# Hybrid haplotype-based and independent baseline genetic simulator
# Parameters are stored separately in config/genetics.csv,
# config/haplotypes.csv, and config/genetics_settings.csv.

format_haplotype_labels <- function(phased, block) {
  alleles <- vapply(seq_len(ncol(phased)), function(j) {
    ifelse(phased[, j] == 1L, block$counted_allele[j], block$other_allele[j])
  }, character(nrow(phased)))
  if (is.null(dim(alleles))) {
    alleles <- matrix(alleles, nrow = nrow(phased), ncol = ncol(phased))
  }
  apply(alleles, 1L, paste, collapse = "/")
}

encode_haplotype_index <- function(phased) {
  m <- ncol(phased)
  weights <- 2L^seq.int(m - 1L, 0L, by = -1L)
  as.integer(phased %*% weights) + 1L
}

build_haplotype_space <- function(block, phased, probabilities) {
  m <- nrow(block)
  grid <- expand.grid(rep(list(0:1), m), KEEP.OUT.ATTRS = FALSE)
  # Order columns so column 1 is the most-significant bit matching encode_haplotype_index()
  space <- as.matrix(grid[, rev(seq_len(m)), drop = FALSE])
  storage.mode(space) <- "integer"
  colnames(space) <- block$column
  rownames(space) <- NULL

  idx <- encode_haplotype_index(space)
  space <- space[order(idx), , drop = FALSE]

  eur_p <- numeric(nrow(space))
  eur_p[encode_haplotype_index(phased)] <- probabilities

  marginal_p <- block$simulation_p
  ind_p <- apply(space, 1L, function(bits) {
    prod(ifelse(bits == 1L, marginal_p, 1 - marginal_p))
  })

  list(
    matrix = space,
    labels = format_haplotype_labels(space, block),
    eur_p = eur_p,
    independent_p = ind_p
  )
}

read_genetics_config <- function(config_dir = "config") {
  markers <- read.csv(file.path(config_dir, "genetics.csv"), stringsAsFactors = FALSE)
  haplotypes <- read.csv(file.path(config_dir, "haplotypes.csv"), stringsAsFactors = FALSE)
  settings <- read.csv(file.path(config_dir, "genetics_settings.csv"), stringsAsFactors = FALSE)

  block <- markers[markers$block == "17q21", , drop = FALSE]
  allele_columns <- sub("_dosage$", "", block$column)
  if (nrow(block) < 2L || anyDuplicated(block$column) ||
      !all(allele_columns %in% names(haplotypes))) {
    stop("The 17q21 block must contain at least two distinct markers present in haplotypes.csv.")
  }

  phased <- as.matrix(haplotypes[, allele_columns, drop = FALSE])
  storage.mode(phased) <- "integer"
  probabilities <- as.numeric(haplotypes$probability)
  if (anyDuplicated(as.data.frame(phased)) || !all(phased %in% 0:1) ||
      !all(is.finite(probabilities) & probabilities >= 0) ||
      abs(sum(probabilities) - 1) > 1e-9) {
    stop("The 17q21 configuration must contain distinct binary haplotypes with probabilities summing to one.")
  }
  if (!all(is.finite(markers$simulation_p) & markers$simulation_p >= 0 &
           markers$simulation_p <= 1) ||
      any(abs(colSums(phased * probabilities) - block$simulation_p) > 1e-9)) {
    stop("Check the allele frequencies and the 17q21 haplotype marginals.")
  }

  expected_labels <- format_haplotype_labels(phased, block)
  if ("haplotype" %in% names(haplotypes) && !all(haplotypes$haplotype == expected_labels)) {
    stop("Haplotype labels in haplotypes.csv do not match the allele coding in genetics.csv.")
  }

  values <- setNames(settings$value, settings$parameter)
  if (!isTRUE(0 < values[["neutral_maf_min"]] &&
              values[["neutral_maf_min"]] <= values[["neutral_maf_max"]] &&
              values[["neutral_maf_max"]] <= 0.5)) {
    stop("The neutral-marker frequencies must be ordered and in (0, 0.5].")
  }

  colnames(phased) <- block$column
  haplotype_space <- build_haplotype_space(block, phased, probabilities)
  list(
    markers = markers,
    block = block,
    phased = phased,
    haplotype_labels = expected_labels,
    haplotype_p = probabilities,
    haplotype_space = haplotype_space,
    settings = values
  )
}

neutral_allele_frequencies <- function(n_neutral, settings) {
  lower <- settings[["neutral_maf_min"]]
  upper <- settings[["neutral_maf_max"]]
  midpoints <- (seq_len(n_neutral) - 0.5) / max(n_neutral, 1L)
  setNames(lower + (upper - lower) * midpoints, sprintf("snp_%03d", seq_len(n_neutral)))
}

simulate_genetic_sample <- function(n, config, n_neutral, candidate,
                                    include_expression,
                                    model = c("hybrid", "independent")) {
  model <- match.arg(model)
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 || n != floor(n) ||
      !is.numeric(n_neutral) || length(n_neutral) != 1L || !is.finite(n_neutral) ||
      n_neutral < 0 || n_neutral != floor(n_neutral)) {
    stop("n and n_neutral must be non-negative integers.")
  }
  n <- as.integer(n)
  n_neutral <- as.integer(n_neutral)

  markers <- config$markers
  candidates <- markers$variant[markers$role == "candidate"]
  if (!is.null(candidate) && (length(candidate) != 1L || !candidate %in% candidates)) {
    stop("Select one candidate by rsID or leave candidate = NULL.")
  }

  block <- config$block
  m_block <- nrow(block)
  n_space <- nrow(config$haplotype_space$matrix)

  if (model == "hybrid") {
    first <- sample.int(nrow(config$phased), n, replace = TRUE, prob = config$haplotype_p)
    second <- sample.int(nrow(config$phased), n, replace = TRUE, prob = config$haplotype_p)
    hap1 <- config$phased[first, , drop = FALSE]
    hap2 <- config$phased[second, , drop = FALSE]
  } else {
    # Independent baseline: H_ij^(1), H_ij^(2) ~ iid Bernoulli(p_j), so G_ij ~ Binomial(2, p_j)
    hap1 <- matrix(0L, nrow = n, ncol = m_block, dimnames = list(NULL, block$column))
    hap2 <- matrix(0L, nrow = n, ncol = m_block, dimnames = list(NULL, block$column))
    for (j in seq_len(m_block)) {
      p_j <- block$simulation_p[j]
      hap1[, j] <- rbinom(n, size = 1L, prob = p_j)
      hap2[, j] <- rbinom(n, size = 1L, prob = p_j)
    }
  }

  block_dosage <- hap1 + hap2
  cohort <- as.data.frame(block_dosage)
  hap_indices <- c(encode_haplotype_index(hap1), encode_haplotype_index(hap2))
  space_counts <- tabulate(hap_indices, nbins = n_space)
  observed_eur_indices <- encode_haplotype_index(config$phased)

  standalone <- markers[
    markers$block == "independent" & (markers$role == "core" | markers$variant %in% candidate),
    ,
    drop = FALSE
  ]
  standalone_p <- setNames(standalone$simulation_p, standalone$column)
  for (column in names(standalone_p)) {
    cohort[[column]] <- rbinom(n, size = 2L, prob = standalone_p[[column]])
  }

  neutral_p <- neutral_allele_frequencies(n_neutral, config$settings)
  for (column in names(neutral_p)) {
    cohort[[column]] <- rbinom(n, size = 2L, prob = neutral_p[[column]])
  }

  if (include_expression) {
    dosage <- cohort$rs7216389_T_dosage
    sd_log <- config$settings[["expression_log_sd"]]
    cohort$ormdl3_expr <- exp(config$settings[["ormdl3_log_effect"]] * dosage + rnorm(n, sd = sd_log))
    cohort$gsdmb_expr <- exp(config$settings[["gsdmb_log_effect"]] * dosage + rnorm(n, sd = sd_log))
  }

  block_p <- setNames(block$simulation_p, block$column)
  list(
    data = cohort,
    model = model,
    haplotype_counts = space_counts[observed_eur_indices],
    haplotype_space_counts = space_counts,
    allele_p = c(block_p, standalone_p, neutral_p)
  )
}

generate_genetics <- function(n, n_neutral = config$settings[["neutral_count"]],
                              candidate = NULL, include_expression = FALSE,
                              model = c("hybrid", "independent"),
                              config = read_genetics_config()) {
  model <- match.arg(model)
  simulate_genetic_sample(n, config, n_neutral, candidate, include_expression, model = model)$data
}

prepare_genetics_release <- function(dataset) {
  marker_positions <- which(grepl("^(rs[0-9]+_[ACGT]_dosage|snp_[0-9]+)$", names(dataset)))
  shuffled <- marker_positions[sample.int(length(marker_positions))]
  anonymized <- sprintf("marker_%03d", seq_along(shuffled))
  marker_key <- data.frame(released_column = anonymized, internal_column = names(dataset)[shuffled])
  dataset[marker_positions] <- dataset[shuffled]
  names(dataset)[marker_positions] <- anonymized
  list(data = dataset, marker_key = marker_key)
}
