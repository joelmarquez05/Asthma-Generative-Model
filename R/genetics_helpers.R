format_haplotype_labels <- function(phased, block) {
  letters <- matrix("", nrow = nrow(phased), ncol = ncol(phased))
  for (j in seq_len(ncol(phased))) {
    letters[, j] <- ifelse(phased[, j] == 1L, block$counted_allele[j], block$other_allele[j])
  }
  apply(letters, 1L, paste, collapse = "/")
}
encode_haplotype_index <- function(phased) {
  weights <- 2^(rev(seq_len(ncol(phased))) - 1L)
  as.integer(phased %*% weights) + 1L
}

build_haplotype_space <- function(block, phased, probabilities) {
  grid <- expand.grid(rep(list(0:1), nrow(block)), KEEP.OUT.ATTRS = FALSE)
  space <- unname(as.matrix(grid[rev(seq_len(nrow(block)))]))
  colnames(space) <- block$column

  eur_p <- numeric(nrow(space))
  eur_p[encode_haplotype_index(phased)] <- probabilities

  p <- block$simulation_p
  independent_p <- apply(space, 1L, function(row) {
    prod(ifelse(row == 1L, p, 1 - p))
  })

  list(
    matrix = space,
    labels = format_haplotype_labels(space, block),
    eur_p = eur_p,
    independent_p = independent_p
  )
}

read_genetics_config <- function(config_dir = "config") {
  markers <- read.csv(file.path(config_dir, "genetics.csv"), stringsAsFactors = FALSE)
  haplotypes <- read.csv(file.path(config_dir, "haplotypes.csv"), stringsAsFactors = FALSE)
  settings <- read.csv(file.path(config_dir, "genetics_settings.csv"), stringsAsFactors = FALSE)

  # find the columns that go together
  block <- markers[markers$block == "17q21", , drop = FALSE]
  allele_columns <- sub("_dosage$", "", block$column)
  if (nrow(block) < 2L || anyDuplicated(block$column) ||
      !all(allele_columns %in% names(haplotypes))) {
    stop("The 17q21 block must contain at least two distinct markers present in haplotypes.csv.")
  }

  phased <- as.matrix(haplotypes[, allele_columns, drop = FALSE])
  storage.mode(phased) <- "integer"
  probabilities <- as.numeric(haplotypes$probability)

  # check for repeated rows and make sure the chances add up to 1
  if (anyDuplicated(as.data.frame(phased)) || !all(phased %in% 0:1) ||
      !all(is.finite(probabilities) & probabilities >= 0) ||
      abs(sum(probabilities) - 1) > 1e-9) {
    stop("The 17q21 configuration must contain distinct binary haplotypes with probabilities summing to one.")
  }
  # check that the numbers for the group match across both files
  p <- markers$simulation_p
  block_p <- colSums(phased * probabilities)
  if (!all(is.finite(p) & p >= 0 & p <= 1) || any(abs(block_p - block$simulation_p) > 1e-9)) {
    stop("Check the allele frequencies and the 17q21 haplotype marginals.")
  }

  # check that the letters match the ones in the file
  labels <- format_haplotype_labels(phased, block)
  if ("haplotype" %in% names(haplotypes) && !all(haplotypes$haplotype == labels)) {
    stop("Haplotype labels in haplotypes.csv do not match the allele coding in genetics.csv.")
  }

  # get the range for the neutral variants
  values <- setNames(settings$value, settings$parameter)
  lower <- values["neutral_maf_min"]
  upper <- values["neutral_maf_max"]
  if (!isTRUE(0 < lower && lower <= upper && upper <= 0.5)) {
    stop("The neutral-marker frequencies must be ordered and in (0, 0.5].")
  }

  colnames(phased) <- block$column
  list(
    markers = markers,
    block = block,
    phased = phased,
    haplotype_labels = labels,
    haplotype_p = probabilities,
    haplotype_space = build_haplotype_space(block, phased, probabilities),
    settings = values
  )
}

# space the chances evenly between the two limits
neutral_allele_frequencies <- function(n_neutral, settings) {
  lower <- settings[["neutral_maf_min"]]
  upper <- settings[["neutral_maf_max"]]
  midpoints <- (seq_len(n_neutral) - 0.5) / max(n_neutral, 1L)
  frequencies <- lower + (upper - lower) * midpoints
  setNames(frequencies, sprintf("snp_%03d", seq_len(n_neutral)))
}

# check the counts and the optional variant
check_sample_inputs <- function(n, n_neutral, candidate, markers) {
  valid_count <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 && x == floor(x)
  }
  if (!valid_count(n) || !valid_count(n_neutral)) {
    stop("n and n_neutral must be non-negative integers.")
  }

  candidates <- markers$variant[markers$role == "candidate"]
  if (!is.null(candidate) && (length(candidate) != 1L || !candidate %in% candidates)) {
    stop("Select one candidate by rsID or leave candidate = NULL.")
  }
}

draw_haplotype_pair <- function(n, config, model) {
  block <- config$block
  if (model == "hybrid") {
    # pick whole rows to keep the variants together
    draw <- function() {
      sample.int(nrow(config$phased), n, replace = TRUE, prob = config$haplotype_p)
    }
    hap1 <- config$phased[draw(), , drop = FALSE]
    hap2 <- config$phased[draw(), , drop = FALSE]
  } else {
    # pick each column on its own
    hap1 <- matrix(0L, nrow = n, ncol = nrow(block), dimnames = list(NULL, block$column))
    hap2 <- hap1
    for (j in seq_len(nrow(block))) {
      p <- block$simulation_p[j]
      hap1[, j] <- rbinom(n, size = 1L, prob = p)
      hap2[, j] <- rbinom(n, size = 1L, prob = p)
    }
  }
  list(first = hap1, second = hap2)
}

# get the chances for the separate variants
standalone_allele_frequencies <- function(markers, candidate) {
  selected <- markers$role == "core" | markers$variant %in% candidate
  standalone <- markers[markers$block == "independent" & selected, , drop = FALSE]
  setNames(standalone$simulation_p, standalone$column)
}

# use the variant and a bit of randomness to get gene activity
add_gene_expression <- function(cohort, n, settings) {
  dosage <- cohort$rs7216389_T_dosage
  sd_log <- settings[["expression_log_sd"]]
  cohort$ormdl3_expr <- exp(settings[["ormdl3_log_effect"]] * dosage + rnorm(n, sd = sd_log))
  cohort$gsdmb_expr <- exp(settings[["gsdmb_log_effect"]] * dosage + rnorm(n, sd = sd_log))
  cohort
}

# shuffle the variant columns and keep their original names separately
prepare_genetics_release <- function(dataset) {
  marker_positions <- which(grepl("^(rs[0-9]+_[ACGT]_dosage|snp_[0-9]+)$", names(dataset)))
  shuffled <- marker_positions[sample.int(length(marker_positions))]
  anonymized <- sprintf("marker_%03d", seq_along(shuffled))
  marker_key <- data.frame(released_column = anonymized, internal_column = names(dataset)[shuffled])
  dataset[marker_positions] <- dataset[shuffled]
  names(dataset)[marker_positions] <- anonymized
  list(data = dataset, marker_key = marker_key)
}
