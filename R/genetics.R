read_genetics_config <- function(config_dir = "config") {
  markers <- read.csv(file.path(config_dir, "genetics.csv"), stringsAsFactors = FALSE)
  haplotypes <- read.csv(file.path(config_dir, "haplotypes.csv"), stringsAsFactors = FALSE)
  settings <- read.csv(file.path(config_dir, "genetics_settings.csv"), stringsAsFactors = FALSE)

  block <- markers[markers$block == "17q21", ]
  allele_columns <- sub("_dosage$", "", block$column)
  phased <- as.matrix(haplotypes[, allele_columns, drop = FALSE])
  probabilities <- haplotypes$probability
  if (nrow(block) != 2L || anyDuplicated(block$column) ||
      anyDuplicated(as.data.frame(phased)) || !all(phased %in% 0:1) ||
      !all(is.finite(probabilities) & probabilities >= 0) ||
      abs(sum(probabilities) - 1) > 1e-10) {
    stop("The 17q21 configuration must contain distinct binary haplotypes with probabilities summing to one.")
  }
  if (!all(is.finite(markers$simulation_p) & markers$simulation_p >= 0 &
           markers$simulation_p <= 1) ||
      any(abs(colSums(phased * probabilities) - block$simulation_p) > 1e-10)) {
    stop("Check the allele frequencies and the 17q21 haplotype marginals.")
  }
  values <- setNames(settings$value, settings$parameter)
  if (!isTRUE(0 < values[["neutral_maf_min"]] &&
              values[["neutral_maf_min"]] <= values[["neutral_maf_max"]] &&
              values[["neutral_maf_max"]] <= 0.5)) {
    stop("The neutral-marker frequencies must be ordered and in (0, 0.5].")
  }

  colnames(phased) <- block$column
  list(markers = markers, phased = phased, haplotype_p = probabilities, settings = values)
}

neutral_allele_frequencies <- function(n_neutral, settings) {
  lower <- settings[["neutral_maf_min"]]
  upper <- settings[["neutral_maf_max"]]
  midpoints <- (seq_len(n_neutral) - 0.5) / max(n_neutral, 1L)
  setNames(lower + (upper - lower) * midpoints, sprintf("snp_%03d", seq_len(n_neutral)))
}

simulate_genetic_sample <- function(n, config, n_neutral, candidate, include_expression) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 || n != floor(n) ||
      !is.numeric(n_neutral) || length(n_neutral) != 1L || !is.finite(n_neutral) ||
      n_neutral < 0 || n_neutral != floor(n_neutral)) {
    stop("n and n_neutral must be non-negative integers.")
  }
  markers <- config$markers
  candidates <- markers$variant[markers$role == "candidate"]
  if (!is.null(candidate) && (length(candidate) != 1L || !candidate %in% candidates)) {
    stop("Select one candidate by rsID or leave candidate = NULL.")
  }

  first <- sample.int(nrow(config$phased), n, replace = TRUE, prob = config$haplotype_p)
  second <- sample.int(nrow(config$phased), n, replace = TRUE, prob = config$haplotype_p)
  block_dosage <- config$phased[first, , drop = FALSE] + config$phased[second, , drop = FALSE]
  cohort <- as.data.frame(block_dosage)
  neutral_p <- neutral_allele_frequencies(n_neutral, config$settings)

  standalone <- markers[
    markers$block == "independent" & (markers$role == "core" | markers$variant %in% candidate),
  ]
  standalone_p <- setNames(standalone$simulation_p, standalone$column)
  for (column in names(standalone_p)) {
    cohort[[column]] <- rbinom(n, size = 2L, prob = standalone_p[[column]])
  }
  for (column in names(neutral_p)) {
    cohort[[column]] <- rbinom(n, size = 2L, prob = neutral_p[[column]])
  }
  if (include_expression) {
    dosage <- cohort$rs7216389_T_dosage
    sd_log <- config$settings[["expression_log_sd"]]
    cohort$ormdl3_expr <- exp(config$settings[["ormdl3_log_effect"]] * dosage + rnorm(n, sd = sd_log))
    cohort$gsdmb_expr <- exp(config$settings[["gsdmb_log_effect"]] * dosage + rnorm(n, sd = sd_log))
  }

  block_p <- setNames(colSums(config$phased * config$haplotype_p), colnames(config$phased))
  list(data = cohort, haplotype_counts = tabulate(c(first, second), nrow(config$phased)),
       allele_p = c(block_p, standalone_p, neutral_p))
}

generate_genetics <- function(n, n_neutral = config$settings[["neutral_count"]],
                              candidate = NULL, include_expression = FALSE,
                              config = read_genetics_config()) {
  simulate_genetic_sample(n, config, n_neutral, candidate, include_expression)$data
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
