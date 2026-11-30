source("R/genetics.R")

hwe_exact <- function(counts) {
  n <- sum(counts)
  allele_copies <- counts[2L] + 2L * counts[3L]
  heterozygotes <- seq.int(allele_copies %% 2L, min(allele_copies, 2L * n - allele_copies), by = 2L)
  hom_counted <- (allele_copies - heterozygotes) / 2L
  hom_other <- n - heterozygotes - hom_counted
  # Conditioning on the allele count removes the frequency terms.
  log_prob <- heterozygotes * log(2) -
    lfactorial(heterozygotes) - lfactorial(hom_counted) - lfactorial(hom_other)
  mass <- exp(log_prob - max(log_prob))
  observed <- log_prob[heterozygotes == counts[2L]]
  sum(mass[log_prob <= observed + 1e-9]) / sum(mass)
}

validate_marker <- function(dosage, p) {
  n <- length(dosage)
  counts <- tabulate(dosage + 1L, nbins = 3L)
  expected <- dbinom(0:2, size = 2L, prob = p)
  observed_p <- mean(dosage) / 2
  expected_het <- 2 * observed_p * (1 - observed_p)
  sampling_range <- qbinom(c(0.025, 0.975), 2L * n, p) / (2L * n)
  data.frame(
    n = n, p_target = p, p_observed = observed_p, p_error = observed_p - p,
    p_sampling_lower_95 = sampling_range[1L], p_sampling_upper_95 = sampling_range[2L],
    n_0 = counts[1L], n_1 = counts[2L], n_2 = counts[3L],
    prop_0 = counts[1L] / n, prop_1 = counts[2L] / n, prop_2 = counts[3L] / n,
    expected_0 = expected[1L], expected_1 = expected[2L], expected_2 = expected[3L],
    f_is = if (expected_het > 0) 1 - (counts[2L] / n) / expected_het else NA_real_,
    hwe_p = hwe_exact(counts)
  )
}

phased_ld <- function(haplotypes, probability) {
  p_a <- sum(haplotypes[, 1L] * probability)
  p_b <- sum(haplotypes[, 2L] * probability)
  d <- sum(probability[haplotypes[, 1L] == 1L & haplotypes[, 2L] == 1L]) - p_a * p_b
  d_max <- if (d >= 0) min(p_a * (1 - p_b), (1 - p_a) * p_b) else
    min(p_a * p_b, (1 - p_a) * (1 - p_b))
  denominator <- p_a * (1 - p_a) * p_b * (1 - p_b)
  c(D = d, D_prime = if (d_max > 0) d / d_max else NA_real_,
    r2 = if (denominator > 0) d^2 / denominator else NA_real_)
}

validate_cohort <- function(simulation, config) {
  cohort <- simulation$data
  markers <- names(simulation$allele_p)
  freq <- do.call(rbind, lapply(markers, function(marker) {
    validate_marker(cohort[[marker]], simulation$allele_p[[marker]])
  }))
  freq <- data.frame(marker = markers, freq, hwe_p_holm = p.adjust(freq$hwe_p, "holm"))

  haplotypes <- config$phased
  observed_hap <- simulation$haplotype_counts / (2 * nrow(cohort))
  hap_freq <- data.frame(haplotypes, copies = simulation$haplotype_counts,
                         target = config$haplotype_p, observed = observed_hap)
  names(hap_freq)[1:2] <- sub("_dosage$", "", colnames(haplotypes))
  target_ld <- phased_ld(haplotypes, config$haplotype_p)
  ld <- phased_ld(haplotypes, observed_hap)

  polymorphic <- freq$p_observed > 0 & freq$p_observed < 1
  dosage_cor <- cor(cohort[, markers[polymorphic], drop = FALSE])
  pair_idx <- which(upper.tri(dosage_cor), arr.ind = TRUE)
  in_block <- colnames(haplotypes)
  linked <- rownames(dosage_cor)[pair_idx[, 1L]] %in% in_block &
    colnames(dosage_cor)[pair_idx[, 2L]] %in% in_block
  independent_idx <- pair_idx[!linked, , drop = FALSE]
  independent <- abs(dosage_cor[independent_idx])
  approx_limit <- if (length(independent) > 0L && nrow(cohort) > 3L) {
    tanh(qnorm(1 - 0.05 / (2 * length(independent))) / sqrt(nrow(cohort) - 3L))
  } else NA_real_
  dosage_r2 <- if (all(in_block %in% colnames(dosage_cor))) {
    dosage_cor[in_block[1L], in_block[2L]]^2
  } else NA_real_
  max_pair <- if (length(independent) > 0L) {
    paste(colnames(dosage_cor)[independent_idx[which.max(independent), ]], collapse = " / ")
  } else NA_character_

  list(
    markers = freq, haplotypes = hap_freq,
    ld = data.frame(
      metric = c("phased_D", "phased_D_prime", "phased_r2", "dosage_r2",
                 "max_abs_independent_dosage_r"),
      target = unname(c(target_ld, target_ld["r2"], NA_real_)),
      observed = unname(c(ld, dosage_r2, if (length(independent) > 0L) max(independent) else NA_real_)),
      approx_95_familywise_limit = c(rep(NA_real_, 4L), approx_limit),
      independent_pairs = c(rep(NA_integer_, 4L), length(independent)),
      pairs_above_limit = c(rep(NA_integer_, 4L), sum(independent > approx_limit)),
      max_pair = c(rep(NA_character_, 4L), max_pair)
    )
  )
}

validate_against_panel <- function(simulated, config) {
  reference <- read.csv("data/reference/1000g_phase3_eur_genotypes.csv")
  index <- match(config$markers$variant, reference$variant)
  reference <- reference[index, ]
  p <- config$markers$simulation_p
  data.frame(
    variant = reference$variant, allele = reference$counted_allele, n_eur = reference$n_diploid,
    p_eur = reference$counted_allele_copies / (2L * reference$n_diploid), p_model = p,
    p_sim_default = simulated$p_observed[match(config$markers$column, simulated$marker)],
    eur_prop_0 = reference$n_0 / reference$n_diploid,
    eur_prop_1 = reference$n_1 / reference$n_diploid,
    eur_prop_2 = reference$n_2 / reference$n_diploid,
    hwe_model_prop_0 = dbinom(0L, 2L, p),
    hwe_model_prop_1 = dbinom(1L, 2L, p),
    hwe_model_prop_2 = dbinom(2L, 2L, p)
  )
}

plot_genetics_validation <- function(baseline, robustness, output_dir) {
  png(file.path(output_dir, "genetics_validation.png"), width = 1800, height = 1050, res = 150)
  on.exit(dev.off())
  par(mfrow = c(2, 2), mar = c(4.5, 4.9, 2.9, 1.3), las = 1)
  colors <- c("#C5D6E2", "#146A75")
  for (marker in c("rs7216389_T_dosage", "rs6967330_A_dosage")) {
    row <- baseline$markers[baseline$markers$marker == marker, ]
    values <- rbind(unlist(row[c("expected_0", "expected_1", "expected_2")]),
                    unlist(row[c("prop_0", "prop_1", "prop_2")]))
    barplot(values, beside = TRUE, col = colors, border = NA, names.arg = 0:2, ylim = c(0, 0.80),
            main = sub("_dosage$", "", marker), xlab = "C\u00f2pies de l'al\u00b7lel",
            ylab = "Proporci\u00f3")
    legend("topright", c("Esperada", "Simulada"), fill = colors, bty = "n")
  }

  h <- baseline$haplotypes
  barplot(rbind(h$target, h$observed), beside = TRUE, col = colors, border = NA,
          names.arg = c("C/A", "C/G", "T/A", "T/G"), ylim = c(0, 0.60),
          main = "Haplotips de 17q21", xlab = "rs7216389 / rs2305480", ylab = "Proporci\u00f3")
  legend("topright", c("EUR Phase 3", "Simulada"), fill = colors, bty = "n")

  boxplot(100 * mean_absolute_frequency_error ~ n, data = robustness, col = colors[1L],
          main = "Error de freq\u00fc\u00e8ncia per mida de mostra", xlab = "Participants",
          ylab = "Error absolut mitj\u00e0 (punts percentuals)")
}

run_genetics_validation <- function(output_dir = "results/genetics") {
  config <- read_genetics_config()
  n_neutral <- config$settings[["neutral_count"]]
  set.seed(42)
  sample <- simulate_genetic_sample(10000L, config, n_neutral, NULL, FALSE)
  baseline <- validate_cohort(sample, config)
  reference <- validate_against_panel(baseline$markers, config)

  scenarios <- expand.grid(seed = seq_len(20L), n = c(2000L, 10000L, 50000L))
  robustness <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(index) {
    seed <- scenarios$seed[index]
    n <- scenarios$n[index]
    set.seed(seed)
    sample <- simulate_genetic_sample(n, config, n_neutral, NULL, FALSE)
    checks <- validate_cohort(sample, config)
    independent <- checks$ld[checks$ld$metric == "max_abs_independent_dosage_r", ]
    data.frame(
      seed = seed, n = n,
      mean_absolute_frequency_error = mean(abs(checks$markers$p_error)),
      n_hwe_p_below_05 = sum(checks$markers$hwe_p < 0.05),
      n_hwe_holm_below_05 = sum(checks$markers$hwe_p_holm < 0.05),
      phased_r2 = checks$ld$observed[checks$ld$metric == "phased_r2"],
      max_abs_independent_r = independent$observed,
      independent_pairs_above_limit = independent$pairs_above_limit
    )
  }))

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(baseline$markers, file.path(output_dir, "marker_validation.csv"), row.names = FALSE)
  write.csv(baseline$haplotypes, file.path(output_dir, "haplotype_validation.csv"), row.names = FALSE)
  write.csv(baseline$ld, file.path(output_dir, "ld_validation.csv"), row.names = FALSE)
  write.csv(reference, file.path(output_dir, "panel_comparison.csv"), row.names = FALSE)
  write.csv(robustness, file.path(output_dir, "seed_sensitivity.csv"), row.names = FALSE)
  plot_genetics_validation(baseline, robustness, output_dir)

  cat("Genetics validation: N = 10000, seed = 42.\n")
  print(baseline$ld, row.names = FALSE)
  cat("Sensitivity: 20 seeds each at N = 2000, 10000 and 50000.\n")
  invisible(baseline)
}

if (sys.nframe() == 0L) {
  run_genetics_validation()
}
