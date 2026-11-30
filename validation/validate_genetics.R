source("R/genetics.R")

hwe_exact <- function(counts) {
  n <- sum(counts)
  allele_copies <- counts[2L] + 2L * counts[3L]
  heterozygotes <- seq.int(allele_copies %% 2L, min(allele_copies, 2L * n - allele_copies), by = 2L)
  hom_counted <- (allele_copies - heterozygotes) / 2L
  hom_other <- n - heterozygotes - hom_counted
  # Conditioning on the allele count removes the frequency terms (Wigginton et al., 2005).
  log_prob <- heterozygotes * log(2) -
    lfactorial(heterozygotes) - lfactorial(hom_counted) - lfactorial(hom_other)
  mass <- exp(log_prob - max(log_prob))
  observed <- log_prob[heterozygotes == counts[2L]]
  sum(mass[log_prob <= observed + 1e-9]) / sum(mass)
}

validate_marker <- function(dosage, p) {
  n <- length(dosage)
  counts <- tabulate(dosage + 1L, nbins = 3L)
  props <- counts / n
  expected <- dbinom(0:2, size = 2L, prob = p)
  geno_err <- props - expected
  observed_p <- mean(dosage) / 2
  expected_het <- 2 * observed_p * (1 - observed_p)
  sampling_range <- qbinom(c(0.025, 0.975), 2L * n, p) / (2L * n)
  data.frame(
    n = n,
    p_target = p,
    p_observed = observed_p,
    p_error = observed_p - p,
    p_sampling_lower_95 = sampling_range[1L],
    p_sampling_upper_95 = sampling_range[2L],
    n_0 = counts[1L],
    n_1 = counts[2L],
    n_2 = counts[3L],
    prop_0 = props[1L],
    prop_1 = props[2L],
    prop_2 = props[3L],
    expected_0 = expected[1L],
    expected_1 = expected[2L],
    expected_2 = expected[3L],
    genotype_mae = mean(abs(geno_err)),
    genotype_rmse = sqrt(mean(geno_err^2)),
    genotype_max_error = max(abs(geno_err)),
    f_is = if (expected_het > 0) 1 - props[2L] / expected_het else NA_real_,
    hwe_p = hwe_exact(counts)
  )
}

pairwise_phased_ld <- function(space_matrix, probability) {
  m <- ncol(space_matrix)
  cols <- colnames(space_matrix)
  pairs <- combn(seq_len(m), 2L)
  do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
    i <- pairs[1L, k]
    j <- pairs[2L, k]
    a <- space_matrix[, i]
    b <- space_matrix[, j]
    p_a <- sum(a * probability)
    p_b <- sum(b * probability)
    d <- sum(probability[a == 1L & b == 1L]) - p_a * p_b
    d_max <- if (d >= 0) min(p_a * (1 - p_b), (1 - p_a) * p_b) else
      min(p_a * p_b, (1 - p_a) * (1 - p_b))
    denom <- p_a * (1 - p_a) * p_b * (1 - p_b)
    d_prime <- if (d_max > 0) d / d_max else NA_real_
    r2 <- if (denom > 0) d^2 / denom else NA_real_
    data.frame(
      snp1 = sub("_[ACGT]_dosage$", "", cols[i]),
      snp2 = sub("_[ACGT]_dosage$", "", cols[j]),
      col1 = cols[i],
      col2 = cols[j],
      D = d,
      D_prime = d_prime,
      abs_D_prime = abs(d_prime),
      r2 = r2,
      stringsAsFactors = FALSE
    )
  }))
}

validate_cohort <- function(simulation, config) {
  cohort <- simulation$data
  markers <- names(simulation$allele_p)
  freq <- do.call(rbind, lapply(markers, function(marker) {
    validate_marker(cohort[[marker]], simulation$allele_p[[marker]])
  }))
  freq <- data.frame(
    model = simulation$model,
    marker = markers,
    block = ifelse(markers %in% config$block$column, "17q21", "independent"),
    freq,
    hwe_p_holm = p.adjust(freq$hwe_p, "holm"),
    stringsAsFactors = FALSE
  )

  space <- config$haplotype_space
  total_chrom <- 2 * nrow(cohort)
  observed_space_p <- simulation$haplotype_space_counts / total_chrom

  eur_ld <- pairwise_phased_ld(space$matrix, space$eur_p)
  obs_ld <- pairwise_phased_ld(space$matrix, observed_space_p)

  polymorphic <- freq$p_observed > 0 & freq$p_observed < 1
  dosage_cor <- cor(cohort[, markers[polymorphic], drop = FALSE])
  dosage_r2_vec <- vapply(seq_len(nrow(obs_ld)), function(k) {
    c1 <- obs_ld$col1[k]
    c2 <- obs_ld$col2[k]
    if (c1 %in% colnames(dosage_cor) && c2 %in% colnames(dosage_cor)) {
      dosage_cor[c1, c2]^2
    } else {
      NA_real_
    }
  }, numeric(1L))

  pairwise_ld <- data.frame(
    model = simulation$model,
    snp1 = eur_ld$snp1,
    snp2 = eur_ld$snp2,
    eur_D = eur_ld$D,
    eur_D_prime = eur_ld$D_prime,
    eur_r2 = eur_ld$r2,
    sim_D = obs_ld$D,
    sim_D_prime = obs_ld$D_prime,
    sim_abs_D_prime = obs_ld$abs_D_prime,
    sim_phased_r2 = obs_ld$r2,
    sim_dosage_r2 = dosage_r2_vec,
    r2_error = obs_ld$r2 - eur_ld$r2,
    abs_D_prime_error = obs_ld$abs_D_prime - eur_ld$abs_D_prime,
    stringsAsFactors = FALSE
  )

  # Off-block independent marker correlations
  pair_idx <- which(upper.tri(dosage_cor), arr.ind = TRUE)
  in_block <- config$block$column
  linked <- rownames(dosage_cor)[pair_idx[, 1L]] %in% in_block &
    colnames(dosage_cor)[pair_idx[, 2L]] %in% in_block
  independent_idx <- pair_idx[!linked, , drop = FALSE]
  independent_r <- abs(dosage_cor[independent_idx])
  approx_limit <- if (length(independent_r) > 0L && nrow(cohort) > 3L) {
    tanh(qnorm(1 - 0.05 / (2 * length(independent_r))) / sqrt(nrow(cohort) - 3L))
  } else {
    NA_real_
  }
  max_pair <- if (length(independent_r) > 0L) {
    paste(colnames(dosage_cor)[independent_idx[which.max(independent_r), ]], collapse = " / ")
  } else {
    NA_character_
  }

  # Full 32-haplotype space error metrics against 1000G EUR
  hap_diff <- observed_space_p - space$eur_p
  eur_indices <- encode_haplotype_index(config$phased)
  hap_table <- data.frame(
    haplotype = config$haplotype_labels,
    copies = simulation$haplotype_counts,
    eur_target = config$haplotype_p,
    independent_expected = space$independent_p[eur_indices],
    observed = simulation$haplotype_counts / total_chrom,
    error_vs_eur = simulation$haplotype_counts / total_chrom - config$haplotype_p,
    stringsAsFactors = FALSE
  )
  unobserved_copies <- total_chrom - sum(simulation$haplotype_counts)
  unobserved_row <- data.frame(
    haplotype = "Other (22 non-EUR haplotypes)",
    copies = unobserved_copies,
    eur_target = 0,
    independent_expected = sum(space$independent_p[space$eur_p == 0]),
    observed = unobserved_copies / total_chrom,
    error_vs_eur = unobserved_copies / total_chrom,
    stringsAsFactors = FALSE
  )
  hap_table <- rbind(hap_table, unobserved_row)

  summary_row <- data.frame(
    model = simulation$model,
    n = nrow(cohort),
    n_markers = length(markers),
    allele_mae_all = mean(abs(freq$p_error)),
    allele_rmse_all = sqrt(mean(freq$p_error^2)),
    allele_max_err_all = max(abs(freq$p_error)),
    allele_mae_17q21 = mean(abs(freq$p_error[freq$block == "17q21"])),
    genotype_mae_all = mean(freq$genotype_mae),
    genotype_rmse_all = sqrt(mean(freq$genotype_rmse^2)),
    genotype_mae_17q21 = mean(freq$genotype_mae[freq$block == "17q21"]),
    n_hwe_p_below_05 = sum(freq$hwe_p < 0.05),
    n_hwe_holm_below_05 = sum(freq$hwe_p_holm < 0.05),
    mean_eur_r2_17q21 = mean(pairwise_ld$eur_r2),
    mean_sim_phased_r2_17q21 = mean(pairwise_ld$sim_phased_r2),
    mean_sim_dosage_r2_17q21 = mean(pairwise_ld$sim_dosage_r2),
    mean_eur_dprime_17q21 = mean(pairwise_ld$eur_D_prime),
    mean_sim_abs_dprime_17q21 = mean(pairwise_ld$sim_abs_D_prime),
    ld_phased_r2_rmse = sqrt(mean((pairwise_ld$sim_phased_r2 - pairwise_ld$eur_r2)^2)),
    ld_dosage_r2_rmse = sqrt(mean((pairwise_ld$sim_dosage_r2 - pairwise_ld$eur_r2)^2)),
    ld_abs_dprime_rmse = sqrt(mean((pairwise_ld$sim_abs_D_prime - abs(pairwise_ld$eur_D_prime))^2)),
    ld_signed_dprime_rmse = sqrt(mean((pairwise_ld$sim_D_prime - pairwise_ld$eur_D_prime)^2)),
    haplotype_mae_32 = mean(abs(hap_diff)),
    haplotype_rmse_32 = sqrt(mean(hap_diff^2)),
    haplotype_max_err_32 = max(abs(hap_diff)),
    haplotype_tvd = 0.5 * sum(abs(hap_diff)),
    non_eur_haplotype_mass = sum(observed_space_p[space$eur_p == 0]),
    independent_pairs = length(independent_r),
    max_abs_independent_r = if (length(independent_r) > 0L) max(independent_r) else NA_real_,
    approx_95_familywise_limit = approx_limit,
    independent_pairs_above_limit = sum(independent_r > approx_limit),
    max_independent_pair = max_pair,
    stringsAsFactors = FALSE
  )

  list(
    markers = freq,
    haplotypes = hap_table,
    pairwise_ld = pairwise_ld,
    summary = summary_row
  )
}

validate_against_panel <- function(hybrid_markers, independent_markers, config) {
  reference <- read.csv("data/reference/1000g_phase3_eur_genotypes.csv", stringsAsFactors = FALSE)
  index <- match(config$markers$variant, reference$variant)
  reference <- reference[index, , drop = FALSE]
  p <- config$markers$simulation_p
  h_idx <- match(config$markers$column, hybrid_markers$marker)
  i_idx <- match(config$markers$column, independent_markers$marker)
  data.frame(
    variant = reference$variant,
    block = config$markers$block,
    allele = reference$counted_allele,
    n_eur = reference$n_diploid,
    p_eur = reference$counted_allele_copies / (2L * reference$n_diploid),
    p_model = p,
    p_sim_hybrid = hybrid_markers$p_observed[h_idx],
    p_sim_independent = independent_markers$p_observed[i_idx],
    eur_prop_0 = reference$n_0 / reference$n_diploid,
    eur_prop_1 = reference$n_1 / reference$n_diploid,
    eur_prop_2 = reference$n_2 / reference$n_diploid,
    hwe_model_prop_0 = dbinom(0L, 2L, p),
    hwe_model_prop_1 = dbinom(1L, 2L, p),
    hwe_model_prop_2 = dbinom(2L, 2L, p),
    hybrid_prop_0 = hybrid_markers$prop_0[h_idx],
    hybrid_prop_1 = hybrid_markers$prop_1[h_idx],
    hybrid_prop_2 = hybrid_markers$prop_2[h_idx],
    independent_prop_0 = independent_markers$prop_0[i_idx],
    independent_prop_1 = independent_markers$prop_1[i_idx],
    independent_prop_2 = independent_markers$prop_2[i_idx],
    stringsAsFactors = FALSE
  )
}

verify_reproducibility_and_extensions <- function(config) {
  n_neutral <- config$settings[["neutral_count"]]

  # Exact reproducibility under fixed random seed
  set.seed(42)
  hyb_a <- generate_genetics(1000L, n_neutral = n_neutral, model = "hybrid", config = config)
  set.seed(42)
  hyb_b <- generate_genetics(1000L, n_neutral = n_neutral, model = "hybrid", config = config)
  stopifnot(identical(hyb_a, hyb_b))

  set.seed(42)
  ind_a <- generate_genetics(1000L, n_neutral = n_neutral, model = "independent", config = config)
  set.seed(42)
  ind_b <- generate_genetics(1000L, n_neutral = n_neutral, model = "independent", config = config)
  stopifnot(identical(ind_a, ind_b))

  # Optional candidates, expression, and anonymized release consistency
  for (cand in c("rs1342326", "rs3771166")) {
    set.seed(99)
    ext <- generate_genetics(500L, n_neutral = n_neutral, candidate = cand,
                             include_expression = TRUE, model = "hybrid", config = config)
    stopifnot(ncol(ext) == nrow(config$block) + 1L + 1L + n_neutral + 2L)
    stopifnot(all(c("ormdl3_expr", "gsdmb_expr") %in% names(ext)))
  }

  set.seed(123)
  rel_a <- prepare_genetics_release(hyb_a)
  set.seed(123)
  rel_b <- prepare_genetics_release(hyb_a)
  stopifnot(identical(rel_a, rel_b))
  stopifnot(all(vapply(seq_len(nrow(rel_a$marker_key)), function(k) {
    identical(rel_a$data[[rel_a$marker_key$released_column[k]]],
              hyb_a[[rel_a$marker_key$internal_column[k]]])
  }, logical(1L))))

  invisible(TRUE)
}

plot_genetics_validation <- function(hybrid_val, ind_val, robustness, output_dir) {
  png(file.path(output_dir, "genetics_validation.png"), width = 2100, height = 1380, res = 150)
  on.exit(dev.off())
  par(mfrow = c(2, 2), las = 1)

  col_eur <- "#94A3B8"
  col_hyb <- "#146A75"
  col_ind <- "#D97757"

  # Panel 1: Pairwise LD (r^2) across all 10 17q21 SNP pairs
  par(mar = c(7.2, 4.8, 3.0, 1.2))
  ld_h <- hybrid_val$pairwise_ld
  ld_i <- ind_val$pairwise_ld
  pair_labels <- paste0(sub("^rs", "", ld_h$snp1), "-", sub("^rs", "", ld_h$snp2))
  r2_mat <- rbind(ld_h$eur_r2, ld_h$sim_phased_r2, ld_i$sim_phased_r2)
  bp <- barplot(
    r2_mat,
    beside = TRUE,
    col = c(col_eur, col_hyb, col_ind),
    border = NA,
    ylim = c(0, 1.18),
    names.arg = rep("", ncol(r2_mat)),
    main = "LD per parells (r\u00b2) al bloc 17q21 (N = 10.000)",
    ylab = "r\u00b2 en fase"
  )
  axis(1, at = colMeans(bp), labels = pair_labels, las = 2, cex.axis = 0.72, tick = FALSE)
  legend("top", c("EUR Phase 3", "H\u00edbrid (haplotips)", "Independent (base)"),
         fill = c(col_eur, col_hyb, col_ind), bty = "n", cex = 0.85, ncol = 3)

  # Panel 2: 17q21 Haplotype distribution (grouped for clarity)
  par(mar = c(7.2, 4.8, 3.0, 1.2))
  hh <- hybrid_val$haplotypes
  hi <- ind_val$haplotypes
  eur_other_idx <- 4:(nrow(hh) - 1L)
  non_eur_idx <- nrow(hh)
  hap_groups_eur <- c(hh$eur_target[1:3], sum(hh$eur_target[eur_other_idx]), 0)
  hap_groups_hyb <- c(hh$observed[1:3], sum(hh$observed[eur_other_idx]), hh$observed[non_eur_idx])
  hap_groups_ind <- c(hi$observed[1:3], sum(hi$observed[eur_other_idx]), hi$observed[non_eur_idx])
  hap_mat <- rbind(hap_groups_eur, hap_groups_hyb, hap_groups_ind)
  hap_names <- c("C/T/T/G/C", "T/C/G/C/T", "C/C/G/C/T", "Altres EUR (7)", "No EUR (22)")
  bp2 <- barplot(
    hap_mat,
    beside = TRUE,
    col = c(col_eur, col_hyb, col_ind),
    border = NA,
    ylim = c(0, 0.88),
    names.arg = rep("", ncol(hap_mat)),
    main = "Freq\u00fc\u00e8ncies d'haplotips a 17q21 (5 SNPs)",
    ylab = "Proporci\u00f3 de cromosomes"
  )
  axis(1, at = colMeans(bp2), labels = hap_names, las = 2, cex.axis = 0.80, tick = FALSE)
  legend("top", c("EUR Phase 3", "H\u00edbrid (haplotips)", "Independent (base)"),
         fill = c(col_eur, col_hyb, col_ind), bty = "n", cex = 0.85, ncol = 3)

  # Panel 3: Allele frequency MAE across sample sizes (Hybrid vs Independent)
  par(mar = c(4.6, 4.8, 3.2, 1.2))
  rob_plot <- robustness
  rob_plot$group <- factor(
    paste0(rob_plot$n, "_", rob_plot$model),
    levels = c("2000_hybrid", "2000_independent",
               "10000_hybrid", "10000_independent",
               "50000_hybrid", "50000_independent")
  )
  at_pos <- c(1, 2, 3.6, 4.6, 6.2, 7.2)
  boxplot(
    100 * allele_mae_all ~ group,
    data = rob_plot,
    at = at_pos,
    col = rep(c(col_hyb, col_ind), 3L),
    border = "#1E293B",
    xaxt = "n",
    main = "Error al\u00b7l\u00e8lic mitj\u00e0 (20 llavors per N)",
    xlab = "Mida de la cohort (N)",
    ylab = "MAE freq\u00fc\u00e8ncia al\u00b7l\u00e8lica (punts %)"
  )
  axis(1, at = c(1.5, 4.1, 6.7), labels = c("2.000", "10.000", "50.000"))
  legend("topright", c("H\u00edbrid", "Independent"), fill = c(col_hyb, col_ind), bty = "n", cex = 0.85)

  # Panel 4: LD matrix r^2 RMSE across sample sizes (Hybrid vs Independent)
  par(mar = c(4.6, 4.8, 3.2, 1.2))
  boxplot(
    ld_phased_r2_rmse ~ group,
    data = rob_plot,
    at = at_pos,
    col = rep(c(col_hyb, col_ind), 3L),
    border = "#1E293B",
    xaxt = "n",
    ylim = c(0, 1.05),
    main = "RMSE de la matriu de LD r\u00b2 a 17q21 (20 llavors)",
    xlab = "Mida de la cohort (N)",
    ylab = "RMSE(r\u00b2 simulat, r\u00b2 EUR)"
  )
  axis(1, at = c(1.5, 4.1, 6.7), labels = c("2.000", "10.000", "50.000"))
  legend("right", c("H\u00edbrid", "Independent"), fill = c(col_hyb, col_ind), bty = "n", cex = 0.85)
}

run_genetics_validation <- function(output_dir = "results/genetics") {
  config <- read_genetics_config()
  n_neutral <- config$settings[["neutral_count"]]

  verify_reproducibility_and_extensions(config)

  # Primary comparison at N = 10,000 with fixed seed = 42
  set.seed(42)
  hyb_sim <- simulate_genetic_sample(10000L, config, n_neutral, NULL, FALSE, model = "hybrid")
  hybrid_val <- validate_cohort(hyb_sim, config)

  set.seed(42)
  ind_sim <- simulate_genetic_sample(10000L, config, n_neutral, NULL, FALSE, model = "independent")
  ind_val <- validate_cohort(ind_sim, config)

  model_comparison <- rbind(hybrid_val$summary, ind_val$summary)
  marker_validation <- rbind(hybrid_val$markers, ind_val$markers)
  ld_validation <- rbind(hybrid_val$pairwise_ld, ind_val$pairwise_ld)

  hap_validation <- data.frame(
    haplotype = hybrid_val$haplotypes$haplotype,
    eur_target = hybrid_val$haplotypes$eur_target,
    independent_theoretical = hybrid_val$haplotypes$independent_expected,
    hybrid_copies = hybrid_val$haplotypes$copies,
    hybrid_observed = hybrid_val$haplotypes$observed,
    hybrid_error = hybrid_val$haplotypes$error_vs_eur,
    independent_copies = ind_val$haplotypes$copies,
    independent_observed = ind_val$haplotypes$observed,
    independent_error = ind_val$haplotypes$error_vs_eur,
    stringsAsFactors = FALSE
  )

  reference <- validate_against_panel(hybrid_val$markers, ind_val$markers, config)

  # Multi-seed sensitivity analysis: 20 seeds x 3 sample sizes x 2 models (120 runs)
  scenarios <- expand.grid(
    seed = seq_len(20L),
    n = c(2000L, 10000L, 50000L),
    model = c("hybrid", "independent"),
    stringsAsFactors = FALSE
  )
  robustness <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(index) {
    seed <- scenarios$seed[index]
    n <- scenarios$n[index]
    model <- scenarios$model[index]
    set.seed(seed)
    sim <- simulate_genetic_sample(n, config, n_neutral, NULL, FALSE, model = model)
    checks <- validate_cohort(sim, config)
    s <- checks$summary
    data.frame(
      model = model,
      seed = seed,
      n = n,
      allele_mae_all = s$allele_mae_all,
      allele_rmse_all = s$allele_rmse_all,
      genotype_mae_all = s$genotype_mae_all,
      n_hwe_p_below_05 = s$n_hwe_p_below_05,
      n_hwe_holm_below_05 = s$n_hwe_holm_below_05,
      ld_phased_r2_rmse = s$ld_phased_r2_rmse,
      ld_dosage_r2_rmse = s$ld_dosage_r2_rmse,
      ld_abs_dprime_rmse = s$ld_abs_dprime_rmse,
      haplotype_rmse_32 = s$haplotype_rmse_32,
      haplotype_tvd = s$haplotype_tvd,
      non_eur_haplotype_mass = s$non_eur_haplotype_mass,
      max_abs_independent_r = s$max_abs_independent_r,
      independent_pairs_above_limit = s$independent_pairs_above_limit,
      stringsAsFactors = FALSE
    )
  }))

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(model_comparison, file.path(output_dir, "model_comparison.csv"), row.names = FALSE)
  write.csv(marker_validation, file.path(output_dir, "marker_validation.csv"), row.names = FALSE)
  write.csv(hap_validation, file.path(output_dir, "haplotype_validation.csv"), row.names = FALSE)
  write.csv(ld_validation, file.path(output_dir, "ld_validation.csv"), row.names = FALSE)
  write.csv(reference, file.path(output_dir, "panel_comparison.csv"), row.names = FALSE)
  write.csv(robustness, file.path(output_dir, "seed_sensitivity.csv"), row.names = FALSE)
  plot_genetics_validation(hybrid_val, ind_val, robustness, output_dir)

  cat("Genetics validation complete: Hybrid vs Independent baseline (N = 10000, seed = 42).\n")
  print(model_comparison[, c(
    "model", "allele_mae_all", "genotype_mae_all", "n_hwe_holm_below_05",
    "ld_phased_r2_rmse", "ld_abs_dprime_rmse", "haplotype_tvd", "non_eur_haplotype_mass"
  )], row.names = FALSE)
  cat("\nMulti-seed sensitivity: 20 seeds x (N = 2000, 10000, 50000) x 2 models.\n")
  invisible(list(
    hybrid = hybrid_val,
    independent = ind_val,
    comparison = model_comparison,
    robustness = robustness
  ))
}

if (sys.nframe() == 0L) {
  run_genetics_validation()
}
