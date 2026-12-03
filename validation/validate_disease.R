# Experimental validation of the childhood asthma disease model
# Run from project root: Rscript --vanilla validation/validate_disease.R

source("R/genetics.R")
source("R/environment.R")
source("R/clinical.R")
source("R/disease.R")

simulate_full_cohort <- function(n, seed, include_interaction = TRUE,
                                 target_prevalence = 0.09,
                                 genetics_config = read_genetics_config()) {
  set.seed(seed)
  genetics <- generate_genetics(n, config = genetics_config)
  genetics$id <- seq_len(n)
  environment <- generate_environment(n, id = genetics$id)
  clinical <- generate_clinical(genetics, environment)
  disease <- generate_disease(
    genetics = genetics,
    environment = environment,
    clinical = clinical,
    include_interaction = include_interaction,
    target_prevalence = target_prevalence
  )

  cohort <- combine_cohort(genetics, environment, clinical)
  cohort$asthma <- disease$asthma
  list(
    data = cohort,
    model = attr(disease, "model"),
    calibration = attr(disease, "calibration"),
    genetics = genetics,
    environment = environment,
    clinical = clinical
  )
}

verify_disease_contracts <- function(genetics_config = read_genetics_config()) {
  set.seed(42L)
  n <- 500L
  g <- generate_genetics(n, config = genetics_config)
  g$id <- seq_len(n)
  e <- generate_environment(n, id = g$id)
  cnd <- generate_clinical(g, e)

  # 1. Reproducibility with identical seed
  set.seed(123L)
  d1 <- generate_disease(g, e, cnd, include_interaction = TRUE)
  set.seed(123L)
  d2 <- generate_disease(g, e, cnd, include_interaction = TRUE)
  stopifnot(identical(d1, d2))

  # 2. Row-order invariance via id alignment
  perm_g <- sample.int(n)
  perm_c <- sample.int(n)
  set.seed(123L)
  d_perm <- generate_disease(g[perm_g, , drop = FALSE], e, cnd[perm_c, , drop = FALSE],
                             include_interaction = TRUE)
  stopifnot(identical(d1$asthma, d_perm$asthma))

  # 3. Exact predict() verification against manual logistic formula
  model <- attr(d1, "model")
  test_profiles <- data.frame(
    rs7216389_T_dosage = c(0L, 1L, 2L, 2L),
    hrv_wheeze = c(0L, 0L, 1L, 1L),
    atopy = c(0L, 1L, 0L, 1L),
    smoke = c(0L, 0L, 1L, 1L),
    preterm = c(0L, 0L, 0L, 1L)
  )
  beta <- coef(model)
  manual_eta <- beta[["(Intercept)"]] +
    beta[["rs7216389_T_dosage"]] * test_profiles$rs7216389_T_dosage +
    beta[["hrv_wheeze"]] * test_profiles$hrv_wheeze +
    beta[["atopy"]] * test_profiles$atopy +
    beta[["smoke"]] * test_profiles$smoke +
    beta[["preterm"]] * test_profiles$preterm +
    beta[["rs7216389_T_dosage:hrv_wheeze"]] * test_profiles$rs7216389_T_dosage * test_profiles$hrv_wheeze
  manual_prob <- stats::plogis(manual_eta)

  pred_link <- stats::predict(model, newdata = test_profiles, type = "link")
  pred_prob <- stats::predict(model, newdata = test_profiles, type = "response")
  pred_class <- stats::predict(model, newdata = test_profiles, type = "class", threshold = 0.25)

  stopifnot(max(abs(pred_link - manual_eta)) < 1e-12)
  stopifnot(max(abs(pred_prob - manual_prob)) < 1e-12)
  stopifnot(identical(pred_class, as.integer(manual_prob >= 0.25)))

  # Single-row and zero-row newdata edge cases
  single_prob <- stats::predict(model, newdata = test_profiles[1L, , drop = FALSE], type = "response")
  stopifnot(length(single_prob) == 1L && abs(single_prob - manual_prob[1L]) < 1e-12)
  empty_prob <- stats::predict(model, newdata = test_profiles[0L, , drop = FALSE], type = "response")
  stopifnot(length(empty_prob) == 0L && is.numeric(empty_prob))

  # 4. Calibration accuracy check
  cohort <- combine_cohort(g, e, cnd)
  recal <- calibrate_disease_model(build_asthma_model(), newdata = cohort, target_prevalence = 0.09)
  stopifnot(abs(mean(stats::predict(recal, cohort, type = "response")) - 0.09) < 1e-9)

  invisible(TRUE)
}

fit_recovery_table <- function(cohort, model, label) {
  fit <- stats::glm(
    asthma ~ rs7216389_T_dosage * hrv_wheeze + atopy + smoke + preterm,
    family = stats::binomial(),
    data = cohort
  )
  sm <- summary(fit)$coefficients
  terms <- c(
    "rs7216389_T_dosage",
    "hrv_wheeze",
    "atopy",
    "smoke",
    "preterm",
    "rs7216389_T_dosage:hrv_wheeze"
  )

  true_or <- vapply(terms, function(term) {
    if (term %in% names(model$odds_ratios)) model$odds_ratios[[term]] else 1.0
  }, numeric(1))

  est <- sm[terms, "Estimate"]
  se <- sm[terms, "Std. Error"]
  pval <- sm[terms, "Pr(>|z|)"]

  data.frame(
    model = label,
    term = terms,
    programmed_or = true_or,
    estimated_or = exp(est),
    ci_lower = exp(est - 1.96 * se),
    ci_upper = exp(est + 1.96 * se),
    log_odds_error = est - log(true_or),
    p_value = pval,
    stringsAsFactors = FALSE
  )
}

stratified_17q21_or <- function(cohort) {
  fit0 <- stats::glm(asthma ~ rs7216389_T_dosage + atopy + smoke + preterm,
                     family = stats::binomial(),
                     data = cohort[cohort$hrv_wheeze == 0L, , drop = FALSE])
  fit1 <- stats::glm(asthma ~ rs7216389_T_dosage + atopy + smoke + preterm,
                     family = stats::binomial(),
                     data = cohort[cohort$hrv_wheeze == 1L, , drop = FALSE])
  c(
    or_g17_no_wheeze = exp(unname(stats::coef(fit0)[["rs7216389_T_dosage"]])),
    or_g17_wheeze = exp(unname(stats::coef(fit1)[["rs7216389_T_dosage"]]))
  )
}

compute_stratified_risk <- function(cohort, model, label) {
  probs <- stats::predict(model, newdata = cohort, type = "response")
  grid <- expand.grid(
    hrv_wheeze = 0:1,
    rs7216389_T_dosage = 0:2,
    KEEP.OUT.ATTRS = FALSE
  )
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    idx <- cohort$hrv_wheeze == grid$hrv_wheeze[i] &
      cohort$rs7216389_T_dosage == grid$rs7216389_T_dosage[i]
    data.frame(
      model = label,
      hrv_wheeze = grid$hrv_wheeze[i],
      rs7216389_T_dosage = grid$rs7216389_T_dosage[i],
      genotype = c("CC", "CT", "TT")[grid$rs7216389_T_dosage[i] + 1L],
      n = sum(idx),
      predicted_prevalence = mean(probs[idx]),
      observed_prevalence = mean(cohort$asthma[idx]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

run_gwas_check <- function(cohort) {
  markers <- grep("^(rs[0-9]+_[ACGT]_dosage|snp_[0-9]+)$", names(cohort), value = TRUE)
  res <- do.call(rbind, lapply(markers, function(marker) {
    fit <- stats::glm(stats::reformulate(marker, response = "asthma"),
                      family = stats::binomial(), data = cohort)
    sm <- summary(fit)$coefficients
    est <- sm[marker, "Estimate"]
    se <- sm[marker, "Std. Error"]
    pval <- sm[marker, "Pr(>|z|)"]
    group <- if (marker == "rs7216389_T_dosage") {
      "17q21_causal"
    } else if (marker %in% c("rs9303277_C_dosage", "rs11557467_G_dosage",
                             "rs12936231_C_dosage", "rs2290400_T_dosage")) {
      "17q21_ld_tag"
    } else if (marker == "rs6967330_A_dosage") {
      "cdhr3_indirect"
    } else {
      "neutral"
    }
    data.frame(
      marker = marker,
      group = group,
      marginal_or = exp(est),
      ci_lower = exp(est - 1.96 * se),
      ci_upper = exp(est + 1.96 * se),
      p_value = pval,
      stringsAsFactors = FALSE
    )
  }))
  res$p_bonferroni <- stats::p.adjust(res$p_value, method = "bonferroni")
  res[order(res$p_value), , drop = FALSE]
}

summarize_replicate <- function(n, seed, include_interaction, genetics_config) {
  label <- if (include_interaction) "interaction" else "additive"
  sim <- simulate_full_cohort(n, seed, include_interaction = include_interaction,
                              genetics_config = genetics_config)
  cohort <- sim$data
  fit <- stats::glm(
    asthma ~ rs7216389_T_dosage * hrv_wheeze + atopy + smoke + preterm,
    family = stats::binomial(),
    data = cohort
  )
  sm <- summary(fit)$coefficients
  strat <- stratified_17q21_or(cohort)

  fit_marg_g17 <- stats::glm(asthma ~ rs7216389_T_dosage, family = stats::binomial(), data = cohort)
  fit_marg_hrv <- stats::glm(asthma ~ hrv_wheeze, family = stats::binomial(), data = cohort)

  data.frame(
    model = label,
    n = n,
    seed = seed,
    intercept = sim$calibration$intercept,
    expected_prevalence = sim$calibration$expected,
    observed_prevalence = sim$calibration$observed,
    prevalence_abs_error = abs(sim$calibration$observed - sim$calibration$target),
    or_g17 = exp(sm["rs7216389_T_dosage", "Estimate"]),
    or_hrv = exp(sm["hrv_wheeze", "Estimate"]),
    or_atopy = exp(sm["atopy", "Estimate"]),
    or_smoke = exp(sm["smoke", "Estimate"]),
    or_preterm = exp(sm["preterm", "Estimate"]),
    or_interaction = exp(sm["rs7216389_T_dosage:hrv_wheeze", "Estimate"]),
    p_interaction = sm["rs7216389_T_dosage:hrv_wheeze", "Pr(>|z|)"],
    or_g17_no_wheeze = strat[["or_g17_no_wheeze"]],
    or_g17_wheeze = strat[["or_g17_wheeze"]],
    marginal_or_g17 = exp(unname(stats::coef(fit_marg_g17)[["rs7216389_T_dosage"]])),
    marginal_or_hrv = exp(unname(stats::coef(fit_marg_hrv)[["hrv_wheeze"]])),
    stringsAsFactors = FALSE
  )
}

plot_disease_validation <- function(strat_risk, recovery_int, output_path) {
  grDevices::png(output_path, width = 1480, height = 580, res = 135)
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit({
    graphics::par(old_par)
    grDevices::dev.off()
  })

  graphics::layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1.15))

  # Panel A: Stratified asthma prevalence by rs7216389 genotype and HRV-wheezing
  graphics::par(mar = c(5, 4.8, 3.2, 1.5))
  int_0 <- strat_risk[strat_risk$model == "interaction" & strat_risk$hrv_wheeze == 0L, ]
  int_1 <- strat_risk[strat_risk$model == "interaction" & strat_risk$hrv_wheeze == 1L, ]
  add_1 <- strat_risk[strat_risk$model == "additive" & strat_risk$hrv_wheeze == 1L, ]

  ymax <- max(c(int_1$observed_prevalence, add_1$observed_prevalence)) * 118
  graphics::plot(
    0:2, 100 * int_1$observed_prevalence,
    type = "b", pch = 19, lwd = 2.2, col = "#C0392B",
    ylim = c(0, ymax), xaxt = "n",
    xlab = "rs7216389 genotype (T allele dosage)",
    ylab = "Observed asthma prevalence (%)",
    main = "A. Stratified asthma risk (N = 10,000)",
    cex.main = 1.05
  )
  graphics::axis(1, at = 0:2, labels = c("CC (0)", "CT (1)", "TT (2)"))
  graphics::lines(0:2, 100 * int_0$observed_prevalence,
                  type = "b", pch = 17, lwd = 2.2, col = "#2980B9")
  graphics::lines(0:2, 100 * add_1$observed_prevalence,
                  type = "b", pch = 1, lwd = 2, lty = 2, col = "#7F8C8D")
  graphics::grid(nx = NA, ny = NULL, col = "#E5E7E9")
  graphics::legend(
    "topleft",
    legend = c(
      "Interaction model: HRV-wheeze = 1",
      "Interaction model: HRV-wheeze = 0",
      "Additive baseline: HRV-wheeze = 1"
    ),
    col = c("#C0392B", "#2980B9", "#7F8C8D"),
    pch = c(19, 17, 1),
    lty = c(1, 1, 2),
    lwd = 2,
    bty = "n",
    cex = 0.85
  )

  # Panel B: Programmed vs GLM-recovered Odds Ratios (N = 10,000)
  graphics::par(mar = c(5, 9.0, 3.2, 1.5))
  rec <- recovery_int[rev(seq_len(nrow(recovery_int))), ]
  y <- seq_len(nrow(rec))
  xlim <- c(0.85, max(c(rec$ci_upper, rec$programmed_or)) * 1.12)
  short_labels <- c(
    "rs7216389_T_dosage" = "17q21 (rs7216389)",
    "hrv_wheeze" = "HRV-wheeze",
    "atopy" = "Atopy",
    "smoke" = "Smoke",
    "preterm" = "Preterm",
    "rs7216389_T_dosage:hrv_wheeze" = "17q21 x HRV"
  )
  graphics::plot(
    rec$estimated_or, y,
    pch = 19, col = "#2C3E50",
    xlim = xlim, ylim = c(0.4, nrow(rec) + 0.6),
    yaxt = "n",
    xlab = "Odds Ratio (95% CI)",
    ylab = "",
    main = "B. Programmed vs. recovered ORs (N = 10,000)",
    cex.main = 1.05
  )
  graphics::axis(2, at = y, labels = short_labels[rec$term], las = 1, cex.axis = 0.92)
  graphics::grid(nx = NULL, ny = NA, col = "#E5E7E9")
  graphics::abline(v = 1, lty = 3, col = "#7F8C8D")
  graphics::segments(rec$ci_lower, y, rec$ci_upper, y, lwd = 2.2, col = "#2C3E50")
  graphics::points(rec$programmed_or, y, pch = 4, cex = 1.35, lwd = 2.2, col = "#E67E22")
  graphics::legend(
    "topright",
    legend = c("GLM recovered OR (95% CI)", "Programmed literature OR"),
    col = c("#2C3E50", "#E67E22"),
    pch = c(19, 4),
    lty = c(1, NA),
    lwd = 2,
    bty = "o",
    bg = "white",
    box.col = "#D5DBDB",
    cex = 0.82
  )
}

run_disease_validation <- function(output_dir = "results/disease",
                                   main_n = 10000L, main_seed = 42L,
                                   sample_sizes = c(2000L, 10000L, 50000L),
                                   seeds = seq_len(20L)) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  genetics_config <- read_genetics_config()

  verify_disease_contracts(genetics_config = genetics_config)

  sim_int <- simulate_full_cohort(main_n, main_seed, include_interaction = TRUE,
                                  genetics_config = genetics_config)
  sim_add <- simulate_full_cohort(main_n, main_seed, include_interaction = FALSE,
                                  genetics_config = genetics_config)

  recovery_int <- fit_recovery_table(sim_int$data, sim_int$model, "interaction")
  recovery_add <- fit_recovery_table(sim_add$data, sim_add$model, "additive")
  parameter_recovery <- rbind(recovery_int, recovery_add)

  strat_risk <- rbind(
    compute_stratified_risk(sim_int$data, sim_int$model, "interaction"),
    compute_stratified_risk(sim_add$data, sim_add$model, "additive")
  )

  model_comparison <- rbind(
    summarize_replicate(main_n, main_seed, include_interaction = TRUE,
                        genetics_config = genetics_config),
    summarize_replicate(main_n, main_seed, include_interaction = FALSE,
                        genetics_config = genetics_config)
  )

  gwas_check <- run_gwas_check(sim_int$data)

  # 120 replicates: 20 seeds x 3 sample sizes x 2 models
  grid <- expand.grid(
    seed = seeds,
    n = sample_sizes,
    include_interaction = c(TRUE, FALSE),
    KEEP.OUT.ATTRS = FALSE
  )
  seed_sensitivity <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    summarize_replicate(
      n = grid$n[i],
      seed = grid$seed[i],
      include_interaction = grid$include_interaction[i],
      genetics_config = genetics_config
    )
  }))

  utils::write.csv(model_comparison, file.path(output_dir, "model_comparison.csv"), row.names = FALSE)
  utils::write.csv(parameter_recovery, file.path(output_dir, "parameter_recovery.csv"), row.names = FALSE)
  utils::write.csv(strat_risk, file.path(output_dir, "stratified_risk.csv"), row.names = FALSE)
  utils::write.csv(gwas_check, file.path(output_dir, "gwas_check.csv"), row.names = FALSE)
  utils::write.csv(seed_sensitivity, file.path(output_dir, "seed_sensitivity.csv"), row.names = FALSE)

  plot_disease_validation(
    strat_risk = strat_risk,
    recovery_int = recovery_int,
    output_path = file.path(output_dir, "disease_validation.png")
  )

  invisible(list(
    model_comparison = model_comparison,
    parameter_recovery = parameter_recovery,
    stratified_risk = strat_risk,
    gwas_check = gwas_check,
    seed_sensitivity = seed_sensitivity
  ))
}

if (sys.nframe() == 0L) {
  res <- run_disease_validation()
  cat("All disease model contract checks passed.\n\n")
  cat("Main comparison (N = 10,000, seed = 42):\n")
  print(res$model_comparison, digits = 4, row.names = FALSE)
  cat("\nParameter recovery (N = 10,000, seed = 42):\n")
  print(res$parameter_recovery, digits = 4, row.names = FALSE)
  cat("\nStratified risk (N = 10,000, seed = 42):\n")
  print(res$stratified_risk, digits = 4, row.names = FALSE)
  cat("\nTop 10 GWAS markers (interaction model, N = 10,000):\n")
  print(utils::head(res$gwas_check, 10L), digits = 4, row.names = FALSE)
}
