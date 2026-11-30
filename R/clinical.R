.calibrate_clinical_intercept <- function(score, target) {
  if (any(!is.finite(score))) {
    stop("The clinical linear predictor must be finite.")
  }
  target_logit <- stats::qlogis(target)
  bracket <- c(target_logit - max(score) - 1, target_logit - min(score) + 1)
  stats::uniroot(function(intercept) mean(stats::plogis(intercept + score)) - target,
                 interval = bracket, tol = 1e-10)$root
}
generate_clinical <- function(genetics, environment,
                              target_rvc = 0.15, target_hrv_wheeze = 0.20,
                              beta_cdhr3 = log(1.51), beta_17q21 = log(1.46),
                              beta_rvc = log(1.30), beta_atopy = log(2.40),
                              beta_rvc_atopy = 0) {
  cdhr3 <- "rs6967330_A_dosage"
  locus_17q21 <- "rs7216389_T_dosage"
  if (!is.data.frame(genetics) || !all(c(cdhr3, locus_17q21) %in% names(genetics))) {
    stop("genetics must contain rs6967330_A_dosage and rs7216389_T_dosage.")
  }
  if (!is.data.frame(environment) || !all(c("id", "atopy") %in% names(environment)) ||
      nrow(environment) == 0L || nrow(environment) != nrow(genetics)) {
    stop("environment must contain id and atopy, with the same non-zero row count as genetics.")
  }
  id <- environment$id
  if (!is.atomic(id) || !is.null(dim(id)) || anyNA(id) || anyDuplicated(id)) {
    stop("environment$id must contain unique, non-missing identifiers.")
  }
  if ("id" %in% names(genetics)) {
    genetic_id <- genetics$id
    if (!is.atomic(genetic_id) || !is.null(dim(genetic_id)) ||
        anyNA(genetic_id) || anyDuplicated(genetic_id) || !setequal(id, genetic_id)) {
      stop("genetics$id and environment$id must contain the same unique identifiers.")
    }
    genetics <- genetics[match(id, genetic_id), , drop = FALSE]
  }

  atopy <- environment$atopy
  if (!is.numeric(atopy) || !is.null(dim(atopy)) || !all(atopy %in% 0:1)) {
    stop("atopy must be coded as 0 or 1.")
  }
  for (column in c(cdhr3, locus_17q21)) {
    dosage <- genetics[[column]]
    if (!is.numeric(dosage) || !is.null(dim(dosage)) || !all(dosage %in% 0:2)) {
      stop(column, " must contain allele dosages of 0, 1 or 2.")
    }
  }
  targets <- list(target_rvc, target_hrv_wheeze)
  effects <- list(beta_cdhr3, beta_17q21, beta_rvc, beta_atopy, beta_rvc_atopy)
  finite_scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!all(vapply(targets, function(x) finite_scalar(x) && x > 0 && x < 1, logical(1)))) {
    stop("The two targets must be probabilities strictly between 0 and 1.")
  }
  if (!all(vapply(effects, finite_scalar, logical(1)))) {
    stop("Each clinical effect must be one finite log-odds coefficient.")
  }

  rvc_score <- beta_cdhr3 * genetics[[cdhr3]]
  rvc_intercept <- .calibrate_clinical_intercept(rvc_score, target_rvc)
  p_rvc <- stats::plogis(rvc_intercept + rvc_score)
  rvc <- stats::rbinom(length(id), size = 1L, prob = p_rvc)

  wheeze_score <- beta_17q21 * genetics[[locus_17q21]] + beta_rvc * rvc +
    beta_atopy * atopy + beta_rvc_atopy * rvc * atopy
  wheeze_intercept <- .calibrate_clinical_intercept(wheeze_score, target_hrv_wheeze)
  p_wheeze <- stats::plogis(wheeze_intercept + wheeze_score)
  hrv_wheeze <- stats::rbinom(length(id), size = 1L, prob = p_wheeze)

  cohort <- data.frame(id = id, rvc = rvc, hrv_wheeze = hrv_wheeze, stringsAsFactors = FALSE)
  attr(cohort, "calibration") <- data.frame(
    outcome = c("rvc", "hrv_wheeze"),
    target = c(target_rvc, target_hrv_wheeze),
    intercept = c(rvc_intercept, wheeze_intercept),
    expected = c(mean(p_rvc), mean(p_wheeze)),
    observed = c(mean(rvc), mean(hrv_wheeze))
  )
  cohort
}
