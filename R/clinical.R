# Clinical variables (RV-C and HRV-wheezing) for early-onset childhood asthma

calibrate_intercept <- function(score, target) {
  uniroot(function(b0) mean(plogis(b0 + score)) - target, c(-15, 15))$root
}

generate_clinical <- function(genetics, environment,
                              target_rvc = 0.15, target_hrv_wheeze = 0.20,
                              or_cdhr3_rvc = 1.51, or_17q21_wheeze = 1.46,
                              or_rvc_wheeze = 1.30, or_atopy_wheeze = 2.40) {
  if ("id" %in% names(genetics)) {
    genetics <- genetics[match(environment$id, genetics$id), , drop = FALSE]
  }

  # RV-C depends on CDHR3 (rs6967330), calibrated to target_rvc
  rvc_score <- log(or_cdhr3_rvc) * genetics$rs6967330_A_dosage
  b0_rvc <- calibrate_intercept(rvc_score, target_rvc)
  rvc <- rbinom(nrow(environment), 1, plogis(b0_rvc + rvc_score))

  # HRV-wheeze depends on 17q21 (rs7216389), RV-C, and atopy, calibrated to target_hrv_wheeze
  wheeze_score <- log(or_17q21_wheeze) * genetics$rs7216389_T_dosage +
    log(or_rvc_wheeze) * rvc +
    log(or_atopy_wheeze) * environment$atopy
  b0_wheeze <- calibrate_intercept(wheeze_score, target_hrv_wheeze)
  hrv_wheeze <- rbinom(nrow(environment), 1, plogis(b0_wheeze + wheeze_score))

  data.frame(id = environment$id, rvc = rvc, hrv_wheeze = hrv_wheeze)
}
