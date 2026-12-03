build_asthma_model <- function(include_interaction = TRUE) {
  # Odds ratios from literature
  odds_ratios <- c(
    rs7216389_T_dosage = 1.40,
    hrv_wheeze = 2.00,
    atopy = 1.70,
    smoke = 1.24,
    preterm = 1.40
  )

  if (include_interaction) {
    formula <- ~ rs7216389_T_dosage * hrv_wheeze + atopy + smoke + preterm
    odds_ratios["rs7216389_T_dosage:hrv_wheeze"] <- 1.80
    baseline_risk <- 0.0335 # gives ~9% overall asthma prevalence
  } else {
    formula <- ~ rs7216389_T_dosage + hrv_wheeze + atopy + smoke + preterm
    baseline_risk <- 0.0443 # gives ~9% overall asthma prevalence
  }

  structure(
    list(
      formula = formula,
      coefficients = c("(Intercept)" = qlogis(baseline_risk), log(odds_ratios))
    ),
    class = "asthma_model"
  )
}

predict.asthma_model <- function(object, newdata, type = c("response", "class"),
                                 threshold = 0.5, ...) {
  type <- match.arg(type)
  X <- model.matrix(object$formula, newdata)
  prob <- plogis(as.numeric(X %*% object$coefficients[colnames(X)]))

  if (type == "response") return(prob)
  as.integer(prob >= threshold)
}

generate_disease <- function(genetics, environment, clinical,
                             model = build_asthma_model()) {
  cohort <- merge(environment, clinical, by = "id", sort = FALSE)
  if ("id" %in% names(genetics)) {
    cohort <- merge(cohort, genetics, by = "id", sort = FALSE)
  } else {
    cohort <- cbind(cohort, genetics)
  }

  prob <- predict(model, cohort, type = "response")
  data.frame(id = cohort$id, asthma = rbinom(nrow(cohort), 1, prob))
}
