# Environmental variables for early-onset childhood asthma

calibrate_intercept <- function(score, target) {
  uniroot(function(b0) mean(plogis(b0 + score)) - target, c(-15, 15))$root
}

generate_environment <- function(n, id = seq_len(n),
                                 p_female = 0.487, p_preterm = 0.08,
                                 p_smoke = 0.145, p_atopy = 0.25,
                                 or_male_preterm = 1.13, or_smoke_atopy = 1) {
  female <- rbinom(n, 1, p_female)

  # Preterm: higher odds in males (1 - female), calibrated to p_preterm
  preterm_score <- log(or_male_preterm) * (1 - female)
  b0_preterm <- calibrate_intercept(preterm_score, p_preterm)
  preterm <- rbinom(n, 1, plogis(b0_preterm + preterm_score))

  smoke <- rbinom(n, 1, p_smoke)

  # Atopy: fixed by default (or_smoke_atopy = 1), optional sensitivity OR = 1.28
  atopy_score <- log(or_smoke_atopy) * smoke
  b0_atopy <- calibrate_intercept(atopy_score, p_atopy)
  atopy <- rbinom(n, 1, plogis(b0_atopy + atopy_score))

  data.frame(id = id, female = female, preterm = preterm, smoke = smoke, atopy = atopy)
}
