.environment_conditional_probability <- function(exposed, target, odds_ratio) {
  if (!length(exposed) || target %in% c(0, 1) || odds_ratio == 1) {
    return(rep(target, length(exposed)))
  }

  # Set the baseline so the weighted mean of the two groups equals target.
  share_exposed <- mean(exposed)
  effect <- log(odds_ratio)
  weights <- c(1 - share_exposed, share_exposed)
  scores <- c(0, effect)
  baseline <- stats::uniroot(
    function(intercept) sum(weights * stats::plogis(intercept + scores)) - target,
    interval = stats::qlogis(target) - c(max(scores) + 1, min(scores) - 1),
    tol = 1e-10
  )$root
  stats::plogis(baseline + effect * exposed)
}

generate_environment <- function(n, id = seq_len(n),
                                 probabilities = c(female = 0.487, preterm = 0.08,
                                                   smoke = 0.145, atopy = 0.25),
                                 or_male_preterm = 1.13, or_smoke_atopy = 1) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 || n != floor(n)) {
    stop("n must be a non-negative integer.")
  }
  if (!is.atomic(id) || !is.null(dim(id)) || length(id) != n ||
      anyNA(id) || anyDuplicated(id)) {
    stop("id must contain one unique, non-missing identifier per row.")
  }

  variables <- c("female", "preterm", "smoke", "atopy")
  if (!is.numeric(probabilities) || !is.null(dim(probabilities)) ||
      length(probabilities) != length(variables) ||
      !setequal(names(probabilities), variables) ||
      any(!is.finite(probabilities) | probabilities < 0 | probabilities > 1)) {
    stop("Provide probabilities in [0, 1] named female, preterm, smoke and atopy.")
  }
  positive_scalar <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) && value > 0
  }
  if (!positive_scalar(or_male_preterm) || !positive_scalar(or_smoke_atopy)) {
    stop("Each environmental odds ratio must be a positive finite number.")
  }

  female <- stats::rbinom(n, size = 1L, prob = probabilities[["female"]])
  p_preterm <- .environment_conditional_probability(
    exposed = 1L - female, target = probabilities[["preterm"]], odds_ratio = or_male_preterm
  )
  preterm <- stats::rbinom(n, size = 1L, prob = p_preterm)
  smoke <- stats::rbinom(n, size = 1L, prob = probabilities[["smoke"]])
  p_atopy <- .environment_conditional_probability(
    exposed = smoke, target = probabilities[["atopy"]], odds_ratio = or_smoke_atopy
  )
  atopy <- stats::rbinom(n, size = 1L, prob = p_atopy)

  data.frame(id = id, female = female, preterm = preterm, smoke = smoke, atopy = atopy,
             stringsAsFactors = FALSE)
}
