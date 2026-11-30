generate_environment <- function(n, id = seq_len(n),
                                 probabilities = c(female = 0.50, preterm = 0.08,
                                                   smoke = 0.15, atopy = 0.25)) {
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

  cohort <- data.frame(id = id, stringsAsFactors = FALSE)
  for (variable in variables) {
    cohort[[variable]] <- stats::rbinom(n, size = 1L, prob = probabilities[[variable]])
  }
  cohort
}
