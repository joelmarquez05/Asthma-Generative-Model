generate_genetics <- function(n, n_neutral = config$settings[["neutral_count"]],
                              candidate = NULL, include_expression = FALSE,
                              model = c("hybrid", "independent"), config = read_genetics_config()) {
  simulate_genetic_sample(n, config, n_neutral, candidate, include_expression, match.arg(model))$data
}

simulate_genetic_sample <- function(n, config, n_neutral, candidate, include_expression,
                                    model = c("hybrid", "independent")) {
  model <- match.arg(model)
  check_sample_inputs(n, n_neutral, candidate, config$markers)
  n <- as.integer(n)
  n_neutral <- as.integer(n_neutral)

  pair <- draw_haplotype_pair(n, config, model)
  cohort <- as.data.frame(pair$first + pair$second)
  indices <- c(encode_haplotype_index(pair$first), encode_haplotype_index(pair$second))
  counts <- tabulate(indices, nbins = nrow(config$haplotype_space$matrix))

  standalone <- standalone_allele_frequencies(config$markers, candidate)
  neutral <- neutral_allele_frequencies(n_neutral, config$settings)
  for (frequencies in list(standalone, neutral)) {
    for (column in names(frequencies)) {
      cohort[[column]] <- rbinom(n, size = 2L, prob = frequencies[[column]])
    }
  }
  if (include_expression) cohort <- add_gene_expression(cohort, n, config$settings)
  block_p <- setNames(config$block$simulation_p, config$block$column)
  list(
    data = cohort,
    model = model,
    haplotype_counts = counts[encode_haplotype_index(config$phased)],
    haplotype_space_counts = counts,
    allele_p = c(block_p, standalone, neutral)
  )
}

local({
  frames <- which(vapply(seq_len(sys.nframe()), function(i) {
    identical(sys.function(i), source) || identical(sys.function(i), sys.source)
  }, logical(1)))
  path <- "R/genetics.R"
  if (length(frames)) {
    frame <- sys.frame(tail(frames, 1L))
    input <- if (is.null(frame$ofile)) frame$file else frame$ofile
    if (is.character(input)) path <- if (isTRUE(frame$chdir)) basename(input) else input
  }
  source(file.path(dirname(path), "genetics_helpers.R"), local = parent.env(environment()))
})
