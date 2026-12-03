# End-to-end synthetic cohort generator for early-onset childhood asthma
# Run from project root: Rscript --vanilla R/generate_dataset.R

source("R/genetics.R")
source("R/environment.R")
source("R/clinical.R")
source("R/disease.R")

generate_synthetic_cohort <- function(n = 10000L, seed = 2026L,
                                      include_interaction = TRUE,
                                      target_prevalence = 0.09,
                                      output_dir = "data/synthetic",
                                      write_files = TRUE,
                                      anonymize_release = TRUE) {
  set.seed(seed)

  genetics <- generate_genetics(n)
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
  model <- attr(disease, "model")

  release <- NULL
  if (anonymize_release) {
    release <- prepare_genetics_release(cohort)
  }

  if (write_files) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(
      cohort,
      file.path(output_dir, "childhood_asthma_dataset.csv"),
      row.names = FALSE
    )
    if (!is.null(release)) {
      utils::write.csv(
        release$data,
        file.path(output_dir, "childhood_asthma_release.csv"),
        row.names = FALSE
      )
      utils::write.csv(
        release$marker_key,
        file.path(output_dir, "INTERNAL_marker_key.csv"),
        row.names = FALSE
      )
    }
  }

  list(
    data = cohort,
    model = model,
    calibration = attr(disease, "calibration"),
    release = release
  )
}

if (sys.nframe() == 0L) {
  out <- generate_synthetic_cohort()
  print(out$model)
  cat("\nCalibration summary:\n")
  print(out$calibration, row.names = FALSE)
  cat("\nSaved synthetic dataset to data/synthetic/ (", nrow(out$data), " rows x ",
      ncol(out$data), " columns).\n", sep = "")
}
