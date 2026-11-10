## run_all.R -------------------------------------------------------------------
## Reproduce every figure and table in this repository.
##
## Run from the project root:
##     Rscript run_all.R
##
## Requires base R (>= 4.0) with the survival, splines and MASS packages, all of
## which ship with R. No CRAN downloads. The data file is in data/raw/.

stopifnot(dir.exists("R"),
          file.exists(file.path("data", "raw", "heart_failure_clinical_records_dataset.csv")))

scripts <- c("R/01_audit.R",
             "R/02_followup_leak.R",
             "R/03_creatinine_leak.R",
             "R/04_survival_model.R",
             "R/05_validation.R")

t0 <- Sys.time()
for (s in scripts) {
  message("\n", strrep("=", 72), "\n", s, "\n", strrep("=", 72))
  source(s, echo = FALSE)
}

message("\n", strrep("=", 72))
message("Done in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
        " seconds.")
message("Figures: ", length(list.files("outputs/figures", "[.]png$")),
        " | Tables: ", length(list.files("outputs/tables", "[.]csv$")))
