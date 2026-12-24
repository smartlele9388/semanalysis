# Weight management difficulties questionnaire
# Rscript --vanilla run_analysis.R "survey.xlsx" "new-output-directory"
# Use the original three-sheet export with Chinese headers and response labels.
# All outputs, including respondent-level files, belong in a private directory.
#
# Tested with R 4.6.0. Install missing packages with install.packages() before use.
# Optional local CSV inputs for comparisons with earlier analyses are selected
# through CFA_REFERENCE_SYNTAX, CFA_REFERENCE_FITS and CFA_REFERENCE_RUNTIME_FITS.
# Without them, the analysis uses only the survey and the built-in model definitions.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop('Usage: Rscript --vanilla run_analysis.R "survey.xlsx" "new-output-directory"')
}

absolute <- function(path) normalizePath(path, winslash = "/", mustWork = TRUE)
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- dirname(absolute(sub("^--file=", "", file_arg[[1L]])))
workbook <- absolute(args[[1L]])
if (dir.exists(workbook) || tolower(tools::file_ext(workbook)) != "xlsx") {
  stop("Expected the original survey .xlsx workbook.")
}

packages <- c(
  "readxl", "psych", "GPArotation", "pbivnorm", "lavaan", "semTools",
  "numDeriv", "mirt", "MASS", "sandwich"
)
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Please install missing R packages: ", paste(missing_packages, collapse = ", "))
}

for (key in c("CFA_REFERENCE_SYNTAX", "CFA_REFERENCE_FITS", "CFA_REFERENCE_RUNTIME_FITS")) {
  path <- Sys.getenv(key)
  if (nzchar(path)) do.call(Sys.setenv, setNames(list(absolute(path)), key))
}
if (nzchar(Sys.getenv("CFA_REFERENCE_RUNTIME_FITS")) && !nzchar(Sys.getenv("CFA_REFERENCE_FITS"))) {
  stop("Runtime comparisons also require CFA_REFERENCE_FITS.")
}
Sys.unsetenv(c("SCENARIO", "PERIOD", "BOOT_PERIOD"))

# Refuse to mix outputs from different runs or save private records in the repository.
destination <- path.expand(args[[2L]])
if (!nzchar(destination) || file.exists(destination)) stop("Choose a new output directory.")
if (!dir.create(destination, recursive = TRUE, mode = "0700")) stop("Cannot create output directory.")
output <- absolute(destination)
if (startsWith(tolower(paste0(output, "/")), tolower(paste0(root, "/")))) {
  stop("Choose a private output directory outside the code repository.")
}
setwd(output)
dir.create("02_Statistical_Results")
dir.create("03_Model_Fit_and_MI")
dir.create("07_Reproducibility/local_only", recursive = TRUE)

# Each module runs in a clean session with its own random seed.
executable <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
rscript <- file.path(R.home("bin"), executable)
run <- function(script, ...) {
  message("Running ", paste(c(script, ...), collapse = " "))
  inputs <- c(file.path(root, "R", script), ...)
  status <- system2(rscript, args = c("--vanilla", shQuote(inputs)))
  if (status != 0L) stop("Analysis failed in ", script, " (exit code ", status, ").")
}

run("01_clean.R", workbook)
run("02_efa.R")
run("03_reliability.R")
run("03b_item_selection.R")
run("06_work_context.R")
for (population in c("occupation", "all_valid")) {
  tasks <- c("invariance", "dif", "irt")
  if (population == "occupation") tasks <- c(tasks, "sex_slopes", "rest_interactions")
  for (task in tasks) run("04_group_psychometrics.R", task, population)
}
run("cfa_grid.R")
run("cfa_collate.R")
run("cfa_date_bootstrap.R")
run("cfa_audit.R")
message("Analysis complete. Keep the output directory private. Review model diagnostics before interpretation.")
