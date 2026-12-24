# Run after cfa_grid.R completes. A full sequential rerun takes precedence over batches.
options(stringsAsFactors = FALSE)
internal <- "07_Reproducibility/local_only/cfa_batches"
out <- "03_Model_Fit_and_MI"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
finished <- list.files(internal, pattern = "^COMPLETE$", recursive = TRUE, full.names = TRUE)
dirs <- dirname(finished)
single <- file.path(internal, "all")
if (single %in% dirs) dirs <- single
if (!length(dirs)) stop("No completed CFA batches")
manifest <- lapply(dirs, function(dir) {
  table_names <- readLines(file.path(dir, "COMPLETE"), warn = FALSE)
  # Empty markers were used by earlier grid code with one fresh directory per batch.
  if (!length(table_names)) table_names <- list.files(dir, pattern = "\\.csv$")
  file.path(dir, table_names)
})
published <- unlist(manifest, use.names = FALSE)
stopifnot(all(file.exists(published)))
tables <- unique(basename(published))
combine <- function(x) {
  keys <- unique(unlist(lapply(x, names)))
  x <- lapply(x, function(a) {
    a[setdiff(keys, names(a))] <- NA
    a[, keys, drop = FALSE]
  })
  do.call(rbind, x)
}
write_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
read_table <- function(name) read.csv(file.path(out, paste0(name, ".csv")), check.names = FALSE)
for (fn in tables) {
  files <- published[basename(published) == fn]
  tmp <- combine(lapply(files, read.csv, check.names = FALSE))
  write.csv(tmp, file.path(out, fn), row.names = FALSE, na = "")
}
fits <- read_table("All_CFA_Models")
keys <- c("population", "period", "model", "parameterization")
stopifnot(!anyDuplicated(fits[keys]))
fits$ordinary_p_note <- ifelse(is.na(fits$pvalue),
  "NA: unadjusted DWLS statistic lacks a known reference distribution, or fit failed", ""
)
fits$robust_fit_note <- ifelse(is.na(fits$cfi.robust) | is.na(fits$rmsea.robust),
  "NA: unavailable from lavaan for this estimate; see status, degrees of freedom and log", ""
)
write_table(fits, "All_CFA_Models")
write_table(
  subset(fits, select = c(
    population, period, model, parameterization, n, status, converged, post_check,
    rank, columns, min_latent_eigen, min_residual_eigen, max_abs_factor_corr, missing_note
  )),
  "Convergence_Diagnostics"
)
write_table(subset(fits, model %in% c(
  "nine_three_correlated", "single_Q17_Q45", "single_Q15_Q16", "cross_Q17_F2",
  "six_three_equal", "six_three_free", "nine_drop_Q17", "nine_drop_Q47", "nine_drop_Q48"
)), "Sensitivity_Analysis")
reference_path <- Sys.getenv("CFA_REFERENCE_FITS")
if (nzchar(reference_path)) {
  if (!file.exists(reference_path)) stop("CFA_REFERENCE_FITS must identify a local CSV")
  history <- read.csv(reference_path, check.names = FALSE)
  stopifnot(!anyDuplicated(history[keys[1:3]]))
  stats <- c(
    "chisq", "df", "pvalue", "chisq.scaled", "df.scaled", "pvalue.scaled", "cfi", "tli",
    "rmsea", "rmsea.ci.lower",
    "rmsea.ci.upper", "cfi.scaled", "tli.scaled", "rmsea.scaled", "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled",
    "cfi.robust", "tli.robust", "rmsea.robust", "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr"
  )
  stats <- intersect(stats, names(history))
  if (!length(stats)) stop("No comparable CFA fit-index columns in CFA_REFERENCE_FITS")
  j <- merge(history[c(keys[1:3], "n", "status", stats)], subset(
    fits,
    parameterization == "delta"
  )[c(keys[1:3], "n", "status", stats)],
  by = keys[1:3], suffixes = c("_old", "_new"), all.x = TRUE
  )
  comparison <- do.call(rbind, lapply(stats, function(m) {
    a <- j[[paste0(m, "_old")]]
    b <- j[[paste0(m, "_new")]]
    difference <- ifelse(!is.na(j$n_new) & j$n_old == j$n_new, b - a, NA_real_)
    classification <- ifelse(is.na(j$n_new), "model not rerun", ifelse(j$n_old != j$n_new, "sample sizes differ",
      ifelse(is.na(a) & is.na(b), "both unavailable", ifelse(is.na(a) | is.na(b), "availability changed",
        ifelse(abs(difference) <= .001, "within 0.001", "exceeds 0.001")
      ))
    ))
    data.frame(j[c(keys[1:3], "n_old", "n_new", "status_old", "status_new")],
      metric = m, historical = a, current = b,
      difference = difference, classification = classification
    )
  }))
  write_table(comparison, "Previous_vs_Current_Results")
}
if ("MI_EPC_All.csv" %in% tables) {
  mi <- read_table("MI_EPC_All")
  mi <- subset(mi, population %in% c("named_occupation", "occ_exclude_peak") &
    period %in% c("earlier", "later") & model == "nine_three_correlated" & parameterization == "delta")
  take <- with(mi, (lhs == "F2" & op == "=~" & rhs == "Q17") |
    (lhs == "Q15" & op == "~~" & rhs == "Q16") | (lhs == "Q17" & op == "~~" & rhs == "Q45"))
  write_table(mi[take, ], "Focal_MI")
}
if ("MI_Model_Comparison.csv" %in% tables) {
  comparison <- read_table("MI_Model_Comparison")
  meas <- c("cfi.robust", "tli.robust", "rmsea.robust", "srmr", "cfi.scaled", "tli.scaled", "rmsea.scaled")
  for (i in seq_len(nrow(comparison))) {
    a <- comparison[i, ]
    filt <- fits$population == a$population & fits$period == a$period & fits$parameterization == a$parameterization
    base <- fits[filt & fits$model == a$restricted, ]
    current <- fits[filt & fits$model == a$model, ]
    stopifnot(nrow(base) == 1L, nrow(current) == 1L, base$n == current$n)
    for (m in meas) comparison[i, paste0("change_", m)] <- current[[m]] - base[[m]]
  }
  write_table(comparison, "MI_Model_Comparison")
}
cat(nrow(fits), "model fits;", sum(fits$status == "admissible"), "admissible overidentified.\n")
print(table(fits$status))
