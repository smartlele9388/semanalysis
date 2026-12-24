# Additional checks after the grid, merge, date bootstrap and (when available)
# the historical-runtime replication. All comparisons use the same item set.
suppressPackageStartupMessages(library(lavaan))
options(stringsAsFactors = FALSE)
target <- "03_Model_Fit_and_MI"
f <- read.csv(file.path(target, "All_CFA_Models.csv"), check.names = FALSE)
syntax <- read.csv(file.path(target, "Model_Syntax.csv"))
dat <- readRDS("07_Reproducibility/local_only/analysis.rds")
keys <- c("population", "period", "model", "parameterization")
id <- subset(syntax, model == "nine_three_orthogonal" & parameterization == "delta" &
  population %in% c("full", "named_occupation"))
rows <- list()
for (i in seq_len(nrow(id))) {
  z <- id[i, ]
  use <- dat$valid & (z$population == "full" | dat$occupation_ok) &
    (z$period == "pooled" | dat$period == if (z$period == "earlier") "early" else "late")
  row <- data.frame(z[c("population", "period", "parameterization", "n")],
    restricted = "nine_three_orthogonal", less_restricted = "nine_three_correlated",
    method = "WLSMV scaled-shifted difference test, Satorra 2000",
    chisq_diff = NA_real_, df_diff = NA_real_, p = NA_real_, status = "model unavailable or inadmissible"
  )
  eligible <- subset(f, population == z$population & period == z$period & parameterization == "delta" &
    model %in% c("nine_three_orthogonal", "nine_three_correlated"))
  if (nrow(eligible) == 2L && all(eligible$status == "admissible")) {
    row <- tryCatch(
      {
        fit3 <- readRDS(file.path(
          "07_Reproducibility/local_only/cfa_objects",
          paste(z$population, z$period, "delta", "nine_three_correlated", "rds", sep = ".")
        ))
        v <- lavNames(fit3, "ov")
        stopifnot(sum(use) == lavInspect(fit3, "nobs"))
        fit2 <- cfa(z$syntax, data = dat[use, v], ordered = v, estimator = "WLSMV", std.lv = TRUE)
        lrt <- lavTestLRT(fit2, fit3, method = "satorra.2000")
        row$chisq_diff <- lrt[2, "Chisq diff"]
        row$df_diff <- lrt[2, "Df diff"]
        row$p <- lrt[2, "Pr(>Chisq)"]
        row$status <- "estimated"
        row
      },
      error = function(e) {
        row$status <- conditionMessage(e)
        row
      }
    )
  }
  rows[[i]] <- row
}
if (length(rows)) write.csv(do.call(rbind, rows), file.path(target, "Orthogonal_vs_Correlated.csv"),
  row.names = FALSE, na = ""
)
# Translate lavaan parameter labels in the constraint score-test table.
if (file.exists(file.path(target, "Constraint_Score.csv"))) {
  score <- read.csv(file.path(target, "Constraint_Score.csv"), check.names = FALSE)
  for (i in seq_len(nrow(score))) {
    s <- score[i, ]
    syn <- subset(
      syntax,
      population == s$population & period == s$period & model == s$model & parameterization == s$parameterization
    )$syntax
    pt <- lavaanify(syn, std.lv = TRUE, auto = TRUE)
    path <- function(label) {
      k <- match(label, pt$plabel)
      if (is.na(k)) return(label)
      paste(pt$lhs[k], pt$op[k], pt$rhs[k])
    }
    score$first_parameter[i] <- path(s$lhs)
    score$second_parameter[i] <- path(s$rhs)
  }
  write.csv(score, file.path(target, "Constraint_Score.csv"), row.names = FALSE, na = "")
}
# Optional comparison across two runtime outputs. The caller supplies both local
# paths. Identically named columns refer to the same fit measure in both files.
runtime <- Sys.getenv("CFA_REFERENCE_RUNTIME_FITS")
archive <- Sys.getenv("CFA_REFERENCE_FITS")
if (nzchar(runtime) && nzchar(archive)) {
  if (!all(file.exists(c(runtime, archive)))) stop("Missing reference comparison input")
  old <- read.csv(runtime, check.names = FALSE)
  archived <- read.csv(archive, check.names = FALSE)
  stopifnot(!anyDuplicated(old[keys[1:3]]), !anyDuplicated(archived[keys[1:3]]))
  stats <- c(
    "chisq.scaled", "df.scaled", "cfi.robust", "tli.robust", "rmsea.robust",
    "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr"
  )
  stats <- Reduce(intersect, list(stats, names(old), names(archived)))
  if (!length(stats)) stop("No comparable runtime fit indices")
  j <- merge(old, subset(f, parameterization == "delta")[c(keys[1:3], "n", "status", stats)],
    by = keys[1:3],
    all.x = TRUE, suffixes = c("_old", "_new")
  )
  orig <- archived[c(keys[1:3], "n", stats)]
  names(orig)[names(orig) == "n"] <- "n_archived"
  names(orig)[match(stats, names(orig))] <- paste0(stats, "_archived")
  j <- merge(j, orig, by = keys[1:3], all.x = TRUE)
  rpt <- do.call(rbind, lapply(stats, function(m) {
    a <- j[[paste0(m, "_old")]]
    b <- j[[paste0(m, "_new")]]
    h <- j[[paste0(m, "_archived")]]
    data.frame(j[c(keys[1:3], "n_archived", "n_old", "n_new", "status")],
      metric = m, archived = h,
      reference_runtime = a, current_runtime = b, version_difference = ifelse(j$n_new == j$n_old, b - a, NA),
      reference_runtime_minus_archive = ifelse(j$n_old == j$n_archived, a - h, NA)
    )
  }))
  write.csv(rpt, file.path(target, "Historical_Runtime_Comparison.csv"), row.names = FALSE, na = "")
}
