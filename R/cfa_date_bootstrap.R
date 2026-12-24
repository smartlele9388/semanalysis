# Run in the analysis directory. Date is a collection marker, not a verified site.
suppressPackageStartupMessages(library(lavaan))
d <- readRDS("07_Reproducibility/local_only/analysis.rds")
d <- d[d$valid & d$occupation_ok, ]
items <- paste0("Q", c(15, 16, 17, 45, 46, 47, 48, 53, 59))
model <- "F1 =~ Q15+Q16+Q17
          F2 =~ Q45+Q46+Q47
          F3 =~ Q48+Q53+Q59
          Q17 ~~ Q45"
B <- 200L
dir <- "03_Model_Fit_and_MI"
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
periods <- trimws(strsplit(Sys.getenv("BOOT_PERIOD", "early,late"), ",")[[1]])
stopifnot(length(periods) > 0, all(periods %in% c("early", "late")))
for (p in unique(periods)) {
  set.seed(if (p == "early") 20261212 else 20261213)
  sample <- d[d$period == p, ]
  index <- split(seq_len(nrow(sample)), sample$date)
  if (!length(index)) stop("No collection dates for requested period")
  expected_levels <- lapply(sample[items], function(z) sort(unique(z)))
  go <- function(b) {
    idx <- unlist(index[sample.int(length(index), length(index), replace = TRUE)], use.names = FALSE)
    dat <- sample[idx, items, drop = FALSE]
    result <- data.frame(
      period = p, replicate = b, days = length(index), n = nrow(dat), retained_categories = TRUE,
      status = "pending", residual_r = NA_real_, message = ""
    )
    messages <- character()
    result$retained_categories <- all(vapply(items, function(i) identical(
      expected_levels[[i]],
      sort(unique(dat[[i]]))
    ), logical(1)))
    # DWLS is the WLSMV point-estimation objective; no per-replicate test or SE is needed.
    fit <- tryCatch(
      withCallingHandlers(
        cfa(model,
          data = dat, ordered = items, std.lv = TRUE,
          estimator = "DWLS", test = "none", se = "none", parameterization = "delta"
        ),
        warning = function(w) {
          messages <<- c(messages, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        messages <<- c(messages, conditionMessage(e))
        NULL
      }
    )
    result$message <- gsub("[\r\n]+", " ", paste(unique(messages), collapse = " | "))
    if (is.null(fit) || !isTRUE(lavInspect(fit, "converged"))) {
      result$status <- "failed"
      return(result)
    }
    if (!isTRUE(suppressWarnings(lavInspect(fit, "post.check")))) {
      result$status <- "inadmissible"
      return(result)
    }
    theta <- lavInspect(fit, "theta")
    if (min(eigen(theta, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
      result$status <- "nonpositive_residual_covariance"
      return(result)
    }
    result$status <- if (result$retained_categories) "admissible" else "category_support_changed"
    result$residual_r <- cov2cor(theta)["Q17", "Q45"]
    result
  }
  rows <- lapply(seq_len(B), function(b) {
    if (b %% 10 == 0) cat(p, b, "\n")
    go(b)
  })
  rows <- do.call(rbind, rows)
  write.csv(rows, file.path(dir, paste0("Date_Bootstrap_", p, ".csv")), row.names = FALSE, na = "")
  use <- rows$residual_r[rows$status == "admissible"]
  summary <- data.frame(
    period = p, dates = length(index), B = B, eligible = length(use), median = median(use),
    lo = quantile(use, .025, names = FALSE), hi = quantile(use, .975, names = FALSE),
    note = "Exploratory unweighted resampling of collection dates within period; percentile interval conditional on admissible fits and original category support"
  )
  write.csv(summary, file.path(dir, paste0("Date_Boot_Summary_", p, ".csv")), row.names = FALSE)
}
