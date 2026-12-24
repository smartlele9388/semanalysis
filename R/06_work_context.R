# Run from the analysis directory after 01_clean.R.
set.seed(6121106)
d <- readRDS("07_Reproducibility/local_only/analysis.rds")
d <- subset(d, valid & occupation_ok)
d$hours <- factor(sub("小时", "", d$work_hours), levels = c("30-40", "<30", "41-50", ">50"))
d$exhaustion <- rowMeans(d[paste0("Q", 21:25)])
d$F1 <- rowMeans(d[c("Q15", "Q16", "Q17")])
d$F2 <- rowMeans(d[c("Q45", "Q46", "Q47")])
d$F3 <- rowMeans(d[c("Q48", "Q53", "Q59")])
stopifnot(!anyNA(d[c(
  "hours", "exhaustion", "age", "bmi", "period", "sex", "occupation", "education",
  "date", "F1", "F2", "F3", "Q45", "Q46"
)]))
fit_one <- function(y, adjust_exhaustion) {
  rhs <- c("hours", "age", "bmi", "sex", "education", "occupation", "period")
  if (adjust_exhaustion) rhs <- c(rhs, "exhaustion")
  fit <- lm(reformulate(rhs, y), data = d, na.action = na.fail)
  v <- sandwich::vcovHC(fit, type = "HC3")
  cf <- coef(fit)
  ix <- grep("^hours|^exhaustion$", names(cf))
  # Single-stage nonparametric submission-date bootstrap within period. Refit
  # the same adjustment set. Return NA for an unestimable contrast.
  X <- model.matrix(fit)
  blocks <- split(seq_len(nrow(d)), d$date)
  days <- lapply(split(as.character(d$date), d$period), unique)
  boot <- replicate(500, {
    selected <- unlist(lapply(days, function(z) sample(z, length(z), replace = TRUE)), use.names = FALSE)
    ii <- unlist(blocks[selected], use.names = FALSE)
    lm.fit(X[ii, , drop = FALSE], d[[y]][ii])$coefficients[ix]
  })
  ci <- t(apply(boot, 1, quantile, probs = c(.025, .975), na.rm = TRUE))
  data.frame(
    outcome = y, additional_exhaustion = adjust_exhaustion, n = nrow(d),
    coefficient = names(cf)[ix], estimate = unname(cf[ix]),
    HC3_lower = unname(cf[ix] - qt(.975, df.residual(fit)) * sqrt(diag(v)[ix])),
    HC3_upper = unname(cf[ix] + qt(.975, df.residual(fit)) * sqrt(diag(v)[ix])),
    date_boot_lower = ci[, 1], date_boot_upper = ci[, 2],
    bootstrap_success = rowSums(is.finite(boot)), date_boot_attempts = 500
  )
}
out <- do.call(rbind, lapply(c("F1", "F2", "F3", "Q45", "Q46"), function(y)
  rbind(fit_one(y, FALSE), fit_one(y, TRUE))))
write.csv(out, "02_Statistical_Results/Work_Context.csv", row.names = FALSE, fileEncoding = "UTF-8")
descr <- function(g) {
  data.frame(
    n = nrow(g), women = sum(g$sex == "female"), age_mean = mean(g$age), age_sd = sd(g$age),
    bmi_mean = mean(g$bmi), bmi_sd = sd(g$bmi), days = length(unique(g$date)),
    F1 = mean(g$F1), F2 = mean(g$F2), F3 = mean(g$F3)
  )
}
write.csv(do.call(rbind, lapply(c(split(d, d$period), list(pooled = d)), descr)),
  "02_Statistical_Results/Occupational_Profile.csv",
  fileEncoding = "UTF-8"
)
