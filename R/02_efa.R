# Recompute item statistics and ordinal parallel analysis from the early occupational records.
set.seed(20261211)
d <- readRDS("07_Reproducibility/local_only/analysis.rds")
domains <- list(F1 = c("Q15", "Q16", "Q17"), F2 = c("Q45", "Q46", "Q47"), F3 = c("Q48", "Q53", "Q59"))
ids <- unlist(domains, use.names = FALSE)
s <- d[d$valid & d$occupation_ok & d$period == "early", ids]
save_tab <- function(x, n) write.csv(x, file.path("02_Statistical_Results", paste0(n, ".csv")),
  row.names = FALSE, na = ""
)
alpha <- function(z) ncol(z) / (ncol(z) - 1) * (1 - sum(diag(cov(z))) / sum(cov(z)))
save_tab(do.call(rbind, lapply(names(domains), function(g) {
  k <- domains[[g]]
  do.call(rbind, lapply(k, function(i) {
    z <- s[[i]]
    other <- setdiff(k, i)
    descr <- psych::describe(z, type = 2)
    data.frame(
      domain = g, item = i, n = length(z), mean = mean(z), sd = sd(z),
      skew_adjusted = descr$skew, kurtosis_excess_adjusted = descr$kurtosis,
      floor_prop = mean(z == 0), ceiling_prop = mean(z == 6), corrected_item_rest_pearson = cor(
        z,
        rowMeans(s[other])
      ),
      alpha_before = alpha(s[k]), alpha_deleted = alpha(s[other])
    )
  }))
})), "Item_Analysis")

# Fixed marginal thresholds. Multinomial likelihood sums over observed bivariate category counts.
# Column shuffling preserves thresholds, which can be cached across the 500 permutation matrices.
v <- as.matrix(s)
th <- lapply(s, function(z) qnorm(cumsum(tabulate(z + 1L, 7))[1:6] / length(z)))
stopifnot(all(is.finite(unlist(th))))
pair <- function(a, b, ta, tb) {
  n <- matrix(tabulate(1L + a + 7L * b, 49), 7, 7)
  left <- rep(ta, times = 6)
  right <- rep(tb, each = 6)
  cdf <- matrix(0, 8, 8)
  cdf[8, ] <- c(0, pnorm(tb), 1)
  cdf[, 8] <- c(0, pnorm(ta), 1)
  nll <- function(r) {
    cdf[2:7, 2:7] <- pbivnorm::pbivnorm(left, right, r)
    p <- cdf[-1, -1] - cdf[-8, -1] - cdf[-1, -8] + cdf[-8, -8]
    -sum(n[n > 0] * log(pmax(p[n > 0], 1e-15)))
  }
  optimize(nll, c(-0.995, 0.995), tol = 1e-6)$minimum
}
poly_matrix <- function(z, thresholds = th) {
  r <- diag(ncol(z))
  dimnames(r) <- list(colnames(z), colnames(z))
  for (i in 2:ncol(z)) for (j in 1:(i - 1)) {
    r[i, j] <- r[j, i] <- pair(z[, i], z[, j], thresholds[[i]], thresholds[[j]])
  }
  r
}
r <- poly_matrix(v)
check <- psych::polychoric(s, correct = 0, smooth = FALSE, progress = FALSE)$rho
stopifnot(max(abs(check - r)) < 0.002)
save_tab(data.frame(item = ids, r, check.names = FALSE), "EFA_Polychoric")
kmo <- psych::KMO(r)
bart <- psych::cortest.bartlett(r, n = nrow(v))
save_tab(data.frame(
  sample = "early_occ", n = nrow(s), kmo = kmo$MSA, bartlett_chisq = bart$chisq,
  df = bart$df, p_value = bart$p.value, log10_p = pchisq(bart$chisq, bart$df,
    lower.tail = FALSE,
    log.p = TRUE
  ) / log(10),
  caveat = "Bartlett reference distribution is approximate for polychoric inputs",
  max_abs_diff_psych_polychoric = max(abs(r - check))
), "EFA_Adequacy")
fit <- psych::fa(r, nfactors = 3, n.obs = nrow(s), fm = "minres", rotate = "promax", n.rotations = 1)
patt <- unclass(fit$loadings)
# Column permutation and sign changes only, align EFA rows with substantive domain labels.
order_by_content <- sapply(domains, function(k) which.max(colMeans(abs(patt[k, , drop = FALSE]))))
stopifnot(!anyDuplicated(order_by_content))
signs <- sign(mapply(function(k, j) mean(patt[k, j]), domains, order_by_content))
L <- sweep(patt[, order_by_content], 2, signs, "*")
colnames(L) <- names(domains)
phi <- fit$Phi[order_by_content, order_by_content] * outer(signs, signs)
colnames(phi) <- rownames(phi) <- names(domains)
save_tab(data.frame(
  item = ids, L, communality = diag(L %*% phi %*% t(L)), msa = kmo$MSAi,
  check.names = FALSE
), "EFA")
save_tab(data.frame(domain = names(domains), phi), "EFA_Factor_Correlations")
roots <- function(r) {
  pc <- eigen(r, symmetric = TRUE, only.values = TRUE)$values
  diag(r) <- 1 - 1 / diag(solve(r))
  c(pc, eigen(r, symmetric = TRUE, only.values = TRUE)$values)
}
B <- 500L
perm <- replicate(B, roots(poly_matrix(apply(v, 2, sample))))
stopifnot(all(is.finite(perm)))
obs <- roots(r)
p95 <- apply(perm, 1, quantile, probs = .95)
save_tab(data.frame(
  method = rep(c("full_correlation_roots", "SMC_reduced_roots"), each = length(ids)),
  rank = rep(seq_along(ids), 2), observed = obs, permutation_mean = rowMeans(perm), permutation_p95 = p95,
  exceeds_null95 = obs > p95, replicates = B, seed = 20261211
), "EFA_Parallel")
cat("Completed", B, "permutations\n")
six <- c("Q15", "Q16", "Q45", "Q46", "Q53", "Q59")
short_pa <- lapply(c("early", "late"), function(period) {
  z <- as.matrix(d[d$valid & d$occupation_ok & d$period == period, six])
  tau <- lapply(seq_len(ncol(z)), function(k) qnorm(cumsum(tabulate(z[, k] + 1L, 7))[1:6] / nrow(z)))
  stopifnot(all(is.finite(unlist(tau))))
  null <- replicate(B, roots(poly_matrix(apply(z, 2, sample), tau)))
  stopifnot(all(is.finite(null)))
  actual <- roots(poly_matrix(z, tau))
  cut <- apply(null, 1, quantile, .95)
  data.frame(
    sample = period, n = nrow(z), method = rep(c("full_correlation_roots", "SMC_reduced_roots"), each = 6),
    rank = rep(1:6, 2), observed = actual, permutation_mean = rowMeans(null), permutation_p95 = cut,
    exceeds_null95 = actual > cut, replicates = B, seed = 20261211
  )
})
save_tab(do.call(rbind, short_pa), "EFA_Parallel_Six")
