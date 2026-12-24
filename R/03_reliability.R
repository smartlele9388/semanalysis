# Split-period and pooled occupational reliability and concurrent associations.
set.seed(20261212)
d <- readRDS("07_Reproducibility/local_only/analysis.rds")
d <- d[d$valid & d$occupation_ok, ]
domains <- list(F1 = c("Q15", "Q16", "Q17"), F2 = c("Q45", "Q46", "Q47"), F3 = c("Q48", "Q53", "Q59"))
pairs <- list(F1 = c("Q15", "Q16"), F2 = c("Q45", "Q46"), F3 = c("Q53", "Q59"))
ids <- unlist(domains, use.names = FALSE)
save_tab <- function(x, n) write.csv(x, file.path("02_Statistical_Results", paste0(n, ".csv")),
  row.names = FALSE, na = ""
)
alpha <- function(z) ncol(z) / (ncol(z) - 1) * (1 - sum(diag(cov(z))) / sum(cov(z)))
sb <- function(z) {
  r <- cor(z)[1, 2]
  2 * r / (1 + r)
}
omega <- function(l) sum(l)^2 / (sum(l)^2 + sum(1 - l^2))
q <- function(x, i) unname(quantile(x, i, na.rm = TRUE))
syntax <- paste(vapply(names(domains), function(g) paste(g, "=~", paste(domains[[g]],
  collapse = " + "
)), character(1)), collapse = "\n")
rr <- list()
vv <- list()
assoc <- list()
ds <- list()
ciB <- 2000L
for (cohort in c("pooled_occupation", "early_occ", "late_occ")) {
  s <- switch(cohort,
    pooled_occupation = d,
    early_occ = d[d$period == "early", ],
    late_occ = d[d$period == "late", ]
  )
  m <- lavaan::cfa(syntax, data = s, ordered = ids, estimator = "WLSMV", std.lv = TRUE, parameterization = "delta")
  stopifnot(lavaan::lavInspect(m, "converged"), lavaan::lavInspect(m, "post.check"))
  load <- lavaan::lavInspect(m, "est")$lambda
  jac_idx <- lavaan::lavInspect(m, "free")$lambda
  covpars <- lavaan::lavInspect(m, "vcov")
  phi <- lavaan::lavInspect(m, "cor.lv")
  ord <- lavaan::lavInspect(m, "sampstat")$cov
  observedCR <- semTools::compRelSEM(m, ord.scale = TRUE)
  pearson <- cor(s[ids])
  htmt <- function(R, g, h) {
    within <- function(k) mean(abs(R[k, k][upper.tri(R[k, k])]))
    mean(abs(R[g, h])) / sqrt(within(g) * within(h))
  }
  score <- as.data.frame(lapply(domains, function(k) rowMeans(s[k])))
  small <- as.data.frame(lapply(pairs, function(k) rowMeans(s[k])))
  for (g in names(domains)) {
    k <- domains[[g]]
    L <- load[k, g]
    om <- omega(L)
    # Robust WLSMV sandwich covariance; transform on the logit scale for bounded intervals.
    grad <- numDeriv::grad(function(p) qlogis(omega(p)), L)
    covL <- covpars[jac_idx[k, g], jac_idx[k, g], drop = FALSE]
    se <- sqrt(drop(t(grad) %*% covL %*% grad))
    boot <- replicate(ciB, {
      ix <- sample.int(nrow(s), replace = TRUE)
      c(alpha(s[ix, k]), sb(s[ix, pairs[[g]]]))
    })
    rr[[length(rr) + 1L]] <- data.frame(
      sample = cohort, domain = g, n = nrow(s),
      alpha_observed = alpha(s[k]), alpha_lower = q(boot[1, ], .025), alpha_upper = q(boot[1, ], .975),
      omega_latent_response = om, omega_lower = plogis(qlogis(om) - qnorm(.975) * se),
      omega_upper = plogis(qlogis(om) + qnorm(.975) * se),
      CR_latent_response = om, CR_observed_ordinal = as.numeric(observedCR[g]), AVE_latent_response = mean(L^2),
      SB_six_observed = sb(s[pairs[[g]]]), SB_lower = q(boot[2, ], .025), SB_upper = q(boot[2, ], .975),
      bootstrap_draws = ciB, alpha_SB_interval = "participant percentile",
      omega_interval = "WLSMV sandwich logit delta"
    )
    for (g2 in setdiff(names(domains)[seq_along(domains) > match(g, names(domains))], g)) {
      h <- domains[[g2]]
      sqAVE <- sqrt(mean(L^2))
      sqAVE2 <- sqrt(mean(load[h, g2]^2))
      vv[[length(vv) + 1L]] <- data.frame(
        sample = cohort, domain_a = g, domain_b = g2, n = nrow(s),
        HTMT_abs_polychoric = htmt(ord, k, h), HTMT_abs_pearson = htmt(pearson, k, h),
        score_r = cor(score[[g]], score[[g2]]), latent_r = phi[g, g2], sqrt_AVE_a = sqAVE, sqrt_AVE_b = sqAVE2,
        Fornell_Larcker = min(sqAVE, sqAVE2) > abs(phi[g, g2])
      )
    }
    ds[[length(ds) + 1L]] <- data.frame(
      sample = cohort, domain = g, n = nrow(s),
      mean_9item_score = mean(score[[g]]), sd_9item_score = sd(score[[g]]),
      mean_6item_score = mean(small[[g]]), sd_6item_score = sd(small[[g]])
    )
  }
  # Q55 exercise frequency, Q56 intention to exercise, Q58 dietary-change intention.
  # Match the archived exercise sensitivity Q46/Q48 and omit directly dietary items for Q58.
  specs <- list(
    Q55 = list(F1 = domains$F1, F2 = c("Q45", "Q47"), F3 = c("Q53", "Q59")),
    Q56 = list(F1 = domains$F1, F2 = c("Q45", "Q47"), F3 = c("Q53", "Q59")),
    Q58 = list(F1 = c("Q15", "Q16"), F2 = c("Q46", "Q47"), F3 = "Q53")
  )
  for (target in names(specs)) {
    for (g in names(domains)) {
      for (method in c("full", "overlap_reduced")) {
        used <- if (method == "full") domains[[g]] else specs[[target]][[g]]
        a <- rowMeans(s[used])
        b <- s[[target]]
        keep <- is.finite(a) & is.finite(b)
        a <- a[keep]
        b <- b[keep]
        n <- length(b)
        B <- 1000L
        boot <- replicate(B, {
          ix <- sample.int(n, replace = TRUE)
          cor(a[ix], b[ix], method = "spearman")
        })
        assoc[[length(assoc) + 1L]] <- data.frame(
          sample = cohort, domain = g,
          concurrent_item = target, model = method,
          items_used = paste(used, collapse = "+"), n = n, spearman_rho = cor(a, b, method = "spearman"),
          lower = q(boot, .025), upper = q(boot, .975), B = B,
          interpretation = if (length(used) == 1) "single proxy item, exploratory" else "concurrent self-report"
        )
      }
    }
  }
}
save_tab(do.call(rbind, rr), "Reliability")
save_tab(do.call(rbind, vv), "AVE_HTMT")
save_tab(do.call(rbind, assoc), "Concurrent_Validity")
save_tab(do.call(rbind, ds), "Domain_Scores")
