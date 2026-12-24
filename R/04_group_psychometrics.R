# Run after cleaning. Arguments select the task and population, respectively.
# The main analysis adds sex_slopes and rest_interactions for the occupational sample.
args <- commandArgs(trailingOnly = TRUE)
task <- if (length(args)) args[1] else "all"
tasks <- c("invariance", "dif", "irt", "sex_slopes", "rest_interactions", "all")
if (length(args) > 2L || !task %in% tasks) stop("Expected task: ", paste(tasks, collapse = ", "))
if (!file.exists("07_Reproducibility/local_only/analysis.rds")) stop("Run 01_clean.R first.")
set.seed(20261211)
suppressPackageStartupMessages(library(lavaan))
d <- readRDS("07_Reproducibility/local_only/analysis.rds")
population <- if (length(args) >= 2) args[2] else "occupation"
stopifnot(population %in% c("occupation", "all_valid"))
d <- if (population == "occupation") subset(d, valid & occupation_ok) else subset(d, valid)
suffix <- if (population == "all_valid") "_AllValid" else ""
domains <- list(F1 = c("Q15", "Q16", "Q17"), F2 = c("Q45", "Q46", "Q47"), F3 = c("Q48", "Q53", "Q59"))
items <- unname(unlist(domains))
form <- paste(sapply(names(domains), function(f) paste(f, "=~", paste(domains[[f]],
  collapse = " + "
))), collapse = "\n")
out <- "02_Statistical_Results"
obj <- "07_Reproducibility/local_only/group_model_objects"
syntax_dir <- "07_Reproducibility/group_model_syntax"
if (population == "all_valid") {
  obj <- file.path(obj, population)
  syntax_dir <- file.path(syntax_dir, population)
}
dir.create(obj, recursive = TRUE, showWarnings = FALSE)
dir.create(syntax_dir, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) {
  if (is.list(x) && !is.data.frame(x)) x <- do.call(rbind, x)
  if (!is.null(x)) write.csv(x, file.path(out, paste0(name, suffix, ".csv")),
    row.names = FALSE,
    na = "NA", fileEncoding = "UTF-8"
  )
}
capture_fit <- function(expr) {
  warn <- character()
  result <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warn <<- unique(c(warn, conditionMessage(w)))
    invokeRestart("muffleWarning")
  }), error = function(e) e)
  list(value = result, warns = paste(warn, collapse = " | "), error = if (inherits(
    result,
    "error"
  )) conditionMessage(result) else "")
}
model_ok <- function(f) isTRUE(lavInspect(f, "converged")) && isTRUE(suppressWarnings(lavInspect(f, "post.check")))
indices <- c(
  "chisq", "df", "pvalue", "cfi", "tli", "rmsea", "rmsea.ci.lower", "rmsea.ci.upper",
  "chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.scaled", "tli.scaled", "rmsea.scaled",
  "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled", "cfi.robust", "tli.robust", "rmsea.robust",
  "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr"
)
get_fit <- function(f) {
  empty <- setNames(rep(NA_real_, length(indices)), indices)
  if (!is.null(f) && isTRUE(lavInspect(f, "converged"))) {
    v <- suppressWarnings(fitMeasures(f, indices))
    empty[names(v)] <- v
  }
  as.data.frame(as.list(empty), check.names = FALSE)
}
safe_diff <- function(base, restricted) {
  w <- capture_fit(lavTestLRT(base, restricted, method = "satorra.2000"))
  if (nzchar(w$error)) return(c(chi = NA, df = NA, p = NA))
  tailval <- function(n) as.numeric(tail(w$value[[n]], 1))
  c(chi = tailval("Chisq diff"), df = tailval("Df diff"), p = tailval("Pr(>Chisq)"))
}
if (task %in% c("all", "invariance")) {
  stages <- list(configural = character(), thresholds = "thresholds", loadings = c(
    "thresholds",
    "loadings"
  ), intercepts = c("thresholds", "loadings", "intercepts"), strict = c(
    "thresholds",
    "loadings", "intercepts", "residuals"
  ))
  groups <- list(
    sex = d$sex, period = d$period, BMI = ifelse(d$bmi < 18.5, NA, ifelse(d$bmi < 24,
      "normal", "overweight_or_obese"
    )),
    age_exploratory = cut(d$age, c(-Inf, 34, 49, Inf), labels = c("18_34", "35_49", "50_plus")),
    BMI_three_category = cut(d$bmi, c(18.5, 24, 28, Inf), right = FALSE, labels = c("normal", "overweight", "obese")),
    BMI_exploratory = cut(d$bmi, c(-Inf, 18.5, 24, 28, Inf),
      right = FALSE,
      labels = c("underweight", "normal", "overweight", "obese")
    )
  )
  results <- sparse <- counts <- list()
  for (g in names(groups)) {
    grp <- factor(groups[[g]])
    dat <- data.frame(d[, items], grp = grp)
    dat <- droplevels(dat[!is.na(dat$grp), ])
    ns <- table(dat$grp)
    counts[[g]] <- data.frame(grouping = g, category = names(ns), n = as.integer(ns))
    cc <- do.call(rbind, lapply(items, function(it) {
      tab <- as.data.frame(table(category = dat$grp, response = factor(dat[[it]], levels = 0:6)))
      data.frame(grouping = g, item = it, tab, sparse_lt5 = tab$Freq < 5)
    }))
    sparse[[g]] <- cc
    reason <- if (any(cc$Freq == 0)) "At least one original item category absent in a group; common seven-category ordinal model unavailable." else if (grepl("exploratory", g) && any(ns < 100)) "Exploratory group n < 100; unstable for seven-category nine-item WLSMV." else ""
    previous <- NULL
    previous_fm <- NULL
    for (stage in names(stages)) {
      cat("Invariance", g, stage, "\n")
      flush.console()
      f <- NULL
      warns <- ""
      err <- reason
      if (!nzchar(reason)) {
        run <- capture_fit({
          s <- semTools::measEq.syntax(
            configural.model = form, data = dat, ordered = items,
            group = "grp", parameterization = "theta", ID.fac = "std.lv", ID.cat = "Wu.Estabrook.2016",
            group.equal = stages[[stage]]
          )
          writeLines(as.character(s), file.path(syntax_dir, paste0("inv_", g, "_", stage, ".txt")))
          cfa(as.character(s),
            data = dat, ordered = items, group = "grp",
            parameterization = "theta", estimator = "WLSMV", meanstructure = TRUE
          )
        })
        warns <- run$warns
        err <- run$error
        if (!nzchar(err)) f <- run$value
      }
      ok <- !is.null(f) && model_ok(f)
      fm <- get_fit(f)
      diff <- if (ok && !is.null(previous) && model_ok(previous)) safe_diff(
        previous,
        f
      ) else c(chi = NA, df = NA, p = NA)
      delnames <- c("cfi.robust", "tli.robust", "rmsea.robust", "srmr", "cfi.scaled", "tli.scaled", "rmsea.scaled")
      del <- if (!is.null(previous_fm) && ok && !is.null(previous) && model_ok(previous)) fm[delnames] - previous_fm[delnames] else fm[delnames] * NA_real_
      names(del) <- paste0("delta_", names(del))
      results[[length(results) + 1]] <- data.frame(
        grouping = g, stage = stage, n = nrow(dat),
        converged = !is.null(f) && lavInspect(f, "converged"), admissible = ok, fm, del,
        diff_chisq = diff[1], diff_df = diff[2], diff_p = diff[3],
        indices_note = if (!is.null(f) && is.na(fm$cfi.robust)) "Categorical robust fit not returned by lavaan under this constraint set; scaled family shown separately." else "", warn = warns, error = err, check.names = FALSE, row.names = NULL
      )
      if (!is.null(f)) saveRDS(f, file.path(obj, paste0("inv_", g, "_", stage, ".rds")))
      previous <- f
      previous_fm <- fm
    }
    save_csv(results, "Measurement_Invariance")
    save_csv(
      sparse,
      "Invariance_Category_Counts"
    )
    save_csv(counts, "Invariance_Group_N")
  }
}
# Restricted cubic spline basis (four historical empirical knots). Scale nonlinear
# columns for numerical stability; keep the latent-mean spline function space.
rcs <- function(x, ref, unit) {
  t <- unname(quantile(x, c(.05, .35, .65, .95)))
  z <- function(j) pmax(x - t[j], 0)^3
  b <- sapply(
    1:2,
    function(j) (z(j) - (t[4] - t[j]) / (t[4] - t[3]) * z(3) + (t[3] - t[j]) / (t[4] - t[3]) * z(4)) / (t[4] - t[1])^2
  )
  cbind((x - ref) / unit, scale(b))
}
if (task %in% c("all", "dif")) {
  dat <- d[complete.cases(d[, c(items, "age", "bmi", "sex", "period")]), ]
  dat[, c("age10", "age_n1", "age_n2")] <- as.data.frame(rcs(dat$age, 40, 10))
  dat[, c("bmi5", "bmi_n1", "bmi_n2")] <- as.data.frame(rcs(dat$bmi, 24, 5))
  dat$female <- as.integer(dat$sex == "female")
  dat$late <- as.integer(dat$period == "late")
  predictors <- c("age10", "bmi5", "female")
  mean_cov <- c("age10", "age_n1", "age_n2", "bmi5", "bmi_n1", "bmi_n2", "female", "late")
  tests <- effects <- logs <- list()
  for (dom in names(domains)) for (anch in 1:3) {
    its <- domains[[dom]]
    anchor <- its[anch]
    targets <- its[-anch]
    key <- paste(dom, anchor, sep = "_")
    cat("Uniform DIF", key, "\n")
    syntax <- c(
      paste("F =~", paste(its, collapse = " + ")), paste("F ~", paste(mean_cov, collapse = " + ")),
      sapply(seq_along(targets), function(i) paste(targets[i], "~", paste(paste0(
        "b", i,
        seq_along(predictors), "*", predictors
      ), collapse = "+")))
    )
    writeLines(syntax, file.path(syntax_dir, paste0("mimic_", key, ".txt")))
    run <- capture_fit(cfa(paste(syntax, collapse = "\n"),
      data = dat, estimator = "WLSMV",
      ordered = its, std.lv = TRUE, parameterization = "theta", fixed.x = TRUE
    ))
    ok <- !nzchar(run$error) && model_ok(run$value)
    logs[[key]] <- data.frame(
      domain = dom, anchor = anchor, admissible = ok, n = nrow(dat),
      warning = run$warns, error = run$error
    )
    for (j in seq_along(predictors)) {
      w <- if (ok) capture_fit(lavTestWald(run$value, paste(paste0("b", 1:2, j, " == 0"),
        collapse = "\n"
      ))) else list(error = "Model unavailable or inadmissible")
      stat <- if (!nzchar(w$error)) w$value else list(stat = NA, df = NA, p.value = NA)
      tests[[length(tests) + 1]] <- data.frame(
        domain = dom, anchor = anchor, anchor_set = anch,
        n = nrow(dat), covariate = predictors[j], Wald = stat$stat, df = stat$df, p = stat$p.value,
        error = w$error
      )
    }
    if (ok) {
      tab <- parameterEstimates(run$value, ci = TRUE)
      effects[[key]] <- cbind(
        data.frame(domain = dom, anchor = anchor, anchor_set = anch),
        tab[tab$op == "~" & tab$lhs %in% targets, c("lhs", "rhs", "est", "se", "ci.lower", "ci.upper", "pvalue")]
      )
      saveRDS(run$value, file.path(obj, paste0("mimic_", key, ".rds")))
    }
  }
  tests <- do.call(rbind, tests)
  tests$q <- ave(tests$p, tests$anchor_set, FUN = function(p) p.adjust(p, method = "BH"))
  save_csv(tests, "DIF")
  save_csv(effects, "DIF_Item_Effects")
  save_csv(logs, "DIF_Diagnostics")
}
if (task %in% c("irt", "sex_slopes", "all")) suppressPackageStartupMessages(library(mirt))
if (task %in% c("irt", "all")) {
  params <- metrics <- curves <- category <- local_dep <- list()
  for (cohort in c("combined", "early", "late")) for (dom in names(domains)) {
    ix <- if (cohort == "combined") rep(TRUE, nrow(d)) else d$period == cohort
    its <- domains[[dom]]
    dat <- d[ix, its, drop = FALSE]
    key <- paste(cohort, dom, sep = "_")
    cat("IRT", key, "\n")
    run <- capture_fit(mirt(dat, 1,
      itemtype = "graded", method = "EM", quadpts = 61,
      technical = list(NCYCLES = 1500), TOL = 1e-5, verbose = FALSE
    ))
    initial_convergence <- !nzchar(run$error) && extract.mirt(run$value, "converged")
    initial_ll <- if (!nzchar(run$error)) as.numeric(logLik(run$value)) else NA_real_
    initial_iter <- if (!nzchar(run$error)) extract.mirt(run$value, "iterations") else NA_integer_
    retry_used <- !nzchar(run$error) && !initial_convergence
    if (retry_used) {
      # Resume the same model from EM estimates with the package's standard
      # parameter-change tolerance. Retain first-attempt diagnostics.
      start <- mod2values(run$value)
      retry <- capture_fit(mirt(dat, 1,
        itemtype = "graded", pars = start, method = "EM", quadpts = 61,
        technical = list(NCYCLES = 2500), TOL = 1e-4, verbose = FALSE
      ))
      if (nzchar(retry$error)) run$warns <- paste(run$warns, "Retry:", retry$error)
      else run <- retry
    }
    met <- data.frame(
      sample = cohort, domain = dom, n = nrow(dat), converged = FALSE, iterations = NA,
      first_converged = initial_convergence, first_logLik = initial_ll,
      first_iterations = initial_iter, retry = retry_used, logLik = NA, marginal_reliability = NA,
      EAP_empirical_reliability = NA,
      warning = run$warns, error = run$error
    )
    if (!nzchar(run$error)) {
      f <- run$value
      saveRDS(f, file.path(obj, paste0("irt_", key, ".rds")))
      met$converged <- extract.mirt(f, "converged")
      met$iterations <- extract.mirt(f, "iterations")
      met$logLik <- as.numeric(logLik(f))
    }
    if (isTRUE(met$converged)) {
      p <- as.data.frame(coef(f, IRTpars = TRUE, simplify = TRUE)$items)
      params[[key]] <- data.frame(sample = cohort, domain = dom, item = rownames(p), p, row.names = NULL)
      met$marginal_reliability <- marginal_rxx(f)
      met$EAP_empirical_reliability <- as.numeric(empirical_rxx(fscores(f,
        method = "EAP",
        full.scores = TRUE, full.scores.SE = TRUE
      )))
      theta <- matrix(seq(-3, 3, .05), ncol = 1)
      di <- testinfo(f, theta)
      for (i in seq_along(its)) {
        it <- extract.item(f, i)
        label <- paste(key, its[i])
        inf <- iteminfo(it, theta)
        curves[[label]] <- data.frame(sample = cohort, domain = dom, item = its[i], theta = theta[
          ,
          1
        ], information = inf, domain_information = di)
        probs <- probtrace(it, theta)
        category[[label]] <- data.frame(
          sample = cohort, domain = dom, item = its[i],
          theta = theta[, 1], setNames(as.data.frame(probs), paste0("P", 0:6))
        )
      }
      invisible(capture.output(q <- residuals(f, type = "Q3", verbose = FALSE)))
      ij <- which(upper.tri(q), arr.ind = TRUE)
      local_dep[[key]] <- data.frame(
        sample = cohort, domain = dom, item1 = its[ij[, 1]],
        item2 = its[ij[, 2]], Q3 = q[ij], centered_Q3 = q[ij] - mean(q[ij])
      )
    }
    metrics[[key]] <- met
    save_csv(metrics, "IRT_Diagnostics")
    save_csv(params, "IRT")
    save_csv(
      curves,
      "IRT_Information"
    )
    save_csv(category, "IRT_Category_Probabilities")
    save_csv(
      local_dep,
      "IRT_Local_Dependence"
    )
  }
}
if (task %in% c("sex_slopes", "all")) {
  # Per domain and anchor: all non-anchor category intercepts differ between groups.
  # Contrast models with two target slopes free vs slopes constrained; free focal mean and variance.
  # mirt slopes are in logistic units. Nonuniform sex DIF here is marginal with respect to age/BMI.
  rows <- slopes <- list()
  for (dom in names(domains)) for (anch in 1:3) {
    its <- domains[[dom]]
    anchor <- its[anch]
    key <- paste(dom, anchor)
    dat <- d[!is.na(d$sex), ]
    group <- factor(dat$sex, levels = c("male", "female"))
    runs <- lapply(c(FALSE, TRUE), function(fixed) capture_fit(multipleGroup(dat[, its], 1, group,
      itemtype = "graded",
      invariance = c(anchor, "free_means", "free_var", if (fixed) "slopes"),
      method = "EM", quadpts = 49, technical = list(NCYCLES = 1000), TOL = 1e-4, verbose = FALSE
    )))
    initial_flags <- sapply(runs, function(r) !nzchar(r$error) && extract.mirt(r$value, "converged"))
    for (i in which(!initial_flags)) {
      if (nzchar(runs[[i]]$error)) next
      continue <- capture_fit(multipleGroup(dat[, its], 1, group,
        itemtype = "graded",
        invariance = c(anchor, "free_means", "free_var", if (i == 2) "slopes"), pars = mod2values(runs[[i]]$value),
        method = "EM", quadpts = 49, technical = list(NCYCLES = 1200), TOL = 1e-4, verbose = FALSE
      ))
      if (!nzchar(continue$error)) runs[[i]] <- continue
    }
    flags <- sapply(runs, function(r) !nzchar(r$error) && extract.mirt(r$value, "converged"))
    lr <- NA
    df <- NA
    p <- NA
    lls <- c(NA, NA)
    if (all(flags)) {
      lls <- sapply(runs, function(r) as.numeric(logLik(r$value)))
      lr <- 2 * diff(rev(lls))
      df <- extract.mirt(runs[[1]]$value, "nest") - extract.mirt(runs[[2]]$value, "nest")
      if (is.finite(lr) && lr >= 0 && df > 0) p <- pchisq(lr, df, lower.tail = FALSE)
      pars <- coef(runs[[1]]$value, IRTpars = TRUE, simplify = TRUE)
      slopes[[key]] <- do.call(rbind, lapply(levels(group), function(s) data.frame(
        domain = dom,
        anchor = anchor, sex = s, item = its, slope = pars[[s]]$items[, "a"]
      )))
    }
    rows[[key]] <- data.frame(
      domain = dom, anchor = anchor, anchor_set = anch, n = nrow(dat),
      free_first_ok = initial_flags[1], restricted_first_ok = initial_flags[2], free_ok = flags[1],
      restricted_ok = flags[2], ll_free = lls[1], ll_restricted = lls[2], LR = lr, df = df, p = p,
      warnings = paste(sapply(runs, "[[", "warns"), collapse = " | "), error = paste(sapply(
        runs, "[[",
        "error"
      ), collapse = " | ")
    )
    allrows <- do.call(rbind, rows)
    allrows$q <- ave(allrows$p, allrows$anchor_set, FUN = function(p) p.adjust(p, "BH", n = 3))
    save_csv(allrows, "DIF_Nonuniform_Sex")
    save_csv(slopes, "DIF_Nonuniform_Slopes")
  }
}
# Complementary test for continuously moderated item response. Observed matching
# on the mean of BOTH other domain items avoids including the outcome in matching.
# Short rest scores are noisy proxies; an interaction is conditional on that score.
if (task %in% c("all", "rest_interactions")) {
  inter <- list()
  for (dom in names(domains)) for (it in domains[[dom]]) {
    dat <- d[complete.cases(d[, c(domains[[dom]], "age", "bmi", "sex", "period")]), ]
    dat$y <- ordered(dat[[it]])
    dat$match_score <- rowMeans(dat[, setdiff(domains[[dom]], it), drop = FALSE])
    dat[, c("a10", "an1", "an2")] <- as.data.frame(rcs(dat$age, 40, 10))
    dat[, c("b5", "bn1", "bn2")] <- as.data.frame(rcs(dat$bmi, 24, 5))
    dat$female <- as.integer(dat$sex == "female")
    base <- "y ~ splines::ns(match_score,df=3) + a10 + an1 + an2 + b5 + bn1 + bn2 + female + period"
    ints <- c(age = "match_score:a10", BMI = "match_score:b5", sex = "match_score:female")
    full <- capture_fit(MASS::polr(as.formula(paste(base, paste(ints, collapse = " + "),
      sep = " + "
    )), dat, method = "logistic", Hess = TRUE))
    for (v in names(ints)) {
      reduced <- capture_fit(MASS::polr(as.formula(paste(base, paste(ints[names(ints) != v],
        collapse = " + "
      ), sep = " + ")), dat, method = "logistic"))
      ok <- !nzchar(full$error) && !nzchar(reduced$error) && full$value$convergence == 0 && reduced$value$convergence == 0
      k <- NA
      se <- NA
      lr <- NA
      p <- NA
      if (ok) {
        lr <- 2 * as.numeric(logLik(full$value) - logLik(reduced$value))
        p <- if (lr >= 0) pchisq(lr, 1, lower.tail = FALSE) else NA
        names1 <- strsplit(ints[v], ":", fixed = TRUE)[[1]]
        name <- intersect(
          c(paste(names1, collapse = ":"), paste(rev(names1), collapse = ":")),
          names(coef(full$value))
        )
        if (length(name) == 1) {
          k <- coef(full$value)[name]
          se <- sqrt(diag(vcov(full$value)))[name]
        }
      }
      inter[[length(inter) + 1]] <- data.frame(
        domain = dom, item = it,
        matching = paste(setdiff(domains[[dom]], it), collapse = ","), covariate = v, n = nrow(dat),
        interaction_log_odds = k, se = se, lower = k - 1.96 * se, upper = k + 1.96 * se, LR = lr, df = 1,
        p = p, converged = ok, warnings = paste(c(full$warns, reduced$warns), collapse = " "),
        error = paste(c(full$error, reduced$error), collapse = " ")
      )
    }
  }
  inter <- do.call(rbind, inter)
  inter$q <- p.adjust(inter$p, method = "BH")
  save_csv(
    inter,
    "DIF_Observed_Score_Interactions"
  )
}
