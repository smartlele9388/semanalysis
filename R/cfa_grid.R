# Run in a fresh analysis directory after the questionnaire cleaning stage.
# Optional SCENARIO and PERIOD filters partition the grid into disjoint batches.
# An optional CFA_REFERENCE_SYNTAX CSV can supply additional local model definitions.
suppressPackageStartupMessages(library(lavaan))
options(stringsAsFactors = FALSE, digits = 15)
set.seed(20261211)
internal <- "07_Reproducibility/local_only"
d <- readRDS(file.path(internal, "analysis.rds"))
# Core Q48,Q53,Q59 are already reversed by the cleaning script.
# Historical food-environment extension reverses access to healthy foods.
d$Q20 <- 6 - d$Q20
m3 <- "F1 =~ Q15 + Q16 + Q17\nF2 =~ Q45 + Q46 + Q47\nF3 =~ Q48 + Q53 + Q59"
six_equal <- "F1 =~ a1*Q15 + a1*Q16\nF2 =~ a2*Q45 + a2*Q46\nF3 =~ a3*Q53 + a3*Q59"
built_in <- c(
  nine_one = "F1 =~ Q15 + Q16 + Q17 + Q45 + Q46 + Q47 + Q48 + Q53 + Q59",
  nine_three_orthogonal = paste(m3, "F1 ~~ 0*F2\nF1 ~~ 0*F3\nF2 ~~ 0*F3", sep = "\n"),
  nine_three_correlated = m3,
  six_one = "F1 =~ Q15 + Q16 + Q45 + Q46 + Q53 + Q59",
  six_merge12 = "F1 =~ Q15 + Q16 + Q45 + Q46\nF2 =~ Q53 + Q59",
  six_merge13 = "F1 =~ Q15 + Q16 + Q53 + Q59\nF2 =~ Q45 + Q46",
  six_merge23 = "F1 =~ Q15 + Q16\nF2 =~ Q45 + Q46 + Q53 + Q59",
  six_two_triplets = "F1 =~ Q15 + Q16 + Q59\nF2 =~ Q45 + Q46 + Q53",
  six_three_equal = six_equal,
  six_three_free = "F1 =~ Q15 + Q16\nF2 =~ Q45 + Q46\nF3 =~ Q53 + Q59",
  four_maintenance_one = "F1 =~ Q45 + Q46 + Q53 + Q59",
  four_maintenance_two_equal = "F1 =~ a1*Q45 + a1*Q46\nF2 =~ a2*Q53 + a2*Q59",
  four_maintenance_two_free = "F1 =~ Q45 + Q46\nF2 =~ Q53 + Q59",
  eight_env_efa_frozen = "F1 =~ Q15 + Q16 + Q18 + Q19\nF2 =~ a2*Q45 + a2*Q46\nF3 =~ a3*Q53 + a3*Q59",
  four_eating_cues_environment = "F1 =~ Q15 + Q16 + Q18 + Q19",
  nine_environment_extension = "F1 =~ a1*Q15 + a1*Q16\nF2 =~ Q18 + Q19 + Q20\nF3 =~ a3*Q45 + a3*Q46\nF4 =~ a4*Q53 + a4*Q59",
  three_environment_only = "F1 =~ Q18 + Q19 + Q20",
  nine_drop_Q17 = "F1 =~ Q15 + Q16\nF2 =~ Q45 + Q46 + Q47\nF3 =~ Q48 + Q53 + Q59",
  nine_drop_Q47 = "F1 =~ Q15 + Q16 + Q17\nF2 =~ Q45 + Q46\nF3 =~ Q48 + Q53 + Q59",
  nine_drop_Q48 = "F1 =~ Q15 + Q16 + Q17\nF2 =~ Q45 + Q46 + Q47\nF3 =~ Q53 + Q59",
  nine_response_style = paste(m3, "M =~ 1*Q15 + 1*Q16 + 1*Q17 + 1*Q45 + 1*Q46 + 1*Q47 + -1*Q48 + -1*Q53 + -1*Q59",
    "M ~~ NA*start(0.02)*vmethod*M", "M ~~ 0*F1 + 0*F2 + 0*F3", "vmethod > 0",
    sep = "\n"
  )
)
extra <- c(
  nine_two_difficulty_confidence = "F1 =~ Q15+Q16+Q17+Q45+Q46+Q47\nF2 =~ Q48+Q53+Q59",
  single_Q17_Q45 = paste(m3, "Q17 ~~ Q45", sep = "\n"),
  single_Q15_Q16 = paste(m3, "Q15 ~~ Q16", sep = "\n"),
  cross_Q17_F2 = paste(m3, "F2 =~ Q17", sep = "\n")
)
syntax <- c(built_in, extra)
reference <- data.frame(
  population = character(), period = character(), model = character(),
  model_syntax = character()
)
syntax_file <- Sys.getenv("CFA_REFERENCE_SYNTAX")
if (nzchar(syntax_file)) {
  if (!file.exists(syntax_file)) stop("CFA_REFERENCE_SYNTAX must identify a local CSV")
  reference <- read.csv(syntax_file, check.names = FALSE)
  stopifnot(
    all(c("population", "period", "model", "model_syntax") %in% names(reference)),
    !anyDuplicated(reference[c("population", "period", "model")]),
    all(grepl("^[A-Za-z][A-Za-z0-9_]*$", reference$model)),
    !anyNA(reference$model_syntax)
  )
}
base_set <- c(
  "nine_three_correlated", names(extra)[-1], "six_three_equal", "six_three_free",
  "nine_drop_Q17", "nine_drop_Q47", "nine_drop_Q48"
)
core <- c(
  "nine_three_correlated", names(extra), "nine_one", "nine_three_orthogonal", "six_three_equal",
  "six_three_free", "six_two_triplets", "nine_drop_Q17", "nine_drop_Q47", "nine_drop_Q48"
)
v <- d$valid
oc <- v & d$occupation_ok
peak_rule <- function(keep) {
  selected <- rep(FALSE, nrow(d))
  for (p in c("early", "late")) {
    use <- which(keep & d$period == p)
    freq <- table(d$date[use])
    peaks <- names(freq)[freq == max(freq)]
    selected[use] <- !as.character(d$date[use]) %in% peaks
  }
  selected
}
scenarios <- list(
  named_occupation = oc, full = v, exclude_peak_date = peak_rule(v),
  reinclude_speed_straightline = d$eligible_pre_quality, bmi_below_40 = v & d$bmi < 40,
  occ_exclude_peak = peak_rule(oc), occ_pre_quality = d$eligible_pre_quality & d$occupation_ok,
  occ_bmi_below40 = oc & d$bmi < 40
)
todo <- data.frame()
for (s in names(scenarios)) {
  for (p in if (s %in% c("named_occupation", "full")) c("earlier", "later", "pooled") else c("earlier", "later")) {
    supplemental <- subset(reference, population == s & period == p & !model %in% names(syntax))
    if (s %in% c("named_occupation", "full")) {
      models <- if (p == "pooled") core else unique(c(names(built_in), core))
    } else if (s == "exclude_peak_date") {
      models <- unique(c(
        "six_one", "six_merge12", "six_merge13", "six_merge23", "six_three_equal",
        "six_three_free", base_set
      ))
    } else if (s %in% c("bmi_below_40", "reinclude_speed_straightline")) {
      models <- unique(c("six_one", "six_three_equal", base_set))
    } else models <- base_set
    models <- c(models, supplemental$model)
    for (m in models) {
      syn <- if (m %in% supplemental$model) supplemental$model_syntax[match(
        m,
        supplemental$model
      )] else unname(syntax[m])
      todo <- rbind(todo, data.frame(population = s, period = p, model = m, parameterization = "delta", syntax = syn))
      if (s == "named_occupation" && m %in% c(
        "nine_three_correlated", "single_Q17_Q45",
        "cross_Q17_F2", "single_Q15_Q16", "six_three_equal"
      ))
        todo <- rbind(todo, data.frame(
          population = s, period = p, model = m,
          parameterization = "theta", syntax = syn
        ))
    }
  }
}
scenario_filter <- Sys.getenv("SCENARIO", "")
if (nzchar(scenario_filter)) todo <- subset(todo, population == scenario_filter)
period_filter <- Sys.getenv("PERIOD", "")
if (nzchar(period_filter)) todo <- subset(todo, period == period_filter)
if (!nrow(todo)) stop("No CFA models match SCENARIO and PERIOD")
batch <- paste(c(scenario_filter, period_filter)[nzchar(c(scenario_filter, period_filter))], collapse = "_")
if (!nzchar(batch)) batch <- "all"
directory <- file.path(internal, "cfa_batches", batch)
objects <- file.path(internal, "cfa_objects")
dir.create(directory, recursive = TRUE, showWarnings = FALSE)
dir.create(objects, recursive = TRUE, showWarnings = FALSE)
marker <- file.path(directory, "COMPLETE")
if (file.exists(marker) && !file.remove(marker)) stop("Could not invalidate the previous CFA batch marker")
measures <- c(
  "chisq", "df", "pvalue", "cfi", "tli", "rmsea", "rmsea.ci.lower", "rmsea.ci.upper",
  "chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.scaled", "tli.scaled", "rmsea.scaled",
  "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled", "cfi.robust", "tli.robust", "rmsea.robust",
  "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr"
)
results <- list()
restricted_models <- list()
add <- function(name, dat) {
  if (is.null(dat) || nrow(dat) == 0) return(invisible(NULL))
  rows <- cbind(meta, as.data.frame(dat, stringsAsFactors = FALSE), row.names = NULL)
  results[[name]][[length(results[[name]]) + 1L]] <<- rows
}
for (k in seq_len(nrow(todo))) {
  task <- todo[k, ]
  s <- task$population
  p <- task$period
  m <- task$model
  use <- which(scenarios[[s]] & (p == "pooled" | d$period == if (p == "earlier") "early" else "late"))
  items <- unique(regmatches(task$syntax, gregexpr("Q[0-9]+", task$syntax))[[1]])
  dat <- d[use, items, drop = FALSE]
  stopifnot(!anyNA(dat))
  meta <- cbind(task[, 1:4], n = nrow(dat))
  par <- task$parameterization
  cat(format(Sys.time()), s, p, m, par, nrow(dat), "\n")
  flush.console()
  add("Model_Syntax", data.frame(syntax = task$syntax))
  notes <- list()
  capture <- function(expr, step) {
    tryCatch(withCallingHandlers(expr, warning = function(w) {
      notes[[length(notes) + 1L]] <<- c(step, "warning", conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      notes[[length(notes) + 1L]] <<- c(step, "error", conditionMessage(e))
      NULL
    })
  }
  fit <- capture(cfa(task$syntax,
    data = dat, ordered = items, estimator = "WLSMV",
    parameterization = par, std.lv = TRUE
  ), "estimation")
  converged <- !is.null(fit) && isTRUE(lavInspect(fit, "converged"))
  fm <- setNames(rep(NA_real_, length(measures)), measures)
  adm <- FALSE
  minlv <- minres <- maxcorr <- rank_j <- free_dim <- NA_real_
  if (converged) {
    raw_fit <- capture(fitMeasures(fit, measures), "fitMeasures")
    fm[intersect(names(raw_fit), measures)] <- raw_fit[intersect(names(raw_fit), measures)]
    adm <- isTRUE(capture(lavInspect(fit, "post.check"), "post.check"))
    lv <- lavInspect(fit, "cov.lv")
    err <- lavInspect(fit, "theta")
    minlv <- min(eigen(lv, symmetric = TRUE, only.values = TRUE)$values)
    minres <- min(eigen(err, symmetric = TRUE, only.values = TRUE)$values)
    corlv <- suppressWarnings(cov2cor(lv))
    if (nrow(lv) > 1) maxcorr <- max(abs(corlv[lower.tri(lv)]))
    J <- lavInspect(fit, "delta")
    # Add the Jacobian of active equality constraints for rank diagnostics.
    # Nonlinear inequality-constrained method-factor variants are separately flagged.
    C <- fit@Model@con.jac
    if (is.matrix(C) && nrow(C) > 0 && ncol(C) == ncol(J)) J <- rbind(J, C)
    rank_j <- qr(J, tol = 1e-7)$rank
    free_dim <- ncol(J)
    pt <- capture(standardizedSolution(fit, type = "std.all", ci = TRUE), "standardizedSolution")
    if (!is.null(pt)) {
      add("Factor_Loadings", subset(pt, op == "=~"))
      add("Factor_Correlations", subset(pt, op == "~~" & lhs != rhs & lhs %in% rownames(lv) & rhs %in% rownames(lv)))
      add("Residual_Parameters", subset(pt, op == "~~" & lhs %in% items & rhs %in% items))
    }
    pe <- capture(parameterEstimates(fit, ci = TRUE), "parameterEstimates")
    if (!is.null(pe)) add("Thresholds", subset(pe, op == "|"))
    # Pearson correlations on the latent response scale, before/after conditioning.
    obs <- lavInspect(fit, "sampstat")$cov
    implied <- cov2cor(fitted(fit)$cov)
    ix <- which(lower.tri(obs), arr.ind = TRUE)
    rerr <- suppressWarnings(cov2cor(err))
    add("Residual_Correlations", data.frame(
      i = rownames(obs)[ix[, 1]], j = colnames(obs)[ix[, 2]],
      sample_polychoric = obs[ix], model_implied = implied[ix], observed_minus_model = obs[ix] - implied[ix],
      model_residual_correlation = rerr[ix]
    ))
    mi <- capture(modindices(fit, sort. = FALSE, standardized = TRUE), "modindices")
    if (!is.null(mi)) add("MI_EPC_All", mi[, c("lhs", "op", "rhs", "mi", "epc", "sepc.lv", "sepc.all", "sepc.nox")])
    if (any(parTable(fit)$op == "==")) {
      score <- capture(lavTestScore(fit), "lavTestScore-equality")
      if (!is.null(score)) {
        add("Constraint_Score", score$uni)
        add("Constraint_Omnibus", score$test)
      }
    }
    if (m %in% names(extra)[-1] && !is.null(pt)) {
      spec <- switch(m,
        single_Q17_Q45 = c("Q17", "~~", "Q45"),
        cross_Q17_F2 = c("F2", "=~", "Q17"),
        single_Q15_Q16 = c("Q15", "~~", "Q16")
      )
      keep <- with(pt, (lhs == spec[1] & op == spec[2] & rhs == spec[3]) |
        (spec[2] == "~~" & lhs == spec[3] & op == spec[2] & rhs == spec[1]))
      add("Modified_Parameters", pt[keep, ])
    }
  }
  identifiable <- !is.na(rank_j) && rank_j == free_dim
  state <- if (!converged) "failed_or_nonconverged" else if (!adm || minlv < 1e-8 || minres < -1e-8) "inadmissible_or_boundary" else if (!identifiable) "rank_deficient" else if (fm["df"] == 0) "just_identified" else "admissible"
  reason <- if (!converged) "estimation unavailable; see log" else if (state != "admissible") paste("descriptive raw output only:", state) else "NA if statistic undefined or unavailable in lavaan"
  add("All_CFA_Models", cbind(
    data.frame(
      status = state, converged = converged, post_check = adm,
      rank = rank_j, columns = free_dim,
      min_latent_eigen = minlv, min_residual_eigen = minres, max_abs_factor_corr = maxcorr
    ),
    as.data.frame(as.list(fm)),
    ratio_ordinary = if (fm["df"] > 0 && !is.na(fm["df"])) fm["chisq"] / fm["df"] else NA,
    ratio_scaled = if (isTRUE(fm["df.scaled"] > 0)) fm["chisq.scaled"] / fm["df.scaled"] else NA,
    missing_note = reason
  ))
  if (converged && m %in% c("nine_three_correlated", "six_three_equal", "six_three_free", names(extra)[-1])) {
    obj <- file.path(objects, paste(s, p, par, m, "rds", sep = "."))
    saveRDS(fit, obj)
    if (m %in% c(names(extra)[-1], "six_three_free")) {
      null_m <- if (m == "six_three_free") "six_three_equal" else "nine_three_correlated"
      null_file <- file.path(objects, paste(s, p, par, null_m, "rds", sep = "."))
      if (state == "admissible") {
        fit0 <- restricted_models[[null_file]]
        if (!is.null(fit0)) {
          lrt <- capture(lavTestLRT(fit0, fit, method = "satorra.2000"), "lavTestLRT")
          if (!is.null(lrt)) {
            row <- lrt[nrow(lrt), , drop = FALSE]
            add("MI_Model_Comparison", data.frame(
              restricted = null_m,
              delta_chisq = row[["Chisq diff"]], delta_df = row[["Df diff"]],
              p_adj_test = row[["Pr(>Chisq)"]], method = "lavaan Satorra 2000; scaled-shifted"
            ))
          }
        }
      }
    } else if (state == "admissible") {
      restricted_models[[obj]] <- fit
    }
  }
  if (length(notes)) {
    msg <- unique(do.call(rbind, notes))
    add("CFA_Log", data.frame(step = msg[, 1], type = msg[, 2], message = gsub("[\r\n]+", " ", msg[, 3])))
  }
}
for (nm in names(results)) {
  tables <- results[[nm]]
  keys <- unique(unlist(lapply(tables, names)))
  tables <- lapply(tables, function(x) {
    x[setdiff(keys, names(x))] <- NA
    x[, keys, drop = FALSE]
  })
  write.csv(do.call(rbind, tables), file.path(directory, paste0(nm, ".csv")), row.names = FALSE, na = "")
}
writeLines(paste0(names(results), ".csv"), marker)
