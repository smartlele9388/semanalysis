# Link the study's retrospective content review to early-sample item statistics.
# The content decisions are fixed inputs, independent of the estimated loadings.
out <- "02_Statistical_Results"
tab <- function(s) read.csv(file.path(out, paste0(s, ".csv")), check.names = FALSE, fileEncoding = "UTF-8")
save_tab <- function(x, n) write.csv(x, file.path(out, paste0(n, ".csv")),
  row.names = FALSE,
  na = "", fileEncoding = "UTF-8"
)
cod <- tab("Item_Dictionary")
item <- tab("Item_Analysis")
efa <- tab("EFA")
k <- match(item$item, efa$item)
stopifnot(identical(item$item, paste0("Q", c(15:17, 45:48, 53, 59))), !anyNA(k))
decision <- c("Retain", "Retain", "Revise", "Retain", "Retain", "Revise", "Revise", "Retain", "Retain")
issue <- c(
  "Self-reported eating in response to distress", "Desire in the presence of a food cue; intake unobserved",
  "Presupposes dietary restriction for weight loss; combines regain and overeating",
  "Difficulty maintaining healthy eating in everyday conditions",
  "Exercise wording overlaps the exercise-frequency comparator",
  "Combines inadequate methods and knowledge; assumes relevance of weight loss",
  "Combines eating and exercise confidence in one rating", "Assumes a health plan is in place",
  "Perceived ability to maintain healthy eating despite temptation"
)
save_tab(data.frame(
  item = item$item, domain = item$domain,
  original_wording = cod$wording[match(item$item, cod$item)],
  archived_content_decision = decision, content_review_issue = issue,
  nine_item_candidate = "retain original response",
  six_item_candidate = ifelse(decision == "Revise", "omitted for content sensitivity", "retained"),
  efa_primary = mapply(function(i, g) efa[i, g], k, item$domain),
  efa_largest_abs_cross_loading = mapply(function(i, g) {
    max(abs(unlist(efa[i, setdiff(c("F1", "F2", "F3"), g)])))
  }, k, item$domain), corrected_item_rest = item$corrected_item_rest_pearson,
  alpha_full = item$alpha_before, alpha_deleted = item$alpha_deleted,
  provenance = "Retrospective content review and early occupational sample"
), "Item_Selection")
