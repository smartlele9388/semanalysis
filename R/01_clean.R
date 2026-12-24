# Read the original three-sheet survey export. Only the first sheet enters the analysis.
# Keep the derived, respondent-level RDS and downstream model objects private.
options(encoding = "UTF-8")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !file.exists(args[[1L]])) stop("Provide the source survey workbook.")
src <- args[[1L]]
out <- "02_Statistical_Results"
private <- "07_Reproducibility/local_only"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(private, recursive = TRUE, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")),
  row.names = FALSE, fileEncoding = "UTF-8", na = ""
)
tabs <- readxl::excel_sheets(src)
stopifnot(length(tabs) == 3)
# Text import preserves blanks and avoids mixed-type coercion. Excel timestamps are serial days.
x <- as.data.frame(readxl::read_excel(src, sheet = 1, col_types = "text", .name_repair = "minimal"))
stems <- c(
  "提交时间", "答题时间", "性别", "年龄", "身高", "体重", "职业类型", "每周工作时长", "情绪不好", "看到美食", "反弹", "生活节奏",
  "规律运动", "缺乏有效", "我有信心", "坚持健康计划", "运动频率", "计划开始", "减少高热量", "即使面对诱惑", "激进的"
)
idx <- c(1, 3, 5:8, 11:12, 21:23, 51:54, 59, 61, 62, 64, 65, 82)
stopifnot(all(mapply(grepl, stems, names(x)[idx], MoreArgs = list(fixed = TRUE))))
num <- function(v) suppressWarnings(as.numeric(v))
date_serial <- num(x[[1]])
dates <- as.Date(floor(date_serial), origin = "1899-12-30")
nonserial <- !is.finite(date_serial) & !is.na(x[[1]])
if (any(nonserial)) dates[nonserial] <- as.Date(substr(x[[1]][nonserial], 1, 10))
stopifnot(!anyNA(dates), all(as.integer(format(dates, "%Y")) %in% 2000:2100))
cols <- c(21:59, 62:82)
items <- as.data.frame(lapply(x[cols], num))
names(items) <- paste0("Q", cols - 6L)
occ_levels <- c("专业人员(如医生、教师、律师等)", "公务员或事业单位人员", "企业职员(如行政、技术、管理等)", "工人或技术操作人员", "服务业人员(如客服、销售等)", "自由职业者或个体经营者")
d <- data.frame(
  date = dates, period = ifelse(dates < as.Date("2025-11-01"), "early", "late"),
  age = num(x[[6]]), height_cm = num(x[[7]]), weight_kg = num(x[[8]]), duration = num(x[[3]]),
  sex = c("男" = "male", "女" = "female")[x[[5]]], occupation = x[[11]], work_hours = x[[12]],
  education = x[[10]], occupation_ok = x[[11]] %in% occ_levels, stringsAsFactors = FALSE, row.names = NULL
)
meters <- d$height_cm >= 1.2 & d$height_cm <= 2.1 & !is.na(d$height_cm)
d$height_cm[meters] <- 100 * d$height_cm[meters]
d$bmi <- d$weight_kg / (d$height_cm / 100)^2
inside <- function(a, l, u) is.finite(a) & a >= l & a <= u
anthro <- inside(d$age, 18, 80) & inside(d$height_cm, 120, 210) & inside(d$weight_kg, 30, 220) & inside(d$bmi, 12, 70)
valid_items <- apply(items, 1, function(z) all(z %in% 0:6))
straight <- apply(items, 1, function(z) length(unique(z[!is.na(z)])) == 1)
fast <- !is.na(d$duration) & d$duration < 90
d$eligible_pre_quality <- anthro & valid_items
d$straight <- straight
d$fast <- fast
d$valid <- d$eligible_pre_quality & !straight & !fast
d <- cbind(d, items)
for (i in c("Q48", "Q53", "Q59")) d[[i]] <- 6 - d[[i]]
d$Q55 <- match(x[[61]], c("几乎不运动", "1-2次", "3-5次", "每天")) - 1L
d$Q54 <- x[[60]]
saveRDS(d, file.path(private, "analysis.rds"))
n_others <- vapply(2:3, function(i) nrow(readxl::read_excel(src, sheet = i, col_types = "text")), integer(1))
nr <- c(
  nrow(d) + sum(n_others), nrow(d), sum(anthro), sum(d$eligible_pre_quality),
  sum(d$eligible_pre_quality & !straight), sum(d$valid), sum(d$valid & d$occupation_ok)
)
save_table(data.frame(step = c(
  "Workbook responses", "Main worksheet only",
  "Age and anthropometric ranges", "All 60 items integer 0-6", "Exclude uniform 60 responses",
  "Exclude duration <90 s", "Six named occupational groups"
), remaining = nr, excluded = c(
  0,
  -diff(nr)
)), "Data_Flow")
save_table(data.frame(sheet = tabs, role = c("main", "excluded", "excluded"), responses = c(
  nrow(d),
  n_others
)), "Sheet_Counts")
dates_n <- as.data.frame(table(date = d$date[d$valid], occupation = d$occupation_ok[d$valid]))
dates_n <- dates_n[dates_n$Freq > 0, ]
save_table(dates_n, "Collection_Dates")
cohorts <- list(
  main = rep(TRUE, nrow(d)), all_valid = d$valid,
  early_all = d$valid & d$period == "early", late_all = d$valid & d$period == "late",
  occupation = d$valid & d$occupation_ok,
  early_occ = d$valid & d$occupation_ok & d$period == "early",
  late_occ = d$valid & d$occupation_ok & d$period == "late"
)
save_table(do.call(rbind, lapply(names(cohorts), function(s) {
  f <- cohorts[[s]]
  fr <- table(d$date[f])
  data.frame(
    sample = s, n = sum(f), days = length(fr), first = min(d$date[f]),
    last = max(d$date[f]), peak_date = paste(names(fr)[fr == max(fr)], collapse = "|"), peak_n = max(fr),
    age_mean = mean(d$age[f], na.rm = TRUE), age_sd = sd(d$age[f], na.rm = TRUE),
    bmi_mean = mean(d$bmi[f], na.rm = TRUE), bmi_sd = sd(d$bmi[f], na.rm = TRUE),
    female = sum(d$sex[f] == "female", na.rm = TRUE)
  )
})), "Cohort_Summary")
group_duplicates <- function(dat) {
  if (!is.data.frame(dat)) dat <- data.frame(value = dat)
  dat <- dat[complete.cases(dat), , drop = FALSE]
  c(
    eligible = nrow(dat), rows_in_ties = sum(duplicated(dat) | duplicated(dat, fromLast = TRUE)),
    extra_rows = sum(duplicated(dat))
  )
}
dups <- lapply(list(
  response_id = x[[2]], query_record_id = x[[83]], timestamp = x[[1]],
  scores_60 = items, scores_60_and_age_height_weight_sex = cbind(items, d[c(
    "age", "height_cm",
    "weight_kg", "sex"
  )])
), group_duplicates)
save_table(data.frame(key = names(dups), do.call(rbind, dups), row.names = NULL), "Duplicate_Screen")
save_table(data.frame(field = names(x), blank_or_missing = vapply(
  x,
  function(v) sum(is.na(v) | trimws(v) == ""), integer(1)
)), "Missing_Main")
save_table(data.frame(
  check = c(
    "height in metres converted", "anthropometric failure",
    "60 item missing or invalid including noninteger", "noninteger numeric response",
    "uniform pattern before exclusions", "duration missing", "duration <90 before exclusions",
    "both uniform and fast after anthropometry and item checks", "occupational response missing"
  ),
  n = c(
    sum(meters), sum(!anthro), sum(!valid_items),
    sum(as.matrix(items) != trunc(as.matrix(items)), na.rm = TRUE), sum(straight),
    sum(is.na(d$duration)), sum(fast), sum(d$eligible_pre_quality & fast & straight),
    sum(is.na(d$occupation))
  )
), "Data_Checks")
save_table(do.call(rbind, lapply(names(cohorts), function(s) do.call(rbind, lapply(names(items), function(i) {
  v <- items[[i]][cohorts[[s]]]
  cnt <- tabulate(match(v, 0:6), 7)
  data.frame(
    sample = s, item = i,
    raw_category = 0:6, n = cnt, denominator = length(v), missing_or_invalid = sum(!v %in% 0:6)
  )
})))), "Response_Distributions")
save_table(data.frame(
  item = names(items), sheet_column = cols, wording = names(x)[cols],
  reverse_for_analysis = names(items) %in% c("Q48", "Q53", "Q59")
), "Item_Dictionary")
print(nr)
