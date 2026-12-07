library(dplyr)
library(readxl)
library(ukbjobs)

# 1. 路径与变量 -------------------------------------------------------------
project <- "D:/projects/flt_ses"
indir <- "D:/data/phe/ukb/phe"
flt_dictionary <- "D:/files/flt.xlsx"
outdir <- file.path(project, "analysis/00data")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

source_map <- c(edu_age = "age_edu", edu_degree = "edu", occupation = "camsis", income = "inc", tdi = "tdi")
base_sources <- c("age", "sex", "ethnic.c", "center", "birth_year", "date_attend")
sensitivity_sources <- c("bmi", "smoke_status", "alcohol_status", "pa_met_tot")

# 2. 读取与合并：核对 ID；不因某项 SES 缺失而删除整个人 -----------------------
read_input <- function(file) {
  if (!file.exists(file)) stop("Missing input: ", file)
  x <- as.data.frame(readRDS(file))
  if (!"eid" %in% names(x)) stop("Missing eid: ", file)
  x$eid <- trimws(as.character(x$eid))
  if (anyNA(x$eid) || any(!nzchar(x$eid)) || anyDuplicated(x$eid))
    stop("Missing/duplicate eid: ", file)
  x
}
dat0 <- read_input(file.path(indir, "Rdata/all.rds"))

# 修正 CAMSIS：all.rds 提供 eid/sex；历史职业 a0 已被上游删除，需从原表补入。
# 不使用 all.rds 的 job_code 替代历史职业；不写入 ses.rds 或 all.rds。
job <- data.table::fread(file.path(indir, "rap/job.tab.gz"),
                        select = c("eid", "p22617_a0"), data.table = FALSE) %>%
  mutate(eid = as.character(eid))
stopifnot(!anyNA(job$eid), !anyDuplicated(job$eid))
job <- dat0 %>%
  transmute(eid, sex = case_when(
    as.character(sex) == "1" ~ "Male",
    as.character(sex) == "0" ~ "Female",
    TRUE ~ NA_character_
  )) %>%
  left_join(job, by = "eid", relationship = "one-to-one") %>%
  ukbjobs::add_occ_status(soc2000_var = "p22617_a0", sex_var = "sex")
stopifnot(!anyDuplicated(job$eid), nrow(job) == nrow(dat0))
camsis_new <- job$camsis[match(dat0$eid, job$eid)]
camsis_audit <- dat0 %>%
  transmute(sex, old = camsis, new = camsis_new) %>%
  group_by(sex) %>%
  summarise(n = n(), observed = sum(!is.na(new)),
            changed = sum(abs(new - old) > 1e-8, na.rm = TRUE),
            missing_changed = sum(is.na(new) != is.na(old)), .groups = "drop")
print(camsis_audit)
dat0$camsis <- camsis_new
rm(job, camsis_new)

flt <- read_input(file.path(indir, "Rdata/flt.rds"))
flt_vars <- read_excel(flt_dictionary, sheet = "Sheet5") %>% pull(name) %>% as.character()
num <- function(x) { y <- suppressWarnings(as.numeric(as.character(x))); y[!is.finite(y)] <- NA_real_; y }
stopifnot(all(vapply(flt[flt_vars], is.numeric, logical(1))))
flt <- flt %>% mutate(across(all_of(flt_vars), ~ replace(.x, !is.finite(.x), NA_real_)))
pc_vars <- grep("^PC[0-9]+$", names(dat0), value = TRUE)
source_audit <- data.frame(variable = unique(c(unname(source_map), base_sources, sensitivity_sources, paste0("PC", 1:10))))
source_audit$present <- source_audit$variable %in% names(dat0)
write.csv(source_audit, file.path(outdir, "source_audit.csv"), row.names = FALSE)

# 核心字段缺失时停止；可选字段缺失时提醒，不能默默减少调整变量。
required <- unique(c(unname(source_map), base_sources))
missing_required <- setdiff(required, names(dat0))
if (length(missing_required)) stop("缺少核心字段：", paste(missing_required, collapse = ", "))
missing_optional <- setdiff(c(sensitivity_sources, paste0("PC", 1:10)), names(dat0))
if (length(missing_optional)) warning("部分敏感性模型不可用，缺少：", paste(missing_optional, collapse = ", "))
for (v in intersect(missing_optional, sensitivity_sources)) dat0[[v]] <- NA_real_
keep <- unique(c("eid", unname(source_map), base_sources, sensitivity_sources, pc_vars))
if (length(intersect(setdiff(keep, "eid"), flt_vars))) stop("FLT and phenotype names overlap")
dat <- flt %>%
  select(eid, all_of(flt_vars), any_of("p20750")) %>%
  inner_join(dat0 %>% select(all_of(keep)), by = "eid", relationship = "one-to-one", na_matches = "never")
flow <- data.frame(step = c("all.rds", "flt.rds", "matched"), n = c(nrow(dat0), nrow(flt), nrow(dat)))
rm(dat0, flt)
if (!nrow(dat)) stop("No matched IDs")

# 3. 五项 SES：已有变量的分析编码，不重新提取 UKB 数据 -----------------------
# 教育年龄：Field 845 仅询问非大学毕业者，不用 edu.years 替代。
# https://biobank.ndph.ox.ac.uk/ukb/field.cgi?id=845
# 大学学位：从 edu 精确识别代码 1；兼容 phe.R 的 -7 -> 7；缺失不记为 0。
degree <- function(x) vapply(strsplit(ifelse(is.na(x), "", as.character(x)), "|", fixed = TRUE), function(z) {
  z <- trimws(z)
  if (!length(z) || any(!z %in% c(as.character(1:7), "-7"))) return(NA_integer_)
  if (any(z %in% c("7", "-7")) && length(z) > 1) return(NA_integer_)
  as.integer("1" %in% z)
}, integer(1))
# CAMSIS 已在本脚本读取阶段按 p22617_a0 和正确性别标签重新映射。
# a0 对应的工作经历仍需核实，不能直接称为当前职业地位。
dat <- dat %>% mutate(
  age = num(age),
  edu_degree = degree(edu),
  edu_age_raw = num(age_edu),
  edu_age = if_else(edu_degree == 0 & edu_age_raw >= 5 & edu_age_raw <= age,
                    edu_age_raw, NA_real_, missing = NA_real_),
  occupation = num(camsis),
  income = ordered(num(inc), levels = 1:5),
  tdi = num(tdi) # 越高越贫困，负值有效；不用 tdi.i。
)

# 4. 协变量与测量时间 -------------------------------------------------------
# age 保留原名以兼容后续代码，它是基线评估年龄，不是 FLT 问卷年龄。
regions <- list(
  London = c(11012, 11020, 11018),
  `North West` = c(11001, 11016, 10003, 11024, 11025, 11008),
  `North East` = c(11017, 11009, 11027),
  Yorkshire = c(11010, 11014),
  `West Midlands` = c(11021, 11006),
  `East Midlands` = 11013,
  `South East` = c(11002, 11007, 11026),
  `South West` = c(11011, 11028),
  Scotland = c(11005, 11004),
  Wales = c(11003, 11022, 11023)
)
# 将中心代码映射为地区；region 是评估中心地区的代理变量。
region_map <- setNames(rep(names(regions), lengths(regions)), unlist(regions, use.names = FALSE))
if (!"p20750" %in% names(dat)) dat$p20750 <- as.Date(NA)
dat <- dat %>% mutate(
  age_baseline = age,
  sex = factor(num(sex), 0:1, c("Female", "Male")),
  across(c(ethnic.c, center), factor),
  region = factor(unname(region_map[sub("^c", "", trimws(as.character(center)))]), levels = names(regions)),
  birth_year = num(birth_year),
  birth_cohort = factor(5 * floor(birth_year / 5)),
  across(all_of(c("bmi", "pa_met_tot", pc_vars)), num),
  across(c(smoke_status, alcohol_status), ~ factor(num(.x), levels = 0:2)),
  date_attend = as.Date(date_attend),
  date_flt = as.Date(p20750),
  flt_interval_years = as.numeric(date_flt - date_attend) / 365.25
)
unmapped <- dat %>% filter(!is.na(center), is.na(region)) %>% distinct(center) %>% pull(center)
if (length(unmapped)) warning("未映射的 center：", paste(unmapped, collapse = ", "))
center_region_audit <- dat %>% count(center, region, name = "n")
# 时间间隔仅用于描述和另行指定的敏感性分析，不自动加入基础模型。

# 5. 统一尺度：合并样本中各变量的非缺失值作为固定标准化参考 -------------------
# FLT 每增加 1 SD；连续结局用 SD 单位；二元/有序结局保持原编码。
# 保留原值；不做逆正态转换，不随结局或模型重新标准化。
scaling <- list()
for (v in c(flt_vars, "edu_age", "occupation", "tdi")) {
  x <- dat[[v]]; n <- sum(!is.na(x)); mu <- if (n) mean(x, na.rm = TRUE) else NA_real_
  s <- if (n > 1) sd(x, na.rm = TRUE) else NA_real_
  dat[[paste0(v, ".z")]] <- if (is.finite(s) && s > 0) (x - mu) / s else rep(NA_real_, length(x))
  scaling[[v]] <- data.frame(variable = v, n = n, mean = mu, sd = s)
}
scaling <- bind_rows(scaling)
# 6. 模型配置与样本量 -------------------------------------------------------
Ys <- names(source_map)
outcomes <- data.frame(outcome = Ys, model = c("linear", "logistic", "linear", "ordinal_logistic", "linear"),
                       analysis_variable = c("edu_age.z", "edu_degree", "occupation.z", "income", "tdi.z"),
                       direction = c("older leaving age", "university degree", "higher CAMSIS", "higher income", "more deprived"))
# Age and birth cohort are strongly linked. Base uses age; cohort is a separate
# sensitivity specification (replace age), not an automatic simultaneous adjustment.
covs.base <- c("age", "sex", "ethnic.c", "region")
model_covariates <- list(
  base = covs.base,
  cohort = c("birth_cohort", "sex", "ethnic.c", "region"),
  lifestyle = c(covs.base, "smoke_status", "alcohol_status", "pa_met_tot"),
  bmi = c(covs.base, "bmi")
)
# 健康模型：待明确疾病指标和测量时间后添加，BMI 不代表完整健康状态。
# 条件模型：待明确具体问题和因果图后添加，不默认互调全部 SES。
# Genetic sensitivity is only runnable if all requested PCs exist; no silent dropping.
model_covariates$genetic <- c(covs.base, paste0("PC", 1:10))
for (m in names(model_covariates)) {
  vv <- model_covariates[[m]]
  dat[[paste0("complete_", m)]] <- if (all(vv %in% names(dat))) complete.cases(dat[vv]) else rep(FALSE, nrow(dat))
}
# Per-pair sample sizes: availability != adequate power or a full-rank design matrix.
pair_counts <- bind_rows(lapply(seq_len(nrow(outcomes)), function(i) {
  y <- outcomes$analysis_variable[i]
  bind_rows(lapply(flt_vars, function(x) {
    observed <- !is.na(dat[[paste0(x, ".z")]]) & !is.na(dat[[y]])
    bind_rows(lapply(names(model_covariates), function(m) data.frame(
      exposure = x, outcome = outcomes$outcome[i], model = m,
      n = sum(observed & dat[[paste0("complete_", m)]]))))
  }))
}))
missingness <- bind_rows(lapply(unique(c(flt_vars, Ys, base_sources, "region", sensitivity_sources, pc_vars)), function(v) {
  x <- dat[[v]]
  data.frame(variable = v, n = length(x), missing = sum(is.na(x)), pct_missing = 100 * mean(is.na(x)))
}))
# 7. 保存：不插补；后续按每个 FLT × SES × 模型选择完整病例 --------------------
config <- list(flt_vars = flt_vars, Xs = paste0(flt_vars, ".z"), Ys = Ys, outcomes = outcomes,
               model_covariates = model_covariates, source_map = source_map, regions = regions,
               scaling_reference = "matched cohort; observed values per variable",
               primary_data_file = "dat.base.rds",
               notes = c("No imputation. Select complete cases per exposure/outcome/model.",
                         "Conditional SES models require a specific question/DAG; not prespecified here.",
                         "Check ordinal proportional odds during fitting; binary/ordinal report OR per SD FLT.",
                         "Continuous outcomes report SD outcome per SD FLT; raw outcomes retained.",
                         "Check rank/levels and nonlinear age during fitting.",
                         "Adult FLT cannot establish effects on prior education.",
                         "PC adjustment alone does not account for relatedness."))
saveRDS(dat, file.path(outdir, "dat.base.rds"))
saveRDS(config, file.path(outdir, "analysis_config.rds"))
for (nm in c("flow", "scaling", "outcomes", "pair_counts", "missingness", "center_region_audit"))
  write.csv(get(nm), file.path(outdir, paste0(nm, ".csv")), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))
print(flow)
print(source_audit[!source_audit$present, ])
message("Saved: ", outdir, "; inspect source_audit.csv and pair_counts.csv before fitting.")
