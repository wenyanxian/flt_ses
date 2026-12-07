# 任意两组性状：LDSC + HDL；全基因组汇总数据，不使用 MR clump SNP
# trait1 / trait2 可选择整组或单个性状

library(data.table)
library(R.utils)
library(GenomicSEM)
library(HDL)

dir0 <- if (Sys.info()[["sysname"]] == "Windows") "D:" else "/mnt/d" # "D:/用户/sph-xwy" else "/mnt/d/用户/sph-xwy" # 
data_dirs <- c(
  flt = file.path(dir0, "data/gwas/flt"),
  brain = file.path(dir0, "data/gwas/brain"),
  covs = file.path(dir0, "data/gwas/covs"),
  ses = file.path(dir0, "data/gwas/ses")
)
outdir <- file.path(dir0, "projects/flt_ses/analysis/02ldsc_hdl")

# ===== 分析选择：填组名或单个性状 ID =====
# 例如 "covs" × "flt"、"education" × "brain"、"G755" × "ad"。
# 重名性状可写 "covs/education"；每侧只填写一个组或一个性状。
trait1 <- "flt"
trait2 <- "ses"
# ===== 缺失逐 SNP N：使用研究总 N 作常数近似 =====
# 仅填 NA/NaN；已有正数 N（包括非整数有效 N）保留。非法 N 不自动替换。
# 键使用“组名/性状ID”，避免同名性状误用样本量。
fill_missing_n <- TRUE
study_total_n <- c(
  "ses/edu_age" = 307897,
  "ses/edu_degree" = 470941,
  "ses/occupation" = 279644,
  "ses/income" = 497413,
  "ses/tdi" = 462464,
  "ses/ea" = 766345,
  "ses/cp" = 257828,
  "ses/cog" = 257700,
  "ses/noncog" = 510795
)
# 以上为用户提供的研究样本量；总 N 填充假设所有 SNP 的 N 相同。
# Cog/NonCog 为派生性状：此处是研究总 N 近似，尚非已核实的 LDSC 有效 N。
# 正式解释 h2/gcov 前应核实作者口径，必要时修改配置；不改写原 GWAS 文件。
if (is.null(names(study_total_n)) || anyDuplicated(names(study_total_n)) ||
    any(!nzchar(names(study_total_n))) || any(!is.finite(study_total_n) | study_total_n <= 0))
  stop("study_total_n 必须为具名、无重复键且均为有限正数的向量")
fill_study_n <- function(d, group, id) {
  key <- paste(group, id, sep = "/")
  if (!"N" %in% names(d)) d[, N := NA_real_]
  d[, N := as.numeric(N)]
  missing <- is.na(d$N)
  invalid <- !missing & (!is.finite(d$N) | d$N <= 0)
  n_total <- unname(study_total_n[key])
  n_filled <- 0L
  if (fill_missing_n && any(missing) && is.finite(n_total)) {
    n_filled <- sum(missing)
    set(d, i = which(missing), j = "N", value = n_total)
    message(key, "：使用研究总 N=", n_total, " 填充 ", n_filled, " 行缺失 N")
    if (key %in% c("ses/cog", "ses/noncog"))
      warning(key, " 使用研究总 N 近似，尚未核实派生性状的 LDSC 有效 N", call. = FALSE)
  }
  list(data = d, audit = data.table(
    group = group, trait = id, rows = nrow(d), study_total_N = n_total,
    missing_N_before = sum(missing), filled_N = n_filled,
    existing_positive_N = sum(!missing & !invalid), invalid_N = sum(invalid),
    missing_N_after = sum(is.na(d$N)),
    N_source = if (n_filled > 0L) "per-SNP where available; study total N approximation for missing" else "input N"
  ))
}

disease_ids <- c("dementia_r13", "anystroke_eur", "sleep_disorder_r13", "mdd_2025", "anxiety_2026")

reuse_inputs <- TRUE # FALSE 可强制重新预处理。
# 按原始文件、参考文件及本性状 N 配置校验共享缓存。
ld_dir <- file.path(dir0, "data/ldref/ldsc/hm3")
hm3 <- file.path(ld_dir, "w_hm3.snplist")
LD.path <- file.path(dir0, "data/ldref/hdl/UKB_imputed_SVD_eigen99_extraction")

resolve_dir <- function(base) {
  if (dir.exists(file.path(base, "common"))) base <- file.path(base, "common")
  normalizePath(base, winslash = "/", mustWork = TRUE)
}
discover_ids <- function(base) {
  ids <- list.dirs(base, recursive = FALSE, full.names = FALSE)
  sort(ids[file.exists(file.path(base, ids, "gwas", paste0(ids, ".gz")))])
}
data_dirs <- vapply(data_dirs, resolve_dir, character(1))
group_ids <- lapply(data_dirs, discover_ids)
missing_diseases <- setdiff(disease_ids, group_ids$brain)
if (length(missing_diseases)) stop("疾病清单中的文件不存在：", paste(missing_diseases, collapse = ", "))
group_ids$brain <- sort(unique(disease_ids))
select_traits <- function(selection) {
  if (!is.character(selection) || length(selection) != 1L || is.na(selection) || !nzchar(selection)) stop("trait1 / trait2 必须是一个组名或性状 ID")
  if (selection %in% names(group_ids)) {
    group <- selection
    ids <- group_ids[[group]]
  } else if (grepl("/", selection, fixed = TRUE)) {
    parts <- strsplit(selection, "/", fixed = TRUE)[[1]]
    if (length(parts) != 2L || !parts[1] %in% names(group_ids)) stop("无效选择：", selection)
    group <- parts[1]
    ids <- parts[2]
    if (!ids %in% group_ids[[group]]) stop("性状不存在或未列入疾病清单：", selection)
  } else {
    groups <- names(group_ids)[vapply(group_ids, function(ids) selection %in% ids, logical(1))]
    if (!length(groups)) stop("性状不存在或未列入疾病清单：", selection)
    if (length(groups) > 1L) stop("性状重名，请使用 组名/性状ID：", selection)
    group <- groups
    ids <- selection
  }
  if (!length(ids)) stop("所选组没有可分析性状：", selection)
  list(group = group, ids = ids, base = unname(data_dirs[[group]]))
}
selection1 <- select_traits(trait1)
selection2 <- select_traits(trait2)
trait1_dir <- selection1$base
trait2_dir <- selection2$base
trait1_ids <- selection1$ids
trait2_ids <- selection2$ids
pairs <- CJ(trait1 = trait1_ids, trait2 = trait2_ids)
result_folder <- function(trait1, trait2) {
  label <- function(x) paste(gsub("[^A-Za-z0-9_.-]", "_", x), collapse = "+")
  paste(label(trait1), label(trait2), sep = "_")
}

# 固定使用 trait1_trait2 子目录，不加时间或随机后缀。
input_cache_dir <- outdir
outdir <- file.path(outdir, result_folder(trait1, trait2))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(outdir)) stop("无法创建输出目录：", outdir)
required <- c(hm3, file.path(ld_dir, paste0(1:22, ".l2.ldscore.gz")), file.path(ld_dir, paste0(1:22, ".l2.M_5_50")))
if (any(!file.exists(required))) stop("缺少 LDSC 参考：", paste(required[!file.exists(required)], collapse = "; "))
# 输入文件持久保存；日志、逐配对结果和临时解压文件按方法归档。
method_dirs <- setNames(lapply(c("ldsc", "hdl"), function(m) {
  c(inputs = file.path(input_cache_dir, m),
    setNames(file.path(outdir, m, c("logs", "results", "temp")),
             c("logs", "results", "temp")))
}), c("ldsc", "hdl"))
for (path in c(outdir, unlist(method_dirs, use.names = FALSE))) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  if (!dir.exists(path)) stop("无法创建输出目录：", path)
}
# 文件信息校验与 UVMR 缓存一致；修改预处理规则时增加 version。
input_stamp <- function(method, group, id, file) {
  refs <- if (method == "ldsc") hm3 else sort(bims)
  paths <- normalizePath(c(file, refs), winslash = "/", mustWork = TRUE)
  stat <- file.info(paths)
  list(version = 1L, method = method, group = group, id = id,
       paths = paths, size = stat$size, mtime = as.numeric(stat$mtime),
       fill_missing_n = fill_missing_n,
       study_total_n = if (fill_missing_n) unname(study_total_n[paste(group, id, sep = "/")]) else NULL)
}
# 不复用缺少校验元数据的旧输入，避免沿用未知 N 配置。
input_path <- function(method, group, id, file, reuse = reuse_inputs) {
  suffix <- if (method == "ldsc") ".sumstats.gz" else "_hdl.rds"
  target <- file.path(method_dirs[[method]][["inputs"]], paste0(group, "__", id, suffix))
  stamp <- input_stamp(method, group, id, file)
  meta <- if (reuse && file.exists(paste0(target, ".meta.rds")))
    tryCatch(readRDS(paste0(target, ".meta.rds")), error = function(e) NULL) else NULL
  valid <- !is.null(meta) && identical(meta$stamp, stamp) &&
    file.exists(target) && identical(meta$output_size, unname(file.info(target)$size)) &&
    identical(meta$output_mtime, as.numeric(file.info(target)$mtime)) &&
    file.info(target)$size > 0 && !is.null(meta$audit)
  list(path = target, cached = valid, stamp = stamp, audit = if (valid) meta$audit else NULL)
}
# 先写同目录临时文件，成功后发布；中断留下的临时文件不会被当成输入。
write_input <- function(path, writer) {
  staging <- tempfile(".partial_", tmpdir = dirname(path))
  on.exit(unlink(staging), add = TRUE)
  writer(staging)
  if (file.exists(path) && !file.remove(path)) stop("无法替换缓存：", path)
  if (!file.rename(staging, path)) stop("无法保存缓存：", path)
  path
}
fwrite(pairs, file.path(outdir, "planned_pairs.csv"))
fwrite(rbind(data.table(side = "trait1", id = trait1_ids, base = trait1_dir),
             data.table(side = "trait2", id = trait2_ids, base = trait2_dir)),
       file.path(outdir, "input_manifest.csv"))
# 均报告观察尺度 h2；不将病例占比当作人群患病率。
sample.prev <- population.prev <- c(NA_real_, NA_real_)
ldsc_ref <- fread(hm3, select = c("SNP", "A1", "A2"))
setnames(ldsc_ref, c("A1", "A2"), c("R1", "R2"))
ldsc_ref[, `:=`(SNP = as.character(SNP), R1 = toupper(R1), R2 = toupper(R2))]
stopifnot(!anyDuplicated(ldsc_ref$SNP))
munge_data <- function(d, trait, path) {
  d <- d[SNP %in% ldsc_ref$SNP]  # 先缩小到 HM3，再转换和合并，减少内存开销
  for (v in c("BETA", "SE", "P", "N")) set(d, j = v, value = as.numeric(d[[v]]))
  d[, `:=`(EA = toupper(trimws(EA)), NEA = toupper(trimws(NEA)))]
  d <- d[is.finite(BETA) & is.finite(P) & P >= 0 & P <= 1 & is.finite(N) & N > 0]
  d <- merge(d, ldsc_ref, by = "SNP")
  d <- d[(EA == R1 & NEA == R2) | (EA == R2 & NEA == R1)]
  d[, Z := sign(BETA) * sqrt(qchisq(P, df = 1, lower.tail = FALSE))]
  d[P == 0 & is.finite(SE) & SE > 0, Z := BETA / SE]  # 保留原来的 P 值下溢处理
  d[EA != R1, Z := -Z]
  d <- d[is.finite(Z) & !duplicated(SNP) & !duplicated(SNP, fromLast = TRUE)]
  if (!nrow(d)) stop("没有可用 SNP，请检查列名、逐 SNP N 和 HM3 匹配：", trait)
  write_input(path, function(dest) fwrite(d[, .(SNP, N, Z, A1 = R1, A2 = R2)], dest, sep = "\t", compress = "gzip"))
  message(trait, "：保留 ", nrow(d), " 个 SNP")
  path
}
panel_files <- list.files(LD.path)
bims <- list.files(LD.path, pattern = "\\.bim$", full.names = TRUE)
if (!length(bims) || !any(grepl("_snp_counter", panel_files)) || !any(grepl("_snp_list", panel_files))) stop("请下载并解压完整的 HDL 面板，修改 LD.path。")
hdl_ref <- rbindlist(lapply(bims, function(f) {
  d <- fread(f, header = FALSE, select = c(2, 5, 6))
  setnames(d, c("SNP", "R1", "R2"))
  d
}))
hdl_ref[, `:=`(SNP = as.character(SNP), R1 = toupper(R1), R2 = toupper(R2))]
stopifnot(!anyDuplicated(hdl_ref$SNP))
# 3. 输入 SNP / A1 / A2 / N / Z；N 优先用逐 SNP 值，缺失按上方配置填充 --------------
# EA 是 BETA 的效应等位基因；BETA 为回归系数/log(OR)。Z 显式用 BETA/SE。
read_hdl <- function(d, file) {
  d <- d[SNP %in% hdl_ref$SNP]  # 匹配 HDL 面板，不事先限制为 LDSC 的 HM3 子集
  for (v in c("BETA", "SE", "N")) set(d, j = v, value = as.numeric(d[[v]]))
  d[, `:=`(EA = toupper(trimws(EA)), NEA = toupper(trimws(NEA)))]
  d <- d[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(N) & N > 0]
  d <- merge(d, hdl_ref, by = "SNP")
  d <- d[(EA == R1 & NEA == R2) | (EA == R2 & NEA == R1)]
  d[, Z := BETA / SE]
  d[EA != R1, Z := -Z]
  d <- d[is.finite(Z) & !duplicated(SNP) & !duplicated(SNP, fromLast = TRUE)]
  if (!nrow(d)) stop("没有可用 SNP：", file)
  as.data.frame(d[, .(SNP, A1 = R1, A2 = R2, N, Z)])
}

run_ldsc <- function(file1, file2, trait1, trait2, prefix) {
old_wd <- setwd(method_dirs$ldsc[["logs"]])
on.exit(setwd(old_wd), add = TRUE)
LDSCoutput <- GenomicSEM::ldsc(traits = c(file1, file2), sample.prev = sample.prev,
  population.prev = population.prev, ld = ld_dir, wld = ld_dir,
  trait.names = c(trait1, trait2), stand = FALSE, ldsc.log = prefix)
S <- LDSCoutput$S; V <- LDSCoutput$V; I <- LDSCoutput$I
# V 的顺序：h2_exp、rgcov、h2_out；下面的 rg_SE 与原 V_Stand 缩放等价。
scale <- if (all(is.finite(diag(S)) & diag(S) > 0)) sqrt(S[1, 1] * S[2, 2]) else NA_real_
rg <- S[1, 2] / scale
rg_se <- sqrt(V[2, 2]) / scale
rg_p <- if (is.finite(rg_se) && rg_se > 0) 2 * pnorm(abs(rg / rg_se), lower.tail = FALSE) else NA_real_
line <- grep("Cross trait Intercept:", readLines(paste0(prefix, "_ldsc.log"), warn = FALSE), value = TRUE)
int_se <- if (length(line) == 1L) suppressWarnings(as.numeric(sub(".*\\(([^)]+)\\).*", "\\1", line))) else NA_real_
result <- data.table(trait1 = trait1, trait2 = trait2,
  h2_exp = S[1, 1], h2_exp_se = sqrt(V[1, 1]), h2_out = S[2, 2], h2_out_se = sqrt(V[3, 3]),
  int_exp = I[1, 1], int_out = I[2, 2], gcov_int = I[1, 2], gcov_int_se = int_se,
  rgcov = S[1, 2], rgcov_se = sqrt(V[2, 2]), rg = rg, rg_se = rg_se, rg_p = rg_p)

result
}
# pairs 按 trait1 排序；仅缓存当前 trait1，避免每个 trait2 配对重复读盘。
# 缓存限定为一个数据框，不将所有 GWAS 常驻内存。
hdl_cache <- new.env(parent = emptyenv())
hdl_cache$file <- NULL
run_hdl <- function(file1, file2, trait1, trait2, prefix) {
old_wd <- setwd(method_dirs$hdl[["logs"]])
on.exit(setwd(old_wd), add = TRUE)
if (!identical(hdl_cache$file, file1)) {
  hdl_cache$data <- readRDS(file1)
  hdl_cache$file <- file1
}
log_file <- paste0(prefix, "_hdl.log")
if (file.exists(log_file)) unlink(log_file)  # 避免包内部 rm 命令影响 Windows 路径
fit <- HDL::HDL.rg(gwas1.df = hdl_cache$data, gwas2.df = readRDS(file2), LD.path = LD.path, output.file = log_file, intercept.output = TRUE)
e <- fit$estimates.df
result <- data.table(trait1 = trait1, trait2 = trait2,
  h2_exp = e["Heritability_1", "Estimate"], h2_exp_se = e["Heritability_1", "se"],
  h2_out = e["Heritability_2", "Estimate"], h2_out_se = e["Heritability_2", "se"],
  int_exp = e["Heritability_1_intercept", "Estimate"], int_out = e["Heritability_2_intercept", "Estimate"],
  gcov_int = e["Genetic_Covariance_intercept", "Estimate"], gcov_int_se = e["Genetic_Covariance_intercept", "se"],
  rgcov = e["Genetic_Covariance", "Estimate"], rgcov_se = e["Genetic_Covariance", "se"],
  rg = fit$rg, rg_se = fit$rg.se, rg_p = fit$P)

result
}

# 先生成各方法 inputs 文件，再从这些路径读取进行配对分析。
# 优先复用共享 inputs；两种方法都命中时，不读取或解压原始 GWAS。
main <- function() {
  on.exit({
    hdl_cache$file <- NULL
    hdl_cache$data <- NULL
  }, add = TRUE)
  inputs <- rbind(data.table(id = unique(pairs$trait1), base = trait1_dir, side = "trait1", group = selection1$group),
                  data.table(id = unique(pairs$trait2), base = trait2_dir, side = "trait2", group = selection2$group))
  prepared <- list(ldsc = list(), hdl = list())
  n_audits <- list()
  fwrite(data.table(trait_key = names(study_total_n), N = unname(study_total_n), fill_enabled = fill_missing_n),
         file.path(outdir, "study_total_N_config.csv"))
  failures <- data.table(method = character(), trait1 = character(), trait2 = character(), error = character())
  results <- list()
  for (i in seq_len(nrow(inputs))) {
    id <- inputs$id[i]
    key <- paste0(inputs$side[i], "__", id)
    file <- file.path(inputs$base[i], id, "gwas", paste0(id, ".gz"))
    paths <- setNames(lapply(c("ldsc", "hdl"), function(m)
      input_path(m, inputs$group[i], id, file, reuse = reuse_inputs)), c("ldsc", "hdl"))
    raw <- NULL
    audit <- NULL
    if (any(!vapply(paths, function(p) p$cached, logical(1)))) {
      # 仅当至少一种格式缺失时读取一次原始文件。
      raw <- tryCatch({
        d <- fread(file, select = c("SNP", "EA", "NEA", "BETA", "SE", "P", "N"))
        d[, SNP := trimws(as.character(SNP))]
        filled <- fill_study_n(d, inputs$group[i], id)
        audit <- filled$audit
        if (!any(is.finite(filled$data$N) & filled$data$N > 0))
          stop("没有有效 N：", inputs$group[i], "/", id,
               "；请在 study_total_n 配置研究样本量或提供逐 SNP N")
        filled$data
      }, error = function(e) list(error = conditionMessage(e)))
    }
    if (is.null(audit)) {
      cached_audits <- lapply(paths, function(p) p$audit)
      cached_audits <- Filter(Negate(is.null), cached_audits)
      if (length(cached_audits)) audit <- cached_audits[[1L]]
    }
    if (!is.null(audit)) {
      n_audits[[length(n_audits) + 1L]] <- audit
      fwrite(rbindlist(n_audits), file.path(outdir, "sample_size_audit.csv"))
    }
    for (method in c("ldsc", "hdl")) {
      prepared[[method]][[key]] <- tryCatch({
        path <- paths[[method]]$path
        if (paths[[method]]$cached) {
          message("复用 ", method, " 输入：", path)
          path
        } else {
          if (!is.data.table(raw)) stop(raw$error)
          # 先移除旧元数据，失败或中断不会误命中旧缓存。
          meta_path <- paste0(path, ".meta.rds")
          if (file.exists(meta_path) && !file.remove(meta_path)) stop("无法替换缓存元数据：", meta_path)
          if (method == "ldsc") munge_data(raw, id, path) else
            write_input(path, function(dest) saveRDS(read_hdl(raw, file), dest, compress = FALSE))
          meta <- list(stamp = paths[[method]]$stamp, audit = audit,
                       output_size = unname(file.info(path)$size),
                       output_mtime = as.numeric(file.info(path)$mtime))
          write_input(meta_path, function(dest) saveRDS(meta, dest))
          path
        }
      }, error = function(e) list(error = conditionMessage(e)))
    }
  }
  rm(raw)
  for (i in seq_len(nrow(pairs))) {
    x <- pairs$trait1[i]; y <- pairs$trait2[i]
    for (method in c("ldsc", "hdl")) {
      message(i, "/", nrow(pairs), " ", method, ": ", x, " × ", y)
      prefix <- file.path(method_dirs[[method]][["logs"]], paste0(x, "__", y))
      result_file <- file.path(method_dirs[[method]][["results"]], paste0(x, "__", y, "_results.csv"))
      result <- tryCatch({
        a <- prepared[[method]][[paste0("trait1__", x)]]; b <- prepared[[method]][[paste0("trait2__", y)]]
        if (is.list(a)) stop(x, ": ", a$error)
        if (is.list(b)) stop(y, ": ", b$error)
        f <- if (method == "ldsc") run_ldsc else run_hdl
        z <- f(a, b, x, y, prefix)
        z[, method := method]
        fwrite(z, result_file)
        z
      }, error = function(e) {
        failures <<- rbind(failures, data.table(method = method, trait1 = x, trait2 = y, error = conditionMessage(e)))
        message(conditionMessage(e))
        NULL
      })
      results[[length(results) + 1L]] <- list(result)
      fwrite(failures, file.path(outdir, "failures.csv"))
    }
  }
  result <- rbindlist(unlist(results, recursive = FALSE), fill = TRUE)
  if (!nrow(result)) stop("全部配对失败，详见 failures.csv")
  result[, rg_p := fifelse(is.finite(rg_p) & rg_p >= 0 & rg_p <= 1, rg_p, NA_real_)]
  # 每种方法对本次全部 trait1 × trait2 配对统一校正；失败配对仍计入检验数。
  result[, FDR := p.adjust(rg_p, "BH", n = nrow(pairs)), by = method]
  fwrite(result, file.path(outdir, "ldsc_hdl_results.csv"))
  for (m in c("ldsc", "hdl")) fwrite(result[method == m], file.path(outdir, m, paste0(m, "_results.csv")))
  fwrite(result[is.finite(FDR) & FDR < 0.05], file.path(outdir, "ldsc_hdl_hits.csv"))
  writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
  message("结果已保存：", outdir)
  invisible(result)
}
result <- main()
