library(dplyr)
library(sandwich)
library(ordinal)

# 1. 路径与设置 -------------------------------------------------------------
project <- "D:/projects/flt_ses"
indir <- file.path(project, "analysis/00data")
outdir <- file.path(project, "analysis/01assoc")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
models <- c("age_sex", "base")
# 其他可选模型：cohort、lifestyle、bmi、genetic、age_spline；按需加入 models。
check_income <- TRUE

# 2. 读取：沿用准备阶段的变量、标准化尺度和协变量 -----------------------------
dat <- as.data.frame(readRDS(file.path(indir, "dat.base.rds")))
config <- readRDS(file.path(indir, "analysis_config.rds"))
scaling <- read.csv(file.path(indir, "scaling.csv"))
Xs <- config$flt_vars
outcomes <- config$outcomes
covs <- c(list(age_sex = c("age", "sex")), config$model_covariates)
covs$age_spline <- covs$base
stopifnot(length(Xs) > 0, !anyNA(Xs), !anyDuplicated(Xs),
          !anyNA(dat$eid), !anyDuplicated(dat$eid),
          !anyDuplicated(models), all(models %in% names(covs)))
required <- unique(c(paste0(Xs, ".z"), outcomes$analysis_variable))
if (length(setdiff(required, names(dat)))) stop("缺少分析变量：", paste(setdiff(required, names(dat)), collapse = ", "))
stopifnot(is.numeric(dat$edu_degree), all(na.omit(dat$edu_degree) %in% 0:1),
          is.ordered(dat$income), identical(levels(dat$income), as.character(1:5)),
          all(vapply(dat[paste0(Xs, ".z")], is.numeric, logical(1))))
# 不重新计算 occupation：当前来源仍是准备脚本中的历史职业 p22617_a0。

# 3. 回归函数：每次只拟合一个 FLT × SES -------------------------------------
# 连续结局：HC3 标准误；二元/有序结局：Wald 标准误。
# beta 对二元/有序结局是 log(OR)；effect 及其 CI 已转换成 OR。
fit_model <- function(d, formula, type) {
  result <- data.frame(n = nrow(d), n_positive = NA_integer_, beta = NA_real_, se = NA_real_,
    effect = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, status = "failed", note = "")
  warnings <- character()
  fit <- NULL
  tryCatch(withCallingHandlers({
    if (!nrow(d)) stop("No complete cases")
    if (length(unique(d$X)) < 2 || length(unique(d$Y)) < 2) stop("Constant exposure/outcome")
    if (any(vapply(d, function(z) is.factor(z) && nlevels(z) < 2, logical(1)))) stop("Single-level factor")
    mm <- model.matrix(formula, d)
    if (qr(mm)$rank < ncol(mm)) stop("Rank-deficient model; covariates were not removed")
    if (nrow(d) <= ncol(mm) + 2) stop("Insufficient residual degrees of freedom")
    if (type == "linear") {
      fit <- lm(formula, d, na.action = na.fail)
      se <- sqrt(sandwich::vcovHC(fit, type = "HC3")["X", "X"])
      df <- df.residual(fit)
    } else if (type == "logistic") {
      if (!is.numeric(d$Y) || !all(d$Y %in% 0:1)) stop("Binary outcome must be numeric 0/1")
      result$n_positive <- sum(d$Y == 1)
      fit <- glm(formula, d, family = binomial(), na.action = na.fail)
      if (!isTRUE(fit$converged) || isTRUE(fit$boundary)) stop("Logistic convergence/boundary problem")
      se <- sqrt(vcov(fit)["X", "X"])
      df <- Inf
    } else if (type == "ordinal_logistic") {
      if (!is.ordered(d$Y) || nlevels(d$Y) < 3) stop("Need >=3 observed ordered levels")
      fit <- ordinal::clm(formula, data = d, link = "logit", na.action = na.fail)
      conv <- fit$convergence
      if (is.list(conv)) conv <- conv$code
      if (!length(conv) || anyNA(conv) || any(conv != 0)) stop("Ordinal convergence/identification problem")
      se <- sqrt(vcov(fit)["X", "X"])
      df <- Inf
    } else stop("Unknown model type: ", type)
    beta <- unname(coef(fit)["X"])
    if (!all(is.finite(c(beta, se))) || se <= 0) stop("Invalid coefficient/SE")
    ci <- beta + c(-1, 1) * qt(0.975, df) * se
    effect <- if (type == "linear") c(beta, ci) else exp(c(beta, ci))
    result[1, c("beta", "se", "effect", "lower", "upper", "p")] <-
      c(beta, se, effect, 2 * pt(-abs(beta / se), df))
    result$status <- "ok"
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) result$note <<- conditionMessage(e))
  if (length(warnings)) {
    result$note <- paste(c(result$note[nzchar(result$note)], unique(warnings)), collapse = " | ")
    if (result$status == "ok") result$status <- "warning"
  }
  list(result = result, fit = fit)
}

# 4. 逐项分析：每个 FLT 分别入模；每个模型分别选择完整病例 -------------------
results <- income_po <- income_thresholds <- list()
for (m in models) {
  for (i in seq_len(nrow(outcomes))) {
    y <- outcomes$analysis_variable[i]
    type <- outcomes$model[i]
    cv <- covs[[m]]
    terms <- c("X", cv)
    if (m == "age_spline") terms[terms == "age"] <- "splines::ns(age, df = 3)"
    formula <- reformulate(terms, response = "Y")
    message("Fitting ", m, ": ", outcomes$outcome[i])
    for (x in Xs) {
      label <- data.frame(exposure = x, outcome = outcomes$outcome[i], model = m, family = type)
      if (length(setdiff(cv, names(dat)))) {
        failed <- fit_model(data.frame(), formula, type)$result
        failed$note <- paste("Missing covariate:", paste(setdiff(cv, names(dat)), collapse = ", "))
        results[[length(results) + 1L]] <- bind_cols(label, failed)
        next
      }
      d <- dat[, c(paste0(x, ".z"), y, cv), drop = FALSE]
      names(d)[1:2] <- c("X", "Y")
      for (v in names(d)[vapply(d, is.numeric, logical(1))]) d[[v]][!is.finite(d[[v]])] <- NA_real_
      d <- droplevels(d[complete.cases(d), , drop = FALSE])
      # 只缩放连续协变量以改善数值稳定性；FLT/SES 保留准备阶段的固定尺度。
      for (v in cv[vapply(d[cv], is.numeric, logical(1))]) {
        if (nrow(d) > 1 && sd(d[[v]]) > 0) d[[v]] <- as.numeric(scale(d[[v]]))
      }
      answer <- fit_model(d, formula, type)
      results[[length(results) + 1L]] <- bind_cols(label, answer$result)

      # 5. 收入诊断：只针对 base；单独记录，不改变主模型结果 -----------------
      if (!check_income || m != "base" || type != "ordinal_logistic" || answer$result$status == "failed") next
      po <- data.frame(exposure = x, n = nrow(d), p = NA_real_, status = "failed", note = "")
      po_warnings <- character()
      tryCatch(withCallingHandlers({
        alt <- ordinal::clm(formula, nominal = ~ X, data = d, link = "logit", na.action = na.fail)
        conv <- alt$convergence
        if (is.list(conv)) conv <- conv$code
        if (!length(conv) || anyNA(conv) || any(conv != 0)) stop("Partial-PO convergence/identification problem")
        ll0 <- logLik(answer$fit)
        ll1 <- logLik(alt)
        df <- attr(ll1, "df") - attr(ll0, "df")
        lr <- 2 * as.numeric(ll1 - ll0)
        if (!is.finite(lr) || df <= 0 || lr < -1e-5) stop("Invalid PO likelihood comparison")
        po$p <- pchisq(max(0, lr), df, lower.tail = FALSE)
        po$status <- "ok"
      }, warning = function(w) {
        po_warnings <<- c(po_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) po$note <<- conditionMessage(e))
      if (length(po_warnings)) {
        po$note <- paste(c(po$note[nzchar(po$note)], unique(po_warnings)), collapse = " | ")
        if (po$status == "ok") po$status <- "warning"
      }
      income_po[[length(income_po) + 1L]] <- po
      # PO 检验只检验 FLT 效应，协变量在两模型中仍服从比例优势假设。
      # 四个收入分界点使用完全相同的样本；结果仅用于诊断，不属于主检验。
      for (k in 1:4) {
        dd <- d
        dd$Y <- as.integer(as.integer(as.character(d$Y)) > k)
        z <- fit_model(dd, formula, "logistic")
        income_thresholds[[length(income_thresholds) + 1L]] <- bind_cols(
          data.frame(exposure = x, threshold = paste0("income > ", k)), z$result)
      }
    }
  }
}

# 6. 效应尺度与多重校正 -----------------------------------------------------
# 每个模型分别校正全部 FLT × SES；失败的检验仍计入预定检验数。
res <- bind_rows(results) %>%
  mutate(effect_type = if_else(family == "linear", "SD outcome / SD FLT", "OR / SD FLT")) %>%
  group_by(model) %>% mutate(n_tests_planned = n(), p_fdr = p.adjust(p, "BH", n = n()),
    p_bonferroni = p.adjust(p, "bonferroni", n = n())) %>% ungroup() %>%
  group_by(model, outcome) %>% mutate(p_fdr_within_outcome = p.adjust(p, "BH", n = n())) %>% ungroup()
# 连续结局额外输出原始单位效应：年、CAMSIS 分、TDI 分 / SD FLT。
res$outcome_sd <- scaling$sd[match(res$outcome, scaling$variable)]
res <- res %>% mutate(raw_effect = if_else(family == "linear", effect * outcome_sd, NA_real_),
  raw_lower = if_else(family == "linear", lower * outcome_sd, NA_real_),
  raw_upper = if_else(family == "linear", upper * outcome_sd, NA_real_))

# 7. 保存 ------------------------------------------------------------------
write.csv(res, file.path(outdir, "associations_all.csv"), row.names = FALSE)
for (m in models) write.csv(filter(res, model == m), file.path(outdir, paste0("associations_", m, ".csv")), row.names = FALSE)
write.csv(filter(res, status != "ok"), file.path(outdir, "fit_issues.csv"), row.names = FALSE)
if (check_income && "base" %in% models) {
  po <- bind_rows(income_po)
  if (nrow(po)) po$p_fdr <- p.adjust(po$p, "BH", n = length(Xs))
  write.csv(po, file.path(outdir, "income_PO_test.csv"), row.names = FALSE)
  write.csv(bind_rows(income_thresholds), file.path(outdir, "income_threshold_diagnostics.csv"), row.names = FALSE)
}
model_covariates <- data.frame(model = models, covariates = vapply(models, function(m) {
  z <- covs[[m]]
  if (m == "age_spline") z[z == "age"] <- "splines::ns(age, df = 3)"
  paste(z, collapse = " + ")
}, character(1)))
write.csv(model_covariates, file.path(outdir, "model_covariates.csv"), row.names = FALSE)
saveRDS(list(results = res, config = config, model_covariates = model_covariates), file.path(outdir, "associations.rds"))
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))
print(res %>% count(model, outcome, status), n = Inf)
message("Saved: ", outdir)
# base 为主分析；age_sex 为最低调整模型。敏感性模型的完整病例样本可能不同。
# 收入 OR >1 表示更高收入等级；TDI beta >0 表示更贫困。
# 当前 occupation 仍是历史职业 a0 的评分；结果仅解释为关联，不推断因果。
