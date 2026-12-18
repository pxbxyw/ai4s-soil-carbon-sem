#!/usr/bin/env Rscript
# =============================================================================
# AI4S week-03 | 欧洲长期定位试验土壤团聚体-碳组分分段结构方程分析
# 数据: Panagea et al. (2022) SOIL 8:621-644, Zenodo doi:10.5281/zenodo.7126484 (CC BY 4.0)
# 运行: Rscript analysis/run_analysis.R   (工作目录 = 仓库根目录)
# 依赖: piecewiseSEM 2.3.2, lme4, car, ggplot2, jsonlite
# =============================================================================
.libPaths(c("D:/R/lib", .libPaths()))
suppressPackageStartupMessages({
  library(piecewiseSEM); library(lme4); library(car); library(ggplot2); library(jsonlite)
})

root <- if (file.exists("data/all_data_perplot.csv")) "." else ".."
dir.create(file.path(root, "output/figures"), recursive = TRUE, showWarnings = FALSE)

# ---- 1. 读入与变量准备 ------------------------------------------------------
d <- read.csv(file.path(root, "data/all_data_perplot.csv"), sep = ";", header = TRUE,
              skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
names(d)[1] <- "row_id"
nm <- names(d)
nm[nm == "s&c_percentage"] <- "sc_percentage"
nm[nm == "s&c_per_cor"]    <- "sc_per_cor"
nm[nm == "gCs&c"]          <- "gC_sc"
nm[nm == "gCs&c_cor"]      <- "gC_sc_cor"
names(d) <- nm
d$row_id <- NULL
# 原表 treatment 列部分标签带尾随空格（如 "Minimum "、"Zero "、"Shallow disk "、"Conventional "）
d$treatment  <- trimws(d$treatment)
d$experiment <- trimws(d$experiment)

# 管理变量（按原文 Table 1 与各试验处理定义统一编码，见 data/CODEBOOK.md）
d$tillage <- 0L; d$organic <- 0L
d$tillage[d$experiment == "CZ_1" & d$treatment == "Minimum"] <- 1L
d$tillage[d$experiment == "CZ_1" & d$treatment %in% c("Direct drilling", "Zero")] <- 2L
d$tillage[d$experiment == "HU_2" & d$treatment %in% c("Minimum", "Shallow disk")] <- 1L
d$tillage[d$experiment == "UK_1" & d$treatment == "Direct drilling"] <- 2L
d$organic[d$experiment == "BE_1" & d$treatment %in% c("15tnyearly", "45tn3-yearly")] <- 1L
d$organic[d$experiment == "BE_1" & d$treatment == "45tnyearly"] <- 2L
d$organic[d$experiment == "HU_1" & d$treatment == "NPK+straw"] <- 1L
d$organic[d$experiment == "HU_1" & d$treatment == "NPK+FYM"] <- 2L
d$organic[d$experiment == "IT_1" & d$treatment %in% c("Manure L1")] <- 1L
d$organic[d$experiment == "IT_1" & d$treatment %in% c("Manure L2")] <- 2L
d$exp <- factor(d$experiment)

z <- function(x) as.numeric(scale(x))
d$l_MWD  <- z(log(d$MWD_corr))   # 团聚体平均重量直径（砂粒校正）
d$l_MAOM <- z(log(d$gC_sc))      # 粉黏粒组分碳浓度（矿物结合态碳 MAOM 指示）
d$l_SOC  <- z(log(d$totalC))     # 表土总有机碳浓度

# ---- 2. 预先指定的候选模型 --------------------------------------------------
fit_models <- function(dat) {
  list(
    mA = psem(
      lm(l_MWD ~ organic + tillage + exp, data = dat),
      lm(z_mM  ~ l_MWD + organic + exp, data = dat),
      lm(l_SOC ~ z_mM + exp, data = dat), data = dat),
    mB = psem(
      lm(l_MAOM ~ organic + tillage + exp, data = dat),
      lm(l_SOC  ~ l_MAOM + exp, data = dat), data = dat),
    mC = psem(
      lm(l_MWD  ~ organic + tillage + exp, data = dat),
      lm(l_MAOM ~ organic + tillage + exp, data = dat),
      lm(l_SOC  ~ l_MAOM + exp, data = dat), data = dat),
    mD = psem(
      lm(l_MWD  ~ organic + tillage + exp, data = dat),
      lm(z_mM   ~ l_MWD + organic + exp, data = dat),
      lm(l_MAOM ~ organic + tillage + exp, data = dat),
      lm(l_SOC  ~ l_MAOM + z_mM + exp, data = dat), data = dat)
  )
}
d$z_mM <- z(log(d$gC_mM))
mods <- fit_models(d)

# ---- 3. 汇总各模型的拟合与 d-分离诊断 --------------------------------------
summarise_psem <- function(m) {
  s <- summary(m)
  dt <- as.data.frame(s$dTable)
  list(
    fisherC = as.numeric(s$Cstat$Fisher.C),
    df = as.integer(s$Cstat$df),
    p = as.numeric(s$Cstat$P.Value),
    aic = as.numeric(s$AIC[1]),
    dsep = dt[, c("Independ.Claim", "Test.Type", "DF", "Crit.Value", "P.Value")],
    dsep_fail = sum(dt$P.Value < 0.05),
    r2 = as.data.frame(s$R2)[, c("Response", "R.squared")],
    coefs = local({
      x <- as.data.frame(s$coefficients)
      for (cc in c("Estimate", "Std.Error", "DF", "Crit.Value", "P.Value", "Std.Estimate")) {
        if (cc %in% names(x)) x[[cc]] <- suppressWarnings(as.numeric(x[[cc]]))
      }
      x
    })
  )
}

labels <- c(mA = "Model A - aggregate pathway", mB = "Model B - mineral pathway",
            mC = "Model C - dual pathway (primary)", mD = "Model D - full model")
model_tab <- do.call(rbind, lapply(names(mods), function(id) {
  s <- summarise_psem(mods[[id]])
  data.frame(id = id, label = labels[[id]], eqs = length(unique(s$coefs$Response)),
             fisherC = round(s$fisherC, 2), df = s$df, p_fisher = round(s$p, 3),
             dsep_fail = s$dsep_fail,
             r2_soc = round(s$r2$R.squared[s$r2$Response == "l_SOC"][1], 2),
             aic = round(s$aic, 1),
             pass = s$dsep_fail == 0 && s$p > 0.05)
}))
rownames(model_tab) <- NULL
print(model_tab)
write.csv(model_tab, file.path(root, "output/model_comparison.csv"), row.names = FALSE)

prim <- summarise_psem(mods$mC)
prim$dsep$Independ.Claim <- gsub("\\s+", " ", prim$dsep$Independ.Claim)
write.csv(prim$dsep, file.path(root, "output/dsep_mC.csv"), row.names = FALSE)
write.csv(prim$coefs, file.path(root, "output/coefficients_mC.csv"), row.names = FALSE)
write.csv(prim$r2, file.path(root, "output/r2_mC.csv"), row.names = FALSE)

# ---- 4. 分层 bootstrap 的效应分解 ------------------------------------------
# 重抽样单元 = 小区(plot)；按试验点分层重抽样；固定效应模型
boot_effects <- function(dat, B = 2000, seed = 20261218) {
  set.seed(seed)
  idx_by_exp <- split(seq_len(nrow(dat)), dat$experiment)
  out <- matrix(NA_real_, B, 4)
  colnames(out) <- c("a_organic", "a_tillage", "b_maom", "ind_organic")
  for (b in seq_len(B)) {
    idx <- unlist(lapply(idx_by_exp, function(i) sample(i, length(i), replace = TRUE)))
    dd <- dat[idx, , drop = FALSE]
    m1 <- try(lm(l_MAOM ~ organic + tillage + exp, data = dd), silent = TRUE)
    m2 <- try(lm(l_SOC  ~ l_MAOM + exp, data = dd), silent = TRUE)
    if (inherits(m1, "try-error") || inherits(m2, "try-error")) next
    cf1 <- coef(m1); cf2 <- coef(m2)
    if (anyNA(cf1) || anyNA(cf2)) next
    out[b, ] <- c(cf1[["organic"]], cf1[["tillage"]], cf2[["l_MAOM"]],
                  cf1[["organic"]] * cf2[["l_MAOM"]])
  }
  out <- out[stats::complete.cases(out[, 1]), , drop = FALSE]
  ci <- function(x) c(est = mean(x), lo = unname(quantile(x, 0.025)), hi = unname(quantile(x, 0.975)),
                      p = 2 * min(mean(x <= 0), mean(x >= 0)))
  list(ci = rbind(a_organic = ci(out[, "a_organic"]), a_tillage = ci(out[, "a_tillage"]),
                  b_maom = ci(out[, "b_maom"]), ind_organic = ci(out[, "ind_organic"])),
       draws = out)
}
bo <- boot_effects(d, B = 2000)
print(round(bo$ci, 4))
write.csv(data.frame(term = rownames(bo$ci), round(bo$ci, 4)),
          file.path(root, "output/bootstrap_effects.csv"), row.names = FALSE)
write.csv(data.frame(ind_organic = bo$draws[, "ind_organic"]),
          file.path(root, "output/bootstrap_draws.csv"), row.names = FALSE)

# ---- 5. 敏感性分析 ---------------------------------------------------------
sens_rows <- list()
sens_boot <- NULL
sens_s3 <- NULL
# S1 去掉高碳泥炭主导的 IT_1 试验点（n = 73）
d_noIT1 <- droplevels(d[d$experiment != "IT_1", ])
m_noIT1 <- try(psem(
  lm(l_MWD  ~ organic + tillage + exp, data = d_noIT1),
  lm(l_MAOM ~ organic + tillage + exp, data = d_noIT1),
  lm(l_SOC  ~ l_MAOM + exp, data = d_noIT1), data = d_noIT1), silent = TRUE)
if (!inherits(m_noIT1, "try-error")) {
  s <- summarise_psem(m_noIT1)
  co <- s$coefs
  g <- function(r, p) co$Estimate[co$Response == r & co$Predictor == p][1]
  # S1 的分层 bootstrap（同主分析：试验点内抽小区，B = 2000）
  bo_s1 <- boot_effects(d_noIT1, B = 2000)
  sens_boot <- as.list(bo_s1$ci["ind_organic", ])
  sh_s1 <- lapply(list(
    l_MWD  ~ organic + tillage + exp,
    l_MAOM ~ organic + tillage + exp,
    l_SOC  ~ l_MAOM + exp), function(f) {
      sh <- shapiro.test(resid(lm(f, data = d_noIT1)))
      c(W = round(as.numeric(sh$statistic), 3), p = signif(sh$p.value, 3))
  })
  sens_rows[[length(sens_rows) + 1]] <- data.frame(
    scenario = "S1 exclude IT_1 (n=73)", fisherC = round(s$fisherC, 2), p_fisher = round(s$p, 3),
    dsep_fail = s$dsep_fail, a_organic = round(g("l_MAOM", "organic"), 3),
    b_maom = round(g("l_SOC", "l_MAOM"), 3), r2_soc = round(s$r2$R.squared[s$r2$Response == "l_SOC"][1], 2))
  sens_boot$shapiro <- sh_s1
}
# S2 随机截距版（试验点作为随机效应，lme4）：只取关键路径系数做稳健性核对
m_lmer <- try(psem(
  lm(l_MWD  ~ organic + tillage, data = d),
  lmer(l_MAOM ~ organic + tillage + (1 | experiment), data = d),
  lmer(l_SOC  ~ l_MAOM + (1 | experiment), data = d), data = d), silent = TRUE)
if (!inherits(m_lmer, "try-error")) {
  co <- local({
    x <- as.data.frame(summary(m_lmer)$coefficients)
    for (cc in c("Estimate", "Std.Error", "DF", "Crit.Value", "P.Value", "Std.Estimate")) {
      if (cc %in% names(x)) x[[cc]] <- suppressWarnings(as.numeric(x[[cc]]))
    }
    x
  })
  g <- function(r, p) co$Estimate[co$Response == r & co$Predictor == p][1]
  sens_rows[[length(sens_rows) + 1]] <- data.frame(
    scenario = "S2 random intercept (1|experiment)", fisherC = NA, p_fisher = NA,
    dsep_fail = NA, a_organic = round(g("l_MAOM", "organic"), 3),
    b_maom = round(g("l_SOC", "l_MAOM"), 3), r2_soc = NA)
}
# S3 编码口径：把 IT_2 的 Residue incorp. 记为 organic = 1（残茬还田视作有机输入）
d$organic3 <- d$organic
d$organic3[d$experiment == "IT_2" & d$treatment == "Residue incorp."] <- 1L
m_s3 <- try(psem(
  lm(l_MWD  ~ organic3 + tillage + exp, data = d),
  lm(l_MAOM ~ organic3 + tillage + exp, data = d),
  lm(l_SOC  ~ l_MAOM + exp, data = d), data = d), silent = TRUE)
if (!inherits(m_s3, "try-error")) {
  ss <- summarise_psem(m_s3)
  cc <- ss$coefs
  cc <- cc[!is.na(cc$Estimate) & cc$Predictor %in% c("organic3", "tillage", "l_MAOM"),
           c("Response", "Predictor", "Estimate", "Std.Error", "P.Value", "Std.Estimate")]
  g3 <- function(r, p) cc$Estimate[cc$Response == r & cc$Predictor == p][1]
  sens_s3 <- list(
    fisherC = round(ss$fisherC, 2), df = ss$df, p = round(ss$p, 3), dsep_fail = ss$dsep_fail,
    r2_soc = round(ss$r2$R.squared[ss$r2$Response == "l_SOC"][1], 2), coefs = cc)
  sens_rows[[length(sens_rows) + 1]] <- data.frame(
    scenario = "S3 residue incorp. as organic=1", fisherC = round(ss$fisherC, 2),
    p_fisher = round(ss$p, 3), dsep_fail = ss$dsep_fail,
    a_organic = round(g3("l_MAOM", "organic3"), 3),
    b_maom = round(g3("l_SOC", "l_MAOM"), 3),
    r2_soc = round(ss$r2$R.squared[ss$r2$Response == "l_SOC"][1], 2))
}
sens <- do.call(rbind, sens_rows)
print(sens)
write.csv(sens, file.path(root, "output/sensitivity.csv"), row.names = FALSE)

# ---- 6. 诊断：VIF、残差 ----------------------------------------------------
vif_out <- as.data.frame(vif(lm(l_MAOM ~ organic + tillage + exp, data = d)))
write.csv(data.frame(term = rownames(vif_out), vif_out), file.path(root, "output/vif_maom.csv"), row.names = FALSE)
shapiro_out <- do.call(rbind, lapply(list(
  list("l_MWD ~ organic + tillage + exp", lm(l_MWD ~ organic + tillage + exp, data = d)),
  list("l_MAOM ~ organic + tillage + exp", lm(l_MAOM ~ organic + tillage + exp, data = d)),
  list("l_SOC ~ l_MAOM + exp", lm(l_SOC ~ l_MAOM + exp, data = d))), function(x) {
    sh <- shapiro.test(resid(x[[2]]))
    data.frame(eq = x[[1]], W = round(as.numeric(sh$statistic), 3), p = signif(sh$p.value, 3))
}))
print(shapiro_out)
write.csv(shapiro_out, file.path(root, "output/residual_shapiro.csv"), row.names = FALSE)

# ---- 7. 导出网站数据 -------------------------------------------------------
exp_means <- aggregate(cbind(MWD = d$MWD_corr, MAOM_C = d$gC_sc, SOC = d$totalC) ~ experiment,
                       data = d, FUN = mean)
exp_means$n <- as.vector(table(d$experiment)[exp_means$experiment])
write.csv(exp_means, file.path(root, "output/experiment_means.csv"), row.names = FALSE)

scatter <- data.frame(
  experiment = d$experiment, treatment = d$treatment,
  organic = d$organic, tillage = d$tillage,
  MAOM = round(d$gC_sc, 2), SOC = round(d$totalC, 2), MWD = round(d$MWD_corr, 0)
)
write.csv(scatter, file.path(root, "output/plots_scatter.csv"), row.names = FALSE)

prim_coef_show <- as.data.frame(prim$coefs)
# 原始尺度（未取对数）SOC 方程的残差正态性，用于报告「对数变换改善了多少」
sw_raw <- shapiro.test(resid(lm(totalC ~ gC_sc + exp, data = d)))
prim_coef_show <- prim_coef_show[prim_coef_show$Predictor %in% c("organic", "tillage", "l_MAOM"),
                                 c("Response", "Predictor", "Estimate", "Std.Error", "DF",
                                   "Crit.Value", "P.Value", "Std.Estimate")]
prim_dsep_show <- as.data.frame(prim$dsep)
names(prim_dsep_show) <- c("claim", "type", "df", "crit", "p")

results <- list(
  meta = list(
    n_plots = nrow(d), n_experiments = length(unique(d$experiment)),
    n_treatments = length(unique(d$treatment)),
    soc_median = round(median(d$totalC), 2), soc_range = round(range(d$totalC), 2),
    mwd_median = round(median(d$MWD_corr), 0), maom_median = round(median(d$gC_sc), 2),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    psem_version = as.character(packageVersion("piecewiseSEM")),
    data_doi = "10.5281/zenodo.7126484", paper_doi = "10.5194/soil-8-621-2022"
  ),
  models = model_tab,
  primary = list(
    id = "mC", fisherC = round(prim$fisherC, 2), df = prim$df, p = round(prim$p, 3),
    aic = round(prim$aic, 1),
    coefs = prim_coef_show, dsep = prim_dsep_show,
    r2 = prim$r2
  ),
  bootstrap = lapply(seq_len(nrow(bo$ci)), function(i) c(as.list(bo$ci[i, ]))),
  sensitivity = sens,
  sens_boot = sens_boot,
  sens_s3 = sens_s3,
  shapiro_raw = list(eq = "totalC ~ gC_sc + exp", W = round(as.numeric(sw_raw$statistic), 3),
                     p = signif(sw_raw$p.value, 3)),
  exp_means = exp_means,
  shapiro = shapiro_out
)
names(results$bootstrap) <- rownames(bo$ci)
write(toJSON(results, auto_unbox = TRUE, digits = 4, pretty = TRUE),
      file.path(root, "output/results.json"))

# ---- 8. 静态图（README 用） -------------------------------------------------
p1 <- ggplot(scatter, aes(MAOM, SOC, colour = experiment)) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_y_log10() + scale_x_log10() +
  labs(x = "细粒组分碳浓度 gC_sc (g C kg-1)", y = "表土总有机碳 totalC (g C kg-1)",
       colour = "试验点") +
  theme_bw(base_size = 11)
ggsave(file.path(root, "output/figures/scatter_maom_soc.png"), p1, width = 6.4, height = 4.2, dpi = 200)

p2 <- ggplot(prim_coef_show, aes(x = Std.Estimate, y = paste(Response, Predictor),
                                 colour = P.Value < 0.05)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = Std.Estimate - 1.96 * Std.Estimate / abs(Crit.Value),
                     xmax = Std.Estimate + 1.96 * Std.Estimate / abs(Crit.Value)), height = 0.15) +
  scale_colour_manual(values = c(`TRUE` = "#c0392b", `FALSE` = "#7f8c8d"), name = "p < 0.05") +
  labs(x = "标准化路径系数", y = NULL) + theme_bw(base_size = 11)
ggsave(file.path(root, "output/figures/coefficients.png"), p2, width = 6.4, height = 3.2, dpi = 200)

cat("\nDone. outputs written to", file.path(root, "output"), "\n")
