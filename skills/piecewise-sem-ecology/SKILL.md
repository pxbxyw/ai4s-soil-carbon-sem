---
name: piecewise-sem-ecology
description: Design, fit, diagnose, compare and report piecewise structural equation models (piecewiseSEM) for hierarchical ecological data, especially soil-carbon mechanism studies. Use when the task involves a mechanistic path analysis, d-separation tests, Fisher's C, multigroup comparisons, or direct/indirect effect decomposition in R.
metadata:
  short-description: 用 piecewiseSEM 规范完成生态机制路径分析
  version: "2.1"
  updated: "2026-12-18"
  language: "zh-CN"
  requires: "R >= 4.2; piecewiseSEM >= 2.3; lme4 / glmmTMB; car; ggplot2"
---

# 生态学分段结构方程（piecewiseSEM）工作流

用本 skill 检验**事先写明**的生态学因果网络，而不是用数据去"搜索"路径。
SEM 只能回答"数据是否与这个机制相容"，不能证明因果。

## 何时用 / 何时不用

**适用**
- 有明确机制假说（先有图，后拟合）：管理 → 团聚体/微生物/养分 → 碳库。
- 多响应变量、每个响应可用不同分布/随机效应建模（分段而非整体协方差）。
- 层次数据结构：样点/小区/重复取样（site/plot/repeat）。

**不适用（改用其他方法）**
- 只想预测或筛选变量：用正则化回归/随机森林，不要用 SEM 假装做机制。
- 数据是**闭合组分**（百分比加和为 100）或响应/预测间存在**代数恒等式**（如 MWD 由各粒级质量分数直接算出、SOC = POM + MAOM）：不能把这些量互为因果路径，见"恒等式与闭合数据"。
- 没有独立重复（每个处理只有 1 个样点）：无法估计路径不确定性。
- 处理效应是唯一问题、没有中介机制：用 ANOVA/混合模型即可（简单优先）。

## 五个前置关卡（任一未过不得拟合）

| 关卡 | 必须产出 |
|---|---|
| G0 数据契约 | 分析单元、样本量、缺失机制、变量单位与量纲、变换方式；**分类标签先 `trimws()` 并打印交叉表**（`table(experiment, treatment)`、`table(experiment, 编码后变量)`） |
| G1 因果图 | 有向无环图（DAG）+ 每条路径的**方向、预期符号、文献/实验依据** |
| G2 恒等式检查 | 列出所有代数关系/闭合组分，决定如何处理（见下） |
| G3 层次结构 | 每个变量的独立重复是什么；随机效应或固定效应如何吸收样点差异 |
| G4 竞争模型 | 事先指定 1–3 个可解释的竞争结构（不是"全模型逐步删路径"） |

### 恒等式与闭合数据（本类数据最常见的错误）

- **质量分数闭合**：LM% + M% + micro% + s&c% = 100，不能同时作为彼此的因果变量；选一个或做对数比（ilr）变换。
- **派生指标**：MWD（平均重量直径）是各粒级质量分数的线性组合，与 LM% 几乎完全相关（本例 r = 0.98）。二者只能取其一作为节点，不能写成 MWD → LM%。
- **收支恒等**：若 SOC = POM + MAOM 由构造决定，则分别对 POM、MAOM 建方程，SOC 在模型外合成；或对 SOC 与 MAOM 占比建模。不要把三者互为因果。
- **浓度 vs 储量**：报告清楚是 g C kg⁻¹ 组分、g C kg⁻¹ 土还是 Mg C ha⁻¹；不同土层/容重需等质量校正。

## 工作流（10 步）

1. **数据审计**：单位、极值、缺失、分布形状（偏态→log）、离群点、共线性（VIF）、有效样本量；
   **分类标签 `trimws()` 去空格并交叉核对编码后的分布**——尾随空格会让字符串匹配静默失败，且 `table()` 目视不易发现。
2. **写假设表**（拟合前）：`预测变量 | 响应 | 机制 | 证据 | 预期符号 | 变换 | 模型族`。
   没有理论依据的路径删掉。
3. **逐个拟合分量模型**：`lm()` / `glm()` / `lmer()` / `glmmTMB()` / `gam()`；
   先做残差诊断（正态/异方差/杠杆/共线性），**分量模型不过关就不要组装 SEM**。
4. **组装**：`psem(m1, m2, ..., data = dat)`；`x %~~% y` 仅用于有共同驱动因子的相关误差；
   `y ~ 1` 仅用于有实质依据的遗漏路径声明。
5. **整体拟合与 d-分离**：`summary(model)` 给出有向分离检验、Fisher's C、AIC、路径系数、R²。
   Fisher's C 的 P 大只说明"数据与这些独立性声明不相悖"，不等于模型被证实；
   P 小要去看 `dTable` 哪条声明失败，问"漏掉的路径在生态学上合理吗"，**不能为了 P 值乱加路径**。
6. **分类预测变量**：系数是组间均值差而非斜率；必须报告整体检验，并用 emmeans 给边际均值。
7. **竞争模型比较**：用**同一数据、同一 AIC 类型**（`AIC_psem(..., AIC.type = "loglik")`）；
   AIC 只作参考，最终依据 = 理论 + 简约 + d-分离 + 效应量 + 分量诊断。
8. **效应分解**：直接/间接/总效应用 `semEff` 或自写重抽样；
   **重抽样单元 = 独立重复单元**（按样点/试验分层抽样，不是对行随便 bootstrap）；
   间接效应必须给区间，不能只看系数乘积的点估计。
9. **稳健性**：(a) 剔除极端样点/试验点重拟合；(b) 随机效应 vs 固定效应互换；(c) 变换敏感（log vs 原尺度）；(d) 报告哪些结论变了。
10. **交付包**：见下方"交付物清单"。

## 标准 R 骨架

```r
library(piecewiseSEM); library(lme4)

# 变换后再标准化（先 log 再 scale，保证系数可比且不改变分布形状）
z <- function(x) as.numeric(scale(x))
dat$l_SOC  <- z(log(dat$soc))
dat$l_MAOM <- z(log(dat$maom))

m <- psem(
  lm(l_MWD  ~ organic + tillage + site, data = dat),
  lm(l_MAOM ~ organic + tillage + site, data = dat),
  lm(l_SOC  ~ l_MAOM + site,          data = dat),
  data = dat
)

s <- summary(m)
s$Cstat            # Fisher's C, df, P (list)
s$dTable           # 每条独立性声明: Independ.Claim, Crit.Value, P.Value
s$coefficients     # 注意：列是字符型，比较前需 as.numeric()
s$R2
AIC_psem(m, AIC.type = "loglik")
```

**读 `summary()` 的要点**
- `dTable` 的 `P.Value < 0.05` = 该独立性声明被拒绝 → 模型与数据不相容，优先检查这一条。
- `"Categorical or non-linear variables detected"` 是提示不是报错；含因子时系数是均值差。
- 2.3.x 的 `s$coefficients$Estimate` 混有 `"-"` 字符，做数值运算前先 `suppressWarnings(as.numeric())`。
- `lmer()` 进入 `psem` 可能给出 `negative Chi-squared` 警告；随机效应层级少（<5–7 组）时优先用固定效应吸收样点。

## 交付物清单（写进仓库，便于复现与评分）

```
skills/<skill-name>/SKILL.md          # 本文件：目标、输入规范、步骤、质检、输出
skills/<skill-name>/references/       # 详细决策清单与案例
data/<raw>.csv  data/CODEBOOK.md      # 原始数据（注明 DOI/许可）+ 变量字典（单位、来源、变换）
analysis/run_analysis.R               # 一键复现脚本：读数据→建变量→拟合→诊断→导出
output/                               # results.json, coefficients.csv, dsep.csv,
                                      # model_comparison.csv, bootstrap_effects.csv,
                                      # sensitivity.csv, residual_shapiro.csv, figures/
docs/                                 # GitHub Pages 报告（自包含，不依赖外网 CDN）
WORKFLOW_LOG.md                       # 调用记录：提示词、决策、被否决的方案
```

**报告最小内容**：软件与包版本；DAG 与依据；每条路径系数（标准化 + 原始）与区间；R²；
Fisher's C 与 d-分离表；竞争模型比较；直接/间接/总效应（含区间）；稳健性；局限（观测设计、外推边界、未能测到的机制）。

## 常见坑（按发生频率）

1. 恒等式当因果（MWD↔粒级%、SOC↔POM+MAOM）——先查 G2。
2. 伪重复：同一小区多次取样被当独立样本；用 `(1 | site/plot)` 或固定效应吸收。
3. 偏态响应不做变换，残差正态性检验不过（本例 SOC 原始 Shapiro W=0.709, P≈4×10⁻¹²；取 log 后峰度 8.3→3.6，但 SOC 方程仍 W=0.853, P≈5×10⁻⁸ → 报告变换前后的 W/P，用 bootstrap 区间交叉核对并列为局限，不能写"取 log 后已正态"）。
4. 分类标签带尾随空格导致处理匹配静默失败（本例 `"Minimum "`、`"Zero "`、`"Shallow disk "`、`"Conventional "`：`tillage` 只剩 1 个试验点有变异，效应被完全掩盖）——`trimws()` + 交叉表核对。
5. 为让 P 值变好看而加/删路径，且把探索性修改说成先验假设。
6. 用 AIC 跨不同样本/不同变量集比较（含不同响应方程集合的 psem 也不能直接比 AIC）。
7. bootstrap 直接对全表按行抽样，忽略分层，区间偏窄。
8. 把标准化系数当效应大小来比不同机制，忽略量纲与变换差异。

## 参考文件（按需读取）

- `references/workflow.md`：完整决策清单、诊断、分组比较、报告模板、权威来源。
- `references/soil-carbon-example.md`：土壤团聚体—碳组分案例（Panagea et al. 2022 欧洲长期试验数据），含真实路径结构、恒等式陷阱、代码与经验结论。

## 权威来源

- piecewiseSEM 官方文档（2.3.2，2026-12-03）：<https://jslefche.github.io/piecewiseSEM/>
- Lefcheck 2016, *Methods in Ecology and Evolution*：<https://doi.org/10.1111/2041-210X.12512>
- `summary.psem()` 参考：<https://github.com/jslefche/piecewiseSEM/blob/048a9652aa8d7747377a79144385b1ee7951c16a/docs/reference/summary.psem.html>
- Lefcheck SEM 教材：<https://jslefche.github.io/sem_book/>
- `semEff`：<https://cran.r-project.org/web/packages/semEff/index.html>
- Shipley 2009 检验：<https://doi.org/10.1111/j.1469-7998.2009.00573.x>
