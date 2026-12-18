# Piecewise SEM workflow and references

Use this reference for model specification, fitting, diagnosis, comparison, effect decomposition, and reporting.

## 1. Analysis contract

Write these items before fitting:

| Element | Required record |
|---|---|
| Question | The mechanism or competing mechanisms being tested |
| Unit of replication | Plot, site, individual, chamber, or repeated observation |
| DAG | Directed acyclic graph with all proposed paths |
| Path evidence | Theory, experiment, or prior study supporting direction and sign |
| Response models | Distribution, link, random effects, correlation structure |
| Transformations | Every variable transformation and its scale |
| Missing data | Deletion or imputation method and sensitivity analysis |
| Candidate models | Competing, pre-specified structures rather than a saturated search |

If the user has only a variable list, first propose a defensible DAG and identify measurements that cannot support the requested causal claim.

## 2. Data and model diagnostics

Check each component model before assembling the SEM:

- independent-unit and pseudoreplication structure;
- response distribution and zero inflation;
- residual distribution, heterogeneity, outliers, and influential observations;
- collinearity among predictors;
- random-effect singularity and whether the design supports random slopes;
- temporal, spatial, phylogenetic, or repeated-measures dependence;
- sample size relative to model complexity, considering clustering rather than raw row count.

`DHARMa` simulated residuals are useful for many generalized and mixed models. Use model-specific diagnostics when the fitted class is not supported.

## 3. Assembling a model

Current package syntax uses fitted model objects:

```r
model <- psem(
  lm(response1 ~ driver, data = dat),
  glmmTMB(response2 ~ driver + response1 + (1 | site/plot),
          family = gaussian(), data = dat),
  data = dat
)
```

Supported classes depend on package and dependency versions. The 2.3.2 documentation lists linear, generalized linear, mixed, generalized least-squares, spatial simultaneous autoregressive, GAM, and phylogenetic least-squares model classes.

Use an explicit omitted-path claim only when needed:

```r
model <- update(model, response4 ~ 1)
```

Use correlated errors only for a justified shared driver or sampling context:

```r
model <- update(model, response2 %~~% response3)
```

## 4. Output to inspect

`summary(model)` returns:

- tests of directed separation;
- Fisher's C statistic and its test;
- information criterion;
- standardized coefficients and tests;
- individual model R-squared values.

Use:

```r
summary(model)
coefs(model, standardize = "scale")
rsquared(model)
basisSet(model)
dSep(model)
fisherC(dSep(model))
AIC_psem(model, AIC.type = "loglik")
```

Important interpretation:

- Fisher's C asks whether the set of implied conditional independencies is collectively compatible with the data.
- A large P value is not confirmation of the full causal theory; omitted confounding, measurement error, and incorrect direction can remain.
- A small P value identifies incompatibility and warrants inspection of `dTable`, not automatic path addition.
- Local fits and global d-separation fit must both be acceptable.

## 5. Non-Gaussian claims and categorical predictors

For GLM independence claims, the test can depend on which variable is treated as response. If this occurs:

- pre-specify `direction` from the causal hypothesis; or
- use `conserve = TRUE` to return the least favorable P value.

For categorical predictors, coefficients are model-estimated means rather than simple slope contrasts. Report the omnibus test and the relevant estimated marginal means or contrasts.

## 6. Model comparison

Use the same information criterion for every candidate model:

```r
AIC_psem(model_a, AIC.type = "loglik")
AIC_psem(model_b, AIC.type = "loglik")
```

Alternatively, use `AIC.type = "dsep"` consistently when comparing d-separation-based path models. Report AIC, AICc, degrees of freedom, and sample size.

Comparison sequence:

1. eliminate models that violate component assumptions or have unstable estimates;
2. retain theoretically credible models;
3. compare information criteria and d-separation diagnostics;
4. check whether the preferred model is supported by effect sizes and independent or cross-validated data;
5. label any post hoc path changes as exploratory.

## 7. Group differences

If the hypothesis is that entire path relationships differ:

```r
multi <- multigroup(model, group = "forest_type")
multi
```

Interpret:

- model-wide interaction tests for each path;
- group-specific coefficients;
- paths marked as constrained to the common model;
- sample size and precision within each group.

Do not use multigroup analysis merely because groups exist. If the treatment changes one upstream variable while downstream relationships are assumed common, representing the group as an exogenous predictor in selected equations is often more appropriate.

## 8. Direct, indirect, and total effects

An indirect effect is the sum of products of coefficients along all directed paths from a source to a target. Its interval must account for uncertainty in every coefficient on each path.

For stable, package-independent reporting:

- use `semEff` for direct, indirect, total, and mediator effects with bootstrap intervals;
- or implement a pre-specified resampling procedure and report the resampling unit;
- bootstrap plots or sites, not individual rows, when repeated observations share plot effects;
- report the number of resamples, interval type, and handling of clustering.

For interactions or non-linear terms, report conditional or marginal effects over relevant predictor values. Do not present a single indirect coefficient when the effect changes across the interaction or smooth.

## 9. Minimum reporting table

Report:

- package and R versions;
- hypothesized DAG and path rationale;
- equation for every response;
- sample size and unit of replication;
- random and correlation structures;
- missing-data treatment;
- transformations and link functions;
- component-model diagnostics;
- d-separation claims and Fisher's C;
- AIC/AICc and candidate-model definitions;
- standardized and, when useful, raw coefficients with uncertainty;
- component marginal and conditional R-squared values where applicable;
- direct, indirect, and total effects with intervals;
- group-specific coefficients or interaction tests;
- sensitivity analyses and limitations of causal inference.

## 10. Authoritative sources

- Official package site, version 2.3.2, updated 2026-12-03: <https://jslefche.github.io/piecewiseSEM/>
- Official `summary.psem` reference: <https://github.com/jslefche/piecewiseSEM/blob/048a9652aa8d7747377a79144385b1ee7951c16a/docs/reference/summary.psem.html>
- Official `dSep()` reference: <https://github.com/jslefche/piecewiseSEM/blob/048a9652aa8d7747377a79144385b1ee7951c16a/docs/reference/dSep.html>
- Official `basisSet()` reference: <https://github.com/jslefche/piecewiseSEM/blob/048a9652aa8d7747377a79144385b1ee7951c16a/docs/reference/basisSet.html>
- Official `multigroup()` reference: <https://github.com/jslefche/piecewiseSEM/blob/048a9652aa8d7747377a79144385b1ee7951c16a/docs/reference/multigroup.html>
- Official `AIC_psem()` reference: <https://github.com/jslefche/piecewiseSEM/blob/048a9652aa8d7747377a79144385b1ee7951c16a/docs/reference/AIC_psem.html>
- Lefcheck SEM book: <https://jslefche.github.io/sem_book/>
- Local-estimation chapter: <https://jslefche.github.io/sem_book/local-estimation.html>
- Lefcheck 2016, Methods in Ecology and Evolution: <https://doi.org/10.1111/2041-210X.12512>
- Gaytán 2026, Oikos, pitfalls and best practices: <https://doi.org/10.1002/oik.12373>
- `semEff` effect decomposition: <https://cran.r-project.org/web/packages/semEff/index.html>

---

## 11. v2 增补：已跑通的排错顺序（中文）

遇到拟合/解读问题时按此顺序排查，不要跳步：

0. **先查分类标签与编码交叉表**（v2.1 新增，来自真实翻车）：读入后立刻
   `dat$treatment <- trimws(dat$treatment)` 等，再 `table(dat$experiment, dat$treatment)` 和
   `table(dat$experiment, dat$tillage)`。本次 `"Minimum "`/`"Zero "`/`"Shallow disk "`/`"Conventional "`
   带尾随空格，匹配静默失败，`tillage` 只剩 UK_1 的 6 个小区有变异，`tillage→MWD` 从 P=0.0007 变成 P=0.475，
   并与原文结论矛盾。**凡是"某处理在多数试验点无变异"或"与原文矛盾"，先怀疑编码，不要先解释生态学。**
1. **先看每条分量方程**：`summary(lm(...))` 的残差图与 Shapiro；偏态响应先 `log()`，再 `scale()`；
   报告变换前后的 W 与 P（本次原尺度 P≈4×10⁻¹² → log 后 SOC 方程 P≈5×10⁻⁸，仍偏离 → 以 bootstrap 交叉核对）。
2. **再看 d-分离表**（`s$dTable`）：哪一条 P < 0.05，就回到因果图问"这条被假设为不存在的路径，生态学上有没有可能？"。
   例：`l_SOC ~ l_MWD` 显著（P = 0.05 边缘）说明"团聚体稳定性只通过 MAOM 影响 SOC"不成立，应要么加路径、要么承认模型不成立。
3. **三种典型失败的处理**：
   - 某外生变量对末端响应仍有残余效应 → 该变量对 SOC 可能有直接路径，模型应加入或改为竞争模型；
   - 某个"中介→响应"为负且显著 → 先查是否存在恒等式/闭合数据（见 SKILL.md G2），再查共线性；
   - 所有路径都不显著且 Fisher's C 完美 → 不是"模型成立"，是数据没有信息量（样本少、变异小）。
4. **随机效应层级太少（< 5–7 组）**：`lmer` 方差估计不稳，会出 `negative Chi-squared`。改用固定效应 `exp` 吸收样点差异，并在方法里写明这是"控制样点基线"而非随机抽样。
5. **固定效应吃掉处理变异**：若处理只在样点内变化（本例如此），固定效应 + 处理项可以共存；若处理与样点完全混淆，则无法区分二者，必须在设计层面说明。
6. **效应分解**：`semEff(psem_obj)` 对复杂 psem 常报 `model fit(s) failed`；
   此时自写**分层 bootstrap**：按 `experiment` 分层有放回抽小区，重拟合两条方程，取系数乘积的 2.5%/97.5% 分位数。
   报告：`a`、`b`、`a×b`（含区间与双侧 P），并说明重抽样单元与次数。
7. **敏感性分析必做三项**：剔除高杠杆试验点；随机截距 vs 固定效应；管理变量编码的替代口径
   （如把残茬还田计为有机输入）。结论若变（如本例剔除 IT_1 后 `a` 从 0.277 降到 0.138、间接效应 0.238→0.113），必须在报告里如实写出。

### 报告数字模板（示例，来自 2026 冬季课程项目，编码修正后）

```
主模型（log 尺度，z 标准化，样点固定效应，n = 91）
  l_MWD  ~ organic(β=0.277, P=0.0014) + tillage(0.300, P=0.0007)   R²=0.65
  l_MAOM ~ organic(β=0.203, P=0.025)  + tillage(0.161, P=0.080)    R²=0.64
  l_SOC  ~ l_MAOM(β=0.851, P<0.001)                                 R²=0.71
  Fisher's C = 13.47, df = 8, P = 0.097（边缘通过）; d-分离 4 条全部 P > 0.05
  间接效应 organic→MAOM→SOC = 0.238 [0.009, 0.499]，P = 0.043（2000 次分层 bootstrap）
  注：bootstrap 区间对 tillage→MAOM 与模型 P=0.080 不一致，tillage 路径以模型推断为准
```