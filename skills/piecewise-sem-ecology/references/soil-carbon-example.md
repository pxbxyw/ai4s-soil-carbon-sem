# Soil-carbon example: rubber monoculture versus medicinal-plant mixed forest

Use this example only as a starting hypothesis. Replace every path with evidence from the study system and confirm the direction before fitting.

## Proposed mechanism

```text
forest system and management
    -> litter and root carbon input
    -> microbial biomass and necromass
    -> aggregate stability and mineral protection
    -> particulate and mineral-associated carbon
    -> total soil organic carbon stock and stability
```

The key distinction is whether the mixed system mainly increases plant-derived particulate carbon, microbial processing toward mineral-associated carbon, physical protection, or reduces carbon loss through erosion and leaching.

## Hypothesis table

| Predictor | Response | Mechanism | Minimum evidence |
|---|---|---|---|
| Forest system | Litter/root carbon input | Greater or higher-quality substrate supply | Litter mass/chemistry, fine roots |
| Carbon input | Microbial biomass | More substrate supports microbial growth | MBC, growth or carbon-use efficiency |
| Microbial biomass/community | Microbial necromass | Microbial products become stable organic matter | Amino sugars or validated biomarkers |
| Forest system/input | Aggregate stability | Roots and fungal networks bind aggregates | MWD, aggregate-size distribution |
| Aggregate stability | Particulate carbon | Physical occlusion slows decomposition | Aggregate-associated POC |
| Necromass + clay + Fe/Al oxides | Mineral-associated carbon | Organo-mineral stabilization | MAOC, clay, Fe/Al oxides |
| Forest system/management | Soil environment and losses | Shade, moisture, erosion, and disturbance change | Soil climate, slope, cover, erosion proxies |
| POC + MAOC | SOC stock | Different fractions jointly determine storage and stability | ESM-corrected stocks |

## Variable preparation

- Use equivalent soil mass (ESM) stocks rather than fixed-depth stocks when bulk density differs.
- Express POC and MAOC as stocks and, when appropriate, MAOC share of SOC.
- Keep POC and MAOC definitions and fractionation recovery consistent.
- Express litter and root inputs on an area-time basis.
- Use clay plus silt, Fe/Al oxides, pH, and parent material where mineral protection is hypothesized.
- Keep site, plot, subplot, depth, and repeated sampling identifiers.
- Standardize continuous variables only after checking distribution and retaining raw scales for interpretation.

## Avoid two common model errors

### Exact accounting identities

If `SOC stock = POC stock + MAOC stock` by construction, do not fit all three as ordinary causal responses and predictors. Either:

- model POC and MAOC separately and calculate total SOC outside the SEM; or
- model total SOC and MAOC share, then report POC separately, provided the quantities are not algebraically redundant.

### Pseudoreplication

A subplot is not independent merely because it has a unique ID. If treatment is assigned at stand level, use a random effect such as `(1 | site/plot)` rather than treating cores or subplots as independent treatment replicates.

## Illustrative R template

This is a structural sketch, not a ready-to-run analysis. Model families, transformations, random slopes, and spatial correlation must match the data.

```r
library(piecewiseSEM)
library(glmmTMB)

sem_mechanism <- psem(
  glmmTMB(
    c_input ~ forest_type + stand_age + (1 | site/plot),
    family = gaussian(), data = dat
  ),
  glmmTMB(
    mbc ~ c_input + soil_ph + (1 | site/plot),
    family = gaussian(), data = dat
  ),
  glmmTMB(
    necromass ~ mbc + clay + (1 | site/plot),
    family = gaussian(), data = dat
  ),
  glmmTMB(
    mwd ~ c_input + clay + fe_al + (1 | site/plot),
    family = gaussian(), data = dat
  ),
  glmmTMB(
    poc_stock ~ c_input + mwd + (1 | site/plot),
    family = gaussian(), data = dat
  ),
  glmmTMB(
    maoc_share ~ necromass + mwd + fe_al + clay + (1 | site/plot),
    family = gaussian(), data = dat
  ),
  data = dat
)

summary(sem_mechanism)
```

## Comparing forest systems

Choose the formulation from the hypothesis:

- If forest type changes only carbon input or another upstream driver, include `forest_type` in those equations and keep downstream slopes shared.
- If the whole mechanism is expected to differ, build a common-path base SEM and use `multigroup(..., group = "forest_type")`.
- If forest type is a binary treatment and sample size per group is limited, favor a single model with focused interactions or group-specific equations only where pre-specified.

Example moderation check:

```r
base_model <- psem(
  glmmTMB(c_input ~ 1 + stand_age + (1 | site/plot),
          family = gaussian(), data = dat),
  glmmTMB(mbc ~ c_input + soil_ph + (1 | site/plot),
          family = gaussian(), data = dat),
  glmmTMB(maoc_share ~ mbc + mwd + fe_al + clay +
            (1 | site/plot),
          family = gaussian(), data = dat),
  data = dat
)

multigroup(base_model, group = "forest_type")
```

Do not automatically include all measured mediators. Add soil temperature, erosion, root traits, or enzyme activities only when they represent explicit competing hypotheses.

## Interpretation targets

Report whether the data support:

- an input-driven pathway through litter and roots;
- a microbial pathway through biomass, community composition, efficiency, or necromass;
- a physical pathway through aggregate formation and stability;
- a mineral pathway through clay and Fe/Al oxides;
- a loss pathway through erosion, leaching, or respiration;
- path differences between forest systems.

Demonstrating different total SOC stocks is not sufficient evidence of different mechanisms. Compare the strength and uncertainty of the proposed mediating paths rather than relying only on global model fit.

## Required caveats

- A space-for-time design does not establish long-term change by itself.
- Observational SEM results support but do not prove mechanistic causation.
- Natural carbon-13 abundance usually cannot separate rubber and most C3 medicinal plants; use labelling or source-specific biomarkers when source partitioning is required.
- Network co-occurrence is an association, not confirmed microbial interaction.
- Report soil depth, parent material, stand age, and management because they can create alternative explanations.

---

## Worked case (v2 实测): Panagea et al. 2022 欧洲长期试验土壤团聚体—碳组分

本案例已用本 skill 完整跑通（R 4.6.2 + piecewiseSEM 2.3.2），可作为同一类数据的模板。

### 数据与变量

- 数据：Zenodo `10.5281/zenodo.7126484`（CC BY 4.0），`all_data_perplot.csv`（分号分隔、**第一行是分组表头，读入需 `skip = 1`**）。
- 91 个小区 × 7 个长期试验点（BE_1, CZ_1, HU_1, HU_2, IT_1, IT_2, UK_1）× 5 国；0–15 cm 表土；原文：Panagea et al. 2022, SOIL 8:621–644。
- 关键变量：`MWD_corr`（团聚体平均重量直径，砂粒校正）；`LM/M/micro/s&c` 粒级质量分数（`*_per_cor`，四者加和为 100）；`totalC`（表土 SOC，g C kg⁻¹）；`gC_sc`（粉黏粒组分碳浓度，代表矿物结合态 MAOM）；`gC_mM`（闭蓄微团聚体碳）；`mM`（闭蓄微团聚体质量比例）。

### 三处必须先处理的陷阱

1. `MWD_corr` 是四个粒级质量分数的加权和，与 `LM_per_cor` 的 r = 0.98 → **不能写 MWD → LM% 的路径**，只能选一个当节点。
2. 粒级质量分数是闭合组分（和 = 100%）→ 不要把四个分数同时作为解释变量；用一个分数或对数比。
3. `gPOM_LM/gPOM_M/gPOM_micro/gPOM_mM/gMAOM_s_c` 与 `gC_*` 若干列**数值完全相同**（导出时重复列），且 `totalC` 与各组分的加权和并不严格闭合 → 不要构造 SOC = POM + MAOM 的恒等路径。
4. **分类标签尾随空格（编码陷阱）**：`"Minimum "`、`"Zero "`、`"Shallow disk "`、`"Conventional "` 带空格，`trimws()` 前逐字匹配全部落空，`tillage` 只剩 UK_1 的 6 个小区有变异（P=0.475）；修正后 P=0.0007。读入后必须先 `trimws()` 并 `table(experiment, tillage)` 核对。

### 管理变量编码（按原文 Table 1 语义）

| 变量 | 取值 | 映射 |
|---|---|---|
| `organic` | 0 / 1 / 2 | 0 = 无外源有机物料（NPK、未施肥、不施堆肥）；1 = 中等（BE 15 t/yr 与 45 t/3yr、HU_1 秸秆、IT_1 Manure L1）；2 = 高（BE 45 t/yr、HU_1 FYM、IT_1 Manure L2） |
| `tillage` | 0 / 1 / 2 | 0 = 常规翻耕或未涉及；1 = 减耕（CZ Minimum、HU_2 Minimum/Shallow disk）；2 = 免耕（CZ Direct drilling/Zero、UK Direct drilling） |
| `exp` | 7 水平因子 | **固定效应**，吸收样点基线差异（7 组做随机效应不稳，`lmer` 会报 negative Chi-squared） |

### 预先指定的四个竞争模型（log + z 标准化）

| 模型 | 方程 | Fisher's C | P | d-分离失败 | R²_SOC | 判定 |
|---|---|---|---|---|---|---|
| A 团聚体通路 | MWD → mM_C → SOC | 21.30 | 0.006 | 1（`SOC ~ organic` P=0.0025） | 0.49 | 失败 |
| B 矿物结合通路 | MAOM → SOC（仅 1 条中介） | 3.85 | 0.427 | 0 | 0.71 | 通过（最简约） |
| **C 双通路（主模型）** | organic/tillage → MWD；organic/tillage → MAOM；MAOM → SOC | 13.47 | 0.097 | 0 | 0.71 | **边缘通过** |
| D 全变量 | C + mM_C → SOC 与 MWD → mM_C | 17.79 | 0.122 | 0 | 0.74 | 通过但更复杂 |

主模型结果（n = 91，z 标准化，样点固定效应）：
`organic → MWD β=0.277 (P=0.0014)`；`tillage → MWD β=0.300 (P=0.0007)`；
`organic → MAOM β=0.203 (P=0.025)`；`tillage → MAOM β=0.161 (P=0.080)`；
`MAOM → SOC β=0.851 (P<0.001)`。
d-分离：`SOC~organic` P=0.167、`SOC~tillage` P=0.874、`MAOM~MWD` P=0.155、`SOC~MWD` P=0.0525。
分层 bootstrap（2000 次，按试验点分层抽小区）：间接效应 `organic → MAOM → SOC = 0.238 [0.009, 0.499]，P = 0.043`。
稳健性：S1 剔除 IT_1（高碳泥炭点，n=73）→ Fisher's C 9.74 (P=0.283)，`a=0.138`、`b=0.783`，
bootstrap 间接效应 0.113 [0.008, 0.243]；S2 随机截距模型 `a=0.276`、`b=0.829`；
S3 把 IT_2 残茬还田记为 organic=1 → C=15.13 (P=0.057)，organic→MWD 0.376、tillage→MWD 0.499、
organic→MAOM 0.300 (P=0.008)、tillage→MAOM 0.268 (P=0.077)、MAOM→SOC 0.851。
残差诊断：`l_MWD` W=0.988 (P=0.58)；`l_MAOM` W=0.966 (P=0.018)；`l_SOC` W=0.853 (P=4.75e-8)；
原尺度 SOC 方程 W=0.709 (P=3.95e-12)、偏度 2.41、峰度 8.34 → 取 log 后峰度 3.55，但正态性仍未完全满足。

### 结论怎么读

- **支持**：外源有机物料与减耕/免耕都提高团聚体稳定性；外源有机物料显著提高 MAOM-C，减耕方向一致但为边缘证据；
  SOC 的组间差异主要由 MAOM-C 浓度承载（R² = 0.71）。
- **不支持**：团聚体稳定性（MWD）本身没有独立的增碳通路——`MAOM ~ MWD`（P=0.155）与 `SOC ~ MWD`（P=0.053 边缘）
  均未被 d-分离拒绝，`SOC ~ organic`、`SOC ~ tillage` 的残余直接效应也不显著（0.167 / 0.874）。
  不能表述为"团聚体越多碳越多"。
- **与原文关系**：修正编码后 `tillage → MWD` 显著，与原文分试验 ANOVA（减耕提高 MWD）一致；
  但原文未做结构方程，没有检验"团聚体通路是否独立承载 SOC"；本模型显示 SOC 差异几乎全部经 MAOM-C 通道，
  与原文"总 SOC 不取决于大团聚体数量"的判断相容。模型 C 的 Fisher's C 只是边缘通过（P=0.097），
  报告需写出，并注明更简约的 B 拟合更好（P=0.427）但无法检验团聚体通路。