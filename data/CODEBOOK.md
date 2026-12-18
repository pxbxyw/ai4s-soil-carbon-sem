# 变量字典（CODEBOOK）

原始文件：`all_data_perplot.csv`（分号 `;` 分隔，第 1 行为分组表头，实际列名在第 2 行 → R 读入 `skip = 1`）。

## 设计与标识

| 字段 | 含义 | 取值 / 备注 |
|---|---|---|
| `Sample_no` | 小区样品编号 | 如 `1L0c`、`Ca`；仅作唯一标识，跨试验不保证唯一含义 |
| `country` | 国家 | Italy / Czech Republic / Hungary / Belgium / United Kingdom |
| `experiment` | 试验点 | 7 个：BE_1, CZ_1, HU_1, HU_2, IT_1, IT_2, UK_1 |
| `treatment` | 处理名（原文 Table 1 简称） | 18 个水平，各试验不同 |
| `block` | 区组 | 如 1–4 或 a–d |
| `main_plot` | 主区标识 | 裂区设计的主区代码 |

各试验的处理构成（与分析代码中的编码一致）：

| 试验点 | 处理 | 管理维度 | `organic` | `tillage` |
|---|---|---|---|---|
| BE_1 | No organic / 15tnyearly / 45tn3-yearly / 45tnyearly | 堆肥剂量（0 / 15 / 15（年均） / 45 Mg ha⁻¹ yr⁻¹） | 0 / 1 / 1 / 2 | 0 |
| CZ_1 | Conventional / Minimum / Direct drilling / Zero | 耕作强度 | 0 | 0 / 1 / 2 / 2 |
| HU_1 | NPK / NPK+straw / NPK+FYM | 外源有机物料 | 0 / 1 / 2 | 0 |
| HU_2 | Conventional / Minimum / Shallow disk | 耕作强度 | 0 | 0 / 1 / 1 |
| IT_1 | Unfertilised / Manure L1 / Manure L2 | 农家肥剂量（含黏土/泥炭两类主区） | 0 / 1 / 2 | 0 |
| IT_2 | Residue incorp. / Residue remov. | 残茬还田 vs 移除（本次未作为主预测变量；S3 中把还田记为 `organic = 1` 做敏感性核对） | 0 | 0 |
| UK_1 | Conventional / Direct drilling | 耕作强度 | 0 | 0 / 2 |

## 响应与中介变量（本次使用）

| 变量 | 含义 | 单位 | 预处理 |
|---|---|---|---|
| `totalC` | 表土总有机碳 SOC | g C kg⁻¹ 土 | `l_SOC = scale(log(totalC))` |
| `gC_sc` | 粉黏粒（<53 µm，s&c）组分碳浓度，代表矿物结合态碳 MAOM-C | g C kg⁻¹ 组分 | `l_MAOM = scale(log(gC_sc))` |
| `MWD_corr` | 团聚体平均重量直径（砂粒校正） | µm | `l_MWD = scale(log(MWD_corr))` |
| `gC_mM` | 闭蓄微团聚体碳浓度（仅模型 D 用） | g C kg⁻¹ 组分 | `z_mM = scale(log(gC_mM))` |

## 未进入主模型的字段及原因

| 字段 | 含义 | 不用的原因 |
|---|---|---|
| `LM_percentage / M_percentage / micro_percentage / sc_percentage` 及 `*_cor` | 四个粒级的质量分数（`_cor` 为砂粒校正，和 = 100%） | 闭合组分；且 `MWD_corr` 是其加权和（与 `LM_per_cor` r = 0.98），不能互为因果 |
| `gPOM_LM / gPOM_M / gPOM_micro / gPOM_mM / gMAOM_s_c` | 各粒级 POM / MAOM 碳 | 经核对与 `gC_LM / gC_M / gC_micro / gC_mM / gC_sc` **数值完全相同**（导出时重复列），不能当作独立变量相加 |
| `totalC` 与各碳组分加权和 | — | 不严格闭合（加权和与 `totalC` 中位差 ≈ 0 但存在 ±10–40 的偏差），不能构造 `SOC = POM + MAOM` 的恒等路径 |
| `M_M`、`mM`、`S_c_M`、`mM_C` 等比例 | 微团聚体分离比例 | 定义/单位在数据说明中未逐一给出，且与质量分数闭合相关，本研究只保留 `mM` 作描述 |
| `BD_norm` | 归一化容重 | 与 SOC 强相关（r = 0.51 within-site），可能是中介也可能是混杂，留作后续研究 |

## 已知的数据质量提示

1. `IT_1` 含泥炭质主区，`totalC` 最高 155 g C kg⁻¹（其余试验多数在 10–70），是右偏与残差非正态的主要来源 → 对数变换 + 敏感性分析剔除 IT_1。
2. **`treatment` 存在尾随空格**：`"Minimum "`（CZ_1/HU_2）、`"Zero "`（CZ_1）、`"Shallow disk "`（HU_2）、`"Conventional "`（HU_2）共 4 个标签带 1 个空格；分析脚本读入后先 `trimws()`。若不去空格，CZ_1 与 HU_2 的减耕处理全部匹配失败，`tillage` 仅在 UK_1 有变异（3 常规 vs 3 免耕），`tillage → MWD` 的 P 值从 0.0007 变成 0.475。
3. `CZ_1` 同时存在 `Direct drilling` 与 `Zero` 两个免耕类处理，均编码为 `tillage = 2`；`HU_2` 的 `Minimum` 与 `Shallow disk` 均编码为 `tillage = 1`。
4. `HU_1` 的 `NPK+straw` 属于新鲜残茬而非成熟外源物料，暂按 `organic = 1`（低-中强度）处理；`IT_2` 的残茬还田未计入主编码（S3 敏感性检验中计入后结论不变：organic→MAOM 0.300, P=0.008）。
5. 所有分析在 91 个小区上进行，无缺失值（`colSums(is.na(d))` 全部为 0）。
6. 编码后的交叉表（`table(experiment, tillage)`，行=试验点，列=0/1/2）：BE_1 16/0/0、CZ_1 4/4/4、HU_1 9/0/0、HU_2 4/8/0、IT_1 18/0/0、IT_2 18/0/0、UK_1 3/0/3。
