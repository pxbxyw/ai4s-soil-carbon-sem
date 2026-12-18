# 工作流调用记录（WORKFLOW_LOG）

记录本次作业里「自建 SKILL → 按 SKILL 执行 → 得到结果」的完整过程、判断依据与被否决的方案。
这样做的目的：让分析过程**可追溯**（作业评分维度之一），也方便别人复用同一工作流。

## 0. 输入材料

| 材料 | 来源 | 用途 |
|---|---|---|
| 课堂 Codex 备份包 `codex-skill-and-chats-updated-20261214.zip` | 用户课堂使用 | 提供 v1 `piecewise-sem-ecology` skill（SKILL.md + references + openai.yaml） |
| 第三次作业说明 `week-03-ai4s-project` | 课程仓库 | 明确要求：自建 SKILL、调用 SKILL、真实数据、Pages |
| 课程提交站 | `d2rs-2026autumn.github.io/members` | 提交格式（repository 类型：仓库名、仓库链接、Pages 链接、20–2000 字说明） |

## 1. 环境

- 本机没有 R；从 CRAN 下载 R 4.6.2 安装到 `D:\R\R-4.6.2`，包库 `D:\R\lib`。
- 安装 `piecewiseSEM 2.3.2`、`lme4`、`glmmTMB`、`DHARMa`、`car`、`ggplot2`、`jsonlite`、`readxl`（均为 CRAN 二进制）。
- 踩坑：R 在 C locale 下读带 BOM 的脚本报 `unexpected invalid token`；解决 = 脚本保存为 UTF-8 无 BOM。
- 踩坑：源码里的中文经 R 输出到 JSON 变乱码；解决 = R 输出标签统一改英文，中文由网页端映射。

## 2. SKILL 优化（v1 → v2 → v2.1）

v1 的长处：原则严谨（先图后拟合、不按 P 值加路径、注意恒等式与伪重复、bootstrap 单元）。
v2 的改动：

1. 新增「何时用 / 何时不用」——避免把 SEM 当预测工具或处理闭合数据。
2. 新增「五个前置关卡 G0–G4」表，要求在拟合前产出可检查的中间物。
3. 把「恒等式与闭合数据」从案例附录提到主文件（本次实测证明这是最容易翻车的地方）。
4. 明确「竞争模型必须事先指定」，并写出 AIC 的可比条件（同数据、同 AIC 类型）。
5. 补充 `summary(psem)` 的实用坑：`s$coefficients$Estimate` 含 `"-"` 字符需转数值；`s$Cstat` 是 list；
   `lmer` 层级少时报 negative Chi-squared。
6. 增加「10 步交付物清单」与报告最小内容，直接对应课程评分维度。
7. 案例文件追加本次实测记录（数据、编码、模型比较、系数、bootstrap 区间、稳健性、与原文核对）。
8. **实测后再次修订**：G0 关卡新增「分类标签清洗」——`table()` 目视看着干净，但 `Minimum `、`Zero ` 等标签有尾随空格，
   字符串匹配会静默失败（本次导致 `tillage` 只剩 1 个试验点有变异，结论方向都被改写）；要求先 `trimws()`、
   打印 `table(experiment, treatment)` 与各编码的 `table(experiment, tillage)` 交叉核对。
   同时把「残差正态性必须报告变换前后的 W/P，不通过时以 bootstrap 交叉核对」写入诊断节。

## 3. 找数据：筛选标准与被否决的候选

筛选标准：① 公开可下载、许可允许再利用；② 有真实实验设计（独立重复、处理对比）；③ 变量能支撑机制链（管理→团聚体→碳组分→SOC）；④ 规模适合课程（几十到几百行）。

| 候选 | 结论 |
|---|---|
| 用户本人「海南橡胶—南药混合林」数据 | 不公开、不在手边；无法作为可复现的公开仓库内容 → 只作为 skill 案例背景 |
| Zenodo 23360290（北方泥炭林不同采伐方式剖面碳） | 变量合适但为剖面、样本结构复杂，时间不够重建 |
| Zenodo 18483025（加拿大北方森林蚯蚓入侵土壤团聚体） | 分组少、变量偏化学表征 |
| **Zenodo 7126484（Panagea et al. 2022，欧洲 7 长期试验）** | **采用**：7 点 91 小区、变量完整（MWD、粒级、POM/MAOM、SOC）、CC BY 4.0、有配套论文可核对 |

## 4. 数据审计（按 SKILL G0–G2）

| 发现 | 处理 |
|---|---|
| CSV 第 1 行是分组表头 | `read.csv(skip = 1)` |
| **`treatment` 部分标签带尾随空格**（`"Minimum "`、`"Zero "`、`"Shallow disk "`、`"Conventional "`） | `trimws()` 后再编码。未处理时 CZ_1、HU_2 的减耕处理全部匹配失败，`tillage` 只剩 UK_1 的 6 个小区有变异（3 常规 vs 3 免耕），导致 `tillage → MWD` 被严重低估（P=0.475）；修正后 P=0.0007。这是本次实测抓到的最大坑，已写入 skill 的 G0 关卡与排错清单 |
| `MWD_corr` 与 `LM_per_cor` r = 0.98（MWD 为粒级加权和） | 不建 MWD ↔ 粒级% 的路径 |
| 粒级质量分数加和恒为 100% | 不把多个分数放进同一方程 |
| `gPOM_*` 与 `gC_*` 数值完全一致（5 列） | 不把 POM、MAOM 当独立组分相加 |
| `totalC` 与组分加权和不闭合 | 不做 SOC = POM + MAOM 的恒等式路径 |
| `totalC` 右偏（9.2–155，中位 19.9，偏度 2.41），残差非正态 | `log()` 后 `scale()`（偏度 1.15、峰度 8.3→3.6）；残差正态性仍不完全满足，用 bootstrap 区间交叉核对 |
| 只有 7 个试验点 | 试验点作**固定效应**（随机效应仅 7 组不稳，见敏感性 S2） |
| `IT_2` 的 `Residue incorp./Residue remov.` 属残茬管理，未纳入 `organic` 主编码 | 主分析保持 `organic = 0`，另做 S3 把 `Residue incorp.` 记为 `organic = 1` 核对结论 |

## 5. 假设表与预先指定的竞争模型

假设（方向来自原文 Introduction/Discussion 的团聚体层级理论）：

| # | 路径 | 预期符号 | 依据 |
|---|---|---|---|
| H1 | organic → MWD | + | 有机物促进团聚体形成（原文 §4） |
| H2 | tillage（减少扰动）→ MWD | + | 免耕/减耕减少大团聚体破坏 |
| H3 | organic → MAOM-C | + | 成熟有机物料提高各组分 OC |
| H4 | tillage → MAOM-C | + | 少耕保护闭蓄碳 |
| H5 | MAOM-C → SOC | + | 矿物结合是 SOC 主要稳定形态 |
| H6 | MWD → SOC（经闭蓄微团聚体碳） | + | 团聚体保护通路（待检验） |

竞争模型：A 团聚体通路 / B 矿物结合通路 / **C 双通路** / D 全变量（见 README 表）。
执行顺序：先拟合 4 个模型 → `summary()` 看 d-分离与 Fisher's C → 只保留通过者；
**未做的事**：没有因为某条路径显著就临时加路径；D 比 C 多两个方程但 R² 只从 0.71 升到 0.74，按简约原则不选。

## 6. 被否决的尝试

| 尝试 | 结果 | 否决原因 |
|---|---|---|
| **未 `trimws(treatment)` 就编码** | `tillage` 仅在 UK_1（6 小区）有变异；`tillage→MWD` P=0.475、`tillage→MAOM` P=0.518，且与原文"减耕提高 MWD"矛盾 | 编码 bug，不是生态学结论。修正后 `tillage→MWD` P=0.0007、`tillage→MAOM` P=0.080；所有旧数字作废重算 |
| 原尺度（不取 log）拟合 | 主模型 d-分离同样通过，但 SOC 方程 Shapiro W=0.709，P=3.95×10⁻¹²（偏度 2.41、峰度 8.34） | 残差严重偏离；取 log 后 W=0.853（P=4.75×10⁻⁸）、峰度 3.55，仍不完全正态，故报告以 bootstrap 区间交叉核对并明确列为局限 |
| 把 MWD、mM-C、SOC 串成一条链（模型 A） | Fisher's C 21.30（P=0.006），d-分离失败：`SOC ~ organic` P=0.0025 | 漏掉 organic → SOC 的路径，模型与数据不相容 |
| 模型 D（含 mM-C） | Fisher's C 17.79（P=0.122），R²_SOC 0.74 | 比 C 多一个方程，R² 只增 0.03，按简约原则不取；结论与 C 一致 |
| `semEff` 做效应分解 | 报 `200 model fit(s) failed` | 改用自写分层 bootstrap（按试验点分层抽小区，2000 次） |
| `lmer` 随机截距版 | 出现负卡方警告、R² 不可得 | 只作敏感性核对：a(organic→MAOM)=0.276、b(MAOM→SOC)=0.829，方向一致 |

## 7. 关键结果（写入 `output/results.json`）

- 主模型 C：Fisher's C = 13.47（df = 8, P = 0.097），d-分离 4 条全部 P > 0.05（0.167 / 0.874 / 0.155 / 0.0525）。
  P 值属边缘（0.05 < P < 0.10），报告如实写为"边缘通过"；更简约的 B（去掉 MWD 方程）拟合更好（C = 3.85, P = 0.427）。
- 路径：`organic→MWD` 0.277 (P=0.0014)、`tillage→MWD` 0.300 (P=0.0007)、`organic→MAOM` 0.203 (P=0.025)、
  `tillage→MAOM` 0.161 (P=0.080)、`MAOM→SOC` 0.851 (P<0.001)。
- R²：MWD 0.65 / MAOM 0.64 / SOC 0.71。
- 分层 bootstrap（2000 次）间接效应 `organic→MAOM→SOC` = 0.238 [0.009, 0.499]，P = 0.043。
  （`tillage→MAOM` 的 bootstrap 区间偏窄 [0.199, 0.347]，与模型 P = 0.080 不一致，报告中以模型推断为准并说明。）
- 稳健性：S1 剔除 IT_1（n=73）→ C = 9.74 (P=0.283)，a=0.138、b=0.783，间接效应 bootstrap 0.113 [0.008, 0.243]；
  S2 随机截距 → a=0.276、b=0.829；S3 把 IT_2 残茬还田计为 organic=1 → C = 15.13 (P=0.057)、1 条 d-分离失败
  （`SOC ~ MWD` P=0.041），路径方向不变：organic→MWD 0.376 (P=0.0005)、tillage→MWD 0.499 (P=0.0006)、
  organic→MAOM 0.300 (P=0.008)、tillage→MAOM 0.268 (P=0.077)、MAOM→SOC 0.851 ——说明核心路径对编码口径稳健，
  但 `SOC~MWD` 的残余关联口径敏感，不能据此宣称"团聚体与 SOC 完全独立"。
- 与原文关系：修正编码后 `tillage → MWD` 显著，与原文分试验 ANOVA（减耕/免耕提高 MWD）一致；
  但原文未做结构方程，未检验"团聚体稳定性是否直接承载 SOC"；本分析显示 MWD 与 SOC 的残余关联 P=0.053（边缘），
  SOC 的差异几乎全部经 MAOM-C 通道，且原文也认为总 SOC 不取决于大团聚体数量。

## 8. 发布

- 仓库 `pxbxyw/ai4s-soil-carbon-sem`，Pages 由 `main` 分支 `/docs` 目录发布（无 Actions 依赖，审查即可见）。
- 提交文件：`submissions/pxbxyw/week-03-ai4s-project.md`（repository 类型，含仓库名、仓库链接、Pages 链接、20–2000 字项目说明）。
