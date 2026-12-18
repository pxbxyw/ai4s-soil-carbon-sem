# AI4S：欧洲长期定位试验土壤团聚体—碳组分分段结构方程分析

《人工智能应用》第三次课堂作业 · **AI4S 工作流与数据分析项目**（week-03-ai4s-project）

把「自建 SKILL → 调用 SKILL → 真实数据分析 → 可视化 → GitHub Pages 发布」整条链路做成一个可复现仓库：
自建 `piecewise-sem-ecology` skill（piecewiseSEM 规范与生态机制路径分析），并用它重新分析了
**Panagea et al. (2022, SOIL 8:621–644)** 的欧洲 7 个长期定位试验数据（91 个小区），检验
「外源有机输入 / 减少耕作扰动 → 团聚体稳定性 → 矿物结合态碳 → 表土有机碳」这条机制链是否成立。

- **在线报告（GitHub Pages）**：<https://pxbxyw.github.io/ai4s-soil-carbon-sem/>
- **数据来源**：Zenodo <https://doi.org/10.5281/zenodo.7126484>（CC BY 4.0）
- **原文**：Panagea, I. S. et al. (2022). *Impact of agricultural management on soil aggregates and associated organic carbon fractions: analysis of long-term experiments in Europe*. **SOIL**, 8(2), 621–644. <https://doi.org/10.5194/soil-8-621-2022>

## 一句话结论

外源有机物料投入和减耕/免耕都明显提高了团聚体稳定性（MWD）（标准化路径 0.277、0.300，P < 0.01），
其中外源有机物料还提高了粉黏粒组分碳浓度（MAOM-C，0.203，P = 0.025；减耕为 0.161，P = 0.080 边缘）；
而表土有机碳的差异**主要由 MAOM-C 承载**（标准化路径 0.851，R² = 0.71）。团聚体稳定性本身与 SOC 之间
没有直接通路（d-分离检验 P = 0.053 边缘）。也就是说：**把大团聚体做多不会自动增碳，碳进入矿物结合态
才是表土固碳的关键环节。**

| 模型 | 结构 | Fisher's C (df) | P | d-分离失败 | R²_SOC | 结论 |
|---|---|---|---|---|---|---|
| A 团聚体通路 | MWD → 闭蓄微团聚体碳 → SOC | 21.30 (8) | 0.006 | 1 条 | 0.49 | 拒绝 |
| B 矿物结合通路 | MAOM → SOC | 3.85 (4) | 0.427 | 0 | 0.71 | 通过（最简约） |
| **C 双通路（主模型）** | 管理 → MWD；管理 → MAOM；MAOM → SOC | **13.47 (8)** | **0.097** | **0** | **0.71** | **边缘通过，保留检验团聚体通路** |
| D 全变量 | C + 闭蓄微团聚体碳 | 17.79 (12) | 0.122 | 0 | 0.74 | 通过但更复杂 |

> 编码修正：原表 `treatment` 中 `Minimum `、`Zero `、`Shallow disk `、`Conventional ` 带尾随空格，
> 未 `trimws()` 会让 `tillage` 只剩 UK_1 的 6 个小区有变异。修正后减耕/免耕效应显著（`tillage → MWD`），
> 与原文分试验 ANOVA 的结论一致；所有数字均为修正后重跑结果（详见 `WORKFLOW_LOG.md` §4）。

## 仓库结构

```text
├── skills/piecewise-sem-ecology/      # ★ 自建 SKILL（本项目的「工作流」）
│   ├── SKILL.md                       #   目标 / 输入规范 / 10 步流程 / 质检标准 / 输出格式
│   ├── references/workflow.md         #   决策清单、诊断、分组比较、报告模板（v2 增补排错顺序）
│   ├── references/soil-carbon-example.md  # 土壤—团聚体碳案例 + 本次实测记录
│   └── agents/openai.yaml             #   Codex/Agent 入口配置
├── data/
│   ├── all_data_perplot.csv           # 原始数据（Zenodo 7126484，原样保存）
│   ├── CODEBOOK.md                    # 变量字典：单位、含义、本次用到的变换
│   └── README.md                      # 数据来源、许可、引用
├── analysis/run_analysis.R            # 一键复现：读数据 → 建变量 → 拟合 → 诊断 → 导出
├── output/                            # 结果表（CSV/JSON）与静态图
├── docs/                              # GitHub Pages 报告（自包含 HTML/SVG，无外部 CDN）
├── WORKFLOW_LOG.md                    # 工作流调用记录：提示词、决策、被否决方案
└── LICENSE
```

## 工作流是怎么被调用的

1. **建 skill**：把课堂 Codex 里搭的 `piecewise-sem-ecology` 整理成结构化 SKILL（v2：新增前置关卡、恒等式陷阱、
   竞争模型比较、效应分解与稳健性要求；v2.1：按本次实测补充「分类标签清洗」与「残差正态性不得夸大」两条硬规则），
   并写入本次案例的实测记录。
2. **按 skill 执行**：
   - 数据审计 → 发现三个必须先处理的问题：`MWD` 是粒级质量分数的加权和（r = 0.98）、粒级分数闭合（和为 100%）、
     多个 `gPOM_*` 列与 `gC_*` 数值完全重复；
   - 处理名清洗 → `Minimum`、`Zero`、`Shallow disk`、`Conventional` 尾部有空格，先 `trimws()` 再编码，
     否则 `tillage` 会只剩 UK_1 的 6 个小区有变异（这是本次实测抓到的编码 bug，已写入 skill 的排错清单）；
   - 写假设表与 DAG → 统一管理变量编码（`organic` 0/1/2、`tillage` 0/1/2，试验点 `exp` 固定效应）；
   - 拟合 4 个预先指定的竞争模型（log + z 标准化，n = 91）→ d-分离与 Fisher's C 比较；
   - 主模型 = 双通路模型（C）；对数变换大幅改善右偏（SOC 方程 Shapiro P 从 4×10⁻¹² 到 5×10⁻⁸，
     峰度 8.3 → 3.6），但残差正态性仍未完全满足，故以分层 bootstrap 区间交叉核对；
   - 分层 bootstrap（2000 次，按试验点分层抽小区）求间接效应；
   - 三项稳健性检验（剔除 IT_1 高碳点；随机截距版；把 IT_2 残茬还田计为有机输入）。
3. **产出**：`output/results.json` 等结果表 + `docs/` 报告 → GitHub Pages。

详细的提示词、判断与被否决的方案见 [`WORKFLOW_LOG.md`](WORKFLOW_LOG.md)。

## 复现

```powershell
# 需要 R >= 4.2；首次安装依赖：
install.packages(c("piecewiseSEM", "lme4", "car", "ggplot2", "jsonlite"))

# 在仓库根目录运行（约 1 分钟）
Rscript analysis/run_analysis.R
```

脚本会在 `output/` 重新生成 `results.json`、各 CSV 与 `figures/*.png`。
页面 `docs/` 是静态文件，可直接双击 `docs/index.html` 或部署到任意静态服务器。

## 本次使用的软件版本

R 4.6.2 · piecewiseSEM 2.3.2 · lme4 · car 3 · ggplot2 4.0 · jsonlite

## 引用

- Panagea, I. S., Apostolakis, A., Berti, A., Bussell, J., Čermak, P., Diels, J., Elsen, A., Kusá, H., Piccoli, I.,
  Poesen, J., Stoate, C., Tits, M., Toth, Z., & Wyseure, G. (2022). Impact of agricultural management on soil
  aggregates and associated organic carbon fractions: analysis of long-term experiments in Europe. *SOIL*, 8(2), 621–644.
  <https://doi.org/10.5194/soil-8-621-2022>
- Panagea, I. S. (2022). *Data to support the publication ...* [Dataset]. Zenodo.
  <https://doi.org/10.5281/zenodo.7126484>
- Lefcheck, J. S. (2016). piecewiseSEM: Piecewise structural equation modelling in R for ecology, evolution, and
  systematics. *Methods in Ecology and Evolution*, 7(5), 573–579. <https://doi.org/10.1111/2041-210X.12512>
- Shipley, B. (2009). Confirmatory path analysis in a generalized multilevel context. *Ecology*, 90(2), 363–368.

## 许可

- 数据：CC BY 4.0（原始 Zenodo 记录）
- 代码与本仓库文档：MIT（见 `LICENSE`）
