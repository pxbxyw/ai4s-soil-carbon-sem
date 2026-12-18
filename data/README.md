# 数据说明与引用

## 来源

- 数据集：*Data to support the publication "Impact of agricultural management on soil aggregates and associated
  organic carbon fractions: Analysis of long-term experiments in Europe"*
- 作者：Ioanna Panagea（KU Leuven / SoilCare 项目）
- DOI：<https://doi.org/10.5281/zenodo.7126484>（Zenodo, 2022-09-29, v1）
- 许可：CC BY 4.0
- 关联论文：Panagea, I. S. et al. (2022). SOIL, 8(2), 621–644. <https://doi.org/10.5194/soil-8-621-2022>
- 资助：EU H2020 SoilCare 项目（grant no. 677407）

## 文件

| 文件 | 说明 |
|---|---|
| `all_data_perplot.csv` | 小区级分析数据（91 行，分号分隔；**第 1 行是分组表头，读入需 `skip = 1`**） |

## 数据设计

- 7 个长期定位试验（运行 8–54 年），5 个国家：比利时 BE_1、捷克 CZ_1、匈牙利 HU_1 / HU_2、意大利 IT_1 / IT_2、英国 UK_1。
- 91 个小区；0–15 cm 表土；每小区为独立实验单元（区组随机设计，部分为裂区设计）。
- 三类管理对比：① 耕作强度（常规翻耕 / 减耕 / 免耕）；② 外源有机物料（堆肥、农家肥、秸秆）；③ 残茬管理（还田 / 移除）。
- 原文统计：各试验内按处理类别分别做单因素 ANOVA + Tukey（emmeans）；**未做混合模型或 SEM**。

## 本次分析的取舍（详见 `CODEBOOK.md`）

只使用与原假设直接对应、且定义清楚的变量：`MWD_corr`、`gC_sc`、`totalC`、`treatment/experiment`；
不使用 `gPOM_*`（与 `gC_*` 数值重复）、不把四个粒级质量分数互为路径（闭合组分 + 与 MWD 代数等价）。
