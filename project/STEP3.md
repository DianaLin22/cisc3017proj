# 成员 C 的跨数据集迁移分析

**排除课内出现过的组合后，四组 CDR3 长度仍有统计差异，但病毒分组只解释约 0.15% 的变异。** CMV 组均值最高，和其他组的平均差距都小于 0.2 个氨基酸。更严格地排除课内出现过的 TCR 后，总体结论一致，涉及 EBV 的两项事后比较会变。

本节对应课程 Category 2 的第二项和小组路线图的 Step 3。英文合稿见 [Step3_Transfer.docx](Step3_Transfer.docx)。如只看一张表，打开 [表 21 迁移总表](outputs/tables/table21_transfer_comparison.csv)。组员 D 可用表 18–19 中同一样本、同一口径的结果作为 Step 4 模型比较的基线。

## 我做了什么

1. **对齐数据。** 读取两份工作簿的第一张表，核对全部 16 个字段、类型、取值和缺失。沿用 `common.py` 的清洗规则，将 CDR3 去首尾空格并转为大写，以氨基酸个数（aa）为结局。分组用 `Epitope species`，`Species` 记录宿主。只保留 CMV、EBV、InfluenzaA 和 SARS-CoV-2。
2. **排查重叠。** 按成员 B 的 `Gene + CDR3 + Epitope` 去重，每个组合保留工作簿中的第一行。先用整份课内文件排除已出现的键，再对保留行去重。来源、评分或 MHC A 不同，不能让同一个组合重复进入 out-only。
3. **比较构成。** 对病毒组、具体表位、Gene、MHC class、Score、Reference 分别列出组合数、占比和相对课内的百分点变化。用总变差距离概括各字段分布的变化，按所有类别占比差的绝对值之和除以 2 计算，取值 0%–100%。跨样本只做描述性比较，避免把嵌套数据当成独立样本检验。
4. **复现统计分析。** 复用 `02_baseline.py`，在每个样本内分别计算描述统计、95% 置信区间、Levene、普通及 Welch ANOVA、Kruskal–Wallis、六组两两 Welch 检验和 Holm 校正、Cohen’s d、HC3 线性回归及残差诊断。额外按原始行、唯一组合、唯一 TCR 三种统计单位做敏感性分析。
5. **验证。** 以表 4–9 的显示精度复核课内结果，用独立集合差复核排除规则，用 SciPy 重算 Welch 检验，手算 Holm 校正，并用矩阵公式复算回归系数和 HC3 标准误。六项自动测试全部通过。

## 样本怎么得到

| 样本与代码标签 | 四组可用行数（去重前） | 唯一组合数 | 唯一 TCR 数 | 适用场景 |
|---|---:|---:|---:|---|
| 课内 `inclass` | 22,683 | 20,091 | 19,129 | 对照成员 B |
| 完整课外 `outclass` | 65,011 | 53,970 | 49,669 | 直接迁移基线方法 |
| 新组合 `outonly` | 35,645 | 33,879 | 32,186 | 排除课内出现过的组合 |
| 严格排除 `tcr_disjoint` | 32,924 | 31,593 | 30,501 | 连同在课内配过其他表位的 TCR 一并排除 |

原始文件分别有 24,275 行和 69,359 行。Step 1 的 21,644 是全物种、包含 MHC A 的四字段唯一键数。Step 3 的 20,091 只统计四种病毒、按三字段去重。两个口径都确认课内键在完整课外文件中覆盖率为 100%。

- **主分析。** 完整课外含全部 20,091 个课内组合，占 53,970 个组合的 37.23%。剔除匹配的 29,366 条原始记录后，剩下 35,645 条，去重后为 33,879 个，与全课内文件共享的组合数为 0。
- **额外检查。** 这里把 `Gene + CDR3` 定义为 TCR。out-only 仍有 2,286 个组合的 TCR 在全课内文件中出现过。剔除这些组合后剩 31,593 个，课内 TCR 重叠为 0。若排除名单只限课内四种病毒，仅有 2,241 个组合的 TCR 命中，另外 45 个只在课内其他表位类别中出现过。
- **适用范围。** out-only 中 33,865 个组合的 Reference、33,494 个组合的 Epitope 在四病毒课内样本也出现过。这里检验同一数据集合中新增记录对结果的影响，无法证明对独立研究或新受试者的外部有效性。

## 如何解读结果

| 样本 | Welch ANOVA p | 普通 ANOVA η² | Kruskal–Wallis H | 调整后 TRB − TRA（aa） | 模型 R² |
|---|---:|---:|---:|---:|---:|
| 课内 | 1.03 × 10⁻⁶ | 0.00150 | 36.88 | +0.828 | 0.04634 |
| 完整课外 | 8.72 × 10⁻¹⁷ | 0.00144 | 98.22 | +0.812 | 0.04428 |
| out-only | 2.63 × 10⁻¹¹ | 0.00153 | 63.66 | +0.803 | 0.04318 |
| 严格排除 | 2.28 × 10⁻⁹ | 0.00134 | 52.93 | +0.781 | 0.04035 |

**缺失和分布。** 两份原始数据的主分析字段均完整。课内与课外的 V 分别缺失 0 和 1 行，J 缺失 238 和 641 行，Epitope gene 缺失 20 和 46 行，Reference 缺失 551 和 1,469 行。以上字段不进入基线回归，保留原缺失且不作插补。课内与课外保留的共享组合中，首行的 Reference 有 402 处不同，Score 有 141 处不同，病毒分组和 MHC class 均相同。Reference 和 Score 的构成比较会受到保留首行规则的影响。

课内到 out-only 变化最大的是具体表位分布（总变差 4.75%）和来源分布（2.66%）。TRB 占比由 61.41% 升到 61.95%，MHCII 由 3.27% 升到 3.30%，Score 为 0 的比例由 94.10% 升到 95.37%。具体表位和研究来源的水平较多，距离也会受稀有类别影响。

**总体和两两比较。** Levene 检验在四个样本中均有 p < 0.05，因此优先说明允许方差不齐的 Welch 结果。out-only 四组均值依次为 CMV 14.311、EBV 14.202、InfluenzaA 14.177、SARS-CoV-2 14.125 aa。中位数均为 14 aa，四分位数均为 13 和 15 aa。Kruskal–Wallis 反映秩分布差异，不能由此推断中位数不同。

| out-only 对比 | 均值差（aa） | 单项 95% CI（aa） | Holm p | Cohen’s d |
|---|---:|---:|---:|---:|
| CMV − EBV | +0.109 | 0.052 至 0.166 | 0.000780 | 0.057 |
| CMV − InfluenzaA | +0.134 | 0.068 至 0.200 | 0.000334 | 0.070 |
| CMV − SARS-CoV-2 | +0.186 | 0.129 至 0.244 | 1.21 × 10⁻⁹ | 0.097 |

对每个样本的六个双侧检验单独做 Holm 校正，图 8 的 95% 区间为未作多重校正的单项区间。课内、完整课外和 out-only 中只有涉及 CMV 的三项达到校正后 0.05 阈值。out-only 的 EBV − SARS-CoV-2 原始 p = 0.0346，经校正后为 0.1037。

**为什么要报告严格排除。** 它移除了 23.3% 的 EBV 组合，其他组仅移除 2.6%–4.9%。EBV 均值由 14.202 升至 14.260 aa。CMV − EBV 的校正 p 变为 0.0798，EBV − SARS-CoV-2 变为 0.0371。总体效应依然很小，个别比较对排除规则敏感。跨过显著性阈值本身不能证明两样本的效应量有统计差异。

**控制混杂。** 在同一回归中加入病毒组、链类型和 MHC class，以 CMV、TRA、MHCI 为参照。out-only 的 TRB 比 TRA 平均长 0.803 aa（HC3 95% CI 0.760 至 0.845）。InfluenzaA 组 TRB 占 79.7%，CMV 组占 59.9%。InfluenzaA 减 CMV 的未调整差为 −0.134 aa，调整后为 −0.309 aa。MHCII 的估计差为 +0.113 aa，区间下界接近 0。HC3 能处理异方差，同一表位或来源下的相关性仍需在 Step 4 处理。上述关系均为观察性关联。

## 复现和合稿

基于 [小组仓库的 7b226d7 版本](https://github.com/anonymousfeline/cisc3017proj/tree/7b226d7b5e1a32b3a6a77572f7cf780701e11823)。合并包按原路径增加文件，解压到含有 `project/` 的仓库根目录。独立运行包已带上原仓库基线代码和两份课程数据，解压后在包含 `project/` 和 `biostatistical pipeline/` 的目录执行以下命令。

```bash
python -m pip install -r project/requirements.txt
python project/03_transfer.py
python project/test_transfer.py -v
```

如需从零重建组内表 1–9 和图 1–5，先运行 `python project/01_eda.py` 和 `python project/02_baseline.py`。Step 3 直接读取原始工作簿，不依赖已有 CSV。测试使用表 4–9 对照。也可进入 `project/` 目录执行 `python 03_transfer.py` 和 `python test_transfer.py -v`。重复运行 Step 3 会覆盖同名的迁移表和图。

- **运行环境**采用 Python 3.14.6、pandas 3.1.2、NumPy 2.5.5、SciPy 1.18.0、statsmodels 0.15.0、Matplotlib 3.11.2、openpyxl 3.1.5。与仓库共用 `requirements.txt` 和随机种子 42。没有额外依赖或随机抽样。如需固定仓库未锁定的 NumPy，可用 `python -m pip install -r project/requirements.txt numpy==2.5.5`。
- **数据位置**为 `biostatistical pipeline/inclass_dataset.xlsx` 和 `biostatistical pipeline/out-of-class dataset.xlsx`。请保留原始行序，以匹配基线的首行规则。
- **输出精度**沿用成员 B 的均值和系数显示精度。两两检验使用未舍入的 p 值做校正。若概率低于浮点数表示范围，表 18 的 `p_underflow` 为真，`p_value` 留空，使用 `p_display` 和 `log10_p`。表 19 同样保留极小概率的上界及对数。报告中不要把 p 写成 0。

| 内容 | 输出位置 |
|---|---|
| 清洗、去重、字段、重叠 | [表 10](outputs/tables/table10_transfer_flow.csv)、[表 11](outputs/tables/table11_transfer_fields.csv)、[表 12](outputs/tables/table12_transfer_overlap.csv) |
| 构成占比、百分点变化和总变差 | [表 13](outputs/tables/table13_transfer_composition.csv)、[表 14](outputs/tables/table14_transfer_shift.csv)、[图 6](outputs/figures/fig06_transfer_composition.png) |
| 分组描述、均值区间、总体检验 | [表 15](outputs/tables/table15_transfer_descriptive.csv)、[表 16](outputs/tables/table16_transfer_tests.csv)、[图 7](outputs/figures/fig07_transfer_means.png) |
| 两两比较、效应量和 Holm 校正 | [表 17](outputs/tables/table17_transfer_posthoc.csv)、[图 8](outputs/figures/fig08_transfer_posthoc.png) |
| HC3 回归、模型诊断 | [表 18](outputs/tables/table18_transfer_regression.csv)、[表 19](outputs/tables/table19_transfer_diagnostics.csv)、[图 9](outputs/figures/fig09_transfer_regression.png) |
| 统计单位敏感性和横向对比 | [表 20](outputs/tables/table20_transfer_sensitivity.csv)、[表 21](outputs/tables/table21_transfer_comparison.csv) |

## 给组员 D 的简版英文段落

We repeated the baseline analysis on 53,970 out-of-class TCR–epitope pairs. All 20,091 in-class pairs reappeared in that file. After removing them, the 33,879 remaining pairs still showed a small difference in CDR3 length across viral groups (Welch F = 17.47, p = 2.63 × 10⁻¹¹, ordinary ANOVA η² = 0.00153). CMV means exceeded the other means by 0.109–0.186 amino acids, with all three Holm-adjusted p-values below 0.001. The adjusted TRB–TRA difference was 0.803 amino acids (HC3 95% CI 0.760–0.845). Excluding all previously observed TCRs retained the overall pattern, although two comparisons involving EBV crossed the 0.05 threshold. Shared epitopes and sources limit claims of external validity.

**贡献说明**可用以下一句，并在合稿时把 Member C 换成实际姓名。

Member C aligned the two course datasets, quantified distribution shifts and overlap, repeated the baseline analyses, tested sensitivity to pair and TCR exclusion, and prepared Figures 6–9 and Tables 10–21.
