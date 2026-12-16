# cisc3017proj# CISC3017 Project Plan

- **类别**：Category 2 — Biostatistics Project
- **研究问题**：四大病毒表位（CMV、EBV、InfluenzaA、SARS-CoV-2）特异性 TCR 的 CDR3 长度是否存在差异？这些差异能否由链类型（TRA/TRB）、MHC class、V 基因家族等协变量解释？
- **随机种子**：`SEED = 42`


## 总路线图

| 阶段 | 内容 | 产出 | 状态 |
|---|---|---|---|
| Step 0 | 环境、目录、依赖 | `project/` + `requirements.txt` | ✅ 已完成 |
| Step 1 | EDA：数据质量、分布、组间构成 | `01_eda.py`，表 1–3，图 1–2 | ✅ 已完成 |
| Step 2 | 基线复现（in-class）：描述统计 → 假设检验 → 事后检验 → 回归 | `02_baseline.py`，表 4–9，图 3–5 | ✅ 已完成 |
| Step 3 | 跨数据集迁移（out-of-class）：字段对齐、分布差异、重跑 | `03_transfer.py` | ⏭ 下一步 |
| Step 4 | 方法改进 + 验证：协变量、分层、聚类稳健/混合模型、交叉验证 | `04_improvement.py` | 待做 |
| Step 5 | 报告、≥3 张成图、运行说明、贡献声明 | 报告文档 + `README.md` | 待做 |


## Step 0 和 Step 1 的关键发现

运行方式：

```powershell
pip install -r requirements.txt
python 01_eda.py
python 02_baseline.py
```

需要记住的 5 个数据事实：

1. **规模**：in-class 24,275 行，out-of-class 69,359 行；16 列完全相同（VDJdb 风格字段）。
2. **缺失很少**：V 缺失 0/1，J 缺失 238/641，Reference 缺失 551/1469，Epitope gene 缺失 20/46。主分析基本不受影响。
3. **四大病毒表位占 93% 以上**：CMV、EBV、InfluenzaA、SARS-CoV-2。只保留这四类，避免大量小类别导致检验不稳定。
4. **最重要的发现：out-of-class 包含全部 in-class 唯一记录**（21,644/21,644，100% 重叠）。这意味着 Step 2 的“迁移”不是独立外部验证，而是嵌套的大数据集。写报告时不能假装它是独立验证；下一步必须做 **out-only（剔除 in-class 记录）敏感性分析**，这是拿“实验严谨性”分的关键点。
5. **重复记录**：in-class 有 1,025 条完全重复行；同一 TCR–表位组合跨文献重复更多。分析单位定为 **唯一 `(gene, cdr3, epitope)` 组合**（n=20,091），并保留原始行和唯一 TCR 两种口径做敏感性分析。


## Step 2 基线结果（in-class）

去重后 n=20,091：

| 表位 | n | 平均 CDR3 长度 | 95% CI |
|---|---:|---:|---|
| CMV | 11,446 | 14.26 | 14.23–14.30 |
| EBV | 3,226 | 14.08 | 14.02–14.15 |
| InfluenzaA | 2,325 | 14.14 | 14.06–14.22 |
| SARS-CoV-2 | 3,094 | 14.14 | 14.07–14.20 |

统计检验：

- **One-way ANOVA**：F=10.04，p=1.31e-6，**η²=0.0015**（效应量极小）
- **Welch ANOVA**：p=1.03e-6；**Kruskal-Wallis**：H=36.88，p=4.88e-8，ε²=0.0018
- **Levene 方差齐性**：p=0.023，方差不齐，因此后续用 Welch 两两比较更稳妥
- **Holm 校正事后检验**：CMV 比 EBV 长 0.18 aa（p=1e-5），比 InfluenzaA 长 0.12 aa（p=0.019），比 SARS-CoV-2 长 0.12 aa（p=0.0062）；其余三组两两之间无显著差异。Cohen's d 只有 0.06–0.09，是**统计显著但实际很小**的差异。
- **多变量线性回归**（HC3 稳健标准误）：调整链类型和 MHC class 后，CMV 仍最长；TRB 比 TRA 平均长 0.83 aa（95% CI 0.77–0.88，p<0.001）；MHCII vs MHCI 不显著（+0.09，95% CI −0.06–0.23）。R²=0.046；Breusch-Pagan p=0.006，说明必须报告稳健标准误；最大 VIF=1.14，无共线性问题。
- **敏感性分析**：原始行、唯一 TCR–表位对、唯一 TCR 三种口径下 ANOVA 和 Kruskal 结论方向一致（η² 约 0.0015–0.0032）。

**解读要点**：CDR3 长度差异主要由链类型（TRB vs TRA）解释，病毒表位间差异很小；这本身就是一个诚实、可讨论的结果，不要硬吹成大效应。另外 CMV 中 KLGGALQAK 这一个表位就占了极大比例，所以下一步改进必须处理“同一表位内 TCR 不独立”的问题。

生成文件：

- 图：`outputs/figures/fig01_composition.png`、`fig02_cdr3_length_by_species.png`、`fig03_baseline_mean_ci.png`、`fig04_baseline_pairwise.png`、`fig05_baseline_regression.png`
- 表：`outputs/tables/table01_dataset_overview.csv` 至 `table09_baseline_sensitivity.csv`

## 分工建议

| 成员 | 主责 | 具体交付 |
|---|---|---|
| David | 数据与可复现性 | EDA（`01_eda.py`）、数据清洗说明、README、依赖环境、最终复现检查 |
| 成员 B | 基线统计（Step 2） | 描述统计、ANOVA/KW、事后检验、回归、基线图表；方法部分 |
| 成员 C | 跨数据集迁移（Step 3） | `03_transfer.py`、分布差异对比、嵌套数据敏感性、迁移图表 |
| 成员 D | 方法改进与验证（Step 4）+ 统稿 | `04_improvement.py`、协变量/分层/混合模型/交叉验证模型比较、局限与讨论，负责合稿 |


## 下一步计划（Step 3 跨数据集迁移）

1. 用同一套清洗和去重规则处理 out-of-class；
2. 对比两个数据集的构成差异（表位、Gene、MHC class、Score、Reference）；
3. 原样重跑描述统计、ANOVA/KW、事后检验、回归，做成迁移前后对比表和图；
4. 做 **out-only 敏感性分析**（排除全部 in-class 记录），检验去掉重复数据后结论是否仍成立。

后续 Step 4 改进方向：

- 加入 V 基因家族、Epitope gene、Score 等协变量；
- 按 Gene（TRA/TRB）和 MHC class 分层分析，并检验 species × Gene 交互；
- 同一表位内 TCR 不独立：使用按 Epitope 聚类的稳健标准误或混合效应模型（随机截距）；
- 基线模型 vs 扩展模型的嵌套比较（F 检验、AIC、调整 R²）与交叉验证 RMSE；
- 敏感性分析：排除 Score=0、不同去重口径、out-only 子集；
- 在 out-of-class 上验证改进模型。