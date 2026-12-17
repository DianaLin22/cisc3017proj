# Step 2 | In-class baseline analysis

The Word report compares CDR3 lengths in 20,091 unique TCR–epitope pairs. It follows the repository numbering for Tables 4–9 and Figures 3–5. The official assignment calls this stage baseline reproduction.

## Reproduce the report

Use the course workbooks in their original locations. From the repository root, run the following commands.

```bash
python -m pip install -r project/requirements.txt
python project/02_baseline.py
python project/Step2_Figures.py
```

The shared baseline script writes Tables 4–9 and Figures 3–5 to the existing project output directories. The supplementary script reads the in-class workbook and writes only to `project/outputs/step2_report/`. Both use seed 42.

| Output | Use in the report |
| --- | --- |
| Table4.csv and Figure_3.png | Group means, confidence intervals and chain proportions |
| Pairwise.csv and Figure_4.png | Six Welch comparisons and Holm-adjusted p-values |
| Regression.csv and Figure_5.png | Adjusted differences with HC3 intervals |
| ChainGaps.csv | Within-group differences in mean length between TRB and TRA |
| ClusterCheck.csv | The same fitted contrasts with epitope-clustered standard errors and normal 95% intervals |

For the overlap check discussed on the final page, see the Step 3 outputs from `python project/03_transfer.py`. Neither the report figures nor the two supplementary checks require Step 4.
