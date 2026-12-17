"""Reproduce the three baseline plots and the sensitivity checks in the report.

Run from the repository root
python -m pip install -r project/requirements.txt
python project/Step2_Figures.py

Uses pandas, openpyxl, numpy, scipy and matplotlib. The input is the original
inclass_dataset.xlsx file in the adjacent biostatistical pipeline directory.
The script also accepts that workbook in its own directory. It writes a separate
outputs/step2_report folder. Run 02_baseline.py for the group's Tables 4–9.
"""
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

np.random.seed(42)
HERE = Path(__file__).resolve().parent
ROOT = next((p for p in (HERE, HERE.parent, HERE / "project", HERE.parent / "project")
             if (p / "02_baseline.py").is_file()), HERE)
SOURCE = ROOT.parent / "biostatistical pipeline" / "inclass_dataset.xlsx"
if not SOURCE.is_file():
    SOURCE = HERE / "inclass_dataset.xlsx"
OUT = ROOT / "outputs" / "step2_report"
OUT.mkdir(parents=True, exist_ok=True)
GROUPS = ["CMV", "EBV", "InfluenzaA", "SARS-CoV-2"]
LABELS = ["CMV", "EBV", "Influenza A", "SARS-CoV-2"]
BLUE, INK = "#244E9B", "#17334D"


def baseline():
    frame = pd.read_excel(SOURCE, sheet_name=0)
    frame = frame.loc[frame["Epitope species"].isin(GROUPS)].copy()
    frame["CDR3"] = frame["CDR3"].str.strip().str.upper()
    frame["length"] = frame["CDR3"].str.len()
    print("Eligible rows:", len(frame))
    pairs = frame.drop_duplicates(["Gene", "CDR3", "Epitope"])
    print("Unique pairs:", len(pairs))
    return pairs


def chart(number, title, labels, values, low, high, axis_title, xlim, ticks,
          notes, column, filled=None):
    fig, ax = plt.subplots(figsize=(8.4, 2.25 + len(labels) * 0.32))
    fig.subplots_adjust(left=0.32, right=0.81, top=0.80, bottom=0.23)
    fig.text(0.014, 0.955, title, fontsize=14, color=INK, fontweight="bold", va="top")
    ax.text(1.05, 1.025, column, transform=ax.transAxes, fontsize=10.5,
            va="bottom", weight="bold", color=INK)
    ax.set_xlim(*xlim)
    ax.set_xticks(ticks)
    ax.set_ylim(-0.5, len(labels) - 0.5)
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    ax.grid(axis="x", color="#D7E3ED", linewidth=0.8)
    ax.set_axisbelow(True)
    if xlim[0] < 0:
        ax.axvline(0, color="#4E6579", lw=1.2, ls="--")
    for i, value in enumerate(values):
        face = BLUE if filled is None or filled[i] else "white"
        ax.errorbar(value, i, xerr=[[value-low[i]], [high[i]-value]],
                    fmt="o", color=BLUE, mfc=face, ms=7, mew=1.5, capsize=3)
        ax.text(1.05, i, notes[i], transform=ax.get_yaxis_transform(),
                va="center", color=INK, fontsize=11)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7, colors=INK, labelsize=10.5)
    ax.set_xlabel(axis_title, color=INK, labelpad=8, fontsize=11)
    fig.savefig(OUT / f"Figure_{number}.png", dpi=220, facecolor="white")
    plt.close(fig)


def summary(frame):
    arrays = []
    records = []
    for group, label in zip(GROUPS, LABELS):
        sample = frame[frame["Epitope species"] == group]
        x = sample["length"].to_numpy(dtype=float)
        arrays.append(x)
        half = 1.96 * stats.sem(x)
        records.append([label, len(x), x.mean(), x.std(ddof=1), np.median(x),
                        x.mean()-half, x.mean()+half, 100*(sample.Gene=="TRB").mean()])
    table = pd.DataFrame(records, columns=["Group","n","Mean","SD","Median","Low","High","TRB_pct"])
    table.to_csv(OUT / "Table4.csv", index=False)
    print(table.to_string(index=False))
    chart(3, "Mean CDR3 length by viral group", LABELS, table.Mean, table.Low, table.High,
          "Mean length (amino acids) with 95% CI", (13.99,14.33), [14,14.1,14.2,14.3],
          [f"{v:.3f}" for v in table.Mean], "Mean")
    return arrays


def pairwise(arrays):
    rows = []
    for i,j in combinations(range(len(arrays)), 2):
        a,b = arrays[i],arrays[j]
        test = stats.ttest_ind(a,b,equal_var=False)
        low,high = test.confidence_interval()
        rows.append([LABELS[i]+" − "+LABELS[j], a.mean()-b.mean(), low, high, test.pvalue])
    pairs = pd.DataFrame(rows, columns=["Label","Diff","Low","High","p"])
    ordered = pairs.p.sort_values()
    pairs["Holm"] = (ordered * np.arange(len(pairs),0,-1)).cummax().clip(upper=1)
    pairs.to_csv(OUT / "Pairwise.csv", index=False)
    chart(4, "Pairwise differences in mean CDR3 length", pairs.Label, pairs.Diff,
          pairs.Low, pairs.High, "First group minus second (amino acids) with 95% CI",
          (-0.19,0.28), [-0.1,0,0.1,0.2],
          ["<0.001" if p < 0.001 else f"{p:.4f}" for p in pairs.Holm],
          "Holm p", pairs.Holm < 0.05)


def adjusted(frame):
    # Ordinary least squares with reference levels CMV, TRA and MHCI.
    virus = frame["Epitope species"]
    design = np.column_stack([np.ones(len(frame)), virus=="EBV", virus=="InfluenzaA",
                              virus=="SARS-CoV-2", frame.Gene=="TRB", frame["MHC class"]=="MHCII"])
    response = frame.length.to_numpy(dtype=float)
    inverse = np.linalg.pinv(design)
    coef = inverse @ response
    residual = response - design @ coef
    leverage = (design.T * inverse).sum(axis=0)
    # HC3 scales each residual by one minus its diagonal hat-matrix entry.
    se = np.sqrt(((inverse * (residual / (1-leverage)))**2).sum(axis=1))
    labels = ["EBV − CMV","Influenza A − CMV","SARS-CoV-2 − CMV","TRB − TRA","MHC II − MHC I"]
    # Cluster sandwich covariance with the finite-sample correction used
    # by statsmodels cov_cluster. Keep the same OLS estimates as for HC3.
    codes, groups = pd.factorize(frame["Epitope"])
    if (codes < 0).any() or len(groups) < 2:
        raise ValueError("The cluster check requires complete epitope labels and at least two clusters.")
    n, k = design.shape
    g = len(groups)
    totals = np.zeros((g, k))
    np.add.at(totals, codes, inverse.T * residual[:, None])
    correction = (g / (g - 1)) * ((n - 1) / (n - k))
    cluster_se = np.sqrt(correction * (totals ** 2).sum(axis=0))[1:]
    cluster_margin = stats.norm.ppf(0.975) * cluster_se
    coef, se = coef[1:], se[1:]
    pd.DataFrame({"Contrast":labels, "Estimate":coef, "Clusters":g,
                  "SE_cluster":cluster_se, "Low":coef-cluster_margin,
                  "High":coef+cluster_margin}).to_csv(OUT/"ClusterCheck.csv", index=False)
    gaps = frame.groupby(["Epitope species", "Gene"])["length"].mean().unstack().loc[GROUPS]
    gaps["TRB_minus_TRA"] = gaps["TRB"] - gaps["TRA"]
    gaps.to_csv(OUT/"ChainGaps.csv")
    margin = stats.norm.ppf(0.975)*se
    pd.DataFrame({"Contrast":labels, "Estimate":coef, "SE_HC3":se,
                  "Low":coef-margin, "High":coef+margin}).to_csv(OUT/"Regression.csv",index=False)
    chart(5, "Adjusted differences in mean CDR3 length", labels, coef, coef-margin,
          coef+margin, "Adjusted difference (amino acids) with 95% CI",
          (-0.42,0.97), [-0.4,-0.2,0,0.2,0.4,0.6,0.8],
          [f"{v:+.3f}".replace("-","−") for v in coef], "Estimate")


if __name__ == "__main__":
    sample = baseline()
    pairwise(summary(sample))
    adjusted(sample)
