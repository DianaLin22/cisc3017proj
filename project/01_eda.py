"""Step 1 EDA: describe the in-class and out-of-class TCR datasets.

Run from the project root:  python 01_eda.py
Outputs go to outputs/tables and outputs/figures.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SEED = 42
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "biostatistical pipeline"
OUT_T = Path(__file__).resolve().parent / "outputs" / "tables"
OUT_F = Path(__file__).resolve().parent / "outputs" / "figures"
OUT_T.mkdir(parents=True, exist_ok=True)
OUT_F.mkdir(parents=True, exist_ok=True)

MAJOR = ["CMV", "EBV", "InfluenzaA", "SARS-CoV-2"]
FILES = {
    "inclass": DATA / "inclass_dataset.xlsx",
    "outclass": DATA / "out-of-class dataset.xlsx",
}


def load(path):
    df = pd.read_excel(path, sheet_name=0)
    df["cdr3_len"] = df["CDR3"].str.len()
    return df


def main():
    frames = {k: load(p) for k, p in FILES.items()}

    # --- Table 1: shape, missingness, duplicates ---
    rows = []
    for name, df in frames.items():
        rows.append({
            "dataset": name,
            "n_rows": len(df),
            "n_unique_cdr3": df["CDR3"].nunique(),
            "exact_duplicate_rows": int(df.duplicated().sum()),
            "cdr3_len_mean": round(df["cdr3_len"].mean(), 3),
            "cdr3_len_sd": round(df["cdr3_len"].std(), 3),
            **{f"missing_{c}": int(df[c].isna().sum()) for c in ["V", "J", "Reference", "Epitope gene"]},
        })
    pd.DataFrame(rows).to_csv(OUT_T / "table01_dataset_overview.csv", index=False)

    # --- Table 2: baseline characteristics by epitope species (major viruses) ---
    tables = []
    for name, df in frames.items():
        sub = df[df["Epitope species"].isin(MAJOR)].copy()
        g = sub.groupby("Epitope species")
        t = pd.DataFrame({
            "n_records": g.size(),
            "n_unique_cdr3": g["CDR3"].nunique(),
            "cdr3_len_mean": g["cdr3_len"].mean(),
            "cdr3_len_sd": g["cdr3_len"].std(),
            "cdr3_len_median": g["cdr3_len"].median(),
            "pct_TRB": g["Gene"].apply(lambda s: (s == "TRB").mean() * 100),
            "pct_MHCII": g["MHC class"].apply(lambda s: (s == "MHCII").mean() * 100),
            "pct_score_ge1": g["Score"].apply(lambda s: (s >= 1).mean() * 100),
        }).round(2)
        t["dataset"] = name
        tables.append(t.reset_index())
    pd.concat(tables).to_csv(OUT_T / "table02_by_epitope_species.csv", index=False)

    # --- overlap check (in-class vs out-of-class) ---
    key = ["Gene", "CDR3", "Epitope", "MHC A"]
    kin = frames["inclass"][key].drop_duplicates()
    kout = frames["outclass"][key].drop_duplicates()
    overlap = kin.merge(kout, on=key, how="inner")
    (pd.DataFrame([{
        "inclass_unique_keys": len(kin),
        "outclass_unique_keys": len(kout),
        "overlap_keys": len(overlap),
        "pct_inclass_found_in_outclass": round(100 * len(overlap) / len(kin), 2),
    }])).to_csv(OUT_T / "table03_overlap.csv", index=False)

    # --- Figure 1: dataset composition (records per epitope species) ---
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, (name, df) in zip(axes, frames.items()):
        counts = df["Epitope species"].value_counts().head(8)[::-1]
        ax.barh(counts.index, counts.values, color="#4C72B0")
        ax.set_title(f"{name} (n={len(df):,})")
        ax.set_xlabel("Number of records")
        for i, v in enumerate(counts.values):
            ax.text(v, i, f" {v:,}", va="center", fontsize=8)
    fig.suptitle("Figure 1. Dataset composition by epitope species")
    fig.tight_layout()
    fig.savefig(OUT_F / "fig01_composition.png", dpi=150)
    plt.close(fig)

    # --- Figure 2: CDR3 length distribution by epitope species ---
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, (name, df) in zip(axes, frames.items()):
        sub = df[df["Epitope species"].isin(MAJOR)]
        data = [sub.loc[sub["Epitope species"] == sp, "cdr3_len"] for sp in MAJOR]
        ax.violinplot(data, showmeans=True, showmedians=False)
        ax.set_xticks(range(1, len(MAJOR) + 1), MAJOR)
        ax.set_title(f"{name} (n={len(sub):,})")
        ax.set_ylabel("CDR3 length (aa)")
        ax.grid(axis="y", alpha=0.3)
    fig.suptitle("Figure 2. CDR3 length by viral epitope species")
    fig.tight_layout()
    fig.savefig(OUT_F / "fig02_cdr3_length_by_species.png", dpi=150)
    plt.close(fig)

    print("EDA complete. Tables -> outputs/tables, figures -> outputs/figures")
    print(pd.read_csv(OUT_T / "table01_dataset_overview.csv").to_string(index=False))
    print(pd.read_csv(OUT_T / "table02_by_epitope_species.csv").to_string(index=False))
    print(pd.read_csv(OUT_T / "table03_overlap.csv").to_string(index=False))


if __name__ == "__main__":
    main()
