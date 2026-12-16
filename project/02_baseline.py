"""Step 2 baseline (in-class): CDR3 length vs viral epitope species.

Statistical pipeline: descriptive stats -> assumption checks -> omnibus tests ->
pairwise post-hoc -> multivariable linear regression with robust SE.

Run:  python 02_baseline.py
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.diagnostic import het_breuschpagan
from statsmodels.stats.outliers_influence import variance_inflation_factor
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import SEED, MAJOR_SPECIES, OUT_T, OUT_F, load_major, load_raw, prepare

np.random.seed(SEED)

C_SPECIES = "C(epitope_species, Treatment('CMV'))"
C_GENE = "C(gene, Treatment('TRA'))"
C_MHC = "C(mhc_class, Treatment('MHCI'))"
FORMULA = f"cdr3_len ~ {C_SPECIES} + {C_GENE} + {C_MHC}"


def welch_pair(a, b):
    na, nb = len(a), len(b)
    va, vb = a.var(ddof=1), b.var(ddof=1)
    diff = a.mean() - b.mean()
    se = np.sqrt(va / na + vb / nb)
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    tcrit = stats.t.ppf(0.975, df)
    p = 2 * stats.t.sf(abs(diff / se), df)
    sp = np.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    d = diff / sp
    se_d = np.sqrt((na + nb) / (na * nb) + d ** 2 / (2 * (na + nb)))
    return {
        "mean_diff": diff, "ci_low": diff - tcrit * se, "ci_high": diff + tcrit * se,
        "t": diff / se, "df": df, "p_raw": p, "cohen_d": d,
        "d_ci_low": d - 1.96 * se_d, "d_ci_high": d + 1.96 * se_d, "n1": na, "n2": nb,
    }


def omnibus(df):
    groups = [df.loc[df["epitope_species"] == s, "cdr3_len"].to_numpy() for s in MAJOR_SPECIES]
    k, n = len(groups), len(df)
    grand = df["cdr3_len"].mean()
    ss_between = sum(len(g) * (g.mean() - grand) ** 2 for g in groups)
    ss_total = ((df["cdr3_len"] - grand) ** 2).sum()
    ss_within = ss_total - ss_between
    df_b, df_w = k - 1, n - k
    eta2 = ss_between / ss_total
    omega2 = max(0.0, (ss_between - df_b * (ss_within / df_w)) / (ss_total + ss_within / df_w))
    f, p_a = stats.f_oneway(*groups)
    welch = sm.stats.anova_oneway(groups, use_var="unequal")
    h, p_kw = stats.kruskal(*groups)
    epsilon2 = h / (n - 1)
    lev_w, p_lev = stats.levene(*groups, center="median")
    # sensitivity: same tests on raw (non-deduplicated) and unique-TCR levels
    return pd.DataFrame([
        {"test": "One-way ANOVA", "statistic": f, "df": f"{df_b}, {df_w}", "p_value": p_a,
         "effect_size": eta2, "effect_size_name": "eta_squared"},
        {"test": "Welch ANOVA", "statistic": welch.statistic, "df": welch.df_num, "p_value": welch.pvalue,
         "effect_size": np.nan, "effect_size_name": ""},
        {"test": "Kruskal-Wallis", "statistic": h, "df": df_b, "p_value": p_kw,
         "effect_size": epsilon2, "effect_size_name": "epsilon_squared"},
        {"test": "Levene (median-centered)", "statistic": lev_w, "df": f"{df_b}, {df_w}", "p_value": p_lev,
         "effect_size": np.nan, "effect_size_name": ""},
    ])


def descriptive(df):
    rows = []
    for s in MAJOR_SPECIES:
        x = df.loc[df["epitope_species"] == s, "cdr3_len"]
        n = len(x)
        se = x.std(ddof=1) / np.sqrt(n)
        rows.append({
            "epitope_species": s, "n": n, "mean": x.mean(), "sd": x.std(ddof=1), "se": se,
            "ci_low": x.mean() - 1.96 * se, "ci_high": x.mean() + 1.96 * se,
            "median": x.median(), "q1": x.quantile(0.25), "q3": x.quantile(0.75),
            "min": x.min(), "max": x.max(),
        })
    return pd.DataFrame(rows).round(4)


def posthoc(df):
    rows = []
    for i, a in enumerate(MAJOR_SPECIES):
        for b in MAJOR_SPECIES[i + 1:]:
            xa = df.loc[df["epitope_species"] == a, "cdr3_len"]
            xb = df.loc[df["epitope_species"] == b, "cdr3_len"]
            r = welch_pair(xa.to_numpy(), xb.to_numpy())
            rows.append({"group1": a, "group2": b, **r})
    out = pd.DataFrame(rows)
    out["p_holm"] = multipletests(out["p_raw"], method="holm")[1]
    out["significant_holm_0.05"] = out["p_holm"] < 0.05
    return out.round(5)


def regression(df):
    model = smf.ols(FORMULA, data=df).fit(cov_type="HC3")
    ci = model.conf_int()
    coef = pd.DataFrame({
        "term": model.params.index,
        "estimate": model.params.values,
        "se_hc3": model.bse.values,
        "ci_low": ci[0].values,
        "ci_high": ci[1].values,
        "p_value": model.pvalues.values,
    })
    coef["ci_low"], coef["ci_high"] = ci[0].values, ci[1].values
    # diagnostics
    bp = het_breuschpagan(model.resid, model.model.exog)[1]
    nk = stats.normaltest(model.resid)[1]
    vif = [variance_inflation_factor(model.model.exog, i) for i in range(1, model.model.exog.shape[1])]
    diag = pd.DataFrame([
        {"metric": "R2", "value": model.rsquared},
        {"metric": "Adj_R2", "value": model.rsquared_adj},
        {"metric": "n", "value": int(model.nobs)},
        {"metric": "Breusch_Pagan_p", "value": bp},
        {"metric": "Residual_normaltest_p", "value": nk},
        {"metric": "Max_VIF", "value": float(max(vif))},
        {"metric": "Residual_skew", "value": float(stats.skew(model.resid))},
        {"metric": "Residual_kurtosis", "value": float(stats.kurtosis(model.resid))},
    ])
    return coef.round(5), diag.round(5), model


def make_figures(desc, pairs, coef, out_f):
    # Figure 3: mean CDR3 length with 95% CI
    fig, ax = plt.subplots(figsize=(7, 4.5))
    x = np.arange(len(desc))
    ax.errorbar(x, desc["mean"], yerr=1.96 * desc["se"], fmt="o", capsize=5,
                markersize=8, color="#1f4e79")
    ax.set_xticks(x, desc["epitope_species"])
    ax.set_ylabel("Mean CDR3 length (aa) with 95% CI")
    ax.set_title("In-class baseline: CDR3 length by viral epitope species")
    for i, (m, n) in enumerate(zip(desc["mean"], desc["n"])):
        ax.annotate(f"{m:.2f}\nn={n:,}", (i, m), textcoords="offset points",
                    xytext=(0, 12), ha="center", fontsize=8)
    ax.set_ylim(desc["mean"].min() - 0.25, desc["mean"].max() + 0.35)
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_f / "fig03_baseline_mean_ci.png", dpi=150)
    plt.close(fig)

    # Figure 4: pairwise mean differences (Welch 95% CI, Holm-adjusted p)
    p = pairs.iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    y = np.arange(len(p))
    ax.errorbar(p["mean_diff"], y, xerr=[p["mean_diff"] - p["ci_low"], p["ci_high"] - p["mean_diff"]],
                fmt="o", capsize=4, color="#c44e52")
    ax.axvline(0, ls="--", color="grey")
    ax.set_yticks(y, [f"{a} - {b}" for a, b in zip(p["group1"], p["group2"])])
    ax.set_xlabel("Mean difference in CDR3 length (aa), 95% CI")
    for i, row in p.iterrows():
        ax.annotate(f"p_Holm={row['p_holm']:.2g}", (row["ci_high"], i),
                    xytext=(4, 0), textcoords="offset points", va="center", fontsize=8)
    ax.set_title("Pairwise Welch comparisons (Holm-adjusted)")
    ax.grid(axis="x", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_f / "fig04_baseline_pairwise.png", dpi=150)
    plt.close(fig)

    # Figure 5: regression coefficients with 95% CI
    c = coef[coef["term"] != "Intercept"].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    y = np.arange(len(c))
    ax.errorbar(c["estimate"], y, xerr=[c["estimate"] - c["ci_low"], c["ci_high"] - c["estimate"]],
                fmt="s", capsize=4, color="#4c72b0")
    ax.axvline(0, ls="--", color="grey")
    ax.set_yticks(y, [t.replace("Treatment('", "").replace("')]", "]").replace("[T.", "=").replace("C(", "").replace(")", "") for t in c["term"]])
    ax.set_xlabel("Adjusted difference in CDR3 length (aa), 95% CI")
    ax.set_title("Adjusted linear regression (HC3 robust SE; ref: CMV, TRA, MHCI)")
    ax.grid(axis="x", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_f / "fig05_baseline_regression.png", dpi=150)
    plt.close(fig)


def main():
    df = load_major("inclass", dedupe=True)
    desc = descriptive(df)
    desc.to_csv(OUT_T / "table04_baseline_descriptive.csv", index=False)
    tests = omnibus(df)
    tests.to_csv(OUT_T / "table05_baseline_tests.csv", index=False)
    pairs = posthoc(df)
    pairs.to_csv(OUT_T / "table06_baseline_posthoc.csv", index=False)
    coef, diag, model = regression(df)
    coef.to_csv(OUT_T / "table07_baseline_regression.csv", index=False)
    diag.to_csv(OUT_T / "table08_baseline_regression_diag.csv", index=False)

    # sensitivity: alternative analysis units
    sens = []
    raw = prepare(load_raw("inclass"))
    raw = raw[raw["epitope_species"].isin(MAJOR_SPECIES)]
    for label, d in [("raw_records", raw),
                     ("unique_tcr_epitope", df),
                     ("unique_tcr", raw.drop_duplicates(["gene", "cdr3"]))]:
        rows = omnibus(d)
        a = rows[rows["test"] == "One-way ANOVA"].iloc[0]
        k = rows[rows["test"] == "Kruskal-Wallis"].iloc[0]
        sens.append({"unit": label, "n": len(d), "anova_F": a["statistic"],
                     "anova_p": a["p_value"], "eta_squared": a["effect_size"],
                     "kruskal_H": k["statistic"], "kruskal_p": k["p_value"]})
    pd.DataFrame(sens).to_csv(OUT_T / "table09_baseline_sensitivity.csv", index=False)

    make_figures(desc, pairs, coef, OUT_F)

    print("Baseline complete.\n")
    print(desc.to_string(index=False))
    print("\n", tests.to_string(index=False))
    print("\n", pairs.to_string(index=False))
    print("\n", coef.to_string(index=False))
    print("\n", diag.to_string(index=False))
    print("\n", pd.DataFrame(sens).to_string(index=False))


if __name__ == "__main__":
    main()
