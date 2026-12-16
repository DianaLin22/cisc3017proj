"""Step 3. Refit the Step 2 analysis on nested course datasets.

From the repository root, run: python project/03_transfer.py
The in-class file is the exclusion list, including records outside the four groups.
Only outputs/tables/table10..21 and outputs/figures/fig06..09 are written.
"""
from importlib import import_module
from itertools import combinations

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.diagnostic import het_breuschpagan
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.oneway import anova_oneway

from common import FILES, MAJOR_SPECIES, OUT_F, OUT_T, RENAME, SEED, load_raw, prepare
from transfer_plots import make_figures

# The filename starts with a digit, so it cannot appear in a normal import.
baseline = import_module("02_baseline")
TCR = ["gene", "cdr3"]
PAIR = TCR + ["epitope"]
GROUP = "epitope_species"
PRIMARY = ("inclass", "outclass", "outonly")
FACTORS = (GROUP, "epitope", "gene", "mhc_class", "score", "reference")
TERMS = {
    "Intercept": "Intercept",
    **{f"{baseline.C_SPECIES}[T.{s}]": f"{s} vs CMV" for s in MAJOR_SPECIES[1:]},
    f"{baseline.C_GENE}[T.TRB]": "TRB vs TRA",
    f"{baseline.C_MHC}[T.MHCII]": "MHCII vs MHCI",
}


def read_course_file(name):
    """Check that the course coding has not changed before applying common.prepare."""
    df = load_raw(name)
    if not df.columns.is_unique or set(df.columns) != set(RENAME.values()):
        raise ValueError(f"{name}: unexpected fields after applying common.RENAME")
    # Do not coerce missing sequences to strings or let OLS silently drop observations.
    for col in PAIR + [GROUP, "mhc_class"]:
        if df[col].isna().any() or df[col].str.strip().eq("").any():
            raise ValueError(f"{name}: missing {col}, review Step 2 eligibility before transfer")
    for col, allowed in [("gene", {"TRA", "TRB"}), ("mhc_class", {"MHCI", "MHCII"}),
                         ("score", {0, 1, 2, 3})]:
        if not set(df[col].dropna()).issubset(allowed):
            raise ValueError(f"{name}: unexpected coding in {col}")
    if not set(MAJOR_SPECIES).issubset(df[GROUP].unique()):
        raise ValueError(f"{name}: check the four epitope species labels")
    return prepare(df)


def key_index(df, key):
    return pd.MultiIndex.from_frame(df[key])


def exclude_seen(df, source, key):
    """Anti-join without matching on study, score, MHC allele or row order."""
    return df.loc[~key_index(df, key).isin(key_index(source, key))].copy()


def cohorts(files):
    """Return pre-deduplication records and unique pairs in workbook order."""
    rows = {name: df.loc[df[GROUP].isin(MAJOR_SPECIES)].copy() for name, df in files.items()}
    rows["outonly"] = exclude_seen(rows["outclass"], files["inclass"], PAIR)
    rows["tcr_disjoint"] = exclude_seen(rows["outonly"], files["inclass"], TCR)
    pairs = {name: df.drop_duplicates(PAIR, keep="first").reset_index(drop=True)
             for name, df in rows.items()}
    for name, df in pairs.items():
        if df.groupby(GROUP).size().reindex(MAJOR_SPECIES, fill_value=0).min() < 2:
            raise ValueError(f"{name}: too few observations for at least one group")
    return rows, pairs


def flow_table(files, rows, pairs):
    result = []
    for name, df in pairs.items():
        source = "inclass" if name == "inclass" else "outclass"
        major_n = len(rows[source])
        result.append(dict(
            dataset=name, source_rows=len(files[source]), four_virus_rows=major_n,
            excluded_as_seen_rows=major_n - len(rows[name]), eligible_rows=len(rows[name]),
            duplicate_rows_removed=len(rows[name]) - len(df), n_pairs=len(df),
            n_unique_tcr=len(df.drop_duplicates(TCR)), n_epitopes=df.epitope.nunique(),
            n_nonmissing_references=df.reference.nunique(),
            flagged_nonstandard_cdr3=int((~df.valid_cdr3).sum()),
        ))
    return pd.DataFrame(result)


def field_table(files, pairs):
    """Audit raw missingness and changes in the first retained row for shared keys."""
    shared = pairs["inclass"].merge(pairs["outclass"], on=PAIR, validate="1:1")
    result = []
    for original, col in RENAME.items():
        mismatches = 0
        if col not in PAIR:
            a, b = shared[col + "_x"], shared[col + "_y"]
            mismatches = int((~(a.eq(b) | (a.isna() & b.isna()))).sum())
        result.append({
            "source_field": original, "field": col,
            **{f"{k}_dtype": str(d[col].dtype) for k, d in files.items()},
            **{f"{k}_missing_raw": d[col].isna().sum() for k, d in files.items()},
            **{f"{k}_missing_pairs": d[col].isna().sum() for k, d in pairs.items()},
            "shared_pairs": len(shared), "discordant_first_values": mismatches,
        })
    return pd.DataFrame(result)


def overlap_table(files, pairs):
    """Keep the Step 1 four-field key separate from the Step 2 analysis unit."""
    checks = [("all", "all", PAIR + ["mhc_a"]), ("all", "all", PAIR)]
    for name in ("outclass", "outonly", "tcr_disjoint"):
        checks.extend([("inclass", name, k) for k in (PAIR, TCR, ["epitope"], ["reference"])])
    checks.extend([("all", name, k) for name in ("outonly", "tcr_disjoint") for k in (PAIR, TCR)])
    result = []
    for source, target, key in checks:
        left = files["inclass"] if source == "all" else pairs[source]
        right = files["outclass"] if target == "all" else pairs[target]
        a = key_index(left.dropna(subset=key), key).unique()
        b = key_index(right.dropna(subset=key), key)
        shared = len(a.intersection(b.unique()))
        result.append(dict(
            source="inclass_all" if source == "all" else source,
            target="outclass_all" if target == "all" else target,
            key="+".join(key), source_unique=len(a), target_unique=b.nunique(),
            shared_unique=shared, pct_source_found=100 * shared / len(a) if len(a) else np.nan,
            target_rows_with_shared_key=int(b.isin(a).sum()),
        ))
    return pd.DataFrame(result)


def composition(pairs):
    """Absolute shares, percentage-point changes and total variation on union support."""
    levels, shifts = [], []
    for field in FACTORS:
        counts = {
            name: pairs[name][field].astype("string").fillna("(missing)").value_counts()
            for name in PRIMARY
        }
        tab = pd.DataFrame(counts).fillna(0).astype(int).sort_index()
        tab.index.name = "level"
        tab = tab.rename(columns=lambda k: f"{k}_n")
        tab.insert(0, "field", field)
        for name in PRIMARY:
            pct = tab[f"{name}_n"] * 100 / len(pairs[name])
            tab[f"{name}_pct"] = pct
            if name != "inclass":
                delta = pct - tab["inclass_pct"]
                tab[f"{name}_minus_inclass_pp"] = delta
                largest = delta.abs().idxmax()
                shifts.append(dict(
                    field=field, dataset=name, tv_pct=delta.abs().sum() / 2,
                    largest_shift_level=largest, shift_pp=delta[largest],
                    levels_inclass=len(counts["inclass"]), levels_target=len(counts[name]),
                    new_levels=len(counts[name].index.difference(counts["inclass"].index)),
                ))
        levels.append(tab.reset_index())
    return pd.concat(levels, ignore_index=True), pd.DataFrame(shifts)


def refit(df):
    """Use the baseline estimators. Keep unrounded p-values for multiplicity and export."""
    desc = baseline.descriptive(df)
    by_group = df.groupby(GROUP)
    for col, level, label in [("gene", "TRB", "TRB"), ("mhc_class", "MHCII", "MHCII"),
                              ("score", 0, "score0")]:
        shares = by_group[col].apply(lambda s: 100 * s.eq(level).mean())
        desc[f"pct_{label}"] = desc[GROUP].map(shares)
    groups = {s: df.loc[df[GROUP] == s, "cdr3_len"].to_numpy() for s in MAJOR_SPECIES}
    tests = baseline.omnibus(df)
    # Table 5 gives only the numerator df for Welch. Also record the denominator here.
    welch = anova_oneway(list(groups.values()), use_var="unequal")
    tests.loc[tests.test == "Welch ANOVA", "df"] = f"{welch.df_num:g}, {welch.df_denom:.6f}"

    # Step 2's posthoc() rounds p-values to 5 decimal places. Call its estimator directly.
    post = pd.DataFrame([{"group1": a, "group2": b, **baseline.welch_pair(groups[a], groups[b])}
                         for a, b in combinations(MAJOR_SPECIES, 2)])
    post["p_holm"] = multipletests(post.p_raw, method="holm")[1]
    post["significant_holm_0.05"] = post.p_holm < 0.05

    coef, diag, model = baseline.regression(df)
    if int(model.nobs) != len(df) or set(coef.term) != set(TERMS):
        raise ValueError("Step 2 regression terms or analysis population changed")
    coef.insert(1, "contrast", coef.term.map(TERMS))
    # HC3 uses a two-sided normal reference. Retain log10(p) even for p below float range.
    coef["p_value"] = model.pvalues.to_numpy()
    coef["log10_p"] = (np.log(2) + stats.norm.logsf(abs(model.tvalues))) / np.log(10)
    coef["p_underflow"] = coef.p_value.eq(0)
    coef["p_display"] = coef.p_value.map(lambda p: f"{p:.5g}" if p else "<1e-300")
    coef.loc[coef.p_underflow, "p_value"] = np.nan
    diag = diag.set_index("metric").value.to_dict()
    diag["Breusch_Pagan_p"] = het_breuschpagan(model.resid, model.model.exog)[1]
    normal = stats.normaltest(model.resid)
    diag["Residual_normaltest_p"] = normal.pvalue if normal.pvalue else "<1e-300"
    # Chi-squared survival probability with two df is exp(-K2/2).
    diag["Residual_normaltest_log10_p"] = -normal.statistic / (2 * np.log(10))
    return desc, tests, post, coef, pd.DataFrame([diag])


def sensitivity(rows, pairs):
    """Repeat the Step 2 alternatives after any exclusion, never before it."""
    results = []
    for name, raw in rows.items():
        for unit, d in [("raw_records", raw), ("unique_tcr_epitope", pairs[name]),
                        ("unique_tcr", raw.drop_duplicates(TCR))]:
            tests = baseline.omnibus(d).set_index("test")
            a, k = tests.loc["One-way ANOVA"], tests.loc["Kruskal-Wallis"]
            results.append(dict(
                dataset=name, unit=unit, n=len(d), anova_F=a.statistic,
                anova_p=a.p_value, eta_squared=a.effect_size, kruskal_H=k.statistic,
                kruskal_p=k.p_value, welch_p=tests.loc["Welch ANOVA", "p_value"],
            ))
    return pd.DataFrame(results)


def side_by_side(fits):
    """A compact comparison, with one column per population and explicit units."""
    result = {}
    for name, (desc, tests, post, coef, diag) in fits.items():
        t = tests.set_index("test")
        result[name] = {
            "n_pairs": desc.n.sum(),
            **{f"mean_aa {r.epitope_species}": r.mean for r in desc.itertuples()},
            "ANOVA F": t.loc["One-way ANOVA", "statistic"],
            "ANOVA p": t.loc["One-way ANOVA", "p_value"],
            "eta_squared": t.loc["One-way ANOVA", "effect_size"],
            "Welch F": t.loc["Welch ANOVA", "statistic"],
            "Welch p": t.loc["Welch ANOVA", "p_value"],
            "Kruskal-Wallis H": t.loc["Kruskal-Wallis", "statistic"],
            "Kruskal-Wallis p": t.loc["Kruskal-Wallis", "p_value"],
            "epsilon_squared": t.loc["Kruskal-Wallis", "effect_size"],
            "Levene p": t.loc["Levene (median-centered)", "p_value"],
            **{f"diff_aa {r.group1} - {r.group2}": r.mean_diff for r in post.itertuples()},
            **{f"Holm p {r.group1} - {r.group2}": r.p_holm for r in post.itertuples()},
            **{f"adjusted_aa {r.contrast}": r.estimate for r in coef.itertuples()},
            "R2": diag.R2.iloc[0], "Adj_R2": diag.Adj_R2.iloc[0],
        }
    return pd.DataFrame(result).rename_axis("metric").reset_index()


def analyse(files):
    rows, pairs = cohorts(files)
    levels, shifts = composition(pairs)
    fits = {k: refit(df) for k, df in pairs.items()}
    tables = {
        "10_flow": flow_table(files, rows, pairs),
        "11_fields": field_table(files, pairs),
        "12_overlap": overlap_table(files, pairs),
        "13_composition": levels, "14_shift": shifts,
    }
    for i, key in enumerate(["15_descriptive", "16_tests", "17_posthoc",
                             "18_regression", "19_diagnostics"]):
        table = pd.concat({name: fit[i] for name, fit in fits.items()}, names=["dataset"])
        tables[key] = table.droplevel(1).reset_index()
    tables["20_sensitivity"] = sensitivity(rows, pairs)
    tables["21_comparison"] = side_by_side(fits)
    return tables


def main():
    np.random.seed(SEED)
    tables = analyse({k: read_course_file(k) for k in FILES})
    for key, data in tables.items():
        number, label = key.split("_", 1)
        data.to_csv(OUT_T / f"table{number}_transfer_{label}.csv", index=False)
    make_figures(tables, OUT_F)
    print(tables["10_flow"].to_string(index=False))
    print(tables["21_comparison"].to_string(index=False))
    print("Step 3 complete. The full out-of-class sample includes in-class pairs.")
    print("Use outonly for pair exclusion and tcr_disjoint for the stricter check.")


if __name__ == "__main__":
    main()
