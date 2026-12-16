"""Verification against the supplied workbooks and committed Step 2 CSVs.

Run after 03_transfer.py, from the repository root: python project/test_transfer.py -v
"""
from importlib import import_module
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy import stats

from common import FILES, MAJOR_SPECIES, OUT_T

transfer = import_module("03_transfer")


def table(number, dataset=None):
    frame = pd.read_csv(next(OUT_T.glob(f"table{number:02d}_*.csv")))
    if dataset is None:
        return frame
    return frame[frame.dataset == dataset].reset_index(drop=True)


class TransferTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = {k: transfer.read_course_file(k) for k in FILES}
        cls.rows, cls.pairs = transfer.cohorts(cls.files)

    def test_baseline_tables_04_to_09(self):
        # Compare all published columns at Step 2 precision, allowing tiny floating-point drift.
        for old, new in [(4, 15), (5, 16), (6, 17), (7, 18), (8, 19), (9, 20)]:
            with self.subTest(table=old):
                expected, actual = table(old), table(new, "inclass")
                if old == 5:  # Step 3 also supplies the Welch denominator df.
                    actual.loc[actual.test == "Welch ANOVA", "df"] = "3.0"
                if old == 7:
                    actual.loc[actual.p_underflow, "p_value"] = 0
                if old == 8:
                    values = actual.iloc[0].replace("<1e-300", 0)
                    actual = pd.DataFrame({"metric": expected.metric,
                                           "value": expected.metric.map(values).astype(float)})
                actual = actual[expected.columns]
                if old in (6, 7, 8):
                    actual = actual.round(5)
                pd.testing.assert_frame_equal(actual, expected, check_dtype=False,
                                              check_exact=False, atol=1e-14, rtol=1e-10)

    def test_exclusions_and_first_record(self):
        source = self.files["inclass"]
        flow = table(10).set_index("dataset")
        self.assertEqual(flow.n_pairs.to_dict(), {"inclass": 20091, "outclass": 53970,
                                                 "outonly": 33879, "tcr_disjoint": 31593})
        for name, data in self.pairs.items():
            self.assertFalse(data.duplicated(transfer.PAIR).any())
            self.assertEqual(len(data), flow.at[name, "n_pairs"])
            expected = self.rows[name].drop_duplicates(transfer.PAIR).reset_index(drop=True)
            pd.testing.assert_frame_equal(data, expected)
        for name, key in [("outonly", transfer.PAIR), ("tcr_disjoint", transfer.TCR)]:
            # Independent set subtraction on the deduplicated data.
            seen = set(source[key].itertuples(index=False, name=None))
            full = self.pairs["outclass"]
            expected = full.loc[[r not in seen for r in full[key].itertuples(index=False, name=None)]]
            pd.testing.assert_frame_equal(self.pairs[name], expected.reset_index(drop=True))
        a, b = self.pairs["inclass"], self.pairs["outclass"]
        self.assertEqual(len(a.merge(b, on=transfer.PAIR)), len(a))
        self.assertEqual(len(a) + len(self.pairs["outonly"]), len(b))

    def test_fields_and_missingness(self):
        audit = table(11).set_index("field")
        for col in transfer.PAIR + [transfer.GROUP, "mhc_class"]:
            self.assertEqual(audit.at[col, "inclass_missing_raw"], 0)
            self.assertEqual(audit.at[col, "outclass_missing_raw"], 0)
            self.assertEqual(audit.at[col, "discordant_first_values"], 0)
        raw = self.files["inclass"].drop(columns=["cdr3_len", "valid_cdr3"]).copy()
        raw.loc[0, "cdr3"] = np.nan
        with patch.object(transfer, "load_raw", return_value=raw):
            with self.assertRaisesRegex(ValueError, "missing cdr3"):
                transfer.read_course_file("inclass")

    def test_distribution_accounting(self):
        levels, shifts = table(13), table(14)
        self.assertEqual(set(levels.field), set(transfer.FACTORS))
        for field, part in levels.groupby("field"):
            for name in transfer.PRIMARY:
                self.assertEqual(part[name + "_n"].sum(), len(self.pairs[name]))
                self.assertAlmostEqual(part[name + "_pct"].sum(), 100)
            for name in ("outclass", "outonly"):
                tv = (part[name + "_pct"] - part.inclass_pct).abs().sum() / 2
                row = shifts[(shifts.field == field) & (shifts.dataset == name)]
                self.assertAlmostEqual(row.tv_pct.item(), tv)

    def test_welch_and_holm(self):
        for name, df in self.pairs.items():
            groups = {s: df.loc[df.epitope_species == s, "cdr3_len"] for s in MAJOR_SPECIES}
            tests = table(16, name).set_index("test")
            desc = table(15, name).set_index("epitope_species")
            self.assertEqual(desc.n.sum(), len(df))
            for virus, group in groups.items():
                self.assertAlmostEqual(desc.at[virus, "mean"], group.mean(), delta=.000051)
            welch = stats.f_oneway(*groups.values(), equal_var=False)
            np.testing.assert_allclose(tests.at["Welch ANOVA", "p_value"], welch.pvalue, rtol=1e-9)
            post = table(17, name)
            self.assertEqual(len(post), 6)
            for row in post.itertuples():
                result = stats.ttest_ind(groups[row.group1], groups[row.group2], equal_var=False)
                np.testing.assert_allclose(result.pvalue, row.p_raw, rtol=1e-9)
                np.testing.assert_allclose(result.confidence_interval(), [row.ci_low, row.ci_high])
            ordered = post.sort_values("p_raw")
            holm = np.minimum(1, np.maximum.accumulate(ordered.p_raw.to_numpy() * np.arange(6, 0, -1)))
            np.testing.assert_allclose(ordered.p_holm, holm)
            np.testing.assert_array_equal(ordered["significant_holm_0.05"], holm < .05)

    def test_ols_and_hc3(self):
        # Matrix calculation, independent of the Step 2 formula and statsmodels fit.
        for name, d in self.pairs.items():
            x = np.column_stack([np.ones(len(d)), *[d.epitope_species == s for s in MAJOR_SPECIES[1:]],
                                 d.gene == "TRB", d.mhc_class == "MHCII"])
            y = d.cdr3_len.to_numpy()
            projection = np.linalg.solve(x.T @ x, x.T)
            beta = projection @ y
            leverage = np.sum(x * projection.T, axis=1)
            scaled = (y - x @ beta) / (1 - leverage)
            se = np.linalg.norm(projection * scaled, axis=1)
            reg = table(18, name).set_index("term").loc[list(transfer.TERMS)]
            np.testing.assert_allclose(reg.estimate, beta, atol=5.01e-6)
            np.testing.assert_allclose(reg.se_hc3, se, atol=5.01e-6)
            self.assertEqual(table(19, name).n.item(), len(d))


if __name__ == "__main__":
    unittest.main()
