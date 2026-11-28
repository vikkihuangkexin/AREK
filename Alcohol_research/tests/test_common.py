"""Unit tests of the shared functions (no data files needed). Run: python -m unittest discover -s tests"""
import sys, unittest
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import compositional as C, models as M, function_overlap as FO, diversity as DV   # noqa: E402


class TestCompositional(unittest.TestCase):
    def test_clr_rows_centred_and_filter(self):
        rng = np.random.default_rng(1)
        X = pd.DataFrame(rng.poisson(20, (30, 8)), columns=list("abcdefgh")).astype(float)
        X["rare"] = 0.0; X.loc[0, "rare"] = 1
        Y, ft = C.filter_and_clr(X)
        self.assertNotIn("rare", Y.columns)
        self.assertTrue(np.allclose(Y.sum(axis=1), 0))

    def test_silva_label(self):
        self.assertEqual(C.silva_genus_label("d__Bacteria;p__Firmicutes;f__Ruminococcaceae;g__Faecalibacterium"), "Faecalibacterium")
        self.assertEqual(C.silva_genus_label("d__Bacteria;f__Oscillospiraceae;g__UCG-002"), "UCG-002 (Oscillospiraceae)")


class TestModels(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(2); n = 60
        self.meta = pd.DataFrame({"Case": np.tile([0, 1], n // 2), "Study": np.repeat(["s1", "s2"], n // 2)}, index=[f"x{i}" for i in range(n)])
        self.meta["unit_id"] = self.meta.index
        self.Y = pd.DataFrame(rng.normal(size=(n, 5)), index=self.meta.index)
        self.Y[0] += 1.5 * self.meta.Case

    def test_ols_matches_lstsq(self):
        r, d = M.ols_case(self.Y, self.meta)
        X = M.design(self.meta).values
        b = np.linalg.lstsq(X, self.Y.values, rcond=None)[0][1]
        self.assertTrue(np.allclose(r.beta.values, b))
        self.assertEqual(r.method.iloc[0], "OLS_CR1_unit")
        self.assertLess(r.p.iloc[0], 1e-4)

    def test_gate_no_double_arm(self):
        m = self.meta.copy(); m["Case"] = (m.Study == "s2").astype(int)
        r, d = M.ols_case(self.Y, m)
        self.assertTrue((r.method == "not_estimable").all())

    def test_bh(self):
        q = M.bh([0.01, 0.04, 0.03, np.nan])
        self.assertTrue(np.allclose(q.values[:3], [0.03, 0.04, 0.04])); self.assertTrue(np.isnan(q.values[3]))


class TestOverlap(unittest.TestCase):
    def test_hyper(self):
        E, p = FO.hyper(100, 10, 10, 10)
        self.assertAlmostEqual(E, 1.0); self.assertLess(p, 1e-12)
        self.assertEqual(FO.hyper(100, 0, 10, 0)[1], 1.0)

    def test_classify(self):
        _, _, c = FO.classify(np.array([1, -1, 1, 1, 0.1]), np.array([1, -1, -1, 0.1, 1]), np.array([.01, .01, .01, .01, .9]),
                              np.array([.01, .01, .01, .9, .01]), 0.2)
        self.assertEqual(list(c), ["both_up", "both_down", "both_opposite", "only_query", "only_target"])

    def test_category(self):
        self.assertEqual(FO.category("X", "L-arginine biosynthesis I")[0], "amino acid biosynthesis")
        self.assertEqual(FO.category("PWY-5838", "anything")[1], "manual")


class TestDiversity(unittest.TestCase):
    def test_permanova_detects_shift(self):
        rng = np.random.default_rng(3); n = 40
        meta = pd.DataFrame({"Case": np.tile([0, 1], n // 2), "Study": "s"}, index=range(n))
        Z = rng.normal(size=(n, 4)); Z[meta.Case.values == 1, 0] += 3
        D = np.sqrt(((Z[:, None] - Z[None]) ** 2).sum(-1))
        self.assertLess(DV.permanova(D, meta, n_perm=199)["p"], 0.01)


if __name__ == "__main__":
    unittest.main()
