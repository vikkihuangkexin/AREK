"""Smoke tests: run each module on examples/data into a temporary directory and compare with examples/expected_outputs.
R steps use $RSCRIPT / $RSCRIPT_MMUPHIN (default Rscript); a test is skipped when its R packages are not installed.
Run: python -m unittest discover -s tests"""
import os, subprocess, sys, tempfile, unittest
from pathlib import Path

PKG = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(PKG / "tests"))
from compare_outputs import compare   # noqa: E402

PY = sys.executable; RS = os.environ.get("RSCRIPT", "Rscript"); RSM = os.environ.get("RSCRIPT_MMUPHIN", RS)
EXP = PKG / "examples/expected_outputs"
TMP = Path(tempfile.mkdtemp(prefix="alcohol_examples_"))


def run(*cmd):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", MPLBACKEND="Agg")
    try:
        return subprocess.run([str(c) for c in cmd], cwd=PKG, env=env, capture_output=True, text=True).returncode
    except FileNotFoundError:
        return 3


class TestModules(unittest.TestCase):
    def check(self, module):
        ok, fail, skip, lines = compare(TMP, EXP, [module])
        self.assertEqual(fail, 0, "\n".join(lines)); self.assertGreater(ok, 0)

    def test_03_main_analysis(self):
        self.assertEqual(run(PY, "03_main_analysis/run_example.py", "--out", TMP / "03_main_analysis"), 0); self.check("03_main_analysis")

    def test_05_merged_cohort(self):
        run(RSM, "05_merged_cohort/mmuphin_example.R", "examples/data", TMP / "05_merged_cohort")   # optional
        self.assertEqual(run(PY, "05_merged_cohort/run_example.py", "--out", TMP / "05_merged_cohort"), 0)
        if not (TMP / "05_merged_cohort/mmuphin_adjusted_genus.tsv").exists():
            self.skipTest("MMUPHin not installed: MMUPHin columns cannot be compared")
        self.check("05_merged_cohort")

    def test_06_disease_groups(self):
        self.assertEqual(run(PY, "06_disease_groups/run_example.py", "--out", TMP / "06_disease_groups"), 0); self.check("06_disease_groups")

    def test_07_08_function(self):
        o7 = TMP / "07_function"
        self.assertEqual(run(PY, "07_function/prepare_example.py", "--out", o7), 0)
        rc = run(RS, "07_function/function_example.R", o7, os.environ.get("NCORES", "4"))
        if rc == 3:   # R not available: 08 still runs on the reference 07 tables
            self.assertEqual(run(PY, "08_function_overlap/run_example.py", "--function-dir", EXP / "07_function",
                                 "--out", TMP / "08_function_overlap"), 0)
            self.check("08_function_overlap")
            self.skipTest("R packages for 07 not installed (08 checked on the reference 07 tables)")
        self.assertEqual(rc, 0)
        self.assertEqual(run(PY, "07_function/integrate_example.py", "--out", o7), 0)
        self.check("07_function")
        self.assertEqual(run(PY, "08_function_overlap/run_example.py", "--function-dir", o7, "--out", TMP / "08_function_overlap"), 0)
        self.check("08_function_overlap")


if __name__ == "__main__":
    unittest.main()
