import io
import math
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from qcbench.cli import main, synth  # noqa: E402
from qcbench.core import (limits_from_calibration, limits_from_replicates, read_recovery, recovery_percent,  # noqa: E402
                          summarise_recovery)
from qcbench.dist import t_ppf  # noqa: E402


class Limits(unittest.TestCase):
    def test_replicate_limits_by_hand(self):
        values = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]           # s = 2.160247
        r = limits_from_replicates(values, "Pb")
        s = math.sqrt(28.0 / 6.0)
        self.assertAlmostEqual(r.sd, s)
        self.assertAlmostEqual(r.lod_3s, 3 * s)
        self.assertAlmostEqual(r.loq_10s, 10 * s)
        self.assertAlmostEqual(r.t99, 3.143, places=3)          # seven replicates
        self.assertAlmostEqual(r.mdl_t99, r.t99 * s)
        self.assertEqual(r.notes, [])

    def test_few_replicates_are_noted(self):
        self.assertTrue(any("customary" in n for n in limits_from_replicates([1.0, 1.2, 0.9]).notes))
        with self.assertRaises(ValueError):
            limits_from_replicates([1.0])

    def test_exact_line_has_zero_limits(self):
        c = limits_from_calibration([0, 1, 2, 3, 4], [1, 3, 5, 7, 9], "Cd")
        self.assertAlmostEqual(c.slope, 2.0)
        self.assertAlmostEqual(c.intercept, 1.0)
        self.assertAlmostEqual(c.lod, 0.0)
        self.assertAlmostEqual(c.r_squared, 1.0)

    def test_calibration_limits_by_hand(self):
        x, y = [0, 1, 2, 3], [0.1, 0.9, 2.1, 2.9]              # slope 0.96, intercept 0.06
        c = limits_from_calibration(x, y)
        self.assertAlmostEqual(c.slope, 0.96)
        self.assertAlmostEqual(c.intercept, 0.06)
        sse = sum((yi - (0.06 + 0.96 * xi)) ** 2 for xi, yi in zip(x, y))
        s = math.sqrt(sse / 2)
        self.assertAlmostEqual(c.residual_sd, s)
        self.assertAlmostEqual(c.lod, 3.3 * s / 0.96)
        self.assertAlmostEqual(c.loq, 10 * s / 0.96)

    def test_calibration_rejects_bad_input(self):
        with self.assertRaises(ValueError):
            limits_from_calibration([1, 1, 1], [1, 2, 3])
        with self.assertRaises(ValueError):
            limits_from_calibration([1, 2], [1, 2])


class Recovery(unittest.TestCase):
    def test_recovery_formulas(self):
        self.assertAlmostEqual(recovery_percent("spike", 14.5, 10.0, 5.0), 95.0)
        self.assertAlmostEqual(recovery_percent("crm", 24.0, 25.0), 96.0)
        with self.assertRaises(ValueError):
            recovery_percent("spike", 1.0, 0.0)
        with self.assertRaises(ValueError):
            recovery_percent("other", 1.0, 1.0)

    def test_summary_by_hand(self):
        items = [("a", 90.0), ("b", 100.0), ("c", 110.0), ("d", 125.0)]
        s = summarise_recovery(items, "Pb", "spike")
        self.assertAlmostEqual(s.mean, 106.25)
        sd = math.sqrt(sum((v - 106.25) ** 2 for _, v in items) / 3)
        self.assertAlmostEqual(s.sd, sd)
        half = t_ppf(0.975, 3) * sd / 2
        self.assertAlmostEqual(s.ci_low, 106.25 - half)
        self.assertEqual(s.outside, ["d"])
        self.assertFalse(s.bias_significant)

    def test_significant_bias_is_reported(self):
        items = [(str(i), v) for i, v in enumerate([80.0, 81.0, 79.5, 80.5, 80.2, 79.8])]
        s = summarise_recovery(items, "As", "crm")
        self.assertTrue(s.bias_significant)
        self.assertLess(s.bias, 0)

    def test_single_result(self):
        s = summarise_recovery([("x", 98.0)], "Cd", "crm")
        self.assertTrue(math.isnan(s.sd))
        self.assertFalse(s.bias_significant)

    def test_window_must_be_ordered(self):
        with self.assertRaises(ValueError):
            summarise_recovery([("x", 98.0)], "Cd", "crm", 120, 80)


class CommandLine(unittest.TestCase):
    def test_synth_and_reports(self):
        with tempfile.TemporaryDirectory() as d:
            paths = {}
            for kind in ("replicates", "calibration", "recovery"):
                paths[kind] = os.path.join(d, kind + ".csv")
                with open(paths[kind], "w", encoding="utf-8") as fh:
                    fh.write(synth(kind, 2))
            out = io.StringIO()
            with redirect_stdout(out):
                self.assertEqual(main(["lod", "--replicates", paths["replicates"], "--calibration", paths["calibration"]]), 0)
                self.assertEqual(main(["recovery", paths["recovery"]]), 0)
            text = out.getvalue()
            self.assertIn("MDL", text)
            self.assertIn("Acceptance window: 80% to 120%", text)
            groups = read_recovery(paths["recovery"])
            self.assertEqual(len(groups[("Pb", "spike")]), 8)
            self.assertEqual(len(groups[("Pb", "crm")]), 4)

    def test_errors_give_exit_code_2(self):
        err = io.StringIO()
        with redirect_stderr(err):
            self.assertEqual(main(["lod"]), 2)
        self.assertIn("--replicates", err.getvalue())
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "bad.csv")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("analyte,kind,sample_id,measured,expected\nPb,spike,S1,abc,10\n")
            err = io.StringIO()
            with redirect_stderr(err):
                self.assertEqual(main(["recovery", path]), 2)
            self.assertIn("row 2", err.getvalue())


if __name__ == "__main__":
    unittest.main()
