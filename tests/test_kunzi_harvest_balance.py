"""Pure computation/source-gate tests. Fixtures are not ecological results."""
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "analyze_kunzi_harvest_balance.py"
SPEC = importlib.util.spec_from_file_location("kunzi_harvest_balance", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class HarvestBalanceTests(unittest.TestCase):
    def test_signed_budget_preserves_loss_and_negative_surplus(self):
        control = np.array([5., 10., 15., 20.])
        drought = np.array([4., 8., 12., 18.])
        np.testing.assert_allclose(MODULE.budgets(control, drought), [6., -2., 8.])
        np.testing.assert_allclose(MODULE.budgets(control, drought)[2], (control - drought).sum())

    def test_area_equal_habitat_weight_and_row_shuffle(self):
        # Unequal species counts make an erroneous equal-species average detectable.
        rows = []
        for treatment in MODULE.TREATMENTS:
            for p in range(3):
                for h, habitat in enumerate(MODULE.HABITATS):
                    for s in range(h + 1):
                        row = {"treatment": treatment, "plot": f"{treatment}_{p}",
                               "subplot.type": habitat}
                        row.update({column: 0.54 * (p + 1) for column in MODULE.BIOMASS})
                        rows.append(row)
        data = pd.DataFrame(rows)
        arrays, ids = MODULE.aggregate_plot_yields(data)
        shuffled, shuffled_ids = MODULE.aggregate_plot_yields(data.sample(frac=1, random_state=79))
        self.assertEqual(ids, shuffled_ids)
        for t in MODULE.TREATMENTS:
            np.testing.assert_allclose(arrays[t], shuffled[t])
            np.testing.assert_allclose(arrays[t][0, :, 0], [2.5, 1., 2., 3., 4.])

    def test_bootstrap_keeps_habitat_harvest_vector_and_shared_control(self):
        offsets = np.arange(20, dtype=float).reshape(5, 4)
        arrays = {t: np.array([offsets + p * 100 + i * 1000 for p in range(3)])
                  for i, t in enumerate(MODULE.TREATMENTS)}
        means, indices = MODULE.bootstrap_plot_means(arrays, n_boot=40, seed=1)
        for t in MODULE.TREATMENTS:
            for b in range(40):
                np.testing.assert_allclose(means[t][b] - means[t][b, 0, 0], offsets)
        # Fixed drought arms isolate the same sampled control vector in all comparisons.
        for t in MODULE.TREATMENTS[1:]:
            arrays[t][:] = offsets + 500
        shared, _ = MODULE.bootstrap_plot_means(arrays, n_boot=40, seed=1)
        reference = MODULE.budgets(shared["t0"], shared["t2"])
        for t in ("t3", "t4"):
            np.testing.assert_array_equal(reference, MODULE.budgets(shared["t0"], shared[t]))
        again, same_indices = MODULE.bootstrap_plot_means(arrays, n_boot=40, seed=1)
        np.testing.assert_array_equal(indices["t0"], same_indices["t0"])

    def test_ratio_gate_is_strict_positive_and_95_percent(self):
        point = np.array([2., -1., 3.])
        draws = np.tile(point, (100, 1))
        draws[:6, 0] = 0
        self.assertIsNone(MODULE.ratio_summary(point, draws)["point"])
        draws[5, 0] = 2
        self.assertEqual(MODULE.ratio_summary(point, draws)["point"], -0.5)
        self.assertIsNone(MODULE.ratio_summary(np.array([0., 1., -1.]), draws)["point"])

    def test_source_gate_stops_before_parser_for_missing_and_changed_files(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source"
            source.mkdir()
            with patch.object(MODULE, "validate_cohort", side_effect=AssertionError("must not parse")):
                self.assertEqual(MODULE.main(["--source-dir", str(source), "--output-dir", str(root / "missing")]), 2)
                for filename in MODULE.EXPECTED_INPUTS:
                    (source / filename).write_bytes(b"unverified fixture\n")
                self.assertEqual(MODULE.main(["--source-dir", str(source), "--output-dir", str(root / "changed")]), 2)
            receipt = json.loads((root / "changed" / "kunzi_harvest_balance_receipt.json").read_text())
            self.assertFalse(receipt["analysis_performed"])
            self.assertEqual(receipt["empirical_analyses_executed"], 0)
            self.assertEqual(receipt["artifacts"], [])
            self.assertTrue(all(f["status"] == "mismatch" for f in receipt["inputs"].values()))

    def test_nonempty_output_is_untouched_before_source_verification(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "prior_success"
            output.mkdir()
            originals = {
                "kunzi_harvest_balance_v1.json": b'{"status":"previous_success"}\n',
                "kunzi_harvest_balance_receipt.json": b'{"analysis_performed":true}\n',
            }
            for name, content in originals.items():
                (output / name).write_bytes(content)
            with patch.object(MODULE, "verify_sources", side_effect=AssertionError("must not verify")):
                status = MODULE.main(["--source-dir", str(root / "missing_source"),
                                      "--output-dir", str(output)])
            self.assertEqual(status, 4)
            self.assertEqual({p.name: p.read_bytes() for p in output.iterdir()}, originals)


if __name__ == "__main__":
    unittest.main()
