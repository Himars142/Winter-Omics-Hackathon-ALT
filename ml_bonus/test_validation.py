"""Small synthetic checks. Run with the ML environment from ml_bonus/."""

import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
import train
from build_dataset import reference_features


class Validation(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame(
            {
                "amplicon_id": np.repeat(np.arange(10), 2),
                "strand": ["fwd", "rev"] * 10,
                "run_len": 4,
                "rate_blood": np.linspace(0.01, 0.20, 20),
                "rate_tumor": np.linspace(0.04, 0.21, 20),
            }
        )

    def test_reference_scoring_needs_no_targets(self):
        panel = pd.DataFrame([{"amplicon_id": "amp", "amp_start": 0, "amp_end": 30, "pool": "1"}])
        site = pd.DataFrame(
            [
                {
                    "hp_id": "run",
                    "chrom": "chr1",
                    "start": 10,
                    "end": 14,
                    "base": "G",
                    "length": 4,
                    "gene": "gene",
                    "amplicon_id": "amp",
                    "left_flank": "ACGTACGTAC",
                    "right_flank": "TGCATGCATG",
                }
            ]
        )
        features = reference_features(site, panel)
        flanks = site[["hp_id", "left_flank", "right_flank"]]
        scored = train.strand_table(features, flanks)
        self.assertEqual(scored.base_read.tolist(), ["G", "C"])
        self.assertEqual(scored.dist_read_start.tolist(), [10, 16])
        self.assertNotIn("y", scored)

        features["weight"] = 2
        for strand in ("fwd", "rev"):
            for group in ("blood", "tumor"):
                features[f"rate_{strand}_{group}"] = 0.1
        labelled = train.strand_table(train.add_strand_targets(features), flanks)
        pd.testing.assert_frame_equal(scored, labelled[scored.columns])

    def test_held_out_values_do_not_change_training_targets(self):
        for data in (self.data, self.data.drop(columns="strand")):
            idx = np.arange(12)
            expected = train.fold_targets(data, idx)
            changed = data.copy()
            changed.loc[12:, ["rate_blood", "rate_tumor"]] = 0.001
            actual = train.fold_targets(changed, idx)
            np.testing.assert_allclose(expected[idx], actual[idx])
            self.assertFalse(np.allclose(expected[12:], actual[12:]))

    def test_folds_keep_strands_together(self):
        seen = []
        for a, b, te in train.folds(self.data, "amplicon_id"):
            self.assertFalse(set(a.amplicon_id) & set(b.amplicon_id))
            seen.extend(te)
        self.assertEqual(sorted(seen), list(range(len(self.data))))

    def test_control_uses_lightgbm(self):
        with patch.object(
            train, "fit_lgbm", side_effect=lambda a, b, n, c: b.index.to_numpy()
        ) as fit:
            result = train.shuffled_control(self.data, "amplicon_id", [], [], n_rep=2)
        self.assertEqual(fit.call_count, 10)
        self.assertEqual(result["model"], "lgbm")

    def test_paired_interval_identical_predictions(self):
        y = self.data.rate_blood.to_numpy()
        groups = self.data.amplicon_id.to_numpy()
        self.assertEqual(train.boot_ci(y, y, groups, n=20, comparator=y), [0.0, 0.0])


if __name__ == "__main__":
    unittest.main()
