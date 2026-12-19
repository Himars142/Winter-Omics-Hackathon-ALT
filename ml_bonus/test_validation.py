"""Small synthetic checks. Run with the ML environment from ml_bonus/."""
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

import train


class Validation(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame({
            "amplicon_id": np.repeat(np.arange(10), 2),
            "strand": ["fwd", "rev"] * 10, "run_len": 4,
            "rate_blood": np.linspace(.01, .20, 20),
            "rate_tumor": np.linspace(.04, .21, 20),
        })

    def test_held_out_values_do_not_change_training_targets(self):
        for data in (self.data, self.data.drop(columns="strand")):
            idx = np.arange(12)
            expected = train.fold_targets(data, idx)
            changed = data.copy()
            changed.loc[12:, ["rate_blood", "rate_tumor"]] = .001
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
        with patch.object(train, "fit_lgbm", side_effect=lambda a, b, n, c: b.index.to_numpy()) as fit:
            result = train.shuffled_control(self.data, "amplicon_id", [], [], n_rep=2)
        self.assertEqual(fit.call_count, 10)
        self.assertEqual(result["model"], "lgbm")

    def test_paired_interval_identical_predictions(self):
        y = self.data.rate_blood.to_numpy()
        groups = self.data.amplicon_id.to_numpy()
        self.assertEqual(train.boot_ci(y, y, groups, n=20, comparator=y), [0., 0.])


if __name__ == "__main__":
    unittest.main()
