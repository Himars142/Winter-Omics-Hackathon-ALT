"""Tests for sample adjustment and strand-specific backgrounds."""

import sys
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from call_qc import check_strands, sample_scales


class CallQC(unittest.TestCase):
    def test_scale_excludes_target_and_carriers(self):
        df = pd.DataFrame(
            [
                {
                    "sample": i,
                    "hp_id": j,
                    "group": "tumor",
                    "depth": 300,
                    "carrier": j == 31,
                    "discordant": 0.02 if i else 0.04,
                }
                for i in range(16)
                for j in range(32)
            ]
        )
        df.loc[0, "discordant"] = 0.8
        scales = sample_scales(df)
        self.assertAlmostEqual(scales[0], 2)
        self.assertAlmostEqual(scales[32], 1)
        df.loc[1, "depth"] = 99
        self.assertAlmostEqual(sample_scales(df)[0], 1)

    def test_both_strands_must_exceed_peer_background(self):
        t = pd.DataFrame(
            [
                {
                    "sample": i,
                    "group": "blood",
                    "hp_id": "a",
                    "delta": -1,
                    "carrier": False,
                    "alt_fwd": 3,
                    "alt_rev": 15,
                    "depth_fwd": 100,
                    "depth_rev": 100,
                }
                for i in range(16)
            ]
        )
        t.loc[0, "alt_fwd"] = 25
        check_strands(t, t.index == 0)
        self.assertFalse(t.at[0, "strand_excess"])
        t.loc[0, "alt_rev"] = 20
        check_strands(t, t.index == 0)
        self.assertTrue(t.at[0, "strand_excess"])
        t.loc[1, "carrier"] = True
        check_strands(t, t.index == 0)
        self.assertTrue(pd.isna(t.at[0, "strand_excess"]))

    def test_unavailable_strand_is_unclassified(self):
        from call_qc import assign_classes
        from s07_call import call

        t = pd.DataFrame(
            [
                {
                    "sample": "T001",
                    "hp_id": "a",
                    "group": "tumor",
                    "delta": 1,
                    "depth": 300,
                    "alt": 90,
                    "depth_fwd": 150,
                    "depth_rev": 150,
                    "alt_fwd": 45,
                    "alt_rev": 45,
                    "af": 0.3,
                    "sample_scale": 1.0,
                    "carrier": False,
                }
            ]
        )
        model = pd.DataFrame(
            [{"hp_id": "a", "group": "tumor", "delta": 1, "mu": 0.01, "kappa": 100}]
        )
        result = call(t, model)
        self.assertTrue(result.at[0, "candidate"])
        self.assertFalse(result.at[0, "real"])
        empty = pd.DataFrame(columns=["label", "confidence", "evidence"])
        obs = assign_classes(result, empty)
        self.assertTrue(pd.isna(obs.at[0, "class"]))
        self.assertEqual(obs.at[0, "evidence"], "insufficient strand background")
        model.loc[0, "mu"] = float("nan")
        with self.assertRaisesRegex(ValueError, "noise model"):
            call(t, model)

    def test_review_uses_shared_signals_and_rate(self):
        from call_qc import sample_review

        rows = [
            {
                "sample": letter + str(i),
                "group": group,
                "hp_id": j,
                "delta": -1,
                "sample_scale": 1.0,
                "alt": 1,
                "candidate": (i == 1 and j < 2) or (letter == "T" and i == 2 and j < 5),
            }
            for letter, group in [("T", "tumor"), ("B", "blood")]
            for i in range(20)
            for j in range(10)
        ]
        summary = sample_review(pd.DataFrame(rows))
        self.assertEqual(summary.review.sum(), 3)
        self.assertTrue(summary.loc[("tumor", "T2"), "high_burden"])
        self.assertEqual(summary.loc[("blood", "B1"), "shared_barcode_hits"], 2)
