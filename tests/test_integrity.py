"""Guards against silent numerical and input failures."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.optimize import OptimizeResult

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import hplib as h
from s00_prepare import harmonise
from s05_cohort import region_stats, split_groups


class Integrity(unittest.TestCase):
    def test_optimizer_retry_and_failure(self):
        bad = OptimizeResult(success=False, x=np.array([-3.0, 5.0]), message="failure")
        good = OptimizeResult(success=True, x=np.array([-2.0, 4.0]), fun=2.0)
        with patch("scipy.optimize.minimize", side_effect=[bad, good]) as opt:
            self.assertAlmostEqual(h.fit_beta_binomial([1, 2], [20, 20])[1], np.exp(4))
            self.assertEqual(opt.call_args.kwargs["method"], "Nelder-Mead")
        with (
            patch("scipy.optimize.minimize", return_value=bad),
            self.assertRaisesRegex(RuntimeError, "after retry"),
        ):
            h.fit_beta_binomial([1], [20])

    def test_bh_rejects_invalid_probabilities(self):
        for invalid in [np.nan, np.inf, -1.0, 1.1]:
            with self.assertRaises(ValueError):
                h.bh_adjust([1.0e-6, invalid])

    def test_bed_intervals(self):
        with tempfile.TemporaryDirectory() as folder:
            src, dst = Path(folder) / "in", Path(folder) / "out"
            for a, b in [(-1, 3), (4, 2), (2, 2)]:
                src.write_text(f"1\t{a}\t{b}\tfoo\tREF=;OBS=A\tlabel\n")
                with self.assertRaises(ValueError):
                    harmonise(src, dst, {"1": 10})
            self.assertEqual(harmonise(src, dst, {"1": 10}, hotspots=True)[0], 1)

    def test_sample_and_count_integrity(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "counts").mkdir()
            sheet = work / "samples.tsv"
            sheet.write_text("sample\tgroup\nB001\tblood\n")
            path = work / "counts/B001.tsv"
            row = dict.fromkeys(h.COUNT_COLUMNS + h.EXTRA_COLUMNS, 0)
            row.update(hp_id="x", fwd_ref=200)
            runs = [{"hp_id": "x"}]
            for rows in [
                [row, row],
                [dict(row, hp_id="y")],
                [dict(row, fwd_ref=-1)],
                [dict(row, fwd_ref=None)],
                [dict(row, fwd_ref=1.5)],
            ]:
                pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
                with self.assertRaises(ValueError):
                    h.load_counts(work, runs)
            sheet.write_text(sheet.read_text() + "B001\tblood\n")
            with self.assertRaisesRegex(ValueError, "duplicate sample"):
                h.load_counts(work, runs)

    def test_depth_denominators(self):
        run = {
            "hp_id": "x",
            "chrom": "chr1",
            "start": 5,
            "end": 9,
            "base": "G",
            "length": 4,
            "gene": "G",
            "amplicon_id": "one",
            "left_flank": "AC",
            "right_flank": "TT",
        }
        df = pd.DataFrame(
            [dict.fromkeys(h.COUNT_COLUMNS + ["n_" + b for b in h.BINS], 0) for _ in range(3)]
        )
        df = df.assign(
            group="tumor",
            hp_id="x",
            depth=[5, 100, 300],
            fwd_frac=0.5,
            carrier=[False, True, False],
            discordant=[0.2, 0.5, 0.03],
        )
        row = region_stats([run], df).iloc[0]
        self.assertEqual(
            (row.n_samples, row.n_noise, row.median_depth, row.median_depth_all), (2, 1, 200, 100)
        )
        self.assertEqual(row.noise_mean, 0.03)

    def test_related_amplicons_share_group(self):
        self.assertEqual(split_groups(["b;c", "a;b", "c", "d"]), ["a", "a", "a", "d"])
