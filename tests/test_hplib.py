"""Unit tests of the logic that decides result quality. Run: python -m unittest discover tests"""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import hplib as h

# reference: 10 nt flank + TTTTT + 10 nt flank, run at 10..15
LEFT, RIGHT = "ACGTACGACA", "GCATGCATCA"


def measure(seq, cigar, pos=0):
    return h.measure_run(pos, h.parse_cigar(cigar), seq, 10, 15, "T", LEFT, RIGHT)


class MeasureRun(unittest.TestCase):
    def test_reference(self):
        self.assertEqual(measure(LEFT + "T" * 5 + RIGHT, "25M"), ("ok", 5))

    def test_deletion_anywhere_in_the_run(self):
        for before in range(5):
            cigar = f"{10 + before}M1D{14 - before}M"
            self.assertEqual(measure(LEFT + "T" * 4 + RIGHT, cigar), ("ok", 4))

    def test_insertion_at_either_border(self):
        for before in (0, 2, 5):
            cigar = f"{10 + before}M2I{15 - before}M"
            self.assertEqual(measure(LEFT + "T" * 7 + RIGHT, cigar), ("ok", 7))

    def test_whole_run_deleted(self):
        self.assertEqual(measure(LEFT + RIGHT, "10M5D10M"), ("ok", 0))

    def test_soft_clip_shifts_the_query(self):
        self.assertEqual(measure("GGG" + LEFT + "T" * 5 + RIGHT, "3S25M"), ("ok", 5))
        self.assertEqual(measure("GGG" + LEFT[4:] + "T" * 5 + RIGHT, "3S21M", 4), ("ok", 5))

    def test_read_ending_in_the_run_is_not_informative(self):
        self.assertEqual(measure(LEFT + "T" * 4, "14M")[0], "edge")
        self.assertEqual(measure(LEFT + "T" * 5 + "G", "16M")[0], "edge")  # 1 flank base

    def test_bad_flank(self):
        self.assertEqual(measure(LEFT[:-1] + "G" + "T" * 5 + RIGHT, "25M")[0], "misaligned")

    def test_substitution_in_run(self):
        self.assertEqual(measure(LEFT + "TTCTT" + RIGHT, "25M"), ("impure", 5))


class Model(unittest.TestCase):
    def test_fit_recovers_parameters(self):
        rng = np.random.default_rng(0)
        depth = np.full(400, 1000)
        alt = rng.binomial(depth, rng.beta(0.02 * 200, 0.98 * 200, 400))
        mu, kappa = h.fit_beta_binomial(alt, depth)
        self.assertAlmostEqual(mu, 0.02, delta=0.003)
        self.assertTrue(130 < kappa < 300, kappa)

    def test_outliers_do_not_inflate_the_background(self):
        rng = np.random.default_rng(0)
        depth = np.full(40, 1000)
        alt = rng.binomial(depth, rng.beta(0.02 * 300, 0.98 * 300, 40))
        alt[:2] = 200
        self.assertLess(h.robust_fit(alt, depth)[0], 0.026)

    def test_single_somatic_sample_does_not_mask_itself(self):
        rng = np.random.default_rng(1)
        for mu in (0.001, 0.03):
            depth = np.full(35, 300)
            alt = rng.binomial(depth, rng.beta(mu * 150, (1 - mu) * 150, 35))
            alt[0] = 54  # 18%
            fit = h.robust_fit(alt, depth)
            self.assertLess(h.bb_sf(alt[:1], depth[:1], *fit[:2])[0], 1e-6)

    def test_carriers(self):
        poly = [0.01] * 20 + [0.5] * 10 + [0.98] * 3
        self.assertEqual(h.carrier_mask(poly).sum(), 13)
        noisy = list(np.linspace(0.30, 0.42, 30))  # very long run: all noise
        self.assertEqual(h.carrier_mask(noisy).sum(), 0)
        self.assertEqual(h.carrier_mask(noisy + [0.70]).sum(), 1)
        self.assertEqual(h.carrier_mask([0.97] * 30).sum(), 30)  # reference = minor allele

    def test_bh(self):
        np.testing.assert_allclose(
            h.bh_adjust([0.01, 0.04, 0.03, 0.5]), [0.04, 0.16 / 3, 0.16 / 3, 0.5]
        )


class Labels(unittest.TestCase):
    def label(
        self,
        group,
        af,
        carriers=0,
        gnomad=None,
        noisy=False,
        hot=False,
        status=None,
        haploid=False,
        tested=15,
    ):
        status = status or ("absent" if gnomad is None else "pass")
        return h.label_call(
            group,
            h.af_band(af, haploid),
            af,
            carriers,
            gnomad,
            noisy,
            hot,
            status,
            blood_tested=tested,
        )[:2]

    def test_insufficient_controls(self):
        for n in (0, 14):
            self.assertEqual(
                self.label("tumor", 0.15, hot=True, tested=n),
                ("insufficient_blood_coverage", "low"),
            )
        self.assertEqual(self.label("tumor", 0.15, tested=15)[0], "likely_somatic")

    def test_decision_table(self):
        self.assertEqual(self.label("blood", 0.48), ("germline_het", "high"))
        self.assertEqual(self.label("blood", 0.10)[0], "blood_lowaf_technical_or_mosaic")
        self.assertEqual(self.label("tumor", 0.97, carriers=2), ("germline_hom", "high"))
        self.assertEqual(self.label("tumor", 0.50), ("germline_het", "medium"))
        self.assertEqual(self.label("tumor", 0.15), ("likely_somatic", "medium"))
        self.assertEqual(self.label("tumor", 0.15, hot=True), ("likely_somatic", "high"))
        self.assertEqual(self.label("tumor", 0.15, noisy=True)[0], "noisy_site_unclassified")
        self.assertEqual(self.label("tumor", 0.15, gnomad=0.05)[0], "germline_offband")
        self.assertEqual(
            self.label("tumor", 0.15, status="filtered_only")[0], "uncertain_population_evidence"
        )
        self.assertEqual(self.label("tumor", 0.15, status="not_checked"), ("likely_somatic", "low"))
        self.assertEqual(self.label("tumor", 0.5, haploid=True)[0], "anomalous_haploid")


class Report(unittest.TestCase):
    def test_no_usable_short_runs(self):
        import tempfile

        import pandas as pd
        from s08_report import drivers, fig_base

        stats = pd.DataFrame({"length": [4, 8], "base": ["A", "C"], "noise_mean": [np.nan, 0.1]})
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "base.png"
            fig_base(stats, path)
            self.assertFalse(path.exists())
        self.assertIsNone(drivers(stats.iloc[:1])[0])


class ExternalVariants(unittest.TestCase):
    def test_length_change(self):
        # run TTTT at 0-based 100..104 -> 1-based 101..104, anchor base at 100
        def f(pos, ref, alt):
            return h.homopolymer_delta(pos, ref, alt, 100, 104, "T")

        self.assertEqual(f(100, "AT", "A"), -1)  # gnomAD, left aligned
        self.assertEqual(f(100, "A", "ATT"), 2)
        self.assertEqual(f(101, "TTTT", "TTT"), -1)  # Ion Torrent full-run style
        self.assertEqual(f(101, "T", ""), -1)
        self.assertIsNone(f(102, "T", "C"))
        self.assertIsNone(f(100, "A", "AG"))
        self.assertIsNone(f(90, "AT", "A"))


if __name__ == "__main__":
    unittest.main()
