"""Reproducible negative control with public run coordinates and simulated counts.

Run separately with python tests/validate_panel_noise.py. No patient input.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from hplib import BINS, STRANDS, load_runs, mark_carriers
from s05_cohort import noise_model
from s07_call import allele_table, call

ROOT = Path(__file__).resolve().parents[1]


def simulate(runs, seed=245):
    rng = np.random.default_rng(seed)
    samples = []
    # Synthetic error probabilities increase with length. Allow variation
    # between libraries, between sites and between strands.
    site = np.array([min(0.30, 0.008 * 1.7 ** (r["length"] - 4)) for r in runs])
    strand_share = rng.uniform(0.3, 0.7, len(site))
    for i in range(80):
        group = "blood" if i < 40 else "tumor"
        base = site * rng.uniform(0.8, 1.2) * (1.2 if group == "blood" else 1)
        error = rng.beta(base * 250, (1 - base) * 250)
        depth = rng.integers(200, 1801, len(site))
        forward = rng.binomial(depth, strand_share)
        frame = pd.DataFrame(
            {
                "sample": f"S{i}",
                "group": group,
                "hp_id": [r["hp_id"] for r in runs],
                "depth": depth,
                "fwd_frac": forward / depth,
            }
        )
        for strand, reads, bias in zip(STRANDS, (forward, depth - forward), (0.9, 1.1)):
            alt = rng.binomial(reads, np.minimum(1, error * bias))
            frame[f"{strand}_ref"] = reads - alt
            for b, counts in zip(
                ("m2", "m1", "p1", "p2", "gt2"),
                rng.multinomial(alt, [0.05, 0.55, 0.32, 0.05, 0.03]).T,
            ):
                frame[f"{strand}_{b}"] = counts
        samples.append(frame)
    df = pd.concat(samples, ignore_index=True)
    for b in BINS:
        df[f"n_{b}"] = df[f"fwd_{b}"] + df[f"rev_{b}"]
    df["discordant"] = 1 - df.n_ref / df.depth
    df["carrier"] = mark_carriers(df)
    return df


if __name__ == "__main__":
    runs = load_runs(ROOT / "results/homopolymers/main.tsv")
    df = simulate(runs)
    tested = call(allele_table(df), noise_model(runs, df))
    print(
        f"80 samples, {len(runs)} runs, {len(tested)} tests, "
        f"{tested.candidate.sum()} candidates, {tested.real.sum()} false calls"
    )
    if tested.real.any():
        sys.exit("Unexpected passing call in the fixed negative control")
