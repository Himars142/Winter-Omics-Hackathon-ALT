"""Shared helpers for the homopolymer pipeline.

Everything that decides result quality lives here as plain functions so it can
be unit-tested without BAM files (see tests/test_hplib.py):

  * Fasta             random access to a FASTA through its .fai index
  * measure_run       length of a homopolymer inside ONE aligned read
  * RunIndex          which homopolymers does a read overlap
  * ReadCounter       per-homopolymer counts (length bin x strand)
  * fit/test helpers  beta-binomial noise model, Benjamini-Hochberg
  * label_call        germline / somatic decision table

Coordinates are hg19, 0-based half-open (BED convention) unless stated.
Only numpy/scipy are needed, and only by the statistics functions (imported
lazily); the counting code is pure Python.
"""
import csv
import os
import re
import shlex
from bisect import bisect_left
from pathlib import Path

# ---------------------------------------------------------------- constants
MIN_RUN = 4          # homopolymers of >= 4 nt are analysed
FLANK_K = 2          # matching flank bases required on EACH side of a run
DELTAS = (-2, -1, 1, 2)                     # alleles reported (vs reference)
BINS = ("m2", "m1", "ref", "p1", "p2", "gt2")   # length-change bins
STRANDS = ("fwd", "rev")
COUNT_COLUMNS = [f"{s}_{b}" for s in STRANDS for b in BINS]
EXTRA_COLUMNS = ["n_edge", "n_misaligned", "n_impure"]

# calling thresholds (documented in docs/METHODS.md; override via env if needed)
DEFAULT_MAPQ = 20
MIN_DEPTH = 100      # informative reads required to call
MIN_ALT = 20         # minimum alternate reads for the candidate screen
MIN_AF = 0.03        # minimum allele fraction
MIN_STRAND_ALT = 3   # alt reads required on EACH strand
STRAND_FRAC = (0.10, 0.90)   # alt reads must not be one-strand dominated
Q_MAX = 1e-3         # BH-adjusted p-value
HET_BAND = (0.30, 0.70)
HOM_MIN = 0.80
CARRIER_AF = 0.30    # alt fraction that marks a "carrier-like" sample ...
CARRIER_EXCESS = 0.20   # ... if it is also this far above the site's baseline
MIN_FIT_SAMPLES = 15    # fewer usable samples -> fall back to a broader model
HIGH_NOISE = 0.20    # sites with a higher median noise: calls are low confidence
MIN_BLOOD_TESTED = 15  # minimum callable controls for a tumour-only inference
GNOMAD_COMMON = 1e-3
GNOMAD_RARE = 1e-4


def env_path(name, default):
    return Path(os.environ.get(name) or default)


def chrom_key(chrom):
    name = chrom.removeprefix("chr")
    return (0, int(name), "") if name.isdigit() else (1, 0, name)


def bin_of(delta):
    """Bin index of a length change; |delta| > 2 goes to the 'gt2' bin."""
    return {-2: 0, -1: 1, 0: 2, 1: 3, 2: 4}.get(delta, 5)


def hp_id(chrom, start, base, length):
    return f"HP_{chrom}_{start}_{base}{length}"


def allele_strings(base, length, delta):
    """REF / OBS strings of the Ion Torrent bedDetail field."""
    return base * length, base * (length + delta)


# ------------------------------------------------------------------- FASTA
class Fasta:
    """Random access through a samtools .fai index (no pysam needed)."""

    def __init__(self, path):
        self.path = str(path)
        self.index = {}
        with open(self.path + ".fai") as handle:
            for line in handle:
                name, length, offset, bases, width = line.split("\t")[:5]
                self.index[name] = (int(length), int(offset), int(bases), int(width))
        self._handle = open(self.path, "rb")

    def contigs(self):
        return {name: v[0] for name, v in self.index.items()}

    def fetch(self, chrom, start, end):
        length, offset, bases, width = self.index[chrom]
        start, end = max(start, 0), min(end, length)
        if end <= start:
            return ""

        def pos(i):
            return offset + (i // bases) * width + i % bases

        self._handle.seek(pos(start))
        raw = self._handle.read(pos(end - 1) - pos(start) + 1)
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode().upper()


# ------------------------------------------------------- read -> run length
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_cigar(cigar):
    return [(int(n), op) for n, op in _CIGAR.findall(cigar)]


def ref_end_of(pos0, ops):
    return pos0 + sum(n for n, op in ops if op in "MDN=X")


def measure_run(pos0, ops, seq, run_start, run_end, base, left, right, k=FLANK_K):
    """Length of the homopolymer in one read, measured on the read sequence.

    The aligner may place an indel anywhere inside a homopolymer, so the CIGAR
    is NOT used to infer the length. Instead the read is anchored on k aligned,
    reference-matching bases on each side of the run and the number of read
    bases between the two anchors is the observed length.

    Returns (status, length):
      ("ok", n)         informative read, n bases, all equal to `base`
      ("impure", n)     informative but the run contains another base
                        (a substitution; out of scope, not counted as a length)
      ("edge", None)    read does not cover run +/- k bases (ends inside it)
      ("misaligned", None)  read covers it but a flank is clipped, gapped or
                        mismatched, so the anchors cannot be trusted
    `left` / `right` are the reference flank strings (>= k bases each).
    """
    lo, hi = run_start - k, run_end + k
    if pos0 > lo or ref_end_of(pos0, ops) < hi:
        return "edge", None
    qmap = {}
    r, q = pos0, 0
    for n, op in ops:
        if op in "M=X":
            for x in range(max(r, lo), min(r + n, hi)):
                qmap[x] = q + (x - r)
            r += n
            q += n
        elif op in "IS":
            q += n
        elif op in "DN":
            r += n
        if r >= hi and op in "M=XDN":
            break
    left_pos = range(lo, run_start)
    right_pos = range(run_end, hi)
    if any(x not in qmap for x in left_pos) or any(x not in qmap for x in right_pos):
        return "misaligned", None
    # flanks must be contiguous in the read (no indel/clip inside the anchors)
    if qmap[run_start - 1] - qmap[lo] != k - 1 or qmap[hi - 1] - qmap[run_end] != k - 1:
        return "misaligned", None
    want = left[len(left) - k:] + right[:k]
    got = "".join(seq[qmap[x]] for x in list(left_pos) + list(right_pos)).upper()
    if got != want:
        return "misaligned", None
    inside = seq[qmap[run_start - 1] + 1:qmap[run_end]].upper()
    if inside.count(base) != len(inside):
        return "impure", len(inside)
    return "ok", len(inside)


class RunIndex:
    """Find the runs a read could inform, per chromosome."""

    def __init__(self, runs, k=FLANK_K):
        self.k = k
        self.by_chrom = {}
        for run in runs:
            self.by_chrom.setdefault(run["chrom"], []).append(run)
        self.starts = {}
        self.max_len = max((r["end"] - r["start"] for r in runs), default=0)
        for chrom, items in self.by_chrom.items():
            items.sort(key=lambda r: r["start"])
            self.starts[chrom] = [r["start"] for r in items]

    def overlapping(self, chrom, start, end):
        items = self.by_chrom.get(chrom)
        if not items:
            return
        starts = self.starts[chrom]
        i = bisect_left(starts, start - self.max_len - self.k)
        while i < len(items) and starts[i] - self.k < end:
            run = items[i]
            if run["end"] + self.k > start:
                yield run
            i += 1


class ReadCounter:
    """Accumulates, per run, 12 length-bin x strand counts + 3 diagnostics."""

    def __init__(self, runs, k=FLANK_K):
        self.k = k
        self.index = RunIndex(runs, k)
        self.counts = {r["hp_id"]: [0] * (len(COUNT_COLUMNS) + len(EXTRA_COLUMNS))
                       for r in runs}
        self.n_reads = 0

    def add_read(self, chrom, pos0, cigar, seq, reverse):
        """Feed one primary, mapped read (SAM fields already filtered)."""
        if seq == "*":
            return
        ops = parse_cigar(cigar)
        end = ref_end_of(pos0, ops)
        self.n_reads += 1
        for run in self.index.overlapping(chrom, pos0, end):
            row = self.counts[run["hp_id"]]
            status, length = measure_run(
                pos0, ops, seq, run["start"], run["end"], run["base"],
                run["left_flank"], run["right_flank"], self.k)
            if status == "ok":
                delta = length - run["length"]
                row[(len(BINS) if reverse else 0) + bin_of(delta)] += 1
            elif status == "edge":
                row[len(COUNT_COLUMNS)] += 1
            elif status == "misaligned":
                row[len(COUNT_COLUMNS) + 1] += 1
            else:
                row[len(COUNT_COLUMNS) + 2] += 1

    def add_sam_line(self, line, min_mapq=20):
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 0xB04 or int(f[4]) < min_mapq:   # unmapped/secondary/qcfail/supp
            return
        self.add_read(f[2], int(f[3]) - 1, f[5], f[9], bool(flag & 16))


# ------------------------------------------------------------ noise model
def _stats():
    import numpy as np
    from scipy import optimize, special, stats
    return np, optimize, special, stats


def fit_beta_binomial(alt, depth):
    """Maximum-likelihood (mu, kappa) of a beta-binomial; a=mu*kappa, b=(1-mu)*kappa.

    mu is the mean error rate of an allele, 1/kappa its over-dispersion
    between samples (noise is NOT binomial: it varies with library quality).
    """
    np, optimize, special, _ = _stats()
    alt, depth = np.asarray(alt, float), np.asarray(depth, float)
    if (alt.shape != depth.shape or not np.isfinite(alt).all() or not np.isfinite(depth).all()
            or (alt < 0).any() or (alt > depth).any()):
        raise ValueError("Invalid beta-binomial counts")
    if len(alt) == 0 or depth.sum() == 0:
        return 1e-3, 50.0
    mu0 = float(np.clip(alt.sum() / depth.sum(), 2e-5, 0.9))

    def nll(x):
        mu = special.expit(x[0])
        kappa = np.exp(x[1])
        a, b = mu * kappa, (1 - mu) * kappa
        return -(special.betaln(alt + a, depth - alt + b) - special.betaln(a, b)).sum()

    def gradient(x):
        # Analytic derivatives avoid subtracting nearly equal log likelihoods
        # at high concentrations.
        mu, kappa = special.expit(x[0]), np.exp(x[1])
        a, b = mu * kappa, (1 - mu) * kappa
        shared = special.digamma(kappa) - special.digamma(depth + kappa)
        da = (special.digamma(alt + a) - special.digamma(a) + shared).sum()
        db = (special.digamma(depth - alt + b) - special.digamma(b) + shared).sum()
        return [(db - da) * a * (1 - mu), -a * da - b * db]

    bounds = [(special.logit(1e-5), special.logit(0.95)), (np.log(2.0), np.log(1e6))]
    res = optimize.minimize(nll, [special.logit(mu0), np.log(100.0)],
                            bounds=bounds, method="L-BFGS-B", jac=gradient)
    if not res.success or not np.isfinite(res.fun) or not np.isfinite(res.x).all():
        start = res.x if np.isfinite(res.x).all() else [special.logit(mu0), np.log(100.)]
        res = optimize.minimize(nll, start, bounds=bounds, method="Nelder-Mead",
                                options={"maxiter": 500})
        if not res.success or not np.isfinite(res.fun) or not np.isfinite(res.x).all():
            raise RuntimeError(f"Beta-binomial fit failed after retry: {res.message}")
    return float(special.expit(res.x[0])), float(np.exp(res.x[1]))


def bb_sf(alt, depth, mu, kappa):
    """P(X >= alt) under the beta-binomial (vectorised)."""
    np, _, _, stats = _stats()
    alt = np.asarray(alt)
    p = stats.betabinom.sf(alt - 1, depth, mu * kappa, (1 - mu) * kappa)
    return np.where(alt <= 0, 1.0, p)


def carrier_mask(fractions):
    """Which samples look like real carriers of an allele at one homopolymer.

    fractions: alt fraction of ONE allele, one value per sample. Near 50% / 100%
    normally means genotype, not noise. But at very long runs (A14, T13) the
    noise itself may reach 30%, so the cut is raised to baseline + 0.20, where
    baseline = 20th percentile of the cohort. A noisy site is high in ALL
    samples (high percentile); a polymorphism leaves wild-type samples near 0.
    A baseline >= 80% cannot be noise: the reference has the minor allele.
    """
    np, _, _, _ = _stats()
    f = np.asarray(fractions, float)
    if len(f) == 0:
        return np.zeros(0, bool)
    baseline = float(np.percentile(f, 20))
    if baseline >= HOM_MIN:
        return f >= CARRIER_AF
    return f >= max(CARRIER_AF, baseline + CARRIER_EXCESS)


def robust_fit(alt, depth, p_cut=1e-4, max_trim=0.10, max_iter=4):
    """Fit the background while ignoring the samples that carry a real signal.

    Samples that look like carriers (see carrier_mask) must already have been
    removed by the caller. A single remaining sample with, say, a 15% somatic
    allele would still inflate the fitted over-dispersion and so hide itself
    (masking). Therefore the first fit leaves out the `max_trim` samples with
    the highest alt fraction; every left-out sample that is compatible with the
    fit (p >= p_cut) is taken back and the model is refitted until stable.
    Returns (mu, kappa, n_used).
    """
    np, _, _, _ = _stats()
    alt, depth = np.asarray(alt), np.asarray(depth)
    limit = int(np.ceil(max_trim * len(alt)))
    keep = np.ones(len(alt), bool)
    keep[np.argsort(-(alt / np.maximum(depth, 1)), kind="stable")[:limit]] = False
    if not keep.any():
        keep[:] = True
    mu, kappa = fit_beta_binomial(alt[keep], depth[keep])
    for _ in range(max_iter):
        p = bb_sf(alt, depth, mu, kappa)
        out = np.where(p < p_cut)[0]
        out = out[np.argsort(p[out], kind="stable")[:limit]]   # never drop more
        new = np.ones(len(alt), bool)
        new[out] = False
        if (new == keep).all():
            break
        keep = new
        mu, kappa = fit_beta_binomial(alt[keep], depth[keep])
    return mu, kappa, int(keep.sum())


def bh_adjust(pvalues):
    """Benjamini-Hochberg adjusted p-values (q-values)."""
    np, _, _, _ = _stats()
    p = np.asarray(pvalues, float)
    if not np.isfinite(p).all() or (p < 0).any() or (p > 1).any():
        raise ValueError("BH correction requires finite probabilities in [0, 1]")
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(ranked, 1.0)
    return q


# ----------------------------------------------------------- classification
def af_band(af, haploid=False):
    """'hom' (>=80%), 'het' (30-70%), 'het_in_haploid' or 'offband'."""
    if af >= HOM_MIN:
        return "hom"
    if HET_BAND[0] <= af <= HET_BAND[1]:
        return "het_in_haploid" if haploid else "het"
    return "offband"


def label_call(group, band, af, blood_germline_carriers, gnomad_af,
               noisy_site, hotspot_exact, gnomad_status="absent", *, blood_tested):
    """Decision table for ONE significant allele. Returns (label, confidence, why).

    group                 'blood' or 'tumor'
    band                  result of af_band()
    blood_germline_carriers  other blood samples carrying this allele at het/hom
    gnomad_af             frequency from records that PASS gnomAD's filters, else None
    gnomad_status         pass | filtered_only | absent | not_checked. gnomAD itself
                          suffers from homopolymer stutter, so a record that failed
                          its filters is neither support nor proof of absence
    noisy_site            blood shows frequent low-AF signal at this allele
    hotspot_exact         allele matches a CHPv2 hotspot row exactly
    """
    support = blood_germline_carriers >= 1 or (
        gnomad_af is not None and gnomad_af >= GNOMAD_COMMON)
    why = []
    if blood_germline_carriers:
        why.append(f"germline in {blood_germline_carriers} other blood sample(s)")
    if gnomad_af is not None:
        why.append(f"gnomAD AF {gnomad_af:.2g}")
    else:
        why.append({"absent": "absent from gnomAD",
                    "filtered_only": "in gnomAD only as a filtered (unreliable) record",
                    }.get(gnomad_status, "gnomAD NOT checked"))
    if band == "het_in_haploid":
        return "anomalous_haploid", "low", "50% allele on haploid chrX/Y; " + "; ".join(why)
    if group == "blood":
        if band in ("het", "hom"):
            return f"germline_{band}", "high", "; ".join(why)
        return "blood_lowaf_technical_or_mosaic", "low", "no somatic expected in blood; " + "; ".join(why)
    if band in ("het", "hom"):
        conf = "high" if support else "medium"
        note = "AF in germline band" + ("" if support else
                                         "; private - could also be a clonal somatic event")
        return f"germline_{band}", conf, note + "; " + "; ".join(why)
    if support:
        return "germline_offband", "medium", "known germline allele at atypical AF (LOH/CNV/noise); " + "; ".join(why)
    if noisy_site:
        return "noisy_site_unclassified", "low", "noisy site (high background or recurrent low-AF signal in blood); " + "; ".join(why)
    if gnomad_status == "filtered_only" or (
            gnomad_af is not None and gnomad_af >= GNOMAD_RARE):
        return "uncertain_population_evidence", "low", "; ".join(why)
    if blood_tested < MIN_BLOOD_TESTED:
        return "insufficient_blood_coverage", "low", (
            f"only {blood_tested} callable blood samples; " + "; ".join(why))
    conf = "high" if (hotspot_exact and af >= 0.05) else ("low" if af < 0.05 else "medium")
    if gnomad_status == "not_checked":
        conf = "low"
    if hotspot_exact:
        why.append("matches CHPv2 hotspot")
    return "likely_somatic", conf, "off-band tumour AF, no germline support; " + "; ".join(why)


# ------------------------------------------ external variant -> length change
def homopolymer_delta(pos, ref, alt, run_start, run_end, base):
    """Net length change of a variant if it is a pure `base` indel in the run.

    Used for gnomAD variants and for CHPv2 rows. pos is 1-based (first REF base). Common prefix/suffix are trimmed first so
    that left-aligned (anchor + base) and other representations agree.
    Returns the signed length change, or None if it is not a homopolymer indel.
    """
    prefix = 0
    while prefix < min(len(ref), len(alt)) and ref[prefix] == alt[prefix]:
        prefix += 1
    r, a = ref[prefix:], alt[prefix:]
    while r and a and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    if (r and a) or not (r or a):
        return None
    event = r or a
    if event.count(base) != len(event):
        return None
    locus = pos + prefix            # 1-based position of first affected base
    if not (run_start + 1 <= locus <= run_end + 1):
        return None
    return len(a) - len(r)


# --------------------------------------------------------------------- I/O
def samtools_cmd():
    """samtools executable; SAMTOOLS may override it (used by the tests)."""
    return shlex.split(os.environ.get("SAMTOOLS", "samtools"))


def load_runs(path):
    """Rows of results/homopolymers/main.tsv with integer coordinates."""
    with open(path) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        for col in ("rank", "start", "end", "length", "edge_distance"):
            row[col] = int(row[col])
    return rows


def load_counts(work, runs=None):
    """All per-sample counts as one DataFrame (one row per sample x homopolymer).

    Adds: depth (informative reads), n_<bin> (both strands), discordant
    (length != reference, including |delta| > 2), fwd_frac (strand balance).
    """
    import pandas as pd
    with open(Path(work) / "samples.tsv") as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))
    if not samples or len({r["sample"] for r in samples}) != len(samples):
        raise ValueError("Empty sample sheet or duplicate sample IDs")
    expected = None if runs is None else {r["hp_id"] for r in runs}
    if runs is not None and len(expected) != len(runs):
        raise ValueError("Duplicate homopolymer IDs")
    frames = []
    for row in samples:
        sample = row["sample"]
        if row["group"] not in ("blood", "tumor"):
            raise ValueError(f"Unknown group for {sample}")
        df = pd.read_csv(Path(work) / "counts" / f"{sample}.tsv", sep="\t")
        if expected is None:
            expected = set(df.hp_id)
        if df.empty or df.hp_id.duplicated().any() or set(df.hp_id) != expected:
            raise ValueError(f"{sample}: duplicate, missing or unexpected homopolymer IDs")
        counts = df[COUNT_COLUMNS + EXTRA_COLUMNS]
        if (not all(pd.api.types.is_integer_dtype(dtype) for dtype in counts.dtypes)
                or (counts < 0).any().any()):
            raise ValueError(f"{sample}: expected nonnegative integer counts in every bin")
        df.insert(0, "sample", row["sample"])
        df.insert(1, "group", row["group"])
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    df["depth"] = df[COUNT_COLUMNS].sum(axis=1)
    for b in BINS:
        df[f"n_{b}"] = df[f"fwd_{b}"] + df[f"rev_{b}"]
    depth = df["depth"].where(df["depth"] > 0)
    df["discordant"] = 1 - df["n_ref"] / depth
    df["fwd_frac"] = df[[f"fwd_{b}" for b in BINS]].sum(axis=1) / depth
    return df


def mark_carriers(df):
    """Boolean Series: sample looks like a het/hom carrier at that homopolymer.

    Judged per group (libraries differ) over samples with enough depth; a sample
    is a carrier if ANY length bin other than the reference stands out.
    """
    import pandas as pd
    flag = pd.Series(False, index=df.index)
    deep = df[df["depth"] >= MIN_DEPTH]
    for _, part in deep.groupby(["hp_id", "group"], sort=False):
        for b in BINS:
            if b != "ref":
                hit = carrier_mask((part[f"n_{b}"] / part["depth"]).to_numpy())
                flag.loc[part.index[hit]] = True
    return flag
