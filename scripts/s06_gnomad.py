#!/usr/bin/env python3
"""Step 06: population frequency of homopolymer alleles from gnomAD v2.1.1 (GRCh37).

Sends only public panel coordinates (never sample data). Every main homopolymer
is queried - not just the called ones - so the requests reveal nothing about
the cohort. Answers are cached in resources/gnomad_cache.json (public data,
committed), so a re-run needs no network.

gnomAD suffers from the same homopolymer stutter as we do: e.g. NPM1 T13 delT
has AF ~0.30 in exomes but fails the InbreedingCoeff filter, against ~0.04 in
genomes. Therefore `af_pass` uses only exome/genome records that PASS.
"""
import argparse
import json
import os
import time
import urllib.request
from pathlib import Path

from hplib import DELTAS, env_path, homopolymer_delta, load_runs

API = "https://gnomad.broadinstitute.org/api"
BATCH = 2      # regions per request; the API refuses queries above cost 25 (one region = 11)
FIELDS = "pos ref alt exome { ac an filters } genome { ac an filters }"


def query(runs, tries=5):
    """Variants of several homopolymers in one request; None if unreachable."""
    # 1-based: anchor base = start, run = start+1..end, next base = end+1
    regions = " ".join(
        f'r{i}: region(chrom: "{r["chrom"].removeprefix("chr")}", start: {r["start"]}, '
        f'stop: {r["end"] + 1}, reference_genome: GRCh37) '
        f'{{ variants(dataset: gnomad_r2_1) {{ {FIELDS} }} }}' for i, r in enumerate(runs))
    body = json.dumps({"query": "{ " + regions + " }"}).encode()
    for attempt in range(tries):
        try:
            request = urllib.request.Request(
                API, body, {"Content-Type": "application/json",
                            "User-Agent": "homopolymer-pipeline"})
            with urllib.request.urlopen(request, timeout=90) as reply:
                answer = json.load(reply)
            if answer.get("errors"):
                raise RuntimeError(answer["errors"][0].get("message"))
            return [answer["data"][f"r{i}"]["variants"] for i in range(len(runs))]
        except Exception as err:
            print(f"  attempt {attempt + 1}: {err}", flush=True)
            if attempt < tries - 1:
                time.sleep(10 * 2 ** attempt)    # the public API is rate limited
    return None


def length_changes_only(run, variants):
    """Keep pure length variants of the run (SNVs are out of scope)."""
    return [v for v in variants if homopolymer_delta(
        v["pos"], v["ref"], v["alt"], run["start"], run["end"], run["base"]) is not None]


def summarise(run, variants):
    """{delta: (status, af_pass, af_raw)} for the reported alleles."""
    result = {}
    for delta in DELTAS:
        if variants is None:
            result[delta] = ("not_checked", "", "")
            continue
        passed, raw = [0, 0], [0, 0]
        for v in variants:
            if homopolymer_delta(v["pos"], v["ref"], v["alt"], run["start"], run["end"],
                                 run["base"]) != delta:
                continue
            for source in (v["exome"], v["genome"]):
                if not source or not source["an"] or not source["ac"]:
                    continue
                raw[0] += source["ac"]
                raw[1] += source["an"]
                if not source["filters"]:
                    passed[0] += source["ac"]
                    passed[1] += source["an"]
        status = "pass" if passed[0] else "filtered_only" if raw[0] else "absent"
        result[delta] = (status, f"{passed[0] / passed[1]:.6g}" if passed[0] else "",
                         f"{raw[0] / raw[1]:.6g}" if raw[0] else "")
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", type=Path, default=env_path("RESULTS_DIR", "results"))
    ap.add_argument("--cache", type=Path,
                    default=Path(__file__).resolve().parent.parent / "resources/gnomad_cache.json")
    ap.add_argument("--pause", type=float, default=float(os.environ.get("GNOMAD_PAUSE", 5)))
    args = ap.parse_args()

    runs = load_runs(args.results / "homopolymers/main.tsv")
    cache = json.loads(args.cache.read_text()) if args.cache.exists() else {}
    args.cache.parent.mkdir(parents=True, exist_ok=True)

    def save():
        part = args.cache.with_suffix(".part")
        part.write_text(json.dumps(cache, sort_keys=True, separators=(",", ":")))
        os.replace(part, args.cache)

    todo = [r for r in runs if r["hp_id"] not in cache]
    print(f"{len(runs)} homopolymers, {len(todo)} to query", flush=True)
    for i in range(0, len(todo), BATCH):
        batch = todo[i:i + BATCH]
        answer = query(batch)
        if answer is None:
            print("  giving up: gnomAD not reachable; re-run this step later", flush=True)
            break
        for run, variants in zip(batch, answer):
            cache[run["hp_id"]] = length_changes_only(run, variants)
        save()
        print(f"  {i + len(batch)}/{len(todo)}", flush=True)
        time.sleep(args.pause)
    save()

    out = args.results / "cohort"
    out.mkdir(parents=True, exist_ok=True)
    missing = 0
    with open(out / "gnomad.tsv", "w", newline="\n") as handle:
        handle.write("hp_id\tdelta\tgnomad_status\tgnomad_af_pass\tgnomad_af_raw\n")
        for run in runs:
            missing += run["hp_id"] not in cache
            for delta, values in summarise(run, cache.get(run["hp_id"])).items():
                handle.write("\t".join([run["hp_id"], str(delta), *values]) + "\n")
    print(f"done; {missing} homopolymer(s) not checked")


if __name__ == "__main__":
    main()
