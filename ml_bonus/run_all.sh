#!/usr/bin/env bash
# reproduce the whole ml bonus from the team's results in one command.
# usage: bash run_all.sh <ml-private dir> <dataset dir with hg19.fasta and the beds>
set -euo pipefail

PRIVATE="${1:?path to ml-private}"
DATA="${2:?path to BioHackathon_ALT_2026}"
PY="${PYTHON:-python3}"
PRIVATE="$(cd "$PRIVATE" && pwd)"
DATA="$(cd "$DATA" && pwd)"
if [[ "$PY" == */* && "$PY" != /* ]]; then PY="$PWD/$PY"; fi
WORK="$PRIVATE/ml_work"
cd "$(dirname "$0")"

echo "== phase 1: dataset"
"$PY" build_dataset.py --private "$PRIVATE" --bed "$DATA/OncoPanel_Hotspot_210_Designed.bed" \
    --out "$WORK/dataset.tsv"

echo "== phase 2: models and grouped cv"
"$PY" train.py --dataset "$WORK/dataset.tsv" --outdir "$WORK/phase2" > "$WORK/phase2_log.json"

echo "== phase 3: final model, shap, rules, cosmic"
"$PY" analyze.py --private "$PRIVATE" \
    --hotspots "$DATA/hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed" --outdir "$WORK/phase3"

echo "== phase 3b: score the panel from the reference only"
"$PY" -W ignore score.py --fasta "$DATA/hg19.fasta" --bed "$DATA/OncoPanel_Hotspot_210_Designed.bed" \
    --hotspots "$DATA/hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed" \
    --modeldir "$WORK/phase3" --out "$WORK/phase3/panel_risk.tsv"

echo "== phase 4: figures"
"$PY" figures.py --work "$WORK" --outdir "$WORK/figures"
echo "done - outputs in $WORK"
