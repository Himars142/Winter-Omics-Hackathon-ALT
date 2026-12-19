#!/usr/bin/env bash
# One script for the whole analysis. Every step is resumable.
#
#   ./run.sh              run everything that is not done yet
#   ./run.sh count call   re-run the named steps (later steps become "not done")
#   ./run.sh status       what is done, how many BAMs/counts exist, last log lines
#   SMOKE=1 ./run.sh      quick technical test: 2+2 samples, 50k reads each,
#                         written to $WORK_DIR/smoke (never mixes with real results)
#
# Paths come from the environment or from config.env (see config.example.env).
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -f "$REPO/config.env" ] && source "$REPO/config.env"

export DATA_DIR="${DATA_DIR:-$REPO/data}"          # tumor/ blood/ hg19.fasta + BEDs, or a zip
export WORK_DIR="${WORK_DIR:-$REPO/work}"          # BAMs, index, per-patient tables (never committed)
export RESULTS_DIR="${RESULTS_DIR:-$REPO/results}" # cohort-level outputs only
export MIN_MAPQ="${MIN_MAPQ:-20}"
export THREADS="${THREADS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)}"
SMOKE="${SMOKE:-0}"
export EXPECTED_BLOOD="${EXPECTED_BLOOD:-29}" EXPECTED_TUMOR="${EXPECTED_TUMOR:-38}"
SHARED="$WORK_DIR/shared"                          # unpacked data + bwa index (smoke and real runs)
if [ "$SMOKE" = 1 ]; then
  WORK_DIR="$WORK_DIR/smoke"; RESULTS_DIR="$WORK_DIR/results"
fi
STEPS=(data index homopolymers align primers count cohort gnomad call report)
DONE="$WORK_DIR/.done"
mkdir -p "$WORK_DIR" "$SHARED" "$RESULTS_DIR" "$DONE" "$WORK_DIR/logs"
export PYTHONDONTWRITEBYTECODE=1
PY="${PYTHON:-python3}"

log() { echo "[$(date '+%F %T')] $*"; }
die() { log "ERROR: $*" >&2; exit 1; }

# ------------------------------------------------------------------ locations
# The inputs may sit in a subfolder (the zip has one), so find them by name.
locate() {
  local fasta root
  for root in "$DATA_DIR" "$SHARED/data"; do
    [ -d "$root" ] || continue
    fasta="$(find "$root" -name hg19.fasta -type f -print -quit)"
    if [ -n "$fasta" ]; then SRC="$(dirname "$fasta")"; REF="$fasta"; return 0; fi
  done
  return 1
}
bed() { # BED next to the reference, else in DATA_DIR
  local f
  for f in "$SRC/$1" "$DATA_DIR/$1"; do [ -f "$f" ] && { echo "$f"; return; }; done
  die "$1 not found"
}

# ---------------------------------------------------------------------- steps
step_data() {
  if ! locate; then
    local zip
    zip="$(find "$DATA_DIR" -maxdepth 1 -name '*.zip' -print -quit)"
    [ -n "$zip" ] || die "no hg19.fasta and no zip in DATA_DIR=$DATA_DIR"
    log "unpacking the data archive (about 10 GB)"
    rm -rf "$SHARED/data.part"
    unzip -q "$zip" -d "$SHARED/data.part"
    mv "$SHARED/data.part" "$SHARED/data"
    locate || die "hg19.fasta is not in the archive"
  fi
  local options=()
  if [ "$SMOKE" = 1 ]; then options+=(--smoke); fi
  "$PY" "$REPO/scripts/s00_prepare.py" --resume "${options[@]}" --data "$SRC" --reference "$REF" \
    --panel "$(bed OncoPanel_Hotspot_210_Designed.bed)" \
    --hotspots "$(bed hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed)"
}

# bwa index: single-threaded, about 1-1.5 h, ~5 GB RAM; needed once
index_current() {
  local ext
  cmp -s "$WORK_DIR/ref/reference.sha256" "$IDX.complete" || return 1
  for ext in amb ann bwt pac sa; do [ -s "$IDX.$ext" ] || return 1; done
}
step_index() {
  if index_current; then return; fi
  rm -f "$IDX.complete"
  mkdir -p "$(dirname "$IDX")"
  log "building the bwa index (long, once)"
  bwa index -p "$IDX" "$REF" 2> "$WORK_DIR/logs/bwa_index.log"
  cp "$WORK_DIR/ref/reference.sha256" "$IDX.complete"
}

step_homopolymers() {
  local table="$RESULTS_DIR/homopolymers/main.tsv" before=""
  [ -f "$table" ] && before="$(cksum < "$table")"
  "$PY" "$REPO/scripts/s01_homopolymers.py" --reference "$REF"
  # counts made for another list of homopolymers are useless
  if [ "$before" != "$(cksum < "$table")" ]; then rm -rf "$WORK_DIR/counts"; fi
}

# bwa mem handles single-end reads of variable length; whole-genome alignment
# keeps reads of pseudogenes (e.g. PTENP1) away from the panel.
step_align() {
  mkdir -p "$WORK_DIR/bam"
  local sample group fastq bam tmp total i=0
  total=$(($(wc -l < "$WORK_DIR/samples.tsv") - 1))
  while IFS=$'\t' read -r sample group fastq <&3; do
    i=$((i + 1))
    bam="$WORK_DIR/bam/$sample.bam"
    [ -s "$bam" ] && [ -s "$bam.bai" ] && continue
    log "align $sample ($i/$total)"
    tmp="$WORK_DIR/bam/$sample.tmp"
    rm -f "$tmp"*
    { if [ "$SMOKE" = 1 ]; then gzip -cdf "$fastq" | awk 'NR>200000{exit} 1' || true
      else gzip -cdf "$fastq"; fi; } |
      bwa mem -t "$THREADS" -R "@RG\tID:$sample\tSM:$sample\tPL:IONTORRENT" \
        "$IDX" - 2> "$WORK_DIR/logs/align_$sample.log" |
      samtools sort -@ 1 -m 768M -T "$tmp" -o "$tmp.bam" - 2>> "$WORK_DIR/logs/align_$sample.log"
    samtools quickcheck "$tmp.bam" || die "broken BAM for $sample"
    samtools index "$tmp.bam"
    # rename last: an unfinished BAM never gets the final name
    mv "$tmp.bam.bai" "$bam.bai"
    mv "$tmp.bam" "$bam"
  done 3< <(tail -n +2 "$WORK_DIR/samples.tsv")
}

step_primers() { "$PY" "$REPO/scripts/s03_primer_check.py"; }
step_count()   { "$PY" "$REPO/scripts/s04_count.py"; }
step_cohort()  { "$PY" "$REPO/scripts/s05_cohort.py"; }
step_gnomad()  { "$PY" "$REPO/scripts/s06_gnomad.py"; }
step_call()    { "$PY" "$REPO/scripts/s07_call.py"; }
step_report()  { "$PY" "$REPO/scripts/s08_report.py"; }

status() {
  local s
  for s in "${STEPS[@]}"; do
    [ -f "$DONE/$s" ] && echo "done     $s ($(cat "$DONE/$s"))" || echo "pending  $s"
  done
  echo "BAMs: $(find "$WORK_DIR/bam" -name '[BT]*[0-9].bam' 2>/dev/null | wc -l)" \
       " counts: $(find "$WORK_DIR/counts" -name '*.tsv' 2>/dev/null | wc -l)" \
       " samples: $(($(wc -l < "$WORK_DIR/samples.tsv" 2>/dev/null || echo 1) - 1))"
  [ -f "$WORK_DIR/logs/run.log" ] && tail -n 5 "$WORK_DIR/logs/run.log"
  return 0
}

# ----------------------------------------------------------------------- main
[ "${1:-}" = status ] && { status; exit 0; }
for s in "$@"; do
  [[ " ${STEPS[*]} " == *" $s "* ]] || die "unknown step '$s' (steps: ${STEPS[*]})"
done
# one run at a time: two would overwrite each other's files
LOCK="$SHARED/run.lock"
mkdir "$LOCK" 2>/dev/null ||
  die "another run.sh is active (if not - e.g. after a power cut - delete the folder $LOCK)"
exec > >(tee -a "$WORK_DIR/logs/run.log") 2>&1
trap 'rc=$?; rmdir "$LOCK"; [ $rc -eq 0 ] && log "RUN FINISHED" || log "RUN FAILED (exit $rc)"' EXIT

REF=""; SRC=""; IDX="$SHARED/bwa/hg19"
need() { # should step $1 run, given the requested steps $2...?
  local s=$1; shift
  if [ $# -gt 0 ]; then [[ " $* " == *" $s "* ]]; else [ ! -f "$DONE/$s" ]; fi
}
invalidate_from() {
  local later hit=0
  for later in "${STEPS[@]}"; do
    if [ "$later" = "$1" ]; then hit=1; fi
    if [ "$hit" = 1 ]; then rm -f "$DONE/$later"; fi
  done
}

# Verify inputs even on a fully cached run. A new manifest clears all markers.
if need data "$@"; then invalidate_from data; fi
step_data
if ! index_current; then rm -f "$DONE/index"; fi
if [ ! -f "$DONE/data" ]; then
  date '+%F %T' > "$DONE/data"
fi
for s in "${STEPS[@]}"; do
  if [ "$s" = data ]; then continue; fi
  if ! need "$s" "$@"; then
    log "skip $s"
    continue
  fi
  case "$s" in
    primers) required=align ;;
    count) required="align homopolymers" ;;
    cohort) required=count ;;
    gnomad) required=homopolymers ;;
    call) required="cohort gnomad" ;;
    report) required=call ;;
    *) required="" ;;
  esac
  for dependency in $required; do
    [ -f "$DONE/$dependency" ] || die "$s requires a completed $dependency step. Run bash run.sh to resume."
  done
  invalidate_from "$s"
  if [ "$s" = align ]; then step_index; fi
  if [ "$s" = count ] && [ $# -gt 0 ]; then rm -rf "$WORK_DIR/counts"; fi
  log "START $s"
  "step_$s"
  date '+%F %T' > "$DONE/$s"
  log "END $s"
done
