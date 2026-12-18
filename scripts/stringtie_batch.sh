#!/bin/bash
# StringTie batch: reference-guided long-read assembly on completed BAMs
# Throttled to leave the aligner tail undisturbed. TMPDIR pinned to big volume.
set -uo pipefail
ROOT=/alina-data1/gboldirev1/pacbio_healthy
ST=$ROOT/tools/stringtie-2.2.1.Linux_x86_64/stringtie
GTF=$ROOT/ref/gencode.v46.primary_assembly.annotation.gtf
BAMDIR=$ROOT/bam
OUT=$ROOT/stringtie
export TMPDIR=$ROOT/tmp_st
mkdir -p "$OUT" "$TMPDIR"
SUMMARY=$OUT/stringtie_summary.tsv
PARALLEL=${PARALLEL:-4}      # concurrent StringTie jobs
THREADS=${THREADS:-6}        # threads each -> 24 cores max, leaves aligner's 64 alone

run_one() {
  local bam="$1" acc
  acc=$(basename "$bam" .bam)
  # skip if already assembled
  if [ -s "$OUT/${acc}.gtf" ]; then return 0; fi
  local t0=$(date +%s)
  TMPDIR=$TMPDIR "$ST" -L -p "$THREADS" -G "$GTF" \
    -o "$OUT/${acc}.gtf" -A "$OUT/${acc}.gene_abund.tab" "$bam" \
    > "$OUT/${acc}.log" 2>&1
  local rc=$? t1=$(date +%s)
  local ntx=0
  [ -s "$OUT/${acc}.gtf" ] && ntx=$(grep -c $'\ttranscript\t' "$OUT/${acc}.gtf" 2>/dev/null)
  if [ $rc -eq 0 ] && [ -s "$OUT/${acc}.gtf" ]; then
    printf '%s\tOK\t%s\t%s\n' "$acc" "$ntx" "$((t1-t0))" >> "$SUMMARY"
  else
    printf '%s\tFAIL\t%s\t%s\n' "$acc" "$ntx" "$((t1-t0))" >> "$SUMMARY"
  fi
}
export -f run_one
export ST GTF OUT TMPDIR THREADS SUMMARY

# process smallest-first so we get many quick wins early
ls -S "$BAMDIR"/*.bam 2>/dev/null | grep -v '.tmp.' | tac \
  | xargs -P "$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}
echo "STRINGTIE_BATCH_DONE"

