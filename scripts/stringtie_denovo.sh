#!/bin/bash
set -uo pipefail
ROOT=/alina-data1/gboldirev1/pacbio_healthy
ST=$ROOT/tools/stringtie-2.2.1.Linux_x86_64/stringtie
BAMDIR=$ROOT/bam
OUT=$ROOT/stringtie_denovo
export TMPDIR=$ROOT/tmp_st
mkdir -p "$OUT" "$TMPDIR"
SUMMARY=$OUT/denovo_summary.tsv
PARALLEL=${PARALLEL:-4}
THREADS=${THREADS:-6}
run_one() {
  local bam="$1" acc
  acc=$(basename "$bam" .bam)
  if [ -s "$OUT/${acc}.gtf" ]; then return 0; fi
  local t0=$(date +%s)
  TMPDIR=$TMPDIR "$ST" -L -p "$THREADS" -o "$OUT/${acc}.gtf" "$bam" > "$OUT/${acc}.log" 2>&1
  local rc=$? t1=$(date +%s) ntx=0
  [ -s "$OUT/${acc}.gtf" ] && ntx=$(grep -c $'\ttranscript\t' "$OUT/${acc}.gtf" 2>/dev/null)
  if [ $rc -eq 0 ] && [ -s "$OUT/${acc}.gtf" ]; then
    printf '%s\tOK\t%s\t%s\n' "$acc" "$ntx" "$((t1-t0))" >> "$SUMMARY"
  else
    printf '%s\tFAIL\t%s\t%s\n' "$acc" "$ntx" "$((t1-t0))" >> "$SUMMARY"
  fi
}
export -f run_one; export ST OUT TMPDIR THREADS SUMMARY
ls -S "$BAMDIR"/*.bam 2>/dev/null | grep -v '.tmp.' | tac | xargs -P "$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}
echo "DENOVO_BATCH_DONE"

