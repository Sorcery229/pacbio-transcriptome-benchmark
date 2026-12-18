#!/bin/bash
set -uo pipefail
ROOT=/alina-data1/gboldirev1/pacbio_healthy
ST=$ROOT/tools/stringtie-2.2.1.Linux_x86_64/stringtie
GTF=$ROOT/ref/gencode.v46.primary_assembly.annotation.gtf
DROOT=/alina-data2/gboldirev1/pacbio_disease
MODE=${1:-denovo}
OUT=$DROOT/stringtie_$MODE
export TMPDIR=$ROOT/tmp_st
mkdir -p "$OUT" "$TMPDIR"
SUMMARY=$OUT/summary.tsv
PARALLEL=${PARALLEL:-10}
THREADS=${THREADS:-6}
if [ "$MODE" = "guided" ]; then GOPT="-G $GTF"; else GOPT=""; fi
run_one() {
  local bam="$1" acc
  acc=$(basename "$bam" .bam)
  [ -s "$OUT/${acc}.gtf" ] && return 0
  local t0=$(date +%s)
  TMPDIR=$TMPDIR "$ST" -L -p "$THREADS" $GOPT -o "$OUT/${acc}.gtf" "$bam" > "$OUT/${acc}.log" 2>&1
  local rc=$? t1=$(date +%s) ntx=0
  [ -s "$OUT/${acc}.gtf" ] && ntx=$(grep -c $'\ttranscript\t' "$OUT/${acc}.gtf" 2>/dev/null)
  if [ $rc -eq 0 ] && [ -s "$OUT/${acc}.gtf" ]; then printf '%s\tOK\t%s\t%s\n' "$acc" "$ntx" "$((t1-t0))" >> "$SUMMARY"
  else printf '%s\tFAIL\t%s\t%s\n' "$acc" "$ntx" "$((t1-t0))" >> "$SUMMARY"; fi
}
export -f run_one; export ST OUT TMPDIR THREADS GOPT SUMMARY
ls -S $DROOT/bam_cancer/*.bam $DROOT/bam_neuro/*.bam 2>/dev/null | grep -v '.tmp.' | tac \
  | xargs -P "$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}
echo "STRINGTIE_${MODE}_DISEASE_DONE"
