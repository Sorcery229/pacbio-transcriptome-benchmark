#!/bin/bash
set -uo pipefail
cd /alina-data1/gboldirev1/pacbio_healthy
export TMPDIR=/alina-data1/gboldirev1/pacbio_healthy/tmp_st
DR=/alina-data2/gboldirev1/pacbio_disease
mkdir -p "$TMPDIR" "$DR/merged" logs
ST=tools/stringtie-2.2.1.Linux_x86_64/stringtie
DENOVO=$DR/stringtie_denovo
GUIDED=$DR/stringtie_guided
MG=$DR/merged
LOG=logs/merge_disease.log
: > "$LOG"
: > "$MG/denovo_gtf_list.txt"
for f in "$DENOVO"/*.gtf; do grep -qP "\ttranscript\t" "$f" && echo "$f" >> "$MG/denovo_gtf_list.txt"; done
: > "$MG/guided_gtf_list.txt"
for f in "$GUIDED"/*.gtf; do grep -qP "\ttranscript\t" "$f" && echo "$f" >> "$MG/guided_gtf_list.txt"; done
echo "[$(date)] de novo $(wc -l < $MG/denovo_gtf_list.txt), guided $(wc -l < $MG/guided_gtf_list.txt)" >> "$LOG"
[ -f "$MG/merged_denovo_default.gtf" ] || { echo "[$(date)] denovo default" >>"$LOG"; "$ST" --merge -o "$MG/merged_denovo_default.gtf" "$MG/denovo_gtf_list.txt" >>"$LOG" 2>&1; }
[ -f "$MG/merged_denovo_strict.gtf" ]  || { echo "[$(date)] denovo strict"  >>"$LOG"; "$ST" --merge -T 1 -c 2 -f 0.05 -o "$MG/merged_denovo_strict.gtf" "$MG/denovo_gtf_list.txt" >>"$LOG" 2>&1; }
[ -f "$MG/merged_guided_default.gtf" ] || { echo "[$(date)] guided default" >>"$LOG"; "$ST" --merge -o "$MG/merged_guided_default.gtf" "$MG/guided_gtf_list.txt" >>"$LOG" 2>&1; }
[ -f "$MG/merged_occurrence_occurrence_stats.tsv" ] || { echo "[$(date)] occurrence" >>"$LOG"; miniconda3/envs/isoquant/bin/python intronchain_merge.py "$DENOVO" "$MG/merged_occurrence" >>"$LOG" 2>&1; }
{ echo -e "strategy\ttranscripts\tgenes"
  for f in $MG/merged_denovo_default.gtf $MG/merged_denovo_strict.gtf $MG/merged_guided_default.gtf $MG/merged_occurrence_k1.gtf $MG/merged_occurrence_k2.gtf $MG/merged_occurrence_k3.gtf $MG/merged_occurrence_k5.gtf; do
    [ -f "$f" ] || continue
    t=$(awk -F'\t' '$3=="transcript"' "$f" | wc -l)
    g=$(grep -oP 'gene_id "[^"]+"' "$f" | sort -u | wc -l)
    echo -e "$(basename $f)\t$t\t$g"
  done; } > "$MG/merge_strategy_stats.tsv"
touch logs/MERGE_DISEASE_DONE
echo "[$(date)] disease merge complete" >> "$LOG"
