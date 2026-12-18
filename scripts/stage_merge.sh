#!/bin/bash
set -e
cd /alina-data1/gboldirev1/pacbio_healthy
export TMPDIR=/alina-data1/gboldirev1/pacbio_healthy/tmp_st
mkdir -p $TMPDIR merged logs
ST=tools/stringtie-3*/stringtie
[ -x $ST ] || ST=$(ls tools/*/stringtie 2>/dev/null | head -1)
[ -x $ST ] || ST=tools/stringtie/stringtie
GTF=ref/gencode.v46.primary_assembly.annotation.gtf
DENOVO=stringtie_denovo
LOG=logs/merge.log
: > $LOG
: > merged/denovo_gtf_list.txt
for f in $DENOVO/*.gtf; do grep -qP "\ttranscript\t" "$f" && echo "$f" >> merged/denovo_gtf_list.txt; done
echo "[$(date)] merging $(wc -l < merged/denovo_gtf_list.txt) de novo GTFs" >> $LOG

# Strategy A: StringTie --merge default
if [ ! -f merged/merged_stringtie_default.gtf ]; then
  echo "[$(date)] A: stringtie --merge default" >> $LOG
  $ST --merge -o merged/merged_stringtie_default.gtf merged/denovo_gtf_list.txt >> $LOG 2>&1
fi

# Strategy D: StringTie --merge strict (min TPM 1, min cov 2, keep-retained-introns off)
if [ ! -f merged/merged_stringtie_strict.gtf ]; then
  echo "[$(date)] D: stringtie --merge strict (-T 1 -c 2 -f 0.05)" >> $LOG
  $ST --merge -T 1 -c 2 -f 0.05 -o merged/merged_stringtie_strict.gtf merged/denovo_gtf_list.txt >> $LOG 2>&1
fi

# Strategy B/C: intron-chain occurrence (K=1,2,3,5)
if [ ! -f merged/merged_occurrence_occurrence_stats.tsv ]; then
  echo "[$(date)] B/C: intron-chain occurrence merge" >> $LOG
  miniconda3/envs/isoquant/bin/python intronchain_merge.py $DENOVO merged/merged_occurrence >> $LOG 2>&1
fi

echo "[$(date)] merge stage complete" >> $LOG
# quick stats
{ echo -e "strategy\ttranscripts\tgenes"
  for f in merged/merged_stringtie_default.gtf merged/merged_stringtie_strict.gtf merged/merged_occurrence_k1.gtf merged/merged_occurrence_k2.gtf merged/merged_occurrence_k3.gtf merged/merged_occurrence_k5.gtf; do
    [ -f $f ] || continue
    t=$(awk -F'\t' '$3=="transcript"' $f | wc -l)
    g=$(grep -oP 'gene_id "[^"]+"' $f | sort -u | wc -l)
    echo -e "$(basename $f)\t$t\t$g"
  done; } > merged/merge_strategy_stats.tsv
touch logs/MERGE_DONE
