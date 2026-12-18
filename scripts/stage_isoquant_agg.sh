#!/bin/bash
cd /alina-data1/gboldirev1/pacbio_healthy
LOG=logs/isoquant_agg.log; : > $LOG
# per-run stats already in logs/isoquant_summary_w*.tsv
cat logs/isoquant_summary_w*.tsv 2>/dev/null | sort > logs/isoquant_summary_all.tsv
# union-merge all per-run transcript_models via intron chain
ls isoquant_cohort/*/OUT/OUT.transcript_models.gtf > merged/isoquant_gtf_list.txt 2>/dev/null
mkdir -p merged/iso_gtfs
# symlink into a flat dir so intronchain_merge can glob *.gtf
rm -rf merged/iso_gtfs; mkdir -p merged/iso_gtfs
while read g; do a=$(echo $g | cut -d/ -f2); ln -sf ../../$g merged/iso_gtfs/$a.gtf; done < merged/isoquant_gtf_list.txt
miniconda3/envs/isoquant/bin/python intronchain_merge.py merged/iso_gtfs merged/merged_isoquant >> $LOG 2>&1
cp merged/merged_isoquant_k1.gtf merged/merged_isoquant.gtf 2>/dev/null
touch logs/ISOQUANT_AGG_DONE
