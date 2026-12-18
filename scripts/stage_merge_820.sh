#!/bin/bash
set -uo pipefail
H=/alina-data1/gboldirev1/pacbio_healthy
cd $H
export TMPDIR=$H/tmp_st
ST=tools/stringtie-2.2.1.Linux_x86_64/stringtie
MG=$H/merged_820; LOG=$H/logs/merge_820.log
mkdir -p $MG/denovo_820 $MG/guided_820 $TMPDIR
: > $LOG; : > $MG/denovo_gtf_list.txt; : > $MG/guided_gtf_list.txt
while read a; do
  ln -sf $H/stringtie_denovo/$a.gtf $MG/denovo_820/$a.gtf
  ln -sf $H/stringtie/$a.gtf $MG/guided_820/$a.gtf
  grep -qP "\ttranscript\t" stringtie_denovo/$a.gtf && echo $H/stringtie_denovo/$a.gtf >> $MG/denovo_gtf_list.txt
  grep -qP "\ttranscript\t" stringtie/$a.gtf && echo $H/stringtie/$a.gtf >> $MG/guided_gtf_list.txt
done < cohort820_runs.txt
echo "[$(date)] de novo $(wc -l < $MG/denovo_gtf_list.txt), guided $(wc -l < $MG/guided_gtf_list.txt)" >> $LOG
$ST --merge -o $MG/merged_denovo_default.gtf $MG/denovo_gtf_list.txt >>$LOG 2>&1; echo "[$(date)] denovo default" >>$LOG
$ST --merge -T 1 -c 2 -f 0.05 -o $MG/merged_denovo_strict.gtf $MG/denovo_gtf_list.txt >>$LOG 2>&1; echo "[$(date)] denovo strict" >>$LOG
$ST --merge -o $MG/merged_guided_default.gtf $MG/guided_gtf_list.txt >>$LOG 2>&1; echo "[$(date)] guided default" >>$LOG
miniconda3/envs/isoquant/bin/python intronchain_merge.py $MG/denovo_820 $MG/merged_occurrence >>$LOG 2>&1; echo "[$(date)] occurrence" >>$LOG
{ echo -e "strategy\ttranscripts\tgenes"
  for f in $MG/merged_denovo_default.gtf $MG/merged_denovo_strict.gtf $MG/merged_guided_default.gtf $MG/merged_occurrence_k1.gtf $MG/merged_occurrence_k2.gtf $MG/merged_occurrence_k3.gtf $MG/merged_occurrence_k5.gtf; do
    [ -f "$f" ] || continue
    echo -e "$(basename $f)\t$(awk -F'\t' '$3=="transcript"' $f | wc -l)\t$(grep -oP 'gene_id "[^"]+"' $f | sort -u | wc -l)"
  done; } > $MG/merge_strategy_stats.tsv
sed -e "s#^REF   = .*#REF   = \"$H/ref/gencode.v46.primary_assembly.annotation.gtf\"#" -e 's#^DENOVO= .*#DENOVO= "merged/merged_denovo_default.gtf"#' coord_and_loss.py > $MG/coord_and_loss_820.py
cd $MG && mkdir -p merged && for f in merged_denovo_default.gtf merged_guided_default.gtf merged_occurrence_k2.gtf; do ln -sf $MG/$f merged/$f; done
$H/miniconda3/envs/isoquant/bin/python coord_and_loss_820.py > coord_loss.stdout 2> coord_loss.log
echo "[$(date)] ALL DONE" >> $LOG
