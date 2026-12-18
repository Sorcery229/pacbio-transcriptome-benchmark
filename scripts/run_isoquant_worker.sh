#!/bin/bash
# args: <shard_file> <worker_id>
cd /alina-data1/gboldirev1/pacbio_healthy
ISO=miniconda3/envs/isoquant/bin/isoquant
FA=ref/GRCh38.primary_assembly.genome.fa
DB=ref/gencode.v46.primary_assembly.annotation.db
SHARD=$1
WID=$2
export TMPDIR=/alina-data1/gboldirev1/pacbio_healthy/tmp_iso_w$WID
mkdir -p $TMPDIR isoquant_cohort logs
SUM=logs/isoquant_summary_w$WID.tsv
mapfile -t ACCS < $SHARD
for A in "${ACCS[@]}"; do
  OUT=isoquant_cohort/$A
  # skip if already produced transcript models
  if [ -f $OUT/OUT/OUT.transcript_models.gtf ]; then echo -e "$A\tSKIP\texists" >> $SUM; continue; fi
  if [ ! -f bam/$A.bam ]; then echo -e "$A\tNOBAM" >> $SUM; continue; fi
  mkdir -p $OUT
  t0=$(date +%s)
  nice -n 15 $ISO --reference $FA --genedb $DB \
    --bam bam/$A.bam --data_type pacbio_ccs \
    --output $OUT -t 8 --prefix OUT > $OUT/isoquant.log 2>&1
  rc=$?
  t1=$(date +%s)
  if [ -f $OUT/OUT/OUT.transcript_models.gtf ]; then
    n=$(grep -Pc "\ttranscript\t" $OUT/OUT/OUT.transcript_models.gtf 2>/dev/null)
    echo -e "$A\tOK\t$((t1-t0))\t$n" >> $SUM
  else
    echo -e "$A\tFAIL\t$((t1-t0))\trc=$rc" >> $SUM
  fi
done
touch logs/ISOQUANT_W${WID}_DONE
