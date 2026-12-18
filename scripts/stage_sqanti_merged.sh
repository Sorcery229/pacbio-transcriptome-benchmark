#!/bin/bash
cd /alina-data1/gboldirev1/pacbio_healthy
# single-instance lock: prevents manual run + driver run colliding
exec 8>logs/sqanti_merged.lock
if ! flock -n 8; then echo "sqanti_merged already running, exit"; exit 0; fi
source miniconda3/etc/profile.d/conda.sh; conda activate sqanti3
export PATH="$PWD/tools/samtools-1.21/bin:$PWD/tools/minimap2-2.28_x64-linux:$PATH"
GENOME=ref/GRCh38.primary_assembly.genome.fa
ANNOT=ref/gencode.v46.primary_assembly.annotation.gtf
LOG=logs/sqanti_merged.log; touch $LOG
for f in merged/merged_stringtie_default.gtf merged/merged_stringtie_strict.gtf merged/merged_occurrence_k2.gtf merged/merged_occurrence_k3.gtf; do
  [ -f $f ] || continue
  name=$(basename $f .gtf)
  OUT=sqanti_merged/$name
  [ -f $OUT/${name}_classification.txt ] && continue
  mkdir -p $OUT
  echo "[$(date)] SQANTI $name" >> $LOG
  nice -n 10 python SQANTI3/sqanti3_qc.py --isoforms $f --refGTF $ANNOT --refFasta $GENOME \
     -d $OUT -o $name --report skip -t 16 >> $LOG 2>&1
done
touch logs/SQANTI_MERGED_DONE
