#!/bin/bash
# Streaming per-run PacBio long-read RNA pipeline for alina.
# For each accession: prefetch -> fasterq-dump -> minimap2 (splice:hq) -> sort BAM -> index
# Deletes .sra and FASTQ after each run so peak disk stays at (accumulated BAMs + one run scratch).
# Usage: run_pipeline.sh <acc_list.txt> <bam_out_dir>
set -uo pipefail

ROOT=/alina-data1/gboldirev1/pacbio_healthy
MM2=$ROOT/tools/minimap2-2.28_x64-linux/minimap2
REF=$ROOT/ref/GRCh38.primary_assembly.genome.fa
MMI=$ROOT/ref/GRCh38.primary_assembly.mmi
SRA=$ROOT/sra
LOG=$ROOT/logs
THREADS=${THREADS:-32}
export PATH=$ROOT/tools/samtools-1.21/bin:$ROOT/tools/sratoolkit.3.1.1-ubuntu64/bin:$PATH

ACC_LIST=${1:?need accession list}
BAM_OUT=${2:?need bam output dir}
mkdir -p "$BAM_OUT" "$SRA" "$LOG"

# Build splice preset index once (reused across all runs)
if [ ! -f "$MMI" ]; then
  echo "[$(date +%T)] building minimap2 splice index..."
  $MM2 -x splice:hq -d "$MMI" "$REF" 2>>"$LOG/index.log"
fi

SUMMARY=${SUMMARY:-$LOG/pipeline_summary.tsv}
[ -f "$SUMMARY" ] || echo -e "run\tstatus\tbam_MB\treads\tsecs" > "$SUMMARY"

while read -r ACC; do
  [ -z "$ACC" ] && continue
  BAM=$BAM_OUT/$ACC.bam
  if [ -f "$BAM" ] && [ -f "$BAM.bai" ]; then
    echo "[$(date +%T)] $ACC already done, skipping"; continue
  fi
  t0=$(date +%s)
  echo "[$(date +%T)] === $ACC : prefetch ==="
  prefetch -O "$SRA" --max-size u "$ACC" >>"$LOG/$ACC.log" 2>&1 || { echo -e "$ACC\tprefetch_fail\t-\t-\t-" >>"$SUMMARY"; rm -rf "$SRA/$ACC"; continue; }

  echo "[$(date +%T)] === $ACC : fasterq-dump ==="
  fasterq-dump --threads $THREADS --concatenate-reads --outdir "$SRA" "$SRA/$ACC/$ACC.sra" >>"$LOG/$ACC.log" 2>&1 \
    || fasterq-dump --threads $THREADS --concatenate-reads --outdir "$SRA" "$ACC" >>"$LOG/$ACC.log" 2>&1 \
    || { echo -e "$ACC\tfqdump_fail\t-\t-\t-" >>"$SUMMARY"; rm -rf "$SRA/$ACC" "$SRA/$ACC".sra "$SRA/$ACC"*.fastq; continue; }

  FQ=$(ls "$SRA/$ACC".fastq "$SRA/$ACC"_1.fastq "$SRA/$ACC".fq 2>/dev/null | head -1)
  [ -z "$FQ" ] && FQ=$(ls "$SRA/$ACC"*.fastq 2>/dev/null | head -1)
  if [ -z "$FQ" ]; then echo -e "$ACC\tno_fastq\t-\t-\t-" >>"$SUMMARY"; rm -rf "$SRA/$ACC"*; continue; fi
  NREADS=$(( $(wc -l < "$FQ") / 4 ))

  echo "[$(date +%T)] === $ACC : minimap2 + sort ==="
  # splice:hq for PacBio HiFi/CCS transcripts; -uf assumes forward-strand cDNA
  $MM2 -t $THREADS -ax splice:hq -uf "$MMI" "$FQ" 2>>"$LOG/$ACC.log" \
    | samtools sort -@ 8 -m 2G -o "$BAM" - >>"$LOG/$ACC.log" 2>&1
  if [ ! -s "$BAM" ]; then echo -e "$ACC\talign_fail\t-\t$NREADS\t-" >>"$SUMMARY"; rm -rf "$SRA/$ACC"*; continue; fi
  samtools index "$BAM"

  BAMMB=$(( $(stat -c %s "$BAM") / 1048576 ))
  t1=$(date +%s)
  echo -e "$ACC\tOK\t$BAMMB\t$NREADS\t$((t1-t0))" >>"$SUMMARY"
  echo "[$(date +%T)] === $ACC DONE : ${BAMMB} MB BAM, $NREADS reads, $((t1-t0))s ==="

  # reclaim scratch
  rm -rf "$SRA/$ACC" "$SRA/$ACC"*.fastq "$SRA/$ACC"*.fq
done < "$ACC_LIST"
echo "ALL_DONE"
