#!/bin/bash
cd /alina-data1/gboldirev1/pacbio_healthy
export PATH="$PWD/tools/gffcompare-0*:$PWD/tools:$PATH"
GFFC=$(ls tools/gffcompare*/gffcompare 2>/dev/null | head -1); [ -x "$GFFC" ] || GFFC=$(which gffcompare)
GTF=ref/gencode.v46.primary_assembly.annotation.gtf
LOG=logs/crosscompare.log; : > $LOG
mkdir -p crosscompare
# Build guided union merge too (from stringtie/ = guided) using default stringtie merge
ST=$(ls tools/*/stringtie 2>/dev/null | head -1)
: > merged/guided_gtf_list.txt
for f in stringtie/*.gtf; do grep -qP "\ttranscript\t" "$f" && echo "$f" >> merged/guided_gtf_list.txt; done
[ -f merged/merged_guided_default.gtf ] || $ST --merge -o merged/merged_guided_default.gtf merged/guided_gtf_list.txt >> $LOG 2>&1
# pairwise gffcompare each method vs GENCODE reference
for f in merged/merged_stringtie_default.gtf merged/merged_occurrence_k2.gtf merged/merged_guided_default.gtf merged/merged_isoquant.gtf; do
  [ -f $f ] || continue
  name=$(basename $f .gtf)
  echo "[$(date)] gffcompare $name vs GENCODE" >> $LOG
  $GFFC -r $GTF -o crosscompare/$name $f >> $LOG 2>&1
done
touch logs/CROSSCOMPARE_DONE
