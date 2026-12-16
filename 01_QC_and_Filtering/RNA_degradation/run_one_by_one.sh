#!/bin/bash
## One library at a time: decompress a scratch copy of the STAR BAM (originals in STARmap1 stay untouched/compressed)
## -> RSeQC tin.py (defaults) + DegNorm coverage -> delete the scratch copy before the next library.
set -uo pipefail
B=${BAMDIR:-$HOME/Dropbox/MendelUni_Vinselect/STARmap1}   # STAR BAMs (gzipped), override with BAMDIR
T=${BAMTMP:-${TMPDIR:-/tmp}/rnadeg_bams}; mkdir -p "$T"      # scratch space for the decompressed copies
D=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
for id in "$@"; do
  t0=$(date +%s)
  if [ -s $D/TIN/$id/$id.summary.txt ] && [ -s $D/DegNorm_coverage/$id.rds ]; then echo "$id already done"; rm -f $T/$id.bam $T/$id.bam.bai; continue; fi
  [ -s $T/$id.bam.bai ] || { zcat $B/${id}_Aligned.uniquellyMapped.sorted.bam.gz > $T/$id.bam && samtools index $T/$id.bam; }
  mkdir -p $D/TIN/$id
  ( cd $D/TIN/$id; [ -s $id.summary.txt ] || tin.py -i $T/$id.bam -r $D/genes26169.canonical.bed12 > tin.log 2>&1 ) &
  [ -s $D/DegNorm_coverage/$id.rds ] || Rscript $D/degnorm_coverage_one.R $id $T/$id.bam $D/DegNorm_coverage $D/genes8097_wellcovered.gtf > $D/DegNorm_coverage/$id.log 2>&1
  wait
  if [ -s $D/TIN/$id/$id.summary.txt ] && [ -s $D/DegNorm_coverage/$id.rds ]; then rm -f $T/$id.bam $T/$id.bam.bai; s=deleted; else s="KEPT (check logs)"; fi
  echo "$id done in $(( $(date +%s) - t0 )) s; scratch copy $s; $(df -h $T | tail -1 | awk '{print $4" free"}')"
done
