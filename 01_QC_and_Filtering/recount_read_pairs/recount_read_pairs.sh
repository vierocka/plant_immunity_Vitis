#!/bin/bash
## Re-count fragments (read pairs) with featureCounts --countReadPairs (BMC revision, 2026-12-08).
## Original 2023 counts (STARmap1/fC) used -p without --countReadPairs (Subread >= 2.0.2 -> reads counted).
## Input: STARmap1/*_Aligned.uniquellyMapped.sorted.bam.gz (STAR 2.7.10b, samtools view -q 20, gzip on top of BGZF).
## Validation: A11 re-counted in read mode reproduces STARmap1/fC/A11.count for all 51,094 features (0 differences).
## Same SAF and options as 2023, plus --countReadPairs. featureCounts v2.0.6 (local).
set -euo pipefail
B=${BAMDIR:-$HOME/Dropbox/MendelUni_Vinselect/STARmap1}
SAF=${SAF:-$HOME/Dropbox/MendelUni_Vinselect/reference/ref_Vv_Pv_genes.saf}
OUT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/fC_pairs
TMP=${TMPDIR:-/tmp}/recount_pairs
mkdir -p $OUT $TMP
for f in $B/*_Aligned.uniquellyMapped.sorted.bam.gz; do
  ID=$(basename $f _Aligned.uniquellyMapped.sorted.bam.gz)
  [ -s $OUT/$ID.count.summary ] && continue
  zcat $f > $TMP/$ID.bam
  featureCounts -T 10 -p --countReadPairs -F SAF -a $SAF -o $OUT/$ID.count $TMP/$ID.bam > $OUT/$ID.log 2>&1
  rm -f $TMP/$ID.bam
  echo "$ID done $(date +%T)"
done
featureCounts -v 2>&1 | grep -v '^$' > $OUT/featureCounts_version.txt
