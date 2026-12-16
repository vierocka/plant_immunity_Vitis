#!/bin/bash
## RNA integrity per library from RNA-seq coverage:
## RSeQC tin.py v5.0.4 (Wang et al. 2016, TIN), default settings (-c 10 min reads, -n 100 sampled positions),
## canonical transcript of the 26,169 analysed genes. Per-sample value = median TIN over transcripts (RSeQC summary).
set -uo pipefail
B=${BAMDIR:-$HOME/Dropbox/MendelUni_Vinselect/STARmap1}   # STAR BAMs (gzipped), override with BAMDIR
T=${BAMTMP:-${TMPDIR:-/tmp}/rnadeg_bams}; mkdir -p "$T"      # scratch space for the decompressed copies
D=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ids=$(ls $B/*_Aligned.uniquellyMapped.sorted.bam.gz | xargs -n1 basename | sed 's/_Aligned.*//')
dec() { id=$1; [ -s $T/$id.bam.bai ] && return 0
  zcat $B/${id}_Aligned.uniquellyMapped.sorted.bam.gz > $T/$id.bam && samtools index $T/$id.bam && echo "$id decompressed $(date +%T)"; }
export -f dec; export B T
echo "$ids" | xargs -P 3 -I{} bash -c 'dec {}'
df -h $T | tail -1
mkdir -p $D/TIN
tin1() { id=$1; mkdir -p $D/TIN/$id; cd $D/TIN/$id
  [ -s $id.summary.txt ] || tin.py -i $T/$id.bam -r $D/genes26169.canonical.bed12 > tin.log 2>&1; echo "$id TIN done $(date +%T)"; }
export -f tin1; export D
echo "$ids" | xargs -P 8 -I{} bash -c 'tin1 {}'
echo "all TIN done $(date +%T)"
