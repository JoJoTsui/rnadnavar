#!/usr/bin/env bash
# Authenticate the BCM chr20 extraction without using any calls or truth.
set -euo pipefail
original=$1
slice=$2
dest=$3
role=$4
case "$role" in
    tumor)
        bam=HG008-T_Illumina_195x_GRCh38-GIABv3.bam
        md5=47b25b4142ac83951b99cf0d3567cdbd
        bai=9d003081ebcf569bb1e0bfff018e362f ;;
    normal)
        bam=HG008-N-D_Illumina_169x_GRCh38-GIABv3.bam
        md5=3bd49f37bc4e44b6f601a8e80d741d90
        bai=98c5bde4fcaddd72d173bf5871587248 ;;
    *) exit 2 ;;
esac
set -C
src="$original/$bam"
part="$slice/$role.bam"
printf '%s  %s\n' "$md5" "$src" "$bai" "$src.bai" > "$dest/$role.md5"
samtools quickcheck -v "$src" "$part"
md5sum -c "$dest/$role.md5"
echo "verified publisher $role"
# Compare the ordered, decoded alignment records including qualities and tags.
samtools view "$src" chr20 | sha256sum > "$dest/$role.original.sam.sha256"
samtools view "$part" | sha256sum > "$dest/$role.slice.sam.sha256"
cmp "$dest/$role.original.sam.sha256" "$dest/$role.slice.sam.sha256"
samtools idxstats "$src" | awk '$1=="chr20"{print $2,$3,$4}' > "$dest/$role.source.count"
samtools idxstats "$part" | awk '$1=="chr20"{print $2,$3,$4}' > "$dest/$role.slice.count"
awk 'NR==1 && $1==64444167 && $2>0 {ok=1} END {exit !ok}' "$dest/$role.source.count"
cmp "$dest/$role.source.count" "$dest/$role.slice.count"
sha256sum "$part" "$part.bai" > "$dest/$role.sha256"
cat "$dest/$role.slice.count" "$dest/$role.slice.sam.sha256"
