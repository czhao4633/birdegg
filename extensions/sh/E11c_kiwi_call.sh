#!/bin/bash
# E11c_kiwi_call.sh
# Joint SNP calling in all kiwi BAMs (bcftools mpileup + call -m), 14
# chunks of 20 Mb at a time. Keeps biallelic SNPs with QUAL >= 30 and sets
# genotypes with depth < 5 to missing. Missingness, MAF and thinning filters
# are in E11_kiwi_popgen.R.
# Run from the repository root after E11b. Output:
#   extensions/cache/E11_kiwi/kiwi_snps.vcf.gz (+ .csi)
set -euo pipefail
W=extensions/cache/E11_kiwi
mkdir -p "$W/calls"
ls "$W"/bam/*.bam | grep -v "\.tmp\.bam$" | sort > "$W/bams.txt"
echo "BAMs: $(wc -l < "$W/bams.txt")"
# 20 Mb chunks, in reference order
awk -v OFS='' '{for (s = 1; s <= $2; s += 20000000) {e = s + 20000000 - 1; if (e > $2) e = $2; print $1, ":", s, "-", e}}' \
  "$W/ref.fa.fai" > "$W/regions.txt"
echo "regions: $(wc -l < "$W/regions.txt")"
call_one() {
  r=$1; W=extensions/cache/E11_kiwi
  out="$W/calls/$(echo "$r" | tr ':-' '__').bcf"
  [ -s "$out" ] && return 0
  bcftools mpileup -f "$W/ref.fa" -b "$W/bams.txt" -r "$r" -q 20 -Q 20 -d 1000 \
      -a FORMAT/AD,FORMAT/DP -Ou 2> /dev/null |
    bcftools call -m -v -Ob -o "$out.tmp" && mv "$out.tmp" "$out"
}
export -f call_one
xargs -P 14 -I{} bash -c 'call_one "$@"' _ {} < "$W/regions.txt"
# concatenate in reference order
while read -r r; do echo "$W/calls/$(echo "$r" | tr ':-' '__').bcf"; done < "$W/regions.txt" > "$W/call_files.txt"
bcftools concat -f "$W/call_files.txt" -Ob -o "$W/kiwi_raw.bcf"
bcftools index -f "$W/kiwi_raw.bcf"
bcftools view -m2 -M2 -v snps -i 'QUAL>=30' -Ou "$W/kiwi_raw.bcf" |
  bcftools +setGT -Ou -- -t q -n . -i 'FMT/DP<5' |
  bcftools view -Oz -o "$W/kiwi_snps.vcf.gz"
bcftools index -f "$W/kiwi_snps.vcf.gz"
echo "raw variants: $(bcftools view -H "$W/kiwi_raw.bcf" | wc -l)"
echo "biallelic SNPs, QUAL >= 30: $(bcftools view -H "$W/kiwi_snps.vcf.gz" | wc -l)"
