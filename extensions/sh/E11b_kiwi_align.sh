#!/bin/bash
# E11b_kiwi_align.sh
# Trims (fastp) and aligns (minimap2 -ax sr) each kiwi GBS run to the
# A. mantelli reference bAptMan1.hap1; sorts and indexes (samtools).
# Runs whose fastq.gz does not yet match the ENA MD5 are skipped and
# retried every 30 s, so this can run alongside E11a.
# No duplicate marking (GBS reads share start positions).
# Run from the repository root. Output: extensions/cache/E11_kiwi/bam/<run>.bam
set -euo pipefail
RAW=extensions/data/raw/sra_kiwi
W=extensions/cache/E11_kiwi
mkdir -p "$W/bam" "$W/fastp"
[ -s "$W/ref.mmi" ] || { gunzip -c extensions/data/raw/ref_kiwi/GCF_036417845.1_bAptMan1.hap1_genomic.fna.gz > "$W/ref.fa";
                         samtools faidx "$W/ref.fa"; minimap2 -x sr -t 8 -d "$W/ref.mmi" "$W/ref.fa"; }

awk -F'\t' 'NR > 1 && $3 != "Apteryx rowi" {print $1, $2, $11}' "$RAW/ena_filereport_PRJNA338056.tsv" > "$W/runs.txt"
n_total=$(wc -l < "$W/runs.txt")
while true; do
  n_done=0
  while read -r run sample md5; do
    bam="$W/bam/$run.bam"
    if [ -s "$bam.csi" ]; then n_done=$((n_done + 1)); continue; fi
    fq="$RAW/fastq/$run.fastq.gz"
    [ -s "$fq" ] && [ "$(md5 -q "$fq")" = "$md5" ] || continue
    fastp -i "$fq" --stdout -w 3 -q 20 -u 40 -l 50 \
          -j "$W/fastp/$run.json" -h /dev/null 2> "$W/fastp/$run.log" |
      minimap2 -t 10 -ax sr -R "@RG\tID:$run\tSM:$run\tLB:$sample" "$W/ref.mmi" - 2> "$W/bam/$run.minimap2.log" |
      samtools sort -@ 2 -m 1G -o "$bam.tmp.bam" - 2> /dev/null
    mv "$bam.tmp.bam" "$bam"
    samtools index -c "$bam"
    n_done=$((n_done + 1))
  done < "$W/runs.txt"
  echo "$(date +%H:%M:%S) aligned $n_done of $n_total"
  [ "$n_done" -eq "$n_total" ] && break
  sleep 30
done
