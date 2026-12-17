#!/bin/bash
# E11a_kiwi_download.sh
# Data for analysis 8 (kiwi):
#   - GBS reads of BioProject PRJNA338056 from ENA, all runs except
#     Apteryx rowi (no egg data);
#   - reference genome GCF_036417845.1 (A. mantelli, bAptMan1.hap1) from NCBI.
# Files are checked against the ENA or NCBI MD5; correct files already
# present are kept. Run from the repository root.
set -euo pipefail
RAW=extensions/data/raw/sra_kiwi
REF=extensions/data/raw/ref_kiwi
mkdir -p "$RAW/fastq" "$REF"

# Run list (ENA portal API)
[ -s "$RAW/ena_filereport_PRJNA338056.tsv" ] || curl -s -o "$RAW/ena_filereport_PRJNA338056.tsv" \
  "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA338056&result=read_run&fields=run_accession,sample_accession,scientific_name,tax_id,library_layout,library_strategy,instrument_model,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes&format=tsv"

# Reference genome
U=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/036/417/845/GCF_036417845.1_bAptMan1.hap1
F=GCF_036417845.1_bAptMan1.hap1_genomic.fna.gz
MD5_REF=$(curl -s "$U/md5checksums.txt" | awk -v f="./$F" '$2 == f {print $1}')
if [ ! -s "$REF/$F" ] || [ "$(md5 -q "$REF/$F")" != "$MD5_REF" ]; then
  curl -s -o "$REF/$F" "$U/$F"
  [ "$(md5 -q "$REF/$F")" = "$MD5_REF" ] || { echo "MD5 mismatch: $F"; rm -f "$REF/$F"; exit 1; }
fi
echo "reference OK: $F $MD5_REF"

# Reads: 16 in parallel; interrupted transfers are resumed (curl -C -),
# up to 40 attempts per file
fetch_one() {
  run=$1; url=$2; md5=$3; bytes=$4; out=extensions/data/raw/sra_kiwi/fastq/$run.fastq.gz
  for attempt in $(seq 1 40); do
    if [ -s "$out" ] && [ "$(stat -f %z "$out")" -ge "$bytes" ]; then
      [ "$(md5 -q "$out")" = "$md5" ] && return 0
      rm -f "$out"                     # full size, wrong MD5
    fi
    curl -s -C - --max-time 900 -o "$out" "https://$url" || true
  done
  echo "FAILED: $run"; return 1
}
export -f fetch_one
awk -F'\t' 'NR > 1 && $3 != "Apteryx rowi" {print $1, $10, $11, $12}' "$RAW/ena_filereport_PRJNA338056.tsv" |
  xargs -P 16 -n 4 bash -c 'fetch_one "$@"' _
n=$(ls "$RAW/fastq" | grep -c fastq.gz)
echo "reads OK: $n files"
{
  echo "Downloaded: $(date +%Y-%m-%d)"
  echo "Reads: ENA, BioProject PRJNA338056, all runs except Apteryx rowi ($n files); MD5 checked against ena_filereport_PRJNA338056.tsv"
  echo "Reference: NCBI $U/$F (MD5 $MD5_REF, checked)"
} > "$RAW/RETRIEVED.txt"
