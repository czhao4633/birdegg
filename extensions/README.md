# Follow-up analyses

These analyses follow up the main study. They read its processed data and
output tables (`data/processed/`, `output/tables/`) and write only inside
`extensions/`. Methods, results and limitations are in
[`REPORT.md`](REPORT.md).

## Analyses

Analyses 1 and 3 test or qualify results of the main study. Analyses 2
and 4 are descriptive, because only six lineages are available. Analyses
5, 5b and 7 ask whether a follow-up study would be feasible. The
population genomic analyses (6, 8) describe structure within species that
the egg analyses treat as single units; like 5, 5b and 7, they test
nothing about egg shape. Further work is listed at the end of the report.

| No. | Analysis | Script | Run time (14 cores) |
|---|---|---|---|
| 1a, 1b | OUwie models (BM1, BMS, OU1, OUM, OUMV, OUMA) on stochastic maps over 100 posterior trees; parametric bootstrap for identifiability | `R/E1_ou_models.R` | 31 min; bootstrap 61 min |
| 1c | Variance and extreme values of flightless species against a volant-only null | `R/E1b_variance_null.R` | < 1 min |
| 1d | The 1a models with an estimated tip variance (`tip.fog`) | `R/E7_tip_error.R` | 66 min |
| 1e | BM models whose rate and tip variance may differ between groups; bootstrap; eggs per species | `R/E8_group_tip_variance.R` | 2 min |
| 2 | Egg-shape difference against time since flight loss | `R/E2_time_since_loss.R` | 1 min |
| 3 | Island endemism as a confounder | `R/E3_insularity.R` | 2 min |
| 4 | OU process model of relaxed selection or a shifted optimum | `R/E4_process_model.R` | < 1 min |
| 5 | Flightless rails without egg data; power if they were measured | `R/E5_rail_gap_power.R` | 4 min |
| 5b | Digitised museum eggs of those rails (GBIF) | `R/E6_rail_egg_holdings.R` | < 1 min with cached responses |
| 6 | Population structure in public penguin RAD-seq SNP sets: PCA, FST, ADMIXTURE | `R/E9_popgen.R` | 13 min; 2 min with cached ADMIXTURE runs |
| 7 | Museum eggs of those penguins by collection locality (GBIF) | `R/E10_penguin_egg_localities.R` | < 1 min with cached responses |
| 8 | Kiwi population structure from raw GBS reads: trimming, alignment, SNP calling, PCA, FST, ADMIXTURE, isolation by distance | `sh/E11a`–`E11c`, `R/E11_kiwi_popgen.R` | download 20 min; alignment 10 s per bird; calling 4 min; R script 16 min |

`R/00_ext_setup.R` holds shared paths, plot style and the stochastic-map
model. `R/popgen_functions.R` holds the plink2 wrappers, PCA, FST and
ADMIXTURE cluster matching used by both E9 and E11.

## How to run

Run the main pipeline first (`Rscript run_all.R`). Then, from the
repository root:

```
Rscript extensions/R/E2_time_since_loss.R    # E4 reads its output
Rscript extensions/R/E1b_variance_null.R
Rscript extensions/R/E3_insularity.R
Rscript extensions/R/E4_process_model.R
Rscript extensions/R/E1_ou_models.R
Rscript extensions/R/E5_rail_gap_power.R
Rscript extensions/R/E6_rail_egg_holdings.R  # reads E5 output; queries GBIF
Rscript extensions/R/E7_tip_error.R          # reads the E1 cache (100 trees)
Rscript extensions/R/E8_group_tip_variance.R # compares with the E7 cache if present
Rscript extensions/R/E9_popgen.R             # needs the Dryad files below
Rscript extensions/R/E10_penguin_egg_localities.R  # queries GBIF
bash extensions/sh/E11a_kiwi_download.sh     # about 11.5 GB from ENA and NCBI
bash extensions/sh/E11b_kiwi_align.sh
bash extensions/sh/E11c_kiwi_call.sh
Rscript extensions/R/E11_kiwi_popgen.R       # fetches BioSample records once
```

Environment variables for shorter runs (defaults in brackets):

- E1, E8: `EXT_N_TREES` (100), `EXT_N_BOOT` (100). For a quick trial:
  `EXT_N_TREES=4 EXT_N_BOOT=3 Rscript extensions/R/E1_ou_models.R`.
- E7: `EXT_N_TREES` (100) and `EXT_TRAITS`, a comma-separated subset of
  the five traits.
- E9, E11: `EXT_N_PERM` (999 FST permutations), `EXT_N_BOOT` (1,000
  bootstrap resamples of loci), `EXT_N_ADMIX_RUNS` (10 per K), and
  `ADMIXTURE_BIN` for the ADMIXTURE binary.

Results are cached in `extensions/cache/` under names that include these
settings; delete a cache file to recompute it. An ADMIXTURE run is reused
only if its input files (by MD5) and seed are unchanged. The kiwi
intermediate files (reference index, BAMs, calls; about 13 GB) are in
`extensions/cache/E11_kiwi/`.

## Seeds

All random steps use the project seed (`SEED` = 1213, `R/00_setup.R`) plus
a fixed offset:

| Step | Seed |
|---|---|
| Stochastic maps (E1; reused by E7, E8) | `SEED + 3e6 + tree` |
| E1 bootstrap | `SEED + 4e6 + 1e5 * trait + 1e4 * generator + replicate` |
| E2 bootstrap | `SEED + 5e6` |
| E1b simulations | `SEED + 6e6 + 1e4 * trait` |
| E5 simulations | `SEED + 7e6 + 1e5 * trait + 1e4 * scenario + replicate` |
| E8 bootstrap | `SEED + 8e6 + 1e5 * trait + 1e4 * generator + replicate` |
| E9 SNP thinning | `SEED + 9e6 + dataset` |
| E9 FST bootstrap and permutations | `SEED + 9e6 + 1e4 * dataset + comparison` (+ 5000 between rockhopper taxa) |
| E9 ADMIXTURE (`-s`) | `SEED + 9e6 + 1e5 * dataset + 100 * K + run` |
| E11 FST | `SEED + 11e6 + 1e4 * dataset + comparison` |
| E11 ADMIXTURE (`-s`) | `SEED + 11e6 + 1e5 * dataset + 100 * K + run` |
| E11 Mantel test; map jitter | `SEED + 11e6 + 900 + dataset`; `SEED + 11e6 + 950` |

E3 and E4 are deterministic, as are read alignment and SNP calling.

## Software

R packages, including those added here (OUwie 3.0.3 with corHMM 2.8,
geiger 2.0.12, nloptr 2.2.1), are recorded in the repository's
`renv.lock`. nloptr needs the NLopt library; on macOS without CMake,
install it first (`brew install nlopt`; NLopt 2.11.0 was used).

Command-line tools:

- PLINK 2.0 (`plink2`) v2.0.0-b.1.6 M1 (8 Dec 2026), Homebrew
  `plink-ng`, on `PATH`.
- ADMIXTURE 1.3.0, macOS binary
  (<https://dalexander.github.io/admixture/binaries/admixture_macosx-1.3.0.tar.gz>,
  SHA-256 `20573453d788e33c01a2756bd9200fd146adf8918b9bb4013d307055926331fc`).
  It is an x86_64 binary and runs under Rosetta 2 on Apple silicon. It is
  expected at
  `extensions/tools/admixture_download/dist/admixture_macosx-1.3.0/admixture`
  (not tracked) unless `ADMIXTURE_BIN` is set.
- For analysis 8, from Homebrew: fastp 1.4.0, minimap2 2.31-r1302,
  samtools 1.25 and bcftools 1.25.

## Data sources

Besides the main pipeline's inputs (main README, `data/raw/MANIFEST.csv`):

- **Insularity** (analysis 3): Sayol F, Steinbauer MJ, Blackburn TM,
  Antonelli A, Faurby S (2020). Anthropogenic extinctions conceal
  widespread evolution of flightlessness in birds. *Science Advances*
  6(49): eabb6095. <https://doi.org/10.1126/sciadv.abb6095>. Data file
  S2, column `IslandEndemic`, from the file the main pipeline already uses.
- **Museum egg records** (5b, 7): GBIF occurrence and species-match API
  (<https://api.gbif.org/v1/>), preserved specimens; rails queried
  2026-12-15, penguins 2026-12-16. Raw responses are kept gzipped in
  `extensions/data/raw/gbif/` and `gbif_penguins/`, with the date in
  `RETRIEVED.txt`, and reruns reuse them. Records belong to the
  publishing institutions named in the output tables. API queries have no
  DOI; a GBIF download of the same query would provide one.
- **Penguin SNP data** (6), both CC0 on Dryad, downloaded 2026-12-16.
  Dryad downloads need a login, so the files are not tracked; place them
  in the folders below, where `RETRIEVED.txt` lists the files with sizes
  and checksums.
  - Frugone MJ et al. (2021). Taxonomy based on limited genomic markers
    may underestimate species diversity of rockhopper penguins and
    threaten their conservation. *Diversity and Distributions* 27:
    2277–2296. <https://doi.org/10.1111/ddi.13399>. Data:
    <https://doi.org/10.5061/dryad.mw6m905v6>, in
    `extensions/data/raw/dryad_rockhopper/`: the 93-individual VCF, the
    two popmaps, the README and, under `author_inputs/`, the unpacked
    `PCA`, `Structure` and `3taxa_Fst_genDiversity` folders (used only to
    check the published PCA).
  - Clucas GV et al. (2018). Comparative population genomics reveals key
    barriers to dispersal in Southern Ocean penguins. *Molecular Ecology*
    27: 4680–4697. <https://doi.org/10.1111/mec.14896>. Data:
    <https://doi.org/10.5061/dryad.bs30388>, in
    `extensions/data/raw/dryad_pygoscelis/`: `Adelie.vcf`,
    `Chinstrap.vcf`, `Gentoos_all-SNPs.vcf`, `Gentoos_neutral-SNPs.vcf`.
- **Kiwi** (8). `sh/E11a_kiwi_download.sh` fetches the reads and the
  reference genome (not tracked) and checks each file against the
  archive's MD5; the run list and download date are in
  `extensions/data/raw/sra_kiwi/`.
  - NCBI BioProject PRJNA338056, "Kiwi Genotype by sequencing data"
    (University of Toronto): single-end Illumina HiSeq 2000 GBS reads,
    from the ENA mirror
    (<https://www.ebi.ac.uk/ena/browser/view/PRJNA338056>). Of 97 runs,
    the 83 that are not *Apteryx rowi* are used (11.04 GB). The archive
    record names no paper; the data are probably those of Weir JT,
    Haddrath O, Robertson HA, Colbourne RM, Baker AJ (2016). Explosive
    ice age diversification of kiwi. *PNAS* 113.
    <https://doi.org/10.1073/pnas.1603795113> (not confirmed).
  - The BioSample records of those runs (locality, coordinates), from
    NCBI E-utilities: `extensions/data/raw/sra_kiwi/biosample_PRJNA338056.xml.gz`
    (tracked).
  - Reference genome *Apteryx mantelli* bAptMan1.hap1, NCBI RefSeq
    GCF_036417845.1 (chromosome level, 1.50 Gb),
    <https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_036417845.1/>.

  Kiwi are a taonga species for Māori. The terms of reuse have not been
  checked beyond the archives' own, and the original authors have not
  been consulted.

## Checks

- Every downloaded file matches the size or checksum given by Dryad, ENA
  or NCBI.
- The FST code agrees with plink2: largest difference 5 × 10⁻⁷ over 136
  penguin comparisons, 4 × 10⁻⁷ for kiwi.
- The PCA percentages and gentoo FST range published for the penguin
  data are reproduced (REPORT, analysis 6).
- ADMIXTURE clusters are matched between runs by an exact subset search;
  on 390 random cases with K = 1–7 it gives the same matches as a full
  search over permutations.
- E8's Brownian-motion likelihood reproduces the OUwie fits of E7 on all
  100 trees (log-likelihood within 0.006, tip variance within 0.9 %).
- Reruns of E9 and E11 give identical tables.

## Changes

- 2026-12-18: functions shared by E9 and E11 moved to
  `R/popgen_functions.R` (all E9 and E11 tables unchanged); added packages
  recorded in `renv.lock`; REPORT reorganised; comments corrected.
- 2026-12-16: analyses 1d and 1e (tip variance), 6 (penguins; the
  gentoo neutral SNP set was added as a sixth data set, placed last so
  that the seeds of the other five did not change), 7 and 8 (kiwi).
- 2026-12-15: analyses 5 and 5b (rails).
- Before that: analyses 1a–4.
