# E9_popgen.R
# Analysis 6: population structure in two public penguin RAD-seq data sets
# (PCA, FST, ADMIXTURE), as a population-genomics extension of the study.
#
# The egg data are species means from museum eggs, so these genomic data
# cannot test the egg-shape results. They show whether some species used as
# units in the comparative analyses are genetically uniform. All five species
# below are in the egg data, and none of their museum eggs has a locality.
#
# Data (Dryad, CC0; sizes and checksums in
# extensions/data/raw/dryad_*/RETRIEVED.txt):
#   A  Rockhopper penguins: Eudyptes moseleyi, E. chrysocome, E. filholi.
#      ddRAD, 93 individuals from 9 colonies. Stacks 2.52 "full" SNP set
#      (FineRadStructure_14226SNPs_93IND_NewNames.vcf, 14,226 SNPs).
#      Frugone et al. 2021, Diversity and Distributions, doi:10.1111/ddi.13399;
#      Dryad doi:10.5061/dryad.mw6m905v6. Section names cited in the output
#      tables refer to the early-view PDF (NORA repository).
#   B  Adelie (Pygoscelis adeliae), chinstrap (P. antarcticus) and gentoo
#      (P. papua) penguins. RAD-seq, 87 / 44 / 69 individuals from 9 / 5 / 6
#      colonies. Clucas et al. 2018, Molecular Ecology 27: 4680-4697,
#      doi:10.1111/mec.14896; Dryad doi:10.5061/dryad.bs30388. The SNP sets
#      are filtered by the authors (one random SNP per RAD tag, MAF >= 0.01,
#      ...). Both gentoo files are analysed: the total SNP set
#      (Gentoos_all-SNPs.vcf, 10,560 SNPs) and the neutral set the paper
#      analysed (Gentoos_neutral-SNPs.vcf, 10,108 SNPs: the total set without
#      452 BayeScan outlier loci).
#
# Steps for each data set:
#   1. QC with plink2: biallelic SNPs only; drop SNPs missing in > 20% of
#      individuals; minor allele frequency >= 0.05 (A: the authors' threshold
#      for their PCA / FST / STRUCTURE sets) or >= 0.01 (B: as delivered);
#      keep one random SNP per RAD locus (A only; B has one already).
#   2. PCA with plink2 --pca, missing genotypes mean-imputed. Allele
#      frequencies come from the same individuals (--freq, then --read-freq),
#      because plink2 does not estimate them itself from < 50 individuals.
#      Variance explained = eigenvalue / sum of all eigenvalues; also given
#      as a share of the first 10 eigenvalues only (the 10 PCs plink2 writes
#      by default), because that reproduces the figures in Frugone et al.
#   3. Weir & Cockerham (1984) FST, ratio of averages over loci. Coded here
#      and checked against plink2 --fst method=wc. Computed between pairs of
#      colonies, between taxa (A), and over all colonies. 95% CI from 1,000
#      bootstrap resamples of loci. P from 999 permutations of individuals
#      between the groups compared; Benjamini-Hochberg within each data set.
#   4. ADMIXTURE 1.3.0, K = 1-6, 10 runs per K with different seeds, 5-fold
#      cross-validation error. The run with the highest log-likelihood at each
#      K is the one plotted; clusters of different runs are matched exactly
#      (popgen_functions.R, shared with E11).
#   Check: PCA of the authors' own filtered sets, to compare with the
#   variance explained given in the paper: 2,301 SNPs, 3 taxa (author_inputs/
#   3taxa_Fst_genDiversity/2301Snps_93IND_9popspopulations.snps.vcf) and
#   922 SNPs, E. chrysocome + E. filholi (author_inputs/PCA/
#   922SNPs_69Ind_chrysocome_filholi_pops.plink.ped/.map).
#
# Seeds: SNP thinning SEED + 9e6 + d (d = data set index). FST bootstrap and
# permutations SEED + 9e6 + 1e4 * d + j (j = comparison index; + 5000 for the
# comparisons between rockhopper taxa). ADMIXTURE -s
# SEED + 9e6 + 1e5 * d + 100 * K + run.
#
# Colony codes in B (APBI, GPKG, ...) are the sample-name prefixes in the
# Dryad VCFs. The colony each code stands for is listed in the paper's
# Supporting Table S1, which is not used here; codes are reported as they
# are and not translated.
#
# Needs plink2 and ADMIXTURE (see README; ADMIXTURE_BIN overrides the path).
# Settings via environment variables (defaults = full run):
#   EXT_N_PERM (999), EXT_N_BOOT (1000), EXT_N_ADMIX_RUNS (10)
# Outputs: extensions/output/tables/E9_popgen_*.csv,
#          extensions/output/figures/E9_popgen_*.(pdf|png);
#          intermediate files in extensions/cache/E9_popgen/

if (Sys.getenv("OPENBLAS_NUM_THREADS") != "1") {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  status <- system2(file.path(R.home("bin"), "Rscript"), script,
                    env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1"))
  quit(save = "no", status = status)
}

source(here::here("extensions", "R", "00_ext_setup.R"))
source(here::here("extensions", "R", "popgen_functions.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(parallel)
})

N_PERM       <- as.integer(Sys.getenv("EXT_N_PERM", "999"))
N_BOOT       <- as.integer(Sys.getenv("EXT_N_BOOT", "1000"))
N_ADMIX_RUNS <- as.integer(Sys.getenv("EXT_N_ADMIX_RUNS", "10"))
K_MAX        <- 6L
N_CORES      <- max(1L, parallel::detectCores() - 1L)
SEED_E9      <- SEED + 9e6

BIN <- list(
  plink2    = unname(Sys.which("plink2")),
  admixture = Sys.getenv("ADMIXTURE_BIN", file.path(EXT$root, "tools", "admixture_download", "dist",
                                                    "admixture_macosx-1.3.0", "admixture"))
)
if (!nzchar(BIN$plink2)) stop("plink2 not found on PATH")
if (!file.exists(BIN$admixture)) stop("ADMIXTURE not found at ", BIN$admixture)

RAW  <- file.path(EXT$root, "data", "raw")
RH   <- file.path(RAW, "dryad_rockhopper")
PY   <- file.path(RAW, "dryad_pygoscelis")
WORK <- file.path(EXT$cache, "E9_popgen")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)

t_start <- Sys.time()

# ---- Tool wrappers -----------------------------------------------------------

# The Stacks VCFs are ordered by RAD locus, not by scaffold; plink2 needs
# them sorted, in a step of its own
import_vcf <- function(vcf, out) plink(c("--vcf", vcf, "--make-pgen", "--sort-vars"), out)

tool_versions <- function() {
  pv <- suppressWarnings(system2(BIN$plink2, "--version", stdout = TRUE, stderr = TRUE))[1]
  av <- suppressWarnings(system2(BIN$admixture, character(0), stdout = TRUE, stderr = TRUE))
  av <- trimws(grep("ADMIXTURE Version", av, value = TRUE)[1])
  c(plink2 = pv, admixture = av)
}

# ---- Sample tables -----------------------------------------------------------

RH_COLONIES <- c("Nightingale", "Amsterdam",                # E. moseleyi
                 "Falklands", "Staten", "Terhalten",         # E. chrysocome
                 "Marion", "Crozet", "Kerguelen", "Macquarie") # E. filholi
RH_TAXA <- c(Moseleyi = "E. moseleyi", Chrysocome = "E. chrysocome", Filholi = "E. filholi")

read_popmap <- function(f, value) {
  x <- utils::read.delim(f, header = FALSE, colClasses = "character", strip.white = TRUE,
                         col.names = c("popmap_id", value))
  x[[value]] <- trimws(x[[value]])
  x
}

# The Dryad VCF names samples <colony>_<id>; the authors' popmaps use
# <id>_Eudyptes_<species>_R1. The 8 Macquarie birds are Macquarie_<n> in the
# VCF and ROY<n>_Eudyptes_schlegeli_R1 in the popmaps. The popmaps give
# their colony as Macquarie and their taxon as Filholi.
rockhopper_popmap <- function() {
  isl <- read_popmap(file.path(RH, "popmap_islands_93IND.txt"), "popmap_colony")
  spp <- read_popmap(file.path(RH, "popmap_species93IND.txt"), "popmap_taxon")
  pm <- inner_join(isl, spp, by = "popmap_id")
  stopifnot(nrow(pm) == 93, nrow(isl) == 93, nrow(spp) == 93)
  pm$key <- sub("^ROY", "", sub("_.*$", "", pm$popmap_id))
  pm$species_in_id <- sub("^[^_]+_Eudyptes_([a-z]+)_.*$", "\\1", pm$popmap_id)
  stopifnot(!anyDuplicated(pm$key), all(pm$popmap_taxon %in% names(RH_TAXA)))
  pm
}

rockhopper_samples <- function(vcf_samples) {
  pm <- rockhopper_popmap()
  s <- tibble(sample = vcf_samples,
              colony = sub("_.*$", "", vcf_samples),
              key    = sub("^[^_]+_", "", vcf_samples)) |>
    left_join(pm, by = "key")
  if (anyNA(s$popmap_colony) || any(s$colony != s$popmap_colony))
    stop("Rockhopper VCF names and popmaps disagree")
  s |>
    mutate(taxon = unname(RH_TAXA[popmap_taxon]),
           colony = factor(colony, levels = RH_COLONIES)) |>
    select(sample, colony, taxon, popmap_id, species_in_id)
}

pygoscelis_samples <- function(vcf_samples, taxon) {
  code <- substr(vcf_samples, 1, 4)
  stopifnot(grepl("^[ACG]P[A-Z]{2}$", code))
  tibble(sample = vcf_samples, colony = factor(code, levels = sort(unique(code))),
         taxon = taxon, popmap_id = NA_character_, species_in_id = NA_character_)
}

vcf_samples <- function(vcf) {
  h <- readLines(vcf, n = 200)
  strsplit(h[startsWith(h, "#CHROM")], "\t")[[1]][-(1:9)]
}

# ---- Data sets ---------------------------------------------------------------

RH_VCF <- file.path(RH, "FineRadStructure_14226SNPs_93IND_NewNames.vcf")
rh_all <- rockhopper_samples(vcf_samples(RH_VCF))

DATASETS <- list(
  list(name = "rockhopper", label = "Rockhopper penguins (3 taxa)", vcf = RH_VCF, maf = 0.05,
       one_per_locus = TRUE, samples = rh_all),
  list(name = "rockhopper_cf", label = "E. chrysocome + E. filholi", vcf = RH_VCF, maf = 0.05,
       one_per_locus = TRUE, samples = filter(rh_all, taxon != "E. moseleyi") |> mutate(colony = droplevels(colony))),
  list(name = "adelie", label = "Adelie penguin", vcf = file.path(PY, "Adelie.vcf"), maf = 0.01,
       one_per_locus = FALSE,
       samples = pygoscelis_samples(vcf_samples(file.path(PY, "Adelie.vcf")), "P. adeliae")),
  list(name = "chinstrap", label = "Chinstrap penguin", vcf = file.path(PY, "Chinstrap.vcf"), maf = 0.01,
       one_per_locus = FALSE,
       samples = pygoscelis_samples(vcf_samples(file.path(PY, "Chinstrap.vcf")), "P. antarcticus")),
  list(name = "gentoo", label = "Gentoo penguin", vcf = file.path(PY, "Gentoos_all-SNPs.vcf"), maf = 0.01,
       one_per_locus = FALSE,
       samples = pygoscelis_samples(vcf_samples(file.path(PY, "Gentoos_all-SNPs.vcf")), "P. papua")),
  # Last, so that the seeds of data sets 1-5 (by index) do not change
  list(name = "gentoo_neutral", label = "Gentoo penguin, neutral SNPs",
       vcf = file.path(PY, "Gentoos_neutral-SNPs.vcf"), maf = 0.01, one_per_locus = FALSE,
       samples = pygoscelis_samples(vcf_samples(file.path(PY, "Gentoos_neutral-SNPs.vcf")), "P. papua"))
)
for (d in seq_along(DATASETS)) DATASETS[[d]]$index <- d
names(DATASETS) <- vapply(DATASETS, `[[`, "", "name")

# ---- QC ----------------------------------------------------------------------

run_qc <- function(ds) {
  dir <- file.path(WORK, ds$name)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  p <- function(x) file.path(dir, x)
  writeLines(c("#IID", ds$samples$sample), p("keep.txt"))

  import_vcf(ds$vcf, p("s00_vcf"))
  plink(c("--pfile", p("s00_vcf"), "--keep", p("keep.txt"), "--snps-only", "--max-alleles", "2",
          "--make-pgen"), p("s0_input"))
  plink(c("--pfile", p("s0_input"), "--geno", "0.2", "--make-pgen"), p("s1_geno"))
  plink(c("--pfile", p("s1_geno"), "--maf", ds$maf, "--make-pgen"), p("s2_maf"))

  pvar <- read_pvar(p("s2_maf"))
  stopifnot(!anyDuplicated(pvar$ID))
  locus <- sub("[:_].*$", "", pvar$ID)   # Stacks locus: "1:35:+" (v2), "8_71" (v1.42), "21" (v1.35)
  if (ds$one_per_locus) {
    set.seed(SEED_E9 + ds$index)
    keep <- unlist(lapply(split(seq_along(locus), locus),
                          function(i) if (length(i) == 1L) i else sample(i, 1L)), use.names = FALSE)
  } else {
    if (anyDuplicated(locus)) stop(ds$name, ": more than one SNP per locus")
    keep <- seq_along(locus)
  }
  writeLines(pvar$ID[sort(keep)], p("thin.txt"))
  plink(c("--pfile", p("s2_maf"), "--extract", p("thin.txt"), "--make-pgen"), p("final"))
  plink(c("--pfile", p("final"), "--missing"), p("final"))

  smiss <- data.table::fread(p("final.smiss"))
  names(smiss)[1] <- sub("^#", "", names(smiss)[1])
  qc <- tibble(
    dataset = ds$name,
    step = c("input (biallelic SNPs, selected individuals)", "SNP missing in <= 20% of individuals",
             paste0("minor allele frequency >= ", ds$maf),
             if (ds$one_per_locus) "one random SNP per RAD locus" else "one SNP per RAD locus (already)"),
    n_individuals = vapply(c("s0_input", "s1_geno", "s2_maf", "final"), function(x) count_samples(p(x)), 1L),
    n_snps = vapply(c("s0_input", "s1_geno", "s2_maf", "final"), function(x) count_variants(p(x)), 1L),
    n_rad_loci = c(NA, NA, length(unique(locus)), length(keep)))
  list(prefix = p("final"), qc = qc,
       smiss = tibble(dataset = ds$name, sample = smiss$IID, missing_fraction = smiss$F_MISS))
}

# ---- FST (Weir & Cockerham 1984) ---------------------------------------------

run_fst <- function(G, prefix, samples, ds, column) {
  samples <- samples[match(rownames(G), samples$sample), ]
  grp <- droplevels(as.factor(samples[[column]]))
  lv <- levels(grp)
  pairs <- t(utils::combn(lv, 2))
  base <- SEED_E9 + 1e4 * ds$index + if (column == "taxon") 5000 else 0
  jobs <- c(list(NULL), lapply(seq_len(nrow(pairs)), function(j) pairs[j, ]))
  res <- mclapply(seq_along(jobs), function(j) {
    pr <- jobs[[j]]
    if (is.null(pr)) {
      out <- fst_test(G, grp, base + 0)
      mutate(out, g1 = "all", g2 = "all", n1 = length(grp), n2 = NA_integer_, .before = 1)
    } else {
      i <- grp %in% pr
      out <- fst_test(G[i, , drop = FALSE], grp[i], base + j - 1)
      mutate(out, g1 = pr[1], g2 = pr[2], n1 = sum(grp == pr[1]), n2 = sum(grp == pr[2]), .before = 1)
    }
  }, mc.cores = N_CORES, mc.preschedule = FALSE)
  res <- bind_rows(check_jobs(res, "FST")) |> mutate(dataset = ds$name, grouping = column, .before = 1)
  pl <- plink_fst(prefix, samples, column)
  pl2 <- rename(pl, g1 = g2, g2 = g1)
  res <- left_join(res, bind_rows(pl, pl2), by = c("g1", "g2"))
  pw <- res$g1 != "all"
  res$p_bh <- NA_real_
  res$p_bh[pw] <- stats::p.adjust(res$p_perm[pw], method = "BH")
  res
}

# ---- ADMIXTURE ---------------------------------------------------------------

run_admixture <- function(prefix, ds) {
  dir <- paste0(prefix, "_admixture")
  dir.create(dir, showWarnings = FALSE)
  plink(c("--pfile", prefix, "--make-bed"), file.path(dir, "adm"))
  # ADMIXTURE accepts only integer chromosome codes; it does not use them
  bim <- utils::read.delim(file.path(dir, "adm.bim"), header = FALSE, colClasses = "character")
  bim$V1 <- "1"
  utils::write.table(bim, file.path(dir, "adm.bim"), sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
  md5 <- unname(tools::md5sum(file.path(dir, c("adm.bed", "adm.bim", "adm.fam"))))
  jobs <- expand.grid(K = seq_len(K_MAX), run = seq_len(N_ADMIX_RUNS))
  res <- mclapply(seq_len(nrow(jobs)), function(j) {
    K <- jobs$K[j]; r <- jobs$run[j]
    seed <- as.integer(SEED_E9 + 1e5 * ds$index + 100 * K + r)
    rdir <- file.path(dir, sprintf("K%d_run%02d", K, r))
    dir.create(rdir, showWarnings = FALSE)
    logf <- file.path(rdir, "admixture.log"); md5f <- file.path(rdir, "input.md5")
    qf <- file.path(rdir, sprintf("adm.%d.Q", K))
    cached <- file.exists(logf) && file.exists(qf) && file.exists(md5f) &&
      identical(readLines(md5f), c(md5, as.character(seed))) &&
      any(grepl("^CV error", readLines(logf)))
    if (!cached) {
      cmd <- sprintf("cd %s && %s --cv=5 -s %d -j1 ../adm.bed %d > admixture.log 2>&1",
                     shQuote(rdir), shQuote(BIN$admixture), seed, K)
      status <- system(cmd)
      if (status != 0) stop("ADMIXTURE failed: ", ds$name, " K=", K, " run ", r)
      writeLines(c(md5, as.character(seed)), md5f)
    }
    lg <- readLines(logf)
    list(K = K, run = r, seed = seed,
         loglik = as.numeric(sub("^Loglikelihood: ", "", grep("^Loglikelihood: ", lg, value = TRUE))),
         cv_error = as.numeric(sub("^CV error \\(K=\\d+\\): ", "", grep("^CV error", lg, value = TRUE))),
         Q = as.matrix(utils::read.table(qf)))
  }, mc.cores = N_CORES, mc.preschedule = FALSE)
  res <- check_jobs(res, paste("ADMIXTURE", ds$name))
  fam <- utils::read.table(file.path(dir, "adm.fam"))
  runs <- tibble(dataset = ds$name, K = vapply(res, `[[`, 1L, "K"), run = vapply(res, `[[`, 1L, "run"),
                 seed = vapply(res, `[[`, 1L, "seed"), loglik = vapply(res, `[[`, 0, "loglik"),
                 cv_error = vapply(res, `[[`, 0, "cv_error"))

  # Best run per K; agreement of the other runs with it (mean |Q difference|
  # after matching clusters)
  best_Q <- list(); agree <- list()
  for (K in seq_len(K_MAX)) {
    idx <- which(runs$K == K)
    b <- idx[which.max(runs$loglik[idx])]
    Qb <- res[[b]]$Q
    qd <- vapply(idx, function(i) {
      o <- match_columns(res[[i]]$Q, Qb)
      mean(abs(res[[i]]$Q[, o, drop = FALSE] - Qb))
    }, 0)
    agree[[K]] <- tibble(K = K, run = runs$run[idx], q_diff_to_best = qd)
    best_Q[[K]] <- Qb
  }
  runs <- left_join(runs, bind_rows(agree), by = c("K", "run"))

  # Align cluster labels of the best runs from K = 2 upwards, for plotting
  for (K in 2:K_MAX) {
    o <- match_columns(best_Q[[K]], best_Q[[K - 1]])
    best_Q[[K]] <- best_Q[[K]][, o, drop = FALSE]
  }
  q_long <- bind_rows(lapply(seq_len(K_MAX), function(K) {
    Q <- best_Q[[K]]
    cl <- rep(seq_len(K), each = nrow(Q))
    tibble(sample = rep(fam$V2, K), K = K, cluster = cl, q = as.vector(Q))
  })) |> mutate(dataset = ds$name, .before = 1)
  list(runs = runs, q = q_long)
}

# ---- Run ---------------------------------------------------------------------

message("Tool versions: ", paste(tool_versions(), collapse = "; "))
qc_tab <- list(); smiss_tab <- list(); pca_var <- list(); pca_scores <- list()
fst_tab <- list(); adm_runs <- list(); adm_q <- list()

for (ds in DATASETS) {
  message("== ", ds$name)
  qc <- run_qc(ds)
  qc_tab[[ds$name]] <- qc$qc
  smiss_tab[[ds$name]] <- qc$smiss
  pca <- run_pca(qc$prefix, ds$name)
  pca_var[[ds$name]] <- pca$variance
  pca_scores[[ds$name]] <- pca$scores
  G <- read_genotypes(qc$prefix)
  fst_tab[[ds$name]] <- run_fst(G, qc$prefix, ds$samples, ds, "colony")
  if (ds$name == "rockhopper") fst_tab[["rockhopper_taxa"]] <- run_fst(G, qc$prefix, ds$samples, ds, "taxon")
  adm <- run_admixture(qc$prefix, ds)
  adm_runs[[ds$name]] <- adm$runs
  adm_q[[ds$name]] <- adm$q
  message("   ", ds$name, " done after ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min")
}

# Check: PCA on the authors' own filtered SNP set (2,301 SNPs, 93 individuals)
AUTHOR_VCF <- file.path(RH, "author_inputs", "3taxa_Fst_genDiversity", "2301Snps_93IND_9popspopulations.snps.vcf")
chk_dir <- file.path(WORK, "rockhopper_author_set")
dir.create(chk_dir, showWarnings = FALSE)
import_vcf(AUTHOR_VCF, file.path(chk_dir, "s00_vcf"))
plink(c("--pfile", file.path(chk_dir, "s00_vcf"), "--snps-only", "--max-alleles", "2", "--make-pgen"),
      file.path(chk_dir, "final"))
chk_pca <- run_pca(file.path(chk_dir, "final"), "rockhopper_author_set")
chk_n <- c(individuals = count_samples(file.path(chk_dir, "final")),
           snps = count_variants(file.path(chk_dir, "final")))
AUTHOR_CF <- file.path(RH, "author_inputs", "PCA", "922SNPs_69Ind_chrysocome_filholi_pops.plink")
chk_cf_dir <- file.path(WORK, "rockhopper_cf_author_set")
dir.create(chk_cf_dir, showWarnings = FALSE)
plink(c("--pedmap", AUTHOR_CF, "--make-pgen", "--sort-vars"), file.path(chk_cf_dir, "final"))
chk_cf_pca <- run_pca(file.path(chk_cf_dir, "final"), "rockhopper_cf_author_set")
chk_cf_n <- c(individuals = count_samples(file.path(chk_cf_dir, "final")),
              snps = count_variants(file.path(chk_cf_dir, "final")))

# ---- Tables ------------------------------------------------------------------

samples_all <- bind_rows(lapply(DATASETS, function(ds) mutate(ds$samples, dataset = ds$name, .before = 1) |>
                                  mutate(colony = as.character(colony)))) |>
  left_join(bind_rows(smiss_tab), by = c("dataset", "sample"))
qc_all <- bind_rows(qc_tab)
var_all <- bind_rows(c(pca_var, list(rockhopper_author_set = chk_pca$variance,
                                      rockhopper_cf_author_set = chk_cf_pca$variance)))
scores_all <- bind_rows(pca_scores) |>
  left_join(select(samples_all, dataset, sample, colony, taxon), by = c("dataset", "sample"))
fst_all <- bind_rows(fst_tab)
runs_all <- bind_rows(adm_runs)
q_all <- bind_rows(adm_q)

adm_summary <- runs_all |>
  group_by(dataset, K) |>
  summarise(cv_mean = mean(cv_error), cv_min = min(cv_error), cv_max = max(cv_error),
            loglik_best = max(loglik),
            n_runs_within_1_loglik = sum(loglik > max(loglik) - 1),
            max_q_diff_to_best = max(q_diff_to_best), .groups = "drop") |>
  group_by(dataset) |>
  mutate(lowest_cv = cv_mean == min(cv_mean)) |>
  ungroup()

ext_write_table(samples_all, "E9_popgen_samples")
ext_write_table(qc_all, "E9_popgen_qc")
ext_write_table(var_all |> filter(pc <= 10) |>
                  mutate(across(c(eigenvalue, pct_variance, pct_of_first10), ~ signif(.x, 4))),
                "E9_popgen_pca_variance")
ext_write_table(scores_all |> mutate(across(starts_with("PC"), ~ signif(.x, 4))), "E9_popgen_pca_scores")
ext_write_table(fst_all |> mutate(across(c(fst, ci_lo, ci_hi, fst_plink2), ~ signif(.x, 4)),
                                  across(c(p_perm, p_bh), ~ signif(.x, 3))), "E9_popgen_fst")
ext_write_table(runs_all |> mutate(loglik = round(loglik, 3), cv_error = signif(cv_error, 5),
                                   q_diff_to_best = signif(q_diff_to_best, 3)), "E9_popgen_admixture_runs")
ext_write_table(adm_summary |> mutate(across(c(cv_mean, cv_min, cv_max), ~ signif(.x, 5)),
                                      loglik_best = round(loglik_best, 3),
                                      max_q_diff_to_best = signif(max_q_diff_to_best, 3)),
                "E9_popgen_admixture_summary")

# Mean ADMIXTURE membership of each colony in each cluster (best run per K)
q_colony <- q_all |>
  left_join(select(samples_all, dataset, sample, colony, taxon), by = c("dataset", "sample")) |>
  group_by(dataset, K, taxon, colony, cluster) |>
  summarise(n = n(), mean_q = mean(q), .groups = "drop")
ext_write_table(q_colony |> mutate(mean_q = round(mean_q, 3)), "E9_popgen_admixture_colony_means")

# FST check: own code vs plink2
fst_check <- fst_all |> filter(!is.na(fst_plink2)) |>
  summarise(n = n(), max_abs_diff = max(abs(fst - fst_plink2)))
message("FST, own code vs plink2: ", fst_check$n, " comparisons, max |difference| = ",
        signif(fst_check$max_abs_diff, 3))

# ---- Comparison with the published results -----------------------------------

pct <- function(ds, k) var_all$pct_variance[var_all$dataset == ds & var_all$pc == k]
pct10 <- function(ds, k) var_all$pct_of_first10[var_all$dataset == ds & var_all$pc == k]
pca_pair <- function(ds) paste0(fmt(pct(ds, 1), 2), ", ", fmt(pct(ds, 2), 2), " of all eigenvalues; ",
                                fmt(pct10(ds, 1), 2), ", ", fmt(pct10(ds, 2), 2), " of the first 10")
fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
rng <- function(x, d = 3) paste0(fmt(min(x), d), " to ", fmt(max(x), d))
fst_pairs <- function(ds, grouping = "colony") filter(fst_all, dataset == ds, grouping == !!grouping, g1 != "all")
fst_overall <- function(ds) filter(fst_all, dataset == ds, grouping == "colony", g1 == "all")
rh_pairs <- fst_pairs("rockhopper") |>
  left_join(distinct(select(rh_all, g1 = colony, t1 = taxon)) |> mutate(g1 = as.character(g1)), by = "g1") |>
  left_join(distinct(select(rh_all, g2 = colony, t2 = taxon)) |> mutate(g2 = as.character(g2)), by = "g2")
within_rh <- function(tx) filter(rh_pairs, t1 == tx, t2 == tx)$fst
between_rh <- filter(rh_pairs, t1 != t2)
n_sig <- function(x) paste0(sum(x$p_bh < 0.05), "/", nrow(x))
best_k <- function(ds) adm_summary$K[adm_summary$dataset == ds & adm_summary$lowest_cv]
within_rh_pairs <- filter(rh_pairs, t1 == t2)
# Gentoo colony pairs, with each colony grouped by its main ADMIXTURE cluster at K = 4
gentoo_pairs <- function(ds) {
  grp <- q_colony |> filter(dataset == ds, K == 4) |> group_by(colony) |>
    summarise(group = cluster[which.max(mean_q)], .groups = "drop")
  fst_pairs(ds) |>
    mutate(grp1 = grp$group[match(g1, grp$colony)], grp2 = grp$group[match(g2, grp$colony)])
}
FR <- "Frugone et al. 2021, Results"
CL <- "Clucas et al. 2018, Table 1"
ov <- function(ds) { o <- fst_overall(ds); paste0(fmt(o$fst), " (", fmt(o$ci_lo), " to ", fmt(o$ci_hi), ")") }

comparison <- tribble(
  ~dataset, ~quantity, ~published, ~source, ~this_analysis, ~note,
  "rockhopper", "individuals; SNPs in the file used",
    "93; 14,226 (full data set)", "Frugone et al. 2021, Methods 2.2 (93 individuals), Results (full data sets 2,975 to 14,226 SNPs)",
    paste0(qc_all$n_individuals[qc_all$dataset == "rockhopper"][1], "; ", qc_all$n_snps[qc_all$dataset == "rockhopper"][1]),
    "",
  "rockhopper", "SNPs after filtering",
    "2,302 (unlinked set, 9 colonies; Dryad file has 2,301)", "Frugone et al. 2021, Methods 2.3",
    as.character(tail(qc_all$n_snps[qc_all$dataset == "rockhopper"], 1)),
    "Different filters: the authors pruned by LD (VIF) and HWE; here one SNP per RAD locus",
  "rockhopper", "PCA, 3 taxa: % variance PC1, PC2", "45.45, 22.19", FR, pca_pair("rockhopper"),
    paste0("Authors' own 2,301-SNP set, same PCA code: ", pca_pair("rockhopper_author_set")),
  "rockhopper_cf", "PCA, E. chrysocome + E. filholi: % variance PC1, PC2", "43.34, 7.8", FR,
    pca_pair("rockhopper_cf"),
    paste0("Authors' own 922-SNP set, same PCA code: ", pca_pair("rockhopper_cf_author_set")),
  "rockhopper", "Pairwise FST within E. moseleyi", "0.053", FR, fmt(within_rh("E. moseleyi")),
    "Published estimator: GenoDive pairwise FST; here Weir & Cockerham",
  "rockhopper", "Pairwise FST within E. chrysocome", "0.002 to 0.032", FR, rng(within_rh("E. chrysocome")), "",
  "rockhopper", "Pairwise FST within E. filholi", "0.004 to 0.013", FR, rng(within_rh("E. filholi")), "",
  "rockhopper", "Significant pairwise FST between colonies of the same taxon",
    "most not significant (Figure 2a)", FR, n_sig(within_rh_pairs),
    "Published: GenoDive, 10,000 permutations, FDR; here 999 permutations, BH",
  "rockhopper", "Pairwise FST between colonies of different taxa", "0.140 to 0.497, all significant", FR,
    paste0(rng(between_rh$fst), "; significant (BH 5%) ", n_sig(between_rh)), "",
  "rockhopper", "Clustering", "STRUCTURE: no shared ancestry among the 3 taxa", "Frugone et al. 2021, Results",
    paste0("ADMIXTURE lowest CV error at K = ", best_k("rockhopper")), "",
  "chinstrap", "individuals; SNPs", "44; 12,921", CL,
    paste0(qc_all$n_individuals[qc_all$dataset == "chinstrap"][1], "; ", qc_all$n_snps[qc_all$dataset == "chinstrap"][1]), "",
  "chinstrap", "FST over all colonies (95% CI)", "0.002 (0.001 to 0.003), AMOVA-based", CL, ov("chinstrap"),
    "Different estimators (AMOVA vs Weir & Cockerham)",
  "chinstrap", "Significant pairwise FST", "3/10", CL, n_sig(fst_pairs("chinstrap")),
    "Published: permutation test, SGoF+ correction; here permutation test, BH",
  "chinstrap", "Clustering", "K = 1 (STRUCTURE, successive K-means)", "Clucas et al. 2018, Results 3.5",
    paste0("ADMIXTURE lowest CV error at K = ", best_k("chinstrap")), "",
  "adelie", "individuals; SNPs", "87; 3,872", CL,
    paste0(qc_all$n_individuals[qc_all$dataset == "adelie"][1], "; ", qc_all$n_snps[qc_all$dataset == "adelie"][1]),
    "The Dryad VCF has one SNP more than Table 1",
  "adelie", "FST over all colonies (95% CI)", "0.002 (0.001 to 0.004), AMOVA-based", CL, ov("adelie"), "",
  "adelie", "Significant pairwise FST", "7/36", CL, n_sig(fst_pairs("adelie")), "",
  "adelie", "Clustering", "K = 1 (STRUCTURE, successive K-means)", "Clucas et al. 2018, Results 3.6",
    paste0("ADMIXTURE lowest CV error at K = ", best_k("adelie")), ""
)
gentoo_rows <- function(ds, snps_published, snps_note) {
  gp <- gentoo_pairs(ds)
  tribble(
    ~dataset, ~quantity, ~published, ~source, ~this_analysis, ~note,
    ds, "individuals; SNPs", snps_published, CL,
      paste0(qc_all$n_individuals[qc_all$dataset == ds][1], "; ", qc_all$n_snps[qc_all$dataset == ds][1]), snps_note,
    ds, "FST over all colonies (95% CI)", "0.217 (0.213 to 0.221), AMOVA-based", CL, ov(ds),
      "Published: neutral SNP set",
    ds, "Significant pairwise FST", "15/15", CL, n_sig(fst_pairs(ds)), "",
    ds, "Pairwise FST between the four groups", "0.127 to 0.298, all p < 0.001",
      "Clucas et al. 2018, Results 3.7",
      paste0(rng(filter(gp, grp1 != grp2)$fst), " (colony pairs in different K = 4 clusters); ",
             rng(filter(gp, grp1 == grp2)$fst), " within the cluster of 3 colonies"),
      "Whether the published range is between clades or between colony pairs was not checked",
    ds, "Clustering", "4 clades: Falklands, Kerguelen, South Georgia, South Shetlands + W Antarctic Peninsula",
      "Clucas et al. 2018, Results 3.7",
      paste0("ADMIXTURE lowest CV error at K = ", best_k(ds)), "Colony codes not translated (Table S1 not available)")
}
comparison <- bind_rows(
  comparison,
  gentoo_rows("gentoo", "69; 10,560 (total set)",
              "Total SNP set; the paper analysed the neutral set and reports the same differentiation pattern with both (Results 3.1)"),
  gentoo_rows("gentoo_neutral", "69; 10,108 (neutral set: total minus 452 outlier loci)", "The set the paper analysed"))
ext_write_table(comparison, "E9_popgen_vs_published")

# ---- Link to the egg data ----------------------------------------------------

mont_raw <- utils::read.csv(file.path(PATHS$raw, "montgomerie2022", "DATAraweggs.csv"),
                            check.names = FALSE, fileEncoding = "UTF-8-BOM")
mont_raw$species_name <- paste(mont_raw$genus, mont_raw$species)
stod <- load_dataset("stoddard")
tax <- utils::read.csv(file.path(PATHS$raw, "birdtree", "BLIOCPhyloMasterTax.csv"), check.names = FALSE)
egg_link <- tibble(
  species = c("Eudyptes moseleyi", "Eudyptes chrysocome", "Eudyptes filholi",
              "Pygoscelis adeliae", "Pygoscelis antarcticus", "Pygoscelis papua"),
  genomic_dataset = c("rockhopper", "rockhopper", "rockhopper", "adelie", "chinstrap", "gentoo")) |>
  rowwise() |>
  mutate(
    birdtree_tip = species %in% tax$Scientific,
    montgomerie_eggs = sum(mont_raw$species_name == species),
    montgomerie_eggs_with_locality = sum(mont_raw$species_name == species &
                                           !is.na(mont_raw$locality) & nzchar(trimws(mont_raw$locality))),
    stoddard_eggs = sum(stod$n_eggs[stod$birdtree_name == gsub(" ", "_", species)]),
    genomic_individuals = if (genomic_dataset == "rockhopper")
      sum(rh_all$taxon == sub("^Eudyptes", "E.", species)) else
      nrow(DATASETS[[genomic_dataset]]$samples),
    genomic_colonies = if (genomic_dataset == "rockhopper")
      length(unique(rh_all$colony[rh_all$taxon == sub("^Eudyptes", "E.", species)])) else
      nlevels(DATASETS[[genomic_dataset]]$samples$colony)) |>
  ungroup()
ext_write_table(egg_link, "E9_popgen_egg_link")

# ---- Figures -----------------------------------------------------------------

OKABE <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7")
TAXON_COL <- c("E. moseleyi" = "#E69F00", "E. chrysocome" = "#0072B2", "E. filholi" = "#D55E00")
SHAPES <- c(16, 17, 15, 18)

colony_scales <- function(levels) {
  i <- seq_along(levels) - 1L
  list(scale_colour_manual(values = setNames(OKABE[i %% 6 + 1], levels), name = NULL),
       scale_shape_manual(values = setNames(c(16, 17, 15)[i %/% 6 + 1], levels), name = NULL))
}

pca_panel <- function(ds_name, title) {
  d <- filter(scores_all, dataset == ds_name)
  labs_xy <- labs(x = paste0("PC1 (", fmt(pct(ds_name, 1), 1), "%)"),
                  y = paste0("PC2 (", fmt(pct(ds_name, 2), 1), "%)"), title = title)
  if (startsWith(ds_name, "rockhopper")) {
    d$colony <- factor(d$colony, levels = RH_COLONIES)
    d <- droplevels(d)
    shp <- unlist(unname(lapply(split(levels(d$colony), as.character(rh_all$taxon[match(levels(d$colony), rh_all$colony)])),
                         function(cl) setNames(SHAPES[seq_along(cl)], cl))))
    col_by_colony <- TAXON_COL[as.character(rh_all$taxon[match(levels(d$colony), rh_all$colony)])]
    ggplot(d, aes(PC1, PC2, colour = taxon, shape = colony)) +
      geom_point(size = 1.4, alpha = 0.85) +
      scale_colour_manual(values = TAXON_COL, name = NULL, guide = "none") +
      scale_shape_manual(values = shp[levels(d$colony)], name = NULL,
                         guide = guide_legend(override.aes = list(colour = unname(col_by_colony)))) +
      labs_xy + theme_pub() + theme(legend.text = element_text(size = 6))
  } else {
    d$colony <- factor(d$colony)
    ggplot(d, aes(PC1, PC2, colour = colony, shape = colony)) +
      geom_point(size = 1.4, alpha = 0.85) +
      colony_scales(levels(d$colony)) +
      labs_xy + theme_pub() + theme(legend.text = element_text(size = 6))
  }
}
fig_pca <- (pca_panel("rockhopper", "Rockhopper penguins") + pca_panel("rockhopper_cf", "E. chrysocome + E. filholi")) /
  (pca_panel("gentoo", "Gentoo penguin, total SNPs") + pca_panel("gentoo_neutral", "Gentoo penguin, neutral SNPs")) /
  (pca_panel("adelie", "Adelie penguin") + pca_panel("chinstrap", "Chinstrap penguin")) +
  plot_annotation(tag_levels = "a")
ext_save_fig(fig_pca, "E9_popgen_pca", width = 180, height = 200)

admix_panel <- function(ds_name, title, Ks = 2:4) {
  d <- filter(q_all, dataset == ds_name, K %in% Ks) |>
    left_join(select(filter(samples_all, dataset == ds_name), sample, colony), by = "sample")
  lv <- if (startsWith(ds_name, "rockhopper")) intersect(RH_COLONIES, d$colony) else sort(unique(d$colony))
  # order individuals within colony by their main cluster at the largest K shown
  ord <- d |> filter(K == max(Ks)) |> group_by(sample) |>
    summarise(colony = first(colony), main = cluster[which.max(q)], qmax = max(q), .groups = "drop") |>
    mutate(colony = factor(colony, levels = lv)) |> arrange(colony, main, desc(qmax))
  d <- mutate(d, sample = factor(sample, levels = ord$sample), colony = factor(colony, levels = lv),
              cluster = factor(cluster), K = paste0("K = ", K))
  ggplot(d, aes(sample, q, fill = cluster)) +
    geom_col(width = 1) +
    facet_grid(K ~ colony, scales = "free_x", space = "free_x", switch = "x") +
    scale_fill_manual(values = setNames(OKABE, seq_along(OKABE)), guide = "none") +
    scale_y_continuous(breaks = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = "Ancestry", title = title) +
    theme_pub(7) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line = element_blank(),
          panel.spacing.x = unit(0.4, "mm"), panel.spacing.y = unit(2.5, "mm"),
          strip.text.x = element_text(angle = 90, hjust = 1, size = 5.5, face = "plain"),
          strip.text.y = element_text(size = 6, face = "plain", hjust = 0.5), strip.placement = "outside")
}
cv_panel <- function() {
  d <- filter(runs_all, dataset != "rockhopper_cf") |>
    mutate(dataset = factor(dataset, levels = c("rockhopper", "gentoo", "gentoo_neutral", "adelie", "chinstrap"),
                            labels = c("Rockhopper", "Gentoo, total", "Gentoo, neutral", "Adelie", "Chinstrap")))
  s <- d |> group_by(dataset, K) |> summarise(cv = mean(cv_error), lo = min(cv_error), hi = max(cv_error), .groups = "drop")
  ggplot(s, aes(K, cv)) +
    geom_linerange(aes(ymin = lo, ymax = hi), colour = "grey60", linewidth = 0.4) +
    geom_line(linewidth = 0.4, colour = "grey30") + geom_point(size = 1, colour = "grey15") +
    facet_wrap(~ dataset, nrow = 1, scales = "free_y") +
    scale_x_continuous(breaks = 1:K_MAX) +
    labs(x = "K", y = "CV error", title = "ADMIXTURE cross-validation error (mean, range of 10 runs)") +
    theme_pub(7)
}
fig_adm <- admix_panel("rockhopper", "Rockhopper penguins") /
  admix_panel("gentoo", "Gentoo penguin, total SNPs") / admix_panel("gentoo_neutral", "Gentoo penguin, neutral SNPs") /
  admix_panel("adelie", "Adelie penguin") / admix_panel("chinstrap", "Chinstrap penguin") / cv_panel() +
  plot_layout(heights = c(1, 1, 1, 1, 1, 0.8)) + plot_annotation(tag_levels = "a")
ext_save_fig(fig_adm, "E9_popgen_admixture", width = 180, height = 270)

# ---- Console summary ---------------------------------------------------------

message("\nQC (final SNPs): ",
        paste(qc_all |> group_by(dataset) |> summarise(n = last(n_snps)) |>
                mutate(s = paste0(dataset, " ", n)) |> pull(s), collapse = "; "))
message("Rockhopper individuals by taxon and species name in the popmap ID:")
print(table(rh_all$taxon, rh_all$species_in_id))
message("Check, authors' sets: ", chk_n["individuals"], " individuals, ", chk_n["snps"], " SNPs; ",
        chk_cf_n["individuals"], " individuals, ", chk_cf_n["snps"], " SNPs")
print(as.data.frame(comparison[, c("dataset", "quantity", "published", "this_analysis")]), right = FALSE)
print(as.data.frame(adm_summary |> mutate(across(where(is.double), ~ signif(.x, 4)))))
message("Total time: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min")
