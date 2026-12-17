# E11_kiwi_popgen.R
# Analysis 8: population structure in kiwi (Apteryx), a terrestrial
# flightless lineage.
#
# Data: GBS reads of NCBI BioProject PRJNA338056 (single-end Illumina HiSeq
# 2000; reads start with the restriction-site remnant TGCAT), all runs
# except A. rowi: A. australis 39, A. mantelli 31, A. haastii 10,
# A. owenii 3. Probably the data of Weir et al. 2016, PNAS 113,
# doi:10.1073/pnas.1603795113 (not confirmed). Localities and coordinates
# from the BioSample records. Reference: A. mantelli bAptMan1.hap1
# (GCF_036417845.1).
#
# Upstream (extensions/sh/):
#   E11a_kiwi_download.sh  reads (ENA) and reference (NCBI), MD5-checked
#   E11b_kiwi_align.sh     fastp, minimap2 -ax sr, samtools sort
#   E11c_kiwi_call.sh      bcftools mpileup + call -m; biallelic SNPs with
#                          QUAL >= 30; genotypes with depth < 5 set missing
#
# Steps for each data set (all kiwi, A. australis, A. mantelli):
#   1. QC (plink2): SNP missingness <= 20%, then individual missingness
#      <= 50%; MAF >= 0.05; SNPs >= 1,000 bp apart (--bp-space).
#   2. PCA (plink2, missing genotypes mean-imputed).
#   3. Weir & Cockerham FST, bootstrap CI over loci, permutation p. Between
#      species; within a species, between ADMIXTURE clusters (lowest-CV K,
#      each individual in its largest cluster, clusters of >= 3 only).
#   4. ADMIXTURE K = 1..k_max (12 all kiwi, 6 within species), 10 runs per
#      K, 5-fold CV.
#   5. Isolation by distance within A. australis and A. mantelli: mean
#      allele difference against great-circle distance, Mantel test (Pearson
#      r, 9,999 permutations) for the species and for each ADMIXTURE cluster
#      of >= 8 individuals.
# PCA, FST and cluster matching use popgen_functions.R, shared with E9.
#
# Seeds: FST SEED + 11e6 + 1e4 * d (+ pair index); ADMIXTURE
# SEED + 11e6 + 1e5 * d + 100 * K + run; Mantel SEED + 11e6 + 900 + d
# (+ 10 * cluster); map jitter SEED + 11e6 + 950.
# Outputs: extensions/output/tables/E11_kiwi_*.csv,
#          extensions/output/figures/E11_kiwi_*.(pdf|png);
#          intermediate files in extensions/cache/E11_kiwi/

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
N_MANTEL     <- 9999L
N_CORES      <- max(1L, parallel::detectCores() - 1L)
SEED_E11     <- SEED + 11e6

BIN <- list(
  plink2    = unname(Sys.which("plink2")),
  admixture = Sys.getenv("ADMIXTURE_BIN", file.path(EXT$root, "tools", "admixture_download", "dist",
                                                    "admixture_macosx-1.3.0", "admixture"))
)
if (!nzchar(BIN$plink2)) stop("plink2 not found on PATH")
if (!file.exists(BIN$admixture)) stop("ADMIXTURE not found at ", BIN$admixture)

RAWK <- file.path(EXT$root, "data", "raw", "sra_kiwi")
WORK <- file.path(EXT$cache, "E11_kiwi")
VCF  <- file.path(WORK, "kiwi_snps.vcf.gz")
if (!file.exists(VCF)) stop(VCF, " not found; run extensions/sh/E11a-c first")
t_start <- Sys.time()

# ---- FST (Weir & Cockerham 1984) ---------------------------------------------

run_fst <- function(G, prefix, samples, ds, column) {
  samples <- samples[match(rownames(G), samples$sample), ]
  grp <- droplevels(as.factor(samples[[column]]))
  lv <- levels(grp)
  pairs <- t(utils::combn(lv, 2))
  base <- SEED_E11 + 1e4 * ds$index + if (column == "taxon") 5000 else 0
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
  jobs <- expand.grid(K = seq_len(ds$k_max), run = seq_len(N_ADMIX_RUNS))
  res <- mclapply(seq_len(nrow(jobs)), function(j) {
    K <- jobs$K[j]; r <- jobs$run[j]
    seed <- as.integer(SEED_E11 + 1e5 * ds$index + 100 * K + r)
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
  for (K in seq_len(ds$k_max)) {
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
  for (K in 2:ds$k_max) {
    o <- match_columns(best_Q[[K]], best_Q[[K - 1]])
    best_Q[[K]] <- best_Q[[K]][, o, drop = FALSE]
  }
  q_long <- bind_rows(lapply(seq_len(ds$k_max), function(K) {
    Q <- best_Q[[K]]
    cl <- rep(seq_len(K), each = nrow(Q))
    tibble(sample = rep(fam$V2, K), K = K, cluster = cl, q = as.vector(Q))
  })) |> mutate(dataset = ds$name, .before = 1)
  list(runs = runs, q = q_long)
}

# ---- Samples: species from ENA, locality and coordinates from BioSample ------

runs <- utils::read.delim(file.path(RAWK, "ena_filereport_PRJNA338056.tsv"), colClasses = "character") |>
  filter(scientific_name != "Apteryx rowi")
bs_file <- file.path(RAWK, "biosample_PRJNA338056.xml.gz")
if (!file.exists(bs_file)) {
  url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=",
                paste(runs$sample_accession, collapse = ","))
  txt <- paste(readLines(url, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  con <- gzfile(bs_file, "w"); writeLines(txt, con); close(con)
}
xml <- paste(readLines(gzfile(bs_file), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
recs <- regmatches(xml, gregexpr("<BioSample [^>]*>.*?</BioSample>", xml, perl = TRUE))[[1]]
attr_val <- function(r, name) {
  m <- regmatches(r, regexpr(sprintf('<Attribute [^>]*attribute_name="%s"[^>]*>[^<]*</Attribute>', name), r, perl = TRUE))
  if (length(m) == 0) NA_character_ else sub(".*>([^<]*)</Attribute>", "\\1", m)
}
biosample <- tibble(
  sample_accession = sub('.*accession="([^"]+)".*', "\\1", vapply(recs, function(r) regmatches(r, regexpr('<BioSample [^>]*>', r)), "")),
  geo_loc_name = vapply(recs, attr_val, "", "geo_loc_name"),
  lat_lon = vapply(recs, attr_val, "", "lat_lon"),
  isolate = vapply(recs, attr_val, "", "isolate"))
parse_coord <- function(x, i) {
  m <- regmatches(x, regexec("^\\s*([0-9.]+)\\s*([NS])\\s+([0-9.]+)\\s*([EW])", x))
  vapply(m, function(v) {
    if (length(v) < 5) return(NA_real_)
    if (i == 1) as.numeric(v[2]) * ifelse(v[3] == "S", -1, 1) else as.numeric(v[4]) * ifelse(v[5] == "W", -1, 1)
  }, 0)
}
samples_all <- runs |>
  transmute(sample = run_accession, sample_accession,
            species = paste0("A. ", sub("^Apteryx (\\w+).*$", "\\1", scientific_name))) |>
  left_join(biosample, by = "sample_accession") |>
  mutate(locality = sub("^New Zealand:\\s*", "", geo_loc_name),
         lat = parse_coord(lat_lon, 1), lon = parse_coord(lat_lon, 2))
stopifnot(nrow(samples_all) == 83, !anyDuplicated(samples_all$sample))

# ---- QC ----------------------------------------------------------------------

import <- file.path(WORK, "s00_vcf")
if (!file.exists(paste0(import, ".pgen")))
  plink(c("--vcf", VCF, "--set-all-var-ids", "@:#", "--make-pgen"), import)

run_qc_kiwi <- function(ds) {
  dir <- file.path(WORK, ds$name); dir.create(dir, showWarnings = FALSE)
  p <- function(x) file.path(dir, x)
  writeLines(c("#IID", ds$samples$sample), p("keep.txt"))
  plink(c("--pfile", import, "--keep", p("keep.txt"), "--make-pgen"), p("s0_input"))
  # SNP filter before individual filter: each bird lacks about half of the
  # raw GBS SNPs
  plink(c("--pfile", p("s0_input"), "--geno", "0.2", "--make-pgen"), p("s1_geno"))
  plink(c("--pfile", p("s1_geno"), "--mind", "0.5", "--make-pgen"), p("s2_mind"))
  plink(c("--pfile", p("s2_mind"), "--maf", "0.05", "--make-pgen"), p("s3_maf"))
  plink(c("--pfile", p("s3_maf"), "--bp-space", "1000", "--make-pgen"), p("final"))
  plink(c("--pfile", p("final"), "--missing"), p("final"))
  steps <- c("s0_input", "s1_geno", "s2_mind", "s3_maf", "final")
  smiss <- data.table::fread(p("final.smiss")); names(smiss)[1] <- sub("^#", "", names(smiss)[1])
  list(prefix = p("final"),
       qc = tibble(dataset = ds$name,
                   step = c("input: biallelic SNPs, QUAL >= 30, genotype depth >= 5",
                            "SNP missing in <= 20% of individuals",
                            "individuals with <= 50% missing genotypes", "minor allele frequency >= 0.05",
                            "SNPs >= 1,000 bp apart"),
                   n_individuals = vapply(steps, function(x) count_samples(p(x)), 1L),
                   n_snps = vapply(steps, function(x) count_variants(p(x)), 1L)),
       smiss = tibble(dataset = ds$name, sample = smiss$IID, missing_fraction = smiss$F_MISS))
}

DATASETS <- list(
  list(name = "kiwi_all", label = "All kiwi", k_max = 12L, samples = samples_all),
  list(name = "kiwi_australis", label = "A. australis", k_max = 6L,
       samples = filter(samples_all, species == "A. australis")),
  list(name = "kiwi_mantelli", label = "A. mantelli", k_max = 6L,
       samples = filter(samples_all, species == "A. mantelli"))
)
for (d in seq_along(DATASETS)) DATASETS[[d]]$index <- d

# ---- Isolation by distance ---------------------------------------------------

haversine_km <- function(lat, lon) {
  r <- pi / 180; n <- length(lat); D <- matrix(0, n, n)
  for (i in seq_len(n)) {
    dlat <- (lat - lat[i]) * r; dlon <- (lon - lon[i]) * r
    a <- sin(dlat / 2)^2 + cos(lat[i] * r) * cos(lat * r) * sin(dlon / 2)^2
    D[i, ] <- 2 * 6371 * asin(pmin(1, sqrt(a)))
  }
  D
}
# Mean allele difference per locus typed in both individuals (0..1)
allele_distance <- function(G) {
  M <- !is.na(G) * 1; G0 <- G; G0[is.na(G0)] <- 0
  n <- nrow(G); D <- matrix(0, n, n)
  for (i in seq_len(n)) {
    both <- sweep(M, 2, M[i, ], `*`)
    D[i, ] <- rowSums(abs(sweep(G0, 2, G0[i, ])) * both) / (2 * rowSums(both))
  }
  D
}
mantel <- function(Dg, Dx, n_perm, seed) {
  lt <- lower.tri(Dg)
  obs <- cor(Dg[lt], Dx[lt])
  set.seed(seed)
  perm <- vapply(seq_len(n_perm), function(k) { o <- sample(nrow(Dx)); cor(Dg[lt], Dx[o, o][lt]) }, 0)
  c(r = obs, p = (1 + sum(perm >= obs)) / (n_perm + 1))
}

# ---- Run ---------------------------------------------------------------------

qc_all <- list(); smiss_all <- list(); var_all <- list(); scores_all <- list()
fst_all <- list(); runs_all <- list(); q_all <- list(); ibd_all <- list(); ibd_pairs <- list()
for (ds in DATASETS) {
  q <- run_qc_kiwi(ds)
  qc_all[[ds$name]] <- q$qc; smiss_all[[ds$name]] <- q$smiss
  kept <- read_psam(q$prefix)$IID
  ds$samples <- filter(ds$samples, sample %in% kept)
  pc <- run_pca(q$prefix, ds$name)
  var_all[[ds$name]] <- pc$variance; scores_all[[ds$name]] <- pc$scores
  adm <- run_admixture(q$prefix, ds)
  runs_all[[ds$name]] <- adm$runs; q_all[[ds$name]] <- adm$q
  G <- read_genotypes(q$prefix)
  if (ds$name == "kiwi_all") {
    fst_all[[ds$name]] <- run_fst(G, q$prefix, ds$samples, ds, "species")
  } else {
    cv <- adm$runs |> group_by(K) |> summarise(cv = mean(cv_error), .groups = "drop")
    k_best <- cv$K[which.min(cv$cv)]
    if (k_best >= 2) {
      cl <- adm$q |> filter(K == k_best) |> group_by(sample) |>
        summarise(cluster = paste0("cluster ", cluster[which.max(q)]), .groups = "drop")
      ds$samples <- left_join(ds$samples, cl, by = "sample")
      # FST only between clusters with at least 3 individuals
      big <- names(which(table(ds$samples$cluster) >= 3))
      if (length(big) >= 2) {
        s_fst <- filter(ds$samples, cluster %in% big)
        fst_all[[ds$name]] <- run_fst(G[s_fst$sample, , drop = FALSE], q$prefix, s_fst, ds, "cluster") |>
          mutate(k_admixture = k_best)
      }
    }
    s <- ds$samples[match(rownames(G), ds$samples$sample), ]
    ok <- !is.na(s$lat) & !is.na(s$lon)
    Dg <- allele_distance(G[ok, , drop = FALSE]); Dx <- haversine_km(s$lat[ok], s$lon[ok])
    m <- mantel(Dg, Dx, N_MANTEL, SEED_E11 + 900 + ds$index)
    rows <- list(tibble(dataset = ds$name, subset = "all individuals", n_individuals = sum(ok),
                        max_distance_km = max(Dx), mantel_r = m[["r"]], mantel_p = m[["p"]]))
    # Within each ADMIXTURE cluster of >= 8 individuals
    cl_ok <- if ("cluster" %in% names(s)) s$cluster[ok] else rep("one cluster (K = 1)", sum(ok))
    if ("cluster" %in% names(s)) for (cl in sort(unique(cl_ok))) {
      idx <- which(cl_ok == cl)
      if (length(idx) < 8 || stats::sd(Dx[idx, idx][lower.tri(Dx[idx, idx])]) == 0) next
      mc <- mantel(Dg[idx, idx], Dx[idx, idx], N_MANTEL,
                   SEED_E11 + 900 + ds$index + 10L * as.integer(sub("cluster ", "", cl)))
      rows[[cl]] <- tibble(dataset = ds$name, subset = cl, n_individuals = length(idx),
                           max_distance_km = max(Dx[idx, idx]), mantel_r = mc[["r"]], mantel_p = mc[["p"]])
    }
    ibd_all[[ds$name]] <- bind_rows(rows) |> mutate(n_permutations = N_MANTEL)
    lt <- lower.tri(Dx)
    same <- outer(cl_ok, cl_ok, `==`)
    ibd_pairs[[ds$name]] <- tibble(dataset = ds$name, distance_km = Dx[lt], genetic_distance = Dg[lt],
                                   pair = ifelse(same[lt], "same cluster", "different clusters"))
  }
  message(ds$name, " done after ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min")
}

# ---- Tables ------------------------------------------------------------------

qc_all <- bind_rows(qc_all); var_all <- bind_rows(var_all)
runs_all <- bind_rows(runs_all); q_all <- bind_rows(q_all); fst_all <- bind_rows(fst_all)
ibd_all <- bind_rows(ibd_all); ibd_pairs <- bind_rows(ibd_pairs)
adm_summary <- runs_all |> group_by(dataset, K) |>
  summarise(cv_mean = mean(cv_error), cv_min = min(cv_error), cv_max = max(cv_error),
            loglik_best = max(loglik), n_runs_within_1_loglik = sum(loglik >= max(loglik) - 1),
            max_q_diff_to_best = max(q_diff_to_best), .groups = "drop") |>
  group_by(dataset) |> mutate(lowest_cv = cv_mean == min(cv_mean)) |> ungroup()
q_locality <- q_all |>
  left_join(select(samples_all, sample, species, locality), by = "sample") |>
  group_by(dataset, K, species, locality, cluster) |>
  summarise(n = n(), mean_q = mean(q), .groups = "drop")
scores <- bind_rows(scores_all) |> left_join(select(samples_all, sample, species, locality, lat, lon), by = "sample")

ext_write_table(samples_all |> select(sample, sample_accession, species, locality, lat, lon, lat_lon, isolate) |>
                  left_join(bind_rows(smiss_all) |> filter(dataset == "kiwi_all") |>
                              select(sample, missing_fraction), by = "sample"),
                "E11_kiwi_samples")
ext_write_table(qc_all, "E11_kiwi_qc")
ext_write_table(filter(var_all, pc <= 10), "E11_kiwi_pca_variance")
ext_write_table(scores, "E11_kiwi_pca_scores")
ext_write_table(fst_all, "E11_kiwi_fst")
ext_write_table(runs_all, "E11_kiwi_admixture_runs")
ext_write_table(adm_summary, "E11_kiwi_admixture_summary")
ext_write_table(q_locality, "E11_kiwi_admixture_locality_means")
ext_write_table(ibd_all, "E11_kiwi_ibd")

# Eggs of these species in the egg data of the main project
mont_raw <- utils::read.csv(file.path(PATHS$raw, "montgomerie2022", "DATAraweggs.csv"), fileEncoding = "UTF-8-BOM")
stod <- load_dataset("stoddard")
egg_link <- tibble(species = c("Apteryx australis", "Apteryx mantelli", "Apteryx haastii", "Apteryx owenii")) |>
  rowwise() |>
  mutate(montgomerie_eggs = sum(paste(mont_raw$genus, mont_raw$species) == species),
         montgomerie_eggs_with_locality = sum(paste(mont_raw$genus, mont_raw$species) == species &
                                                !is.na(mont_raw$locality) & nzchar(trimws(mont_raw$locality))),
         stoddard_eggs = sum(stod$n_eggs[stod$birdtree_name == gsub(" ", "_", species)]),
         gbs_individuals = sum(samples_all$species == sub("Apteryx", "A.", species))) |>
  ungroup()
ext_write_table(egg_link, "E11_kiwi_egg_link")

# ---- Figures -----------------------------------------------------------------

# 12 colours for ADMIXTURE clusters: Dark2 plus 4
ADM_PAL <- c(RColorBrewer::brewer.pal(8, "Dark2"), "#56B4E9", "#CC79A7", "#000000", "#F0E442")
SP_COL <- c("A. australis" = "#E69F00", "A. mantelli" = "#0072B2", "A. haastii" = "#009E73", "A. owenii" = "#CC79A7")
best_cluster <- function(ds_name) {
  k <- adm_summary$K[adm_summary$dataset == ds_name & adm_summary$lowest_cv]
  q_all |> filter(dataset == ds_name, K == k) |> group_by(sample) |>
    summarise(cluster = cluster[which.max(q)], .groups = "drop") |>
    mutate(cluster = factor(cluster, levels = sort(unique(cluster))))
}
pca_panel <- function(ds_name, title, colour_by = "species") {
  d <- filter(scores, dataset == ds_name)
  v <- filter(var_all, dataset == ds_name)
  if (colour_by == "cluster") d <- left_join(d, best_cluster(ds_name), by = "sample")
  p <- ggplot(d, aes(PC1, PC2, colour = .data[[colour_by]])) + geom_point(size = 1.6, alpha = 0.85) +
    labs(x = sprintf("PC1 (%.1f%%)", v$pct_variance[1]), y = sprintf("PC2 (%.1f%%)", v$pct_variance[2]),
         title = title, colour = NULL) + theme_pub()
  if (colour_by == "species") p + scale_colour_manual(values = SP_COL) else p + scale_colour_manual(values = ADM_PAL)
}
# Sample sites (BioSample coordinates), jittered by up to 0.05 degrees
map_panel <- function(ds_name, title, colour_by = "cluster") {
  d <- filter(scores, dataset == ds_name)
  if (colour_by == "cluster") d <- left_join(d, best_cluster(ds_name), by = "sample")
  set.seed(SEED_E11 + 950)
  p <- ggplot(d, aes(lon, lat, colour = .data[[colour_by]])) +
    geom_jitter(size = 1.6, width = 0.05, height = 0.05, alpha = 0.85) +
    coord_quickmap() + scale_x_continuous(n.breaks = 3) +
    labs(x = "Longitude", y = "Latitude", title = title,
         colour = if (colour_by == "cluster") "ADMIXTURE\ncluster" else NULL) + theme_pub()
  if (colour_by == "species") p + scale_colour_manual(values = SP_COL) else p + scale_colour_manual(values = ADM_PAL)
}
ibd_panel <- function() {
  ggplot(ibd_pairs, aes(distance_km, genetic_distance, colour = pair)) + geom_point(size = 0.5, alpha = 0.5) +
    scale_colour_manual(values = c("same cluster" = "#0072B2", "different clusters" = "#BBBBBB"), name = NULL) +
    facet_wrap(~ dataset, scales = "free", labeller = as_labeller(c(kiwi_australis = "A. australis",
                                                                    kiwi_mantelli = "A. mantelli"))) +
    labs(x = "Distance between individuals (km)", y = "Genetic distance", title = "Isolation by distance") + theme_pub()
}
fig_pca <- (pca_panel("kiwi_all", "All kiwi") + map_panel("kiwi_all", "All kiwi: sample sites", "species")) /
  (pca_panel("kiwi_australis", "A. australis", "cluster") + map_panel("kiwi_australis", "A. australis: sample sites")) /
  (pca_panel("kiwi_mantelli", "A. mantelli", "cluster") + map_panel("kiwi_mantelli", "A. mantelli: sample sites")) /
  ibd_panel() + plot_annotation(tag_levels = "a")
ext_save_fig(fig_pca, "E11_kiwi_structure", width = 180, height = 260)

# All kiwi: grouped by species. Within a species: ordered by latitude, north
# to south (no coordinates: last).
admix_panel <- function(ds_name, title, Ks) {
  d <- filter(q_all, dataset == ds_name, K %in% Ks) |>
    left_join(select(samples_all, sample, species, lat), by = "sample")
  if (ds_name == "kiwi_all") {
    ord <- d |> filter(K == max(Ks)) |> group_by(sample) |>
      summarise(g = first(species), main = cluster[which.max(q)], qmax = max(q), .groups = "drop") |>
      arrange(g, main, desc(qmax))
    d$g <- d$species
  } else {
    ord <- d |> distinct(sample, lat) |> arrange(desc(lat))
    d$g <- "north to south"
  }
  d <- mutate(d, sample = factor(sample, levels = ord$sample), cluster = factor(cluster), K = paste0("K = ", K))
  ggplot(d, aes(sample, q, fill = cluster)) + geom_col(width = 1) +
    facet_grid(K ~ g, scales = "free_x", space = "free_x", switch = "x") +
    scale_fill_manual(values = ADM_PAL, guide = "none") + scale_y_continuous(breaks = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = "Ancestry", title = title) + theme_pub(7) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line = element_blank(),
          panel.spacing.x = unit(0.5, "mm"), panel.spacing.y = unit(2.5, "mm"),
          strip.text.x = element_text(size = 6, face = "plain"),
          strip.text.y = element_text(size = 6, face = "plain"), strip.placement = "outside",
          strip.clip = "off")
}
k_all <- adm_summary$K[adm_summary$dataset == "kiwi_all" & adm_summary$lowest_cv]
fig_adm <- admix_panel("kiwi_all", "All kiwi", sort(unique(c(2:5, k_all)))) / admix_panel("kiwi_australis", "A. australis", 2:4) /
  admix_panel("kiwi_mantelli", "A. mantelli", 2:4) + plot_annotation(tag_levels = "a")
ext_save_fig(fig_adm, "E11_kiwi_admixture", width = 180, height = 250)

message("\nQC final: ", paste(qc_all$dataset[qc_all$step == "SNPs >= 1,000 bp apart"],
                              qc_all$n_individuals[qc_all$step == "SNPs >= 1,000 bp apart"],
                              qc_all$n_snps[qc_all$step == "SNPs >= 1,000 bp apart"], collapse = "; "))
print(filter(adm_summary, lowest_cv))
print(filter(fst_all, g1 == "all"))
print(ibd_all)
message("Total time: ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min")
