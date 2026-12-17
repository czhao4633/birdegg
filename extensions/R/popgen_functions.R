# popgen_functions.R
# Functions shared by E9_popgen.R and E11_kiwi_popgen.R: plink2 wrappers,
# PCA, Weir & Cockerham (1984) FST with a bootstrap over loci and a
# permutation test, and the matching of ADMIXTURE clusters between runs.
# The calling script defines BIN (tool paths), N_BOOT and N_PERM.

plink <- function(args, out) {
  res <- suppressWarnings(system2(BIN$plink2, c(args, "--allow-extra-chr", "--out", out),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(res, "status")
  if (!is.null(st) && st != 0) stop("plink2 failed (", basename(out), "):\n", paste(tail(res, 15), collapse = "\n"))
  invisible(res)
}

read_pvar <- function(prefix) {
  x <- data.table::fread(paste0(prefix, ".pvar"), skip = "#CHROM", sep = "\t",
                         colClasses = list(character = c("#CHROM", "ID")))
  names(x)[1] <- "CHROM"
  tibble::as_tibble(x)
}

read_psam <- function(prefix) {
  x <- data.table::fread(paste0(prefix, ".psam"), sep = "\t")
  names(x)[1] <- sub("^#", "", names(x)[1])
  tibble::as_tibble(x)
}

count_variants <- function(prefix) nrow(read_pvar(prefix))

check_jobs <- function(res, what) {
  bad <- vapply(res, inherits, TRUE, "try-error")
  if (any(bad)) stop(what, ": ", sum(bad), " parallel job(s) failed:\n", as.character(res[[which(bad)[1]]]))
  res
}

count_samples  <- function(prefix) nrow(read_psam(prefix))

run_pca <- function(prefix, dataset) {
  n <- count_samples(prefix)
  plink(c("--pfile", prefix, "--freq"), paste0(prefix, "_freq"))
  plink(c("--pfile", prefix, "--read-freq", paste0(prefix, "_freq.afreq"),
          "--pca", n - 1L, "meanimpute"), paste0(prefix, "_pca"))
  ev <- scan(paste0(prefix, "_pca.eigenval"), quiet = TRUE)
  vec <- data.table::fread(paste0(prefix, "_pca.eigenvec"))
  names(vec)[1] <- "sample"
  list(variance = tibble(dataset = dataset, pc = seq_along(ev), eigenvalue = ev,
                         pct_variance = 100 * ev / sum(ev),
                         pct_of_first10 = ifelse(seq_along(ev) <= 10, 100 * ev / sum(ev[1:10]), NA)),
       scores = tibble::as_tibble(vec)[, c("sample", paste0("PC", 1:4))] |>
         mutate(dataset = dataset, .before = 1))
}

read_genotypes <- function(prefix) {
  plink(c("--pfile", prefix, "--export", "A"), paste0(prefix, "_raw"))
  x <- data.table::fread(paste0(prefix, "_raw.raw"))
  G <- as.matrix(x[, -(1:6)])
  storage.mode(G) <- "double"
  rownames(G) <- x$IID
  G
}

# Per-locus variance components a, b, c for r groups. G: individuals x loci,
# 0/1/2 with NA; grp: factor. Loci not typed in every group are dropped.
wc_components <- function(G, grp) {
  grp <- droplevels(as.factor(grp))
  r <- nlevels(grp)
  M <- !is.na(G)
  G0 <- G; G0[!M] <- 0
  Z <- stats::model.matrix(~ grp - 1)
  n <- crossprod(Z, M * 1)                       # r x L individuals typed
  x <- crossprod(Z, G0)                          # r x L allele count
  h <- crossprod(Z, (G0 == 1 & M) * 1)           # r x L heterozygotes
  ok <- colSums(n == 0) == 0
  n <- n[, ok, drop = FALSE]; x <- x[, ok, drop = FALSE]; h <- h[, ok, drop = FALSE]
  p  <- x / (2 * n)
  ho <- h / n
  nbar <- colSums(n) / r
  nc   <- (r * nbar - colSums(n^2) / (r * nbar)) / (r - 1)
  pbar <- colSums(n * p) / (r * nbar)
  s2   <- colSums(n * sweep(p, 2, pbar)^2) / ((r - 1) * nbar)
  hbar <- colSums(n * ho) / (r * nbar)
  pq <- pbar * (1 - pbar)
  a <- nbar / nc * (s2 - (pq - (r - 1) / r * s2 - hbar / 4) / (nbar - 1))
  b <- nbar / (nbar - 1) * (pq - (r - 1) / r * s2 - (2 * nbar - 1) / (4 * nbar) * hbar)
  c <- hbar / 2
  keep <- is.finite(a + b + c)
  list(a = a[keep], b = b[keep], c = c[keep])
}

wc_ratio <- function(w, i = seq_along(w$a)) sum(w$a[i]) / sum(w$a[i] + w$b[i] + w$c[i])

wc_fst <- function(G, grp) wc_ratio(wc_components(G, grp))

fst_test <- function(G, grp, seed) {
  grp <- droplevels(as.factor(grp))
  w <- wc_components(G, grp)
  obs <- wc_ratio(w)
  set.seed(seed)
  L <- length(w$a)
  boot <- vapply(seq_len(N_BOOT), function(b) wc_ratio(w, sample.int(L, L, replace = TRUE)), 0)
  perm <- vapply(seq_len(N_PERM), function(b) wc_fst(G, sample(grp)), 0)
  tibble(n_loci = L, fst = obs,
         ci_lo = unname(stats::quantile(boot, 0.025)), ci_hi = unname(stats::quantile(boot, 0.975)),
         p_perm = (1 + sum(perm >= obs)) / (N_PERM + 1))
}

plink_fst <- function(prefix, samples, column) {
  ph <- paste0(prefix, "_", column, "_pheno.txt")
  vals <- gsub("[^A-Za-z0-9]", "", as.character(samples[[column]]))   # plink-safe category names
  utils::write.table(data.frame(`#IID` = samples$sample, grp = vals, check.names = FALSE), ph,
                     sep = "\t", quote = FALSE, row.names = FALSE)
  out <- paste0(prefix, "_", column, "_fst")
  plink(c("--pfile", prefix, "--pheno", ph, "--fst", "grp", "method=wc"), out)
  x <- data.table::fread(paste0(out, ".fst.summary"))
  names(x) <- c("pop1", "pop2", "fst_plink2")
  key <- setNames(as.character(samples[[column]]), vals)
  tibble(g1 = key[x$pop1], g2 = key[x$pop2], fst_plink2 = x$fst_plink2)
}

# Column order of Q that best matches the columns of ref (ncol(ref) <= ncol(Q)),
# minimising the summed absolute difference. Exact, by dynamic programming
# over subsets of columns (2^K states, so K = 12 is fast). Unmatched columns
# of Q follow in their original order.
match_columns <- function(Q, ref) {
  k <- ncol(Q); m <- ncol(ref)
  C <- matrix(vapply(seq_len(k), function(i) colSums(abs(Q[, i] - ref)), numeric(m)), m, k)
  bit <- bitwShiftL(1L, 0:(k - 1))
  n_mask <- bitwShiftL(1L, k)
  popc <- vapply(0:(n_mask - 1), function(x) sum(bitwAnd(x, bit) > 0), 0L)
  dp <- rep(Inf, n_mask); last <- integer(n_mask); dp[1] <- 0       # element mask + 1
  for (mask in 0:(n_mask - 1)) {
    j <- popc[mask + 1] + 1L
    if (j > m || !is.finite(dp[mask + 1])) next
    for (i in seq_len(k)) {
      if (bitwAnd(mask, bit[i]) != 0) next
      nm <- bitwOr(mask, bit[i]); v <- dp[mask + 1] + C[j, i]
      if (v < dp[nm + 1]) { dp[nm + 1] <- v; last[nm + 1] <- i }
    }
  }
  full <- which(popc == m)
  mask <- full[which.min(dp[full])] - 1L
  o <- integer(m)
  for (j in m:1) { o[j] <- last[mask + 1]; mask <- bitwAnd(mask, bitwNot(bit[o[j]])) }
  c(o, setdiff(seq_len(k), o))
}

