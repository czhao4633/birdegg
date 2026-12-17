# E1_ou_models.R
# Analysis 1a/1b: is egg shape shifted, or constrained, after flight loss?
#
# A. Model comparison over posterior trees. On each of N_TREES BirdTree
#    posterior trees, flight status (volant / flightless) is mapped by one
#    stochastic character map (phytools::make.simmap; irreversible
#    volant -> flightless model, volant root, see SIMMAP_Q). Six models are
#    then fitted with OUwie (three-point algorithm) to each standardised trait:
#      BM1  one-rate Brownian motion        BMS  rate differs by regime
#      OU1  one optimum                     OUM  optimum differs by regime
#      OUMV optimum and rate differ         OUMA optimum and alpha differ
#    Shifted optimum (OUM, OUMA) = "shift"; lower sigma^2 or higher alpha in
#    flightless lineages (BMS, OUMV, OUMA) = "constraint".
#    OUwie requires positive regime means, so a constant (OFFSET) is added to
#    the standardised trait and removed again from the optima.
# B. Identifiability (parametric bootstrap, tree 1 and its map): data are
#    simulated (i) under the fitted OU1, i.e. no flight effect, and (ii) under
#    the model with the highest median AICc weight across trees; all six models are refitted
#    to each simulated data set. (i) gives how often a flight-dependent model is
#    preferred when none is true; (ii) gives the spread of the re-estimated
#    flight parameters, i.e. their sampling uncertainty.
#
# Units: traits are standardised over all species of the dataset (mean 0,
# SD 1), so optima are in SD units and sigma^2 is per Myr in SD^2.
# Seeds: simmap on tree i uses SEED + 3e6 + i; bootstrap replicate r of trait
# j and generator g uses SEED + 4e6 + 1e5 * j + 1e4 * g + r.
# Settings via environment variables (defaults = full run):
#   EXT_N_TREES (100), EXT_N_BOOT (100)
# Outputs: extensions/output/tables/E1_ou_fits.csv (every fit),
#          E1_ou_summary.csv, E1_ou_bootstrap.csv, E1_ou_bootstrap_summary.csv;
#          extensions/cache/E1_*.rds

if (Sys.getenv("OPENBLAS_NUM_THREADS") != "1") {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  status <- system2(file.path(R.home("bin"), "Rscript"), script,
                    env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1"))
  quit(save = "no", status = status)
}

source(here::here("extensions", "R", "00_ext_setup.R"))
suppressPackageStartupMessages({
  library(ape)
  library(phytools)
  library(OUwie)
  library(dplyr)
  library(tidyr)
  library(parallel)
})

N_TREES <- as.integer(Sys.getenv("EXT_N_TREES", "100"))
N_BOOT  <- as.integer(Sys.getenv("EXT_N_BOOT", "100"))
N_CORES <- max(1L, parallel::detectCores() - 1L)
MODELS  <- c("BM1", "BMS", "OU1", "OUM", "OUMV", "OUMA")
OFFSET  <- 10

trees <- readRDS(file.path(PATHS$processed, "trees_posterior_100.rds"))[seq_len(N_TREES)]
DATA <- list(montgomerie = load_dataset("montgomerie"), stoddard = load_dataset("stoddard"))
JOBS <- bind_rows(tibble(dataset = "montgomerie", trait = MONT_TRAITS),
                  tibble(dataset = "stoddard", trait = STOD_TRAITS))

# ---- Helpers ---------------------------------------------------------------------
map_tree <- function(tree, d, seed) {
  tr <- keep.tip(tree, d$birdtree_name)
  x <- flight_state(d)[tr$tip.label]
  set.seed(seed)
  sm <- make.simmap(tr, x, model = SIMMAP_Q, pi = SIMMAP_PI, nsim = 1, message = FALSE)
  list(sm = sm, x = x)
}

ou_data <- function(sm, x, y) {
  data.frame(species = sm$tip.label, regime = x[sm$tip.label],
             X = OFFSET + y[sm$tip.label])
}

# One OUwie fit -> one row; regime-specific parameters as flightless / volant
fit_row <- function(sm, dat, model) {
  f <- tryCatch(OUwie(sm, dat, model = model, simmap.tree = TRUE,
                      algorithm = "three.point", quiet = TRUE),
                error = function(e) NULL)
  if (is.null(f)) return(tibble(model = model, ok = FALSE))
  sol <- f$solution
  getp <- function(par, reg) {
    if (!par %in% rownames(sol)) return(NA_real_)
    if (ncol(sol) == 1) sol[par, 1] else sol[par, reg]
  }
  th <- f$theta[, 1]
  th_fl <- unname(if (length(th) == 1) th else th[["flightless"]])
  th_vo <- unname(if (length(th) == 1) th else th[["volant"]])
  tibble(model = model, ok = TRUE,
         loglik = f$loglik, aicc = f$AICc, k = f$param.count,
         hessian_ok = isTRUE(all(f$eigval > 0)),
         alpha_fl = getp("alpha", "flightless"), alpha_vo = getp("alpha", "volant"),
         sig2_fl = getp("sigma.sq", "flightless"), sig2_vo = getp("sigma.sq", "volant"),
         theta_fl = th_fl - OFFSET, theta_vo = th_vo - OFFSET)
}

fit_all <- function(sm, dat) bind_rows(lapply(MODELS, function(m) fit_row(sm, dat, m)))

# Simulate tip values on a stochastic map under regime-specific BM / OU
# parameters (named vectors over flightless / volant; alpha NA = Brownian motion). Exact
# transition densities along each mapped segment; the root starts at the
# volant optimum (OU) or at theta (BM). OUwie.sim(fitted.object = ...) fails
# on simmap trees in OUwie 3.0.3, hence this small simulator.
sim_on_map <- function(sm, alpha, sig2, theta) {
  n <- Ntip(sm)
  val <- numeric(n + sm$Nnode)
  val[n + 1] <- theta[["volant"]]
  for (e in seq_len(nrow(sm$edge))) {            # edges are in preorder (cladewise)
    x <- val[sm$edge[e, 1]]
    seg <- sm$maps[[e]]
    for (s in seq_along(seg)) {
      st <- names(seg)[s]; t <- seg[[s]]; a <- alpha[[st]]
      if (is.na(a) || a <= 0) {
        x <- x + rnorm(1, 0, sqrt(sig2[[st]] * t))
      } else {
        m <- theta[[st]] + (x - theta[[st]]) * exp(-a * t)
        v <- sig2[[st]] / (2 * a) * (1 - exp(-2 * a * t))
        x <- rnorm(1, m, sqrt(v))
      }
    }
    val[sm$edge[e, 2]] <- x
  }
  setNames(val[seq_len(n)], sm$tip.label)
}

std_trait <- function(d, trait) setNames(as.numeric(scale(d[[trait]])), d$birdtree_name)

# ---- A. Fits over posterior trees ---------------------------------------------------
cache_A <- file.path(EXT$cache, sprintf("E1_fits_trees%d.rds", N_TREES))
if (!file.exists(cache_A)) {
  log_msg("E1A: ", nrow(JOBS), " traits x ", N_TREES, " trees x ", length(MODELS),
          " models on ", N_CORES, " cores")
  t0 <- Sys.time()
  grid <- expand.grid(i = seq_len(N_TREES), ds = names(DATA), stringsAsFactors = FALSE)
  res <- mclapply(seq_len(nrow(grid)), function(g) {
    i <- grid$i[g]; ds <- grid$ds[g]; d <- DATA[[ds]]
    mp <- map_tree(trees[[i]], d, SEED + 3e6 + i)
    n_tr <- sum(sapply(mp$sm$maps, length) > 1)
    bind_rows(lapply(JOBS$trait[JOBS$dataset == ds], function(tr) {
      fit_all(mp$sm, ou_data(mp$sm, mp$x, std_trait(d, tr))) |>
        mutate(dataset = ds, trait = tr, tree = i, n_transition_branches = n_tr, .before = 1)
    }))
  }, mc.cores = N_CORES)
  fits <- bind_rows(res)
  attr(fits, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(fits, cache_A)
}
fits <- readRDS(cache_A)
log_msg("E1A fits: ", nrow(fits), " rows; computed in ", round(attr(fits, "minutes"), 1), " min")

fits <- fits |>
  group_by(dataset, trait, tree) |>
  mutate(daicc = aicc - min(aicc, na.rm = TRUE),
         w = exp(-daicc / 2) / sum(exp(-daicc / 2), na.rm = TRUE)) |>
  ungroup() |>
  mutate(theta_diff = theta_fl - theta_vo,
         sig2_ratio = sig2_fl / sig2_vo,
         alpha_ratio = alpha_fl / alpha_vo,
         half_life_vo = log(2) / alpha_vo)
ext_write_table(round_fit_table(fits), "E1_ou_fits")

q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
summ <- fits |>
  group_by(dataset, trait, model) |>
  summarise(n_trees = sum(ok), n_failed = sum(!ok),
            share_hessian_ok = mean(hessian_ok, na.rm = TRUE),
            weight_median = median(w, na.rm = TRUE),
            share_best = mean(daicc == 0, na.rm = TRUE),
            daicc_median = median(daicc, na.rm = TRUE),
            theta_diff_median = median(theta_diff, na.rm = TRUE),
            theta_diff_lo = q(theta_diff, 0.025), theta_diff_hi = q(theta_diff, 0.975),
            sig2_ratio_median = median(sig2_ratio, na.rm = TRUE),
            sig2_ratio_lo = q(sig2_ratio, 0.025), sig2_ratio_hi = q(sig2_ratio, 0.975),
            alpha_ratio_median = median(alpha_ratio, na.rm = TRUE),
            alpha_ratio_lo = q(alpha_ratio, 0.025), alpha_ratio_hi = q(alpha_ratio, 0.975),
            half_life_vo_median = median(half_life_vo, na.rm = TRUE),
            .groups = "drop") |>
  mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(summ, "E1_ou_summary")
print(summ |> select(dataset, trait, model, weight_median, share_best, theta_diff_median,
                     sig2_ratio_median, alpha_ratio_median), n = Inf, width = Inf)

# ---- B. Parametric bootstrap on tree 1 --------------------------------------------------
best <- summ |> group_by(dataset, trait) |>
  slice_max(weight_median, n = 1, with_ties = FALSE) |> ungroup() |>
  select(dataset, trait, best_model = model)
cache_B <- file.path(EXT$cache, sprintf("E1_boot_n%d.rds", N_BOOT))
if (!file.exists(cache_B)) {
  log_msg("E1B: bootstrap, ", N_BOOT, " replicates x 2 generators x ", nrow(JOBS), " traits")
  t0 <- Sys.time()
  maps <- lapply(DATA, function(d) map_tree(trees[[1]], d, SEED + 3e6 + 1))
  # Generating parameters: the tree-1 fits of the generating models (same map)
  gen_par <- list()
  for (k in seq_len(nrow(JOBS))) for (gm in unique(c("OU1", best$best_model[
      best$dataset == JOBS$dataset[k] & best$trait == JOBS$trait[k]]))) {
    r1 <- fits |> filter(tree == 1, dataset == JOBS$dataset[k], trait == JOBS$trait[k], model == gm)
    stopifnot(nrow(r1) == 1, r1$ok)
    vo <- function(a, b) { a <- as.numeric(a); b <- as.numeric(b); c(flightless = if (is.na(a)) b else a, volant = b) }
    gen_par[[paste(JOBS$dataset[k], JOBS$trait[k], gm)]] <- list(
      alpha = vo(r1$alpha_fl, r1$alpha_vo), sig2 = vo(r1$sig2_fl, r1$sig2_vo),
      theta = vo(r1$theta_fl, r1$theta_vo))
  }
  boot_jobs <- JOBS |> left_join(best, by = c("dataset", "trait")) |>
    mutate(j = row_number()) |>
    crossing(gen = c("OU1", "best"), r = seq_len(N_BOOT)) |>
    mutate(gen_model = if_else(gen == "OU1", "OU1", best_model),
           g = if_else(gen == "OU1", 1L, 2L))
  res <- mclapply(seq_len(nrow(boot_jobs)), function(b) {
    bj <- boot_jobs[b, ]; mp <- maps[[bj$dataset]]; d <- DATA[[bj$dataset]]
    key <- paste(bj$dataset, bj$trait, bj$gen_model)
    p <- gen_par[[key]]
    if (is.null(p)) stop("no generating parameters for ", key, "; have ", paste(names(gen_par), collapse = " | "))
    set.seed(SEED + 4e6 + 1e5 * bj$j + 1e4 * bj$g + bj$r)
    y <- sim_on_map(mp$sm, p$alpha, p$sig2, p$theta)
    dat <- data.frame(species = names(y), regime = mp$x[names(y)], X = OFFSET + y)
    fit_all(mp$sm, dat) |>
      mutate(dataset = bj$dataset, trait = bj$trait, generator = bj$gen_model,
             generator_role = bj$gen, rep = bj$r, .before = 1)
  }, mc.cores = N_CORES)
  errs <- Filter(function(z) inherits(z, "try-error"), res)
  if (length(errs)) stop("Bootstrap worker failed: ", errs[[1]])
  boot <- bind_rows(res)
  attr(boot, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  # also keep the generating parameters
  saveRDS(boot, cache_B)
}
boot <- readRDS(cache_B)
log_msg("E1B bootstrap: ", nrow(boot), " rows; computed in ", round(attr(boot, "minutes"), 1), " min")

boot <- boot |>
  group_by(dataset, trait, generator_role, rep) |>
  mutate(daicc = aicc - min(aicc, na.rm = TRUE)) |>
  ungroup() |>
  mutate(theta_diff = theta_fl - theta_vo, sig2_ratio = sig2_fl / sig2_vo,
         alpha_ratio = alpha_fl / alpha_vo)
ext_write_table(round_fit_table(boot), "E1_ou_bootstrap")

# Tree-1 estimates on the real data, to compare with the bootstrap spread
real1 <- fits |> filter(tree == 1) |>
  select(dataset, trait, model, real_theta_diff = theta_diff,
         real_sig2_ratio = sig2_ratio, real_alpha_ratio = alpha_ratio)
boot_summ <- boot |>
  group_by(dataset, trait, generator_role, generator) |>
  summarise(n_rep = n_distinct(rep),
            best_BM1 = sum(model == "BM1" & daicc == 0, na.rm = TRUE) / n_distinct(rep), best_BMS = sum(model == "BMS" & daicc == 0, na.rm = TRUE) / n_distinct(rep),
            best_OU1 = sum(model == "OU1" & daicc == 0, na.rm = TRUE) / n_distinct(rep), best_OUM = sum(model == "OUM" & daicc == 0, na.rm = TRUE) / n_distinct(rep),
            best_OUMV = sum(model == "OUMV" & daicc == 0, na.rm = TRUE) / n_distinct(rep), best_OUMA = sum(model == "OUMA" & daicc == 0, na.rm = TRUE) / n_distinct(rep),
            # sampling spread of the generator's own flight parameters, refitted with the generator
            theta_diff_lo = q(theta_diff[model == first(generator)], 0.025),
            theta_diff_hi = q(theta_diff[model == first(generator)], 0.975),
            sig2_ratio_lo = q(sig2_ratio[model == first(generator)], 0.025),
            sig2_ratio_hi = q(sig2_ratio[model == first(generator)], 0.975),
            alpha_ratio_lo = q(alpha_ratio[model == first(generator)], 0.025),
            alpha_ratio_hi = q(alpha_ratio[model == first(generator)], 0.975),
            .groups = "drop") |>
  left_join(real1, by = c("dataset", "trait", "generator" = "model")) |>
  mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(boot_summ, "E1_ou_bootstrap_summary")
print(boot_summ, n = Inf, width = Inf)
