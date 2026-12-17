# E8_group_tip_variance.R
# Analysis 1e: is the flightless / volant difference in the rate of evolution
# (analysis 1a, R/09) or in the variance that the tree does not explain?
#
# In analysis 1d (E7_tip_error.R) one tip variance shared by all species
# removed the slower polar-asymmetry rate, and OU models reduced to Brownian
# motion (alpha at its lower bound). Here, only Brownian-motion models are
# fitted, and the tip variance may differ between groups of species:
#
#   model  rate (sigma^2)            tip variance (tau^2)                 k
#   S1     one                       one                                  3
#   S2     flightless / volant       one                                  4
#   T1     one                       flightless / volant                  4
#   T2     flightless / volant       flightless / volant                  5
#   L1     one                       volant / terrestrial / diving        5
#   L2     flightless / volant       volant / terrestrial / diving        6
#   (k counts the root mean as well.)
#
# S1 and S2 are the BM1 and BMS models of 1d; their fits are compared with the
# OUwie fits of E7 as a check of the likelihood code.
#
# Covariance: V = sigma2_fl * C_fl + sigma2_vo * C_vo + diag(tau2 of each tip's
# group), where C_r holds the time two tips share in regime r on the
# stochastic map. This equals a Brownian motion with unit rate on a tree whose
# mapped segments are stretched by their regime's sigma^2 and whose terminal
# branches are extended by the tip's tau^2, so the likelihood is computed with
# phylolm's three-point algorithm (O(n)). The root mean is profiled out by GLS;
# maximum likelihood, not REML (as OUwie). Larger models start from the
# optimum of the models they contain, so they cannot fit worse because of the
# starting point.
#
# Trees, stochastic maps (seed SEED + 3e6 + i on tree i), standardised traits:
# exactly as in E1 / E7.
# Bootstrap (tree 1, as 1b): data simulated (i) under the fitted S1 (no group
# difference at all) and (ii) under the model with the best median AICc
# weight, if that is not S1; all six models refitted. Seed for replicate r of
# trait j and generator g: SEED + 8e6 + 1e5 * j + 1e4 * g + r.
#
# Settings via environment variables (defaults = full run):
#   EXT_N_TREES (100), EXT_N_BOOT (100)
# Outputs: extensions/output/tables/E8_group_tipvar_fits.csv (every fit),
#          E8_group_tipvar_summary.csv, E8_group_tipvar_check_vs_E7.csv,
#          E8_group_tipvar_bootstrap.csv, E8_group_tipvar_bootstrap_summary.csv;
#          extensions/cache/E8_*.rds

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
  library(phylolm)
  library(dplyr)
  library(tidyr)
  library(parallel)
})

N_TREES <- as.integer(Sys.getenv("EXT_N_TREES", "100"))
N_BOOT  <- as.integer(Sys.getenv("EXT_N_BOOT", "100"))
N_CORES <- max(1L, parallel::detectCores() - 1L)

# Model definitions: which rate and tip-variance groupings each model uses
MODELS <- tibble::tribble(
  ~model, ~rate,    ~tip,
  "S1",   "one",    "one",
  "S2",   "flight", "one",
  "T1",   "one",    "flight",
  "T2",   "flight", "flight",
  "L1",   "one",    "loco",
  "L2",   "flight", "loco"
)
# Nesting: each model's sub-models (used for starting values and the check)
SUBMODELS <- list(S1 = character(0), S2 = "S1", T1 = "S1", T2 = c("S2", "T1"),
                  L1 = "T1", L2 = c("T2", "L1"))
LOG_LB <- log(1e-8); LOG_UB <- log(1e2)

JOBS <- bind_rows(tibble(dataset = "montgomerie", trait = MONT_TRAITS),
                  tibble(dataset = "stoddard", trait = STOD_TRAITS))
trees <- readRDS(file.path(PATHS$processed, "trees_posterior_100.rds"))[seq_len(N_TREES)]
DATA <- list(montgomerie = load_dataset("montgomerie"), stoddard = load_dataset("stoddard"))

# ---- Tree preparation -----------------------------------------------------------------
# One stochastic map per tree and dataset, exactly as in E1 / E7, turned into a
# plain tree in pruningwise order plus, per edge, the time spent in each regime.
prep_map <- function(tree, d, seed) {
  tr <- keep.tip(tree, d$birdtree_name)
  x <- flight_state(d)[tr$tip.label]
  set.seed(seed)
  sm <- make.simmap(tr, x, model = SIMMAP_Q, pi = SIMMAP_PI, nsim = 1, message = FALSE)
  me <- sm$mapped.edge
  for (st in c("flightless", "volant")) if (!st %in% colnames(me)) me <- cbind(me, setNames(0, st))
  base <- sm; class(base) <- "phylo"
  base$maps <- NULL; base$mapped.edge <- NULL; base$Q <- NULL; base$logL <- NULL
  idx <- reorder.phylo(base, "pruningwise", index.only = TRUE)
  base$edge <- base$edge[idx, ]
  base$edge.length <- base$edge.length[idx]
  attr(base, "order") <- "pruningwise"
  me <- me[idx, c("flightless", "volant"), drop = FALSE]
  n <- Ntip(base)
  tip_edge <- which(base$edge[, 2] <= n)
  loco <- setNames(as.character(d$flight_status), d$birdtree_name)[base$tip.label]
  list(tree = base, me = me, tip_edge = tip_edge, tip_of_edge = base$edge[tip_edge, 2],
       flight = unname(x[base$tip.label]), loco = unname(loco), n = n)
}

# Tip groups for a tip-variance grouping
tip_groups <- function(mp, tip) {
  switch(tip,
         one = rep("all", mp$n),
         flight = mp$flight,
         loco = mp$loco)
}

# ---- Likelihood -------------------------------------------------------------------------
# par: log sigma^2 (1 or 2: flightless, volant) then log tau^2 (one per group level)
loglik_fun <- function(mp, y, rate, groups) {
  lev <- sort(unique(groups))
  g_idx <- match(groups[mp$tip_of_edge], lev)       # group of each terminal edge
  ymat <- matrix(y[mp$tree$tip.label], ncol = 1, dimnames = list(mp$tree$tip.label, NULL))
  n_sig <- if (rate == "one") 1 else 2
  f <- function(par) {
    s2 <- exp(par[seq_len(n_sig)])
    s2 <- if (n_sig == 1) c(s2, s2) else s2         # flightless, volant
    t2 <- exp(par[n_sig + seq_along(lev)])
    tr <- mp$tree
    tr$edge.length <- drop(mp$me %*% s2)
    tr$edge.length[mp$tip_edge] <- tr$edge.length[mp$tip_edge] + t2[g_idx]
    tp <- tryCatch(three.point.compute(tr, ymat, check.pruningwise = FALSE,
                                       check.names = FALSE),
                   error = function(e) NULL)
    if (is.null(tp)) return(-1e10)
    quad <- tp$PP - tp$P1^2 / tp$vec11
    -0.5 * (mp$n * log(2 * pi) + tp$logd + quad)
  }
  list(f = f, n_sig = n_sig, lev = lev)
}

# Root mean at given parameters (GLS)
root_mean <- function(mp, y, rate, groups, par) {
  lf <- loglik_fun(mp, y, rate, groups)
  s2 <- exp(par[seq_len(lf$n_sig)]); s2 <- if (lf$n_sig == 1) c(s2, s2) else s2
  t2 <- exp(par[lf$n_sig + seq_along(lf$lev)])
  tr <- mp$tree
  tr$edge.length <- drop(mp$me %*% s2)
  tr$edge.length[mp$tip_edge] <- tr$edge.length[mp$tip_edge] +
    t2[match(groups[mp$tip_of_edge], lf$lev)]
  tp <- three.point.compute(tr, matrix(y[tr$tip.label], ncol = 1,
                                       dimnames = list(tr$tip.label, NULL)),
                            check.pruningwise = FALSE, check.names = FALSE)
  tp$P1 / tp$vec11
}

# Map a parameter vector of a sub-model to the parameterisation of a larger model
lift_par <- function(par_sub, sub, model, lev_sub, lev_new) {
  rs <- MODELS$rate[MODELS$model == sub]; rn <- MODELS$rate[MODELS$model == model]
  ns <- if (rs == "one") 1 else 2
  s2 <- par_sub[seq_len(ns)]
  s2 <- if (rn == "one") mean(s2) else if (ns == 1) c(s2, s2) else s2
  t2 <- setNames(par_sub[ns + seq_along(lev_sub)], lev_sub)
  # new tip groups inherit the value of the sub-model group they fall into
  parent <- function(g) {
    if (g %in% lev_sub) return(g)
    if ("all" %in% lev_sub) return("all")
    if (g %in% c("terrestrial", "diving") && "flightless" %in% lev_sub) return("flightless")
    stop("cannot lift group ", g)
  }
  c(s2, unname(t2[vapply(lev_new, parent, "")]))
}

fit_model <- function(mp, y, model, prev) {
  rate <- MODELS$rate[MODELS$model == model]; tip <- MODELS$tip[MODELS$model == model]
  groups <- tip_groups(mp, tip)
  lf <- loglik_fun(mp, y, rate, groups)
  # Starts: a generic start (sigma^2 from the total variance over the tree
  # depth, tau^2 at 15 % of the trait variance) and every sub-model optimum
  depth <- max(node.depth.edgelength(mp$tree))
  v <- var(y)
  generic <- c(rep(log(0.85 * v / depth), lf$n_sig), rep(log(0.15 * v), length(lf$lev)))
  starts <- list(generic)
  for (sub in SUBMODELS[[model]]) if (!is.null(prev[[sub]])) {
    starts[[length(starts) + 1]] <- lift_par(prev[[sub]]$par, sub, model,
                                             prev[[sub]]$lev, lf$lev)
  }
  best <- NULL
  for (st in starts) {
    st <- pmin(pmax(st, LOG_LB + 1e-6), LOG_UB - 1e-6)
    o <- tryCatch(optim(st, lf$f, method = "L-BFGS-B", lower = LOG_LB, upper = LOG_UB,
                        control = list(fnscale = -1, maxit = 2000)),
                  error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value > best$value)) best <- o
  }
  if (is.null(best)) return(list(ok = FALSE))
  k <- lf$n_sig + length(lf$lev) + 1
  list(ok = TRUE, par = best$par, lev = lf$lev, loglik = best$value, k = k,
       convergence = best$convergence, n_sig = lf$n_sig,
       at_bound = any(abs(best$par - LOG_LB) < 1e-3 | abs(best$par - LOG_UB) < 1e-3),
       mu = root_mean(mp, y, rate, groups, best$par))
}

fit_all <- function(mp, y) {
  prev <- list()
  for (m in MODELS$model) prev[[m]] <- fit_model(mp, y, m, prev)
  bind_rows(lapply(MODELS$model, function(m) {
    f <- prev[[m]]
    if (!isTRUE(f$ok)) return(tibble(model = m, ok = FALSE))
    s2 <- exp(f$par[seq_len(f$n_sig)]); if (f$n_sig == 1) s2 <- c(s2, s2)
    t2 <- setNames(exp(f$par[f$n_sig + seq_along(f$lev)]), f$lev)
    tget <- function(g) if (g %in% names(t2)) t2[[g]] else if ("all" %in% names(t2)) t2[["all"]] else
      if (g %in% c("terrestrial", "diving") && "flightless" %in% names(t2)) t2[["flightless"]] else NA_real_
    n <- mp$n; k <- f$k
    tibble(model = m, ok = TRUE, loglik = f$loglik, k = k,
           aicc = -2 * f$loglik + 2 * k + 2 * k * (k + 1) / (n - k - 1),
           convergence = f$convergence, at_bound = f$at_bound, mu = f$mu,
           sig2_fl = s2[1], sig2_vo = s2[2],
           tau2_vo = tget("volant"), tau2_fl = if ("flightless" %in% names(t2)) t2[["flightless"]] else
             if ("all" %in% names(t2)) t2[["all"]] else NA_real_,
           tau2_terr = tget("terrestrial"), tau2_div = tget("diving"))
  }))
}

# ---- Simulation under a fitted model (for the bootstrap) ----------------------------------
sim_model <- function(mp, row) {
  s2 <- c(row$sig2_fl, row$sig2_vo)
  len <- drop(mp$me %*% s2)                 # BM part only
  tr <- mp$tree
  n <- mp$n
  val <- numeric(n + tr$Nnode)
  val[n + 1] <- row$mu
  pre <- rev(seq_len(nrow(tr$edge)))        # reverse pruningwise = parents first
  for (e in pre) val[tr$edge[e, 2]] <- val[tr$edge[e, 1]] + rnorm(1, 0, sqrt(len[e]))
  tau <- ifelse(mp$flight == "volant", row$tau2_vo,
                ifelse(mp$loco == "terrestrial", row$tau2_terr, row$tau2_div))
  setNames(val[seq_len(n)] + rnorm(n, 0, sqrt(tau)), tr$tip.label)
}

std_trait <- function(d, trait) setNames(as.numeric(scale(d[[trait]])), d$birdtree_name)

# ---- A. Fits over posterior trees -----------------------------------------------------------
cache_A <- file.path(EXT$cache, sprintf("E8_fits_trees%d.rds", N_TREES))
if (!file.exists(cache_A)) {
  log_msg("E8A: ", nrow(JOBS), " traits x ", N_TREES, " trees x ", nrow(MODELS),
          " models on ", N_CORES, " cores")
  t0 <- Sys.time()
  grid <- expand.grid(i = seq_len(N_TREES), ds = names(DATA), stringsAsFactors = FALSE)
  res <- mclapply(seq_len(nrow(grid)), function(g) {
    i <- grid$i[g]; ds <- grid$ds[g]; d <- DATA[[ds]]
    mp <- prep_map(trees[[i]], d, SEED + 3e6 + i)
    bind_rows(lapply(JOBS$trait[JOBS$dataset == ds], function(tr) {
      fit_all(mp, std_trait(d, tr)) |> mutate(dataset = ds, trait = tr, tree = i, .before = 1)
    }))
  }, mc.cores = N_CORES)
  errs <- Filter(function(z) inherits(z, "try-error"), res)
  if (length(errs)) stop("Worker failed: ", errs[[1]])
  fits <- bind_rows(res)
  attr(fits, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(fits, cache_A)
}
fits <- readRDS(cache_A)
log_msg("E8A fits: ", nrow(fits), " rows (", sum(!fits$ok), " failed); computed in ",
        round(attr(fits, "minutes"), 1), " min")

fits <- fits |>
  group_by(dataset, trait, tree) |>
  mutate(daicc = aicc - min(aicc, na.rm = TRUE),
         w = exp(-daicc / 2) / sum(exp(-daicc / 2), na.rm = TRUE)) |>
  ungroup() |>
  mutate(sig2_ratio = sig2_fl / sig2_vo,
         tau2_ratio_fl = tau2_fl / tau2_vo,
         tau2_ratio_terr = tau2_terr / tau2_vo,
         tau2_ratio_div = tau2_div / tau2_vo)
ext_write_table(round_fit_table(fits), "E8_group_tipvar_fits")

# ---- Check against the OUwie fits of E7 (S1 = BM1, S2 = BMS, both with tip error) ----------
e7_file <- file.path(EXT$cache, "E7_fits_trees100_all.rds")
if (file.exists(e7_file)) {
  e7 <- readRDS(e7_file) |>
    filter(model %in% c("BM1", "BMS"), tree <= N_TREES) |>
    transmute(dataset, trait, tree, model = c(BM1 = "S1", BMS = "S2")[model],
              loglik_e7 = loglik, tip_var_e7 = tip_var)
  check <- fits |> filter(model %in% c("S1", "S2")) |>
    select(dataset, trait, tree, model, loglik, tau2_vo) |>
    inner_join(e7, by = c("dataset", "trait", "tree", "model")) |>
    group_by(dataset, trait, model) |>
    summarise(n = n(),
              dloglik_median = median(loglik - loglik_e7),
              dloglik_min = min(loglik - loglik_e7),
              dloglik_max = max(loglik - loglik_e7),
              tau2_rel_diff_max = max(abs(tau2_vo / tip_var_e7 - 1)), .groups = "drop") |>
    mutate(across(where(is.double), ~ signif(.x, 3)))
  ext_write_table(check, "E8_group_tipvar_check_vs_E7")
  print(check, width = Inf)
}

# Nesting check: a model must not fit worse than any of its sub-models
nest <- bind_rows(lapply(names(SUBMODELS), function(m) bind_rows(lapply(SUBMODELS[[m]], function(s) {
  fits |> filter(model %in% c(m, s)) |> select(dataset, trait, tree, model, loglik) |>
    pivot_wider(names_from = model, values_from = loglik) |>
    transmute(dataset, trait, tree, pair = paste0(s, "<", m), shortfall = .data[[s]] - .data[[m]])
}))))
log_msg("Nesting: ", sum(nest$shortfall > 0.01, na.rm = TRUE), " of ", nrow(nest),
        " pairs with the larger model worse by > 0.01; worst ",
        signif(max(nest$shortfall, na.rm = TRUE), 3))

q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
summ <- fits |>
  group_by(dataset, trait, model) |>
  summarise(n_trees = sum(ok), n_failed = sum(!ok), share_at_bound = mean(at_bound, na.rm = TRUE),
            weight_median = median(w, na.rm = TRUE),
            share_best = mean(daicc == 0, na.rm = TRUE),
            daicc_median = median(daicc, na.rm = TRUE),
            sig2_ratio_median = median(sig2_ratio, na.rm = TRUE),
            sig2_ratio_lo = q(sig2_ratio, 0.025), sig2_ratio_hi = q(sig2_ratio, 0.975),
            tau2_vo_median = median(tau2_vo, na.rm = TRUE),
            tau2_ratio_fl_median = median(tau2_ratio_fl, na.rm = TRUE),
            tau2_ratio_fl_lo = q(tau2_ratio_fl, 0.025), tau2_ratio_fl_hi = q(tau2_ratio_fl, 0.975),
            tau2_ratio_terr_median = median(tau2_ratio_terr, na.rm = TRUE),
            tau2_ratio_terr_lo = q(tau2_ratio_terr, 0.025), tau2_ratio_terr_hi = q(tau2_ratio_terr, 0.975),
            tau2_ratio_div_median = median(tau2_ratio_div, na.rm = TRUE),
            tau2_ratio_div_lo = q(tau2_ratio_div, 0.025), tau2_ratio_div_hi = q(tau2_ratio_div, 0.975),
            .groups = "drop") |>
  mutate(model = factor(model, levels = MODELS$model)) |>
  arrange(dataset, trait, model) |>
  mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(summ, "E8_group_tipvar_summary")
print(summ |> select(dataset, trait, model, weight_median, share_best, daicc_median,
                     sig2_ratio_median, tau2_ratio_fl_median, tau2_ratio_terr_median,
                     tau2_ratio_div_median, share_at_bound), n = Inf, width = Inf)

# ---- B. Parametric bootstrap on tree 1 --------------------------------------------------------
best <- summ |> group_by(dataset, trait) |>
  slice_max(weight_median, n = 1, with_ties = FALSE) |> ungroup() |>
  transmute(dataset, trait, best_model = as.character(model))
cache_B <- file.path(EXT$cache, sprintf("E8_boot_n%d.rds", N_BOOT))
if (!file.exists(cache_B)) {
  log_msg("E8B: bootstrap, ", N_BOOT, " replicates x up to 2 generators x ", nrow(JOBS), " traits")
  t0 <- Sys.time()
  maps <- lapply(DATA, function(d) prep_map(trees[[1]], d, SEED + 3e6 + 1))
  boot_jobs <- JOBS |> left_join(best, by = c("dataset", "trait")) |>
    mutate(j = row_number()) |>
    crossing(gen = c("S1", "best"), r = seq_len(N_BOOT)) |>
    mutate(gen_model = if_else(gen == "S1", "S1", best_model),
           g = if_else(gen == "S1", 1L, 2L)) |>
    filter(!(gen == "best" & gen_model == "S1"))
  res <- mclapply(seq_len(nrow(boot_jobs)), function(b) {
    bj <- boot_jobs[b, ]; mp <- maps[[bj$dataset]]
    row <- fits |> filter(tree == 1, dataset == bj$dataset, trait == bj$trait, model == bj$gen_model)
    stopifnot(nrow(row) == 1, row$ok)
    set.seed(SEED + 8e6 + 1e5 * bj$j + 1e4 * bj$g + bj$r)
    y <- sim_model(mp, row)
    fit_all(mp, y) |>
      mutate(dataset = bj$dataset, trait = bj$trait, generator = bj$gen_model,
             generator_role = bj$gen, rep = bj$r, .before = 1)
  }, mc.cores = N_CORES)
  errs <- Filter(function(z) inherits(z, "try-error"), res)
  if (length(errs)) stop("Bootstrap worker failed: ", errs[[1]])
  boot <- bind_rows(res)
  attr(boot, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(boot, cache_B)
}
boot <- readRDS(cache_B)
log_msg("E8B bootstrap: ", nrow(boot), " rows; computed in ", round(attr(boot, "minutes"), 1), " min")

boot <- boot |>
  group_by(dataset, trait, generator_role, rep) |>
  mutate(daicc = aicc - min(aicc, na.rm = TRUE)) |>
  ungroup() |>
  mutate(sig2_ratio = sig2_fl / sig2_vo, tau2_ratio_fl = tau2_fl / tau2_vo,
         tau2_ratio_terr = tau2_terr / tau2_vo)
ext_write_table(round_fit_table(boot), "E8_group_tipvar_bootstrap")

real1 <- fits |> filter(tree == 1) |>
  select(dataset, trait, model, real_sig2_ratio = sig2_ratio,
         real_tau2_ratio_fl = tau2_ratio_fl, real_tau2_ratio_terr = tau2_ratio_terr)
boot_summ <- boot |>
  group_by(dataset, trait, generator_role, generator) |>
  summarise(n_rep = n_distinct(rep),
            best_S1 = sum(model == "S1" & daicc == 0) / n_distinct(rep),
            best_S2 = sum(model == "S2" & daicc == 0) / n_distinct(rep),
            best_T1 = sum(model == "T1" & daicc == 0) / n_distinct(rep),
            best_T2 = sum(model == "T2" & daicc == 0) / n_distinct(rep),
            best_L1 = sum(model == "L1" & daicc == 0) / n_distinct(rep),
            best_L2 = sum(model == "L2" & daicc == 0) / n_distinct(rep),
            # sampling spread of the generator's own group parameters, refitted with the generator
            sig2_ratio_lo = q(sig2_ratio[model == first(generator)], 0.025),
            sig2_ratio_hi = q(sig2_ratio[model == first(generator)], 0.975),
            tau2_ratio_fl_lo = q(tau2_ratio_fl[model == first(generator)], 0.025),
            tau2_ratio_fl_hi = q(tau2_ratio_fl[model == first(generator)], 0.975),
            tau2_ratio_terr_lo = q(tau2_ratio_terr[model == first(generator)], 0.025),
            tau2_ratio_terr_hi = q(tau2_ratio_terr[model == first(generator)], 0.975),
            .groups = "drop") |>
  left_join(real1, by = c("dataset", "trait", "generator" = "model")) |>
  mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(boot_summ, "E8_group_tipvar_bootstrap_summary")
print(boot_summ, n = Inf, width = Inf)

# ---- C. Eggs measured per species, by flight status ------------------------------------------
# A lower tip variance could reflect more precise species means. Montgomerie:
# eggs per species counted from the egg-level file (DATAraweggs.csv), matched
# to analysis species through their source names. Stoddard: the number of eggs
# recorded in the processed data.
raw_eggs <- read.csv(file.path(PATHS$raw, "montgomerie2022", "DATAraweggs.csv"),
                     fileEncoding = "UTF-8-BOM") |>
  transmute(source_name = paste(genus, species)) |>
  count(source_name, name = "n_eggs")
mont_eggs <- DATA$montgomerie |>
  select(birdtree_name, source_names, flight_status) |>
  tidyr::separate_rows(source_names, sep = "; ") |>
  left_join(raw_eggs, by = c("source_names" = "source_name"))
log_msg("Montgomerie source names without egg-level records: ", sum(is.na(mont_eggs$n_eggs)),
        " of ", nrow(mont_eggs))
eggs <- bind_rows(
  mont_eggs |> group_by(birdtree_name, flight_status) |>
    summarise(n_eggs = sum(n_eggs, na.rm = TRUE), .groups = "drop") |>
    mutate(dataset = "montgomerie"),
  DATA$stoddard |> transmute(birdtree_name, flight_status, n_eggs, dataset = "stoddard")) |>
  mutate(flight_status = as.character(flight_status)) |>
  group_by(dataset, flight_status) |>
  summarise(n_species = n(), eggs_median = median(n_eggs), eggs_q1 = q(n_eggs, 0.25),
            eggs_q3 = q(n_eggs, 0.75), eggs_min = min(n_eggs), eggs_max = max(n_eggs),
            .groups = "drop")
ext_write_table(eggs, "E8_eggs_per_species")
print(eggs)
