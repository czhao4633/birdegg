# E7_tip_error.R
# Analysis 1d: does the OUwie model comparison (analysis 1a, E1_ou_models.R)
# survive tip error?
#
# E1 fitted BM1, BMS, OU1, OUM, OUMV and OUMA without any tip error, although
# Pagel's lambda fits much better than OU in the main analysis, which points
# to variation that is not phylogenetically structured. Here the same six
# models are refitted with one extra parameter, a tip variance shared by all
# species (OUwie tip.fog = "estimate"; added to the diagonal of the
# phylogenetic covariance matrix). No within-species SDs are available, so the
# tip variance is estimated, not supplied. It absorbs measurement error,
# within-species variation and any other non-phylogenetic variance.
#
# Everything else is identical to E1A: the same posterior trees, the same
# stochastic maps (seed SEED + 3e6 + i on tree i, irreversible volant ->
# flightless model), the same standardised traits and OFFSET. Each fit can
# therefore be compared with the E1 fit of the same model on the same map.
#
# Units: traits are standardised (variance 1 across species), so the tip
# variance is roughly the share of trait variance attributed to tips.
# When alpha is near zero the OU optima are not identifiable; theta
# differences are summarised only for fits whose phylogenetic half-life
# (log 2 / alpha) is shorter than the root age of the pruned tree.
#
# Settings via environment variables (defaults = full run):
#   EXT_N_TREES (100); EXT_TRAITS (comma-separated subset of trait names;
#   default all five)
# Outputs: extensions/output/tables/E7_tip_error_fits.csv (every fit),
#          E7_tip_error_summary.csv, E7_tip_error_vs_E1.csv;
#          extensions/output/figures/E7_tip_error_rates.(pdf|png);
#          extensions/cache/E7_*.rds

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
  library(ggplot2)
  library(parallel)
})

N_TREES <- as.integer(Sys.getenv("EXT_N_TREES", "100"))
N_CORES <- max(1L, parallel::detectCores() - 1L)
MODELS  <- c("BM1", "BMS", "OU1", "OUM", "OUMV", "OUMA")
OFFSET  <- 10        # as in E1
NEST_TOL <- 0.5      # log-likelihood units; see nesting check below

ALL_JOBS <- bind_rows(tibble(dataset = "montgomerie", trait = MONT_TRAITS),
                      tibble(dataset = "stoddard", trait = STOD_TRAITS))
trait_env <- Sys.getenv("EXT_TRAITS", "")
JOBS <- if (nzchar(trait_env)) {
  ALL_JOBS |> filter(trait %in% trimws(strsplit(trait_env, ",")[[1]]))
} else ALL_JOBS
stopifnot(nrow(JOBS) > 0)
TAG <- if (nrow(JOBS) == nrow(ALL_JOBS)) "all" else paste(JOBS$trait, collapse = "-")

trees <- readRDS(file.path(PATHS$processed, "trees_posterior_100.rds"))[seq_len(N_TREES)]
DATA <- list(montgomerie = load_dataset("montgomerie"), stoddard = load_dataset("stoddard"))

# ---- Helpers (map and data as in E1_ou_models.R) ---------------------------------
map_tree <- function(tree, d, seed) {
  tr <- keep.tip(tree, d$birdtree_name)
  x <- flight_state(d)[tr$tip.label]
  set.seed(seed)
  sm <- make.simmap(tr, x, model = SIMMAP_Q, pi = SIMMAP_PI, nsim = 1, message = FALSE)
  list(sm = sm, x = x, root_age = max(node.depth.edgelength(tr)))
}

ou_data <- function(sm, x, y) {
  data.frame(species = sm$tip.label, regime = x[sm$tip.label],
             X = OFFSET + y[sm$tip.label])
}

std_trait <- function(d, trait) setNames(as.numeric(scale(d[[trait]])), d$birdtree_name)

fit_row <- function(sm, dat, model) {
  t0 <- Sys.time()
  f <- tryCatch(OUwie(sm, dat, model = model, simmap.tree = TRUE,
                      algorithm = "three.point", tip.fog = "estimate", quiet = TRUE),
                error = function(e) NULL)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (is.null(f)) return(tibble(model = model, ok = FALSE, secs = secs))
  sol <- f$solution
  getp <- function(par, reg) {
    if (!par %in% rownames(sol)) return(NA_real_)
    if (ncol(sol) == 1) sol[par, 1] else sol[par, reg]
  }
  th <- f$theta[, 1]
  th_fl <- unname(if (length(th) == 1) th else th[["flightless"]])
  th_vo <- unname(if (length(th) == 1) th else th[["volant"]])
  tibble(model = model, ok = TRUE, secs = secs,
         loglik = f$loglik, aicc = f$AICc, k = f$param.count,
         hessian_ok = isTRUE(all(f$eigval > 0)),
         tip_var = f$tip.fog.est,
         alpha_fl = getp("alpha", "flightless"), alpha_vo = getp("alpha", "volant"),
         sig2_fl = getp("sigma.sq", "flightless"), sig2_vo = getp("sigma.sq", "volant"),
         theta_fl = th_fl - OFFSET, theta_vo = th_vo - OFFSET)
}

# ---- Fits over posterior trees ------------------------------------------------------
cache <- file.path(EXT$cache, sprintf("E7_fits_trees%d_%s.rds", N_TREES, TAG))
if (!file.exists(cache)) {
  log_msg("E7: ", nrow(JOBS), " traits x ", N_TREES, " trees x ", length(MODELS),
          " models with tip error on ", N_CORES, " cores")
  t0 <- Sys.time()
  grid <- expand.grid(i = seq_len(N_TREES), ds = unique(JOBS$dataset), stringsAsFactors = FALSE)
  res <- mclapply(seq_len(nrow(grid)), function(g) {
    i <- grid$i[g]; ds <- grid$ds[g]; d <- DATA[[ds]]
    mp <- map_tree(trees[[i]], d, SEED + 3e6 + i)
    bind_rows(lapply(JOBS$trait[JOBS$dataset == ds], function(tr) {
      dat <- ou_data(mp$sm, mp$x, std_trait(d, tr))
      bind_rows(lapply(MODELS, function(m) fit_row(mp$sm, dat, m))) |>
        mutate(dataset = ds, trait = tr, tree = i, root_age = mp$root_age, .before = 1)
    }))
  }, mc.cores = N_CORES)
  errs <- Filter(function(z) inherits(z, "try-error"), res)
  if (length(errs)) stop("Worker failed: ", errs[[1]])
  fits <- bind_rows(res)
  attr(fits, "minutes") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(fits, cache)
}
fits <- readRDS(cache)
log_msg("E7 fits: ", nrow(fits), " rows (", sum(!fits$ok), " failed); computed in ",
        round(attr(fits, "minutes"), 1), " min; median ", round(median(fits$secs), 1),
        " s per fit")

fits <- fits |>
  group_by(dataset, trait, tree) |>
  mutate(daicc = aicc - min(aicc, na.rm = TRUE),
         w = exp(-daicc / 2) / sum(exp(-daicc / 2), na.rm = TRUE)) |>
  ungroup() |>
  mutate(theta_diff = theta_fl - theta_vo,
         sig2_ratio = sig2_fl / sig2_vo,
         alpha_ratio = alpha_fl / alpha_vo,
         half_life_vo = log(2) / alpha_vo,
         # optimum identifiable only if the volant half-life is shorter than the tree
         alpha_identifiable = !is.na(alpha_vo) & half_life_vo < root_age)

# ---- Comparison with E1 (same trees, same maps, no tip error) ------------------------
e1 <- readRDS(file.path(EXT$cache, "E1_fits_trees100.rds")) |>
  filter(tree <= N_TREES) |>
  semi_join(JOBS, by = c("dataset", "trait")) |>
  group_by(dataset, trait, tree) |>
  mutate(daicc = aicc - min(aicc, na.rm = TRUE),
         w = exp(-daicc / 2) / sum(exp(-daicc / 2), na.rm = TRUE)) |>
  ungroup() |>
  mutate(sig2_ratio = sig2_fl / sig2_vo)
fits <- fits |>
  left_join(e1 |> select(dataset, trait, tree, model, aicc_noerr = aicc,
                         loglik_noerr = loglik),
            by = c("dataset", "trait", "tree", "model")) |>
  mutate(daicc_vs_noerr = aicc - aicc_noerr)
ext_write_table(round_fit_table(fits), "E7_tip_error_fits")

q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))

# ---- Optimiser check: nested models must not fit worse than their sub-models --------
# Each pair is (sub-model, larger model); with tip error in both.
NEST <- list(c("BM1", "BMS"), c("BM1", "OU1"), c("OU1", "OUM"),
             c("OUM", "OUMV"), c("OUM", "OUMA"))
nest <- bind_rows(lapply(NEST, function(p) {
  fits |> filter(model %in% p) |>
    select(dataset, trait, tree, model, loglik) |>
    pivot_wider(names_from = model, values_from = loglik) |>
    transmute(dataset, trait, tree, pair = paste(p, collapse = "<"),
              shortfall = .data[[p[1]]] - .data[[p[2]]])
}))
# Would the best model change if every larger model were given at least its
# sub-model's log-likelihood? (AICc shifted by the log-likelihood change only,
# so OUwie's own penalty term is kept.)
repaired <- fits |> select(dataset, trait, tree, model, loglik, aicc) |> mutate(ll0 = loglik)
for (p in NEST) {
  sub <- repaired |> filter(model == p[1]) |> select(dataset, trait, tree, ll_sub = loglik)
  repaired <- repaired |> left_join(sub, by = c("dataset", "trait", "tree")) |>
    mutate(loglik = if_else(model == p[2] & ll_sub > loglik, ll_sub, loglik)) |>
    select(-ll_sub)
}
best_changed <- repaired |>
  mutate(aicc_rep = aicc - 2 * (loglik - ll0)) |>
  group_by(dataset, trait, tree) |>
  summarise(changed = model[which.min(aicc)] != model[which.min(aicc_rep)], .groups = "drop")
nest_summ <- nest |>
  group_by(dataset, trait) |>
  summarise(n_pairs = n(),
            n_nesting_violations = sum(shortfall > NEST_TOL, na.rm = TRUE),
            worst_shortfall = max(shortfall, na.rm = TRUE), .groups = "drop") |>
  left_join(best_changed |> group_by(dataset, trait) |>
              summarise(n_best_changed_if_repaired = sum(changed), .groups = "drop"),
            by = c("dataset", "trait"))
print(nest_summ)
print(nest |> filter(shortfall > NEST_TOL) |> count(dataset, trait, pair))

# Rate difference and OU pull, with tip error: per-tree AICc of BMS and OU1 relative to BM1
vs_bm1 <- fits |>
  filter(model %in% c("BM1", "BMS", "OU1")) |>
  select(dataset, trait, tree, model, aicc, loglik) |>
  pivot_wider(names_from = model, values_from = c(aicc, loglik)) |>
  group_by(dataset, trait) |>
  summarise(daicc_BMS_vs_BM1_median = median(aicc_BMS - aicc_BM1),
            daicc_BMS_vs_BM1_lo = q(aicc_BMS - aicc_BM1, 0.025),
            daicc_BMS_vs_BM1_hi = q(aicc_BMS - aicc_BM1, 0.975),
            share_BMS_better_by2 = mean(aicc_BMS - aicc_BM1 < -2),
            dloglik_OU1_vs_BM1_median = median(loglik_OU1 - loglik_BM1),
            dloglik_OU1_vs_BM1_max = max(loglik_OU1 - loglik_BM1), .groups = "drop")
print(vs_bm1, width = Inf)

# ---- Summaries ----------------------------------------------------------------------------
summ <- fits |>
  group_by(dataset, trait, model) |>
  summarise(n_trees = sum(ok), n_failed = sum(!ok),
            share_hessian_ok = mean(hessian_ok, na.rm = TRUE),
            weight_median = median(w, na.rm = TRUE),
            share_best = mean(daicc == 0, na.rm = TRUE),
            daicc_median = median(daicc, na.rm = TRUE),
            tip_var_median = median(tip_var, na.rm = TRUE),
            tip_var_lo = q(tip_var, 0.025), tip_var_hi = q(tip_var, 0.975),
            daicc_vs_noerr_median = median(daicc_vs_noerr, na.rm = TRUE),
            share_alpha_identifiable = mean(alpha_identifiable, na.rm = TRUE),
            half_life_vo_median = median(half_life_vo, na.rm = TRUE),
            sig2_ratio_median = median(sig2_ratio, na.rm = TRUE),
            sig2_ratio_lo = q(sig2_ratio, 0.025), sig2_ratio_hi = q(sig2_ratio, 0.975),
            alpha_ratio_median = median(alpha_ratio, na.rm = TRUE),
            n_theta = sum(alpha_identifiable & !is.na(theta_diff)),
            theta_diff_median = median(theta_diff[alpha_identifiable], na.rm = TRUE),
            theta_diff_lo = q(theta_diff[alpha_identifiable], 0.025),
            theta_diff_hi = q(theta_diff[alpha_identifiable], 0.975),
            .groups = "drop") |>
  mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(summ, "E7_tip_error_summary")
print(summ |> select(dataset, trait, model, weight_median, share_best, tip_var_median,
                     daicc_vs_noerr_median, share_alpha_identifiable, sig2_ratio_median,
                     sig2_ratio_lo, sig2_ratio_hi, theta_diff_median),
      n = Inf, width = Inf)

# Per trait: model preference and flight-rate estimates without vs with tip error
best_of <- function(df) df |> filter(daicc == 0) |> count(dataset, trait, model) |>
  group_by(dataset, trait) |> slice_max(n, n = 1, with_ties = FALSE) |>
  transmute(dataset, trait, best = model, best_share = n / N_TREES)
rate_models <- c("BMS", "OUMV")
flight_models <- c("BMS", "OUM", "OUMV", "OUMA")
side <- function(df, suffix) {
  per_tree <- df |> group_by(dataset, trait, tree) |>
    summarise(w_flight = sum(w[model %in% flight_models], na.rm = TRUE),
              aicc_best = min(aicc, na.rm = TRUE), .groups = "drop")
  out <- best_of(df) |>
    left_join(per_tree |> group_by(dataset, trait) |>
                summarise(w_flight_median = median(w_flight), .groups = "drop"),
              by = c("dataset", "trait")) |>
    left_join(df |> filter(model == "OUMV") |> group_by(dataset, trait) |>
                summarise(oumv_sig2_ratio = median(sig2_ratio, na.rm = TRUE),
                          oumv_sig2_ratio_lo = q(sig2_ratio, 0.025),
                          oumv_sig2_ratio_hi = q(sig2_ratio, 0.975), .groups = "drop"),
              by = c("dataset", "trait")) |>
    left_join(df |> filter(model == "BMS") |> group_by(dataset, trait) |>
                summarise(bms_sig2_ratio = median(sig2_ratio, na.rm = TRUE),
                          bms_sig2_ratio_lo = q(sig2_ratio, 0.025),
                          bms_sig2_ratio_hi = q(sig2_ratio, 0.975), .groups = "drop"),
              by = c("dataset", "trait"))
  list(table = rename_with(out, ~ paste0(.x, "_", suffix), -c(dataset, trait)),
       per_tree = per_tree)
}
s0 <- side(e1, "noerr")
s1 <- side(fits, "tiperr")
cmp <- s0$table |>
  left_join(s1$table, by = c("dataset", "trait")) |>
  left_join(s1$per_tree |>
              left_join(s0$per_tree, by = c("dataset", "trait", "tree"),
                        suffix = c("_tiperr", "_noerr")) |>
              group_by(dataset, trait) |>
              summarise(daicc_best_tiperr_vs_noerr = median(aicc_best_tiperr - aicc_best_noerr),
                        .groups = "drop"),
            by = c("dataset", "trait")) |>
  left_join(summ |> filter(model == "OU1") |>
              select(dataset, trait, tip_var_OU1 = tip_var_median), by = c("dataset", "trait")) |>
  left_join(vs_bm1, by = c("dataset", "trait")) |>
  left_join(nest_summ, by = c("dataset", "trait")) |>
  mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(cmp, "E7_tip_error_vs_E1")
print(cmp, width = Inf)

# ---- Figure: flightless / volant rate ratio, without vs with tip error ---------------------
fig_dat <- bind_rows(
  e1 |> filter(model %in% rate_models) |> mutate(fit = "Without tip error"),
  fits |> filter(model %in% rate_models) |> mutate(fit = "With tip error")) |>
  filter(!is.na(sig2_ratio)) |>
  group_by(trait, model, fit) |>
  summarise(med = median(sig2_ratio), lo = q(sig2_ratio, 0.025), hi = q(sig2_ratio, 0.975),
            .groups = "drop") |>
  mutate(trait = factor(TRAIT_LAB[trait], levels = rev(TRAIT_LAB)),
         fit = factor(fit, levels = c("Without tip error", "With tip error")))
p <- ggplot(fig_dat, aes(med, trait, colour = fit)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = "grey60", linetype = "dashed") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25, linewidth = 0.5,
                  position = position_dodge(width = 0.5)) +
  facet_wrap(~ model, nrow = 1) +
  scale_x_log10() +
  scale_colour_manual(values = c("Without tip error" = "#9A9A9A", "With tip error" = "#0072B2"),
                      name = NULL) +
  labs(x = expression(sigma^2 ~ "ratio, flightless / volant (median, 95% range across trees)"),
       y = NULL) +
  theme_pub() + theme(legend.position = "top")
ext_save_fig(p, "E7_tip_error_rates", width = 160, height = 75)
