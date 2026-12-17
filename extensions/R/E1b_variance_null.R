# E1b_variance_null.R
# Analysis 1c: are egg shapes of flightless species less variable, or less
# often extreme, than expected?
#
# Null model: the trait is fitted on volant species only (MCC tree pruned to
# volant species), as BM or OU (phylolm OUfixedRoot, several alpha starts);
# the better model by AIC is the "flighted-only model". Data are then
# simulated under it on the full MCC tree, so flightless species inherit the
# same process and the same phylogenetic clustering they really have.
# Statistics, computed on the observed and on every simulated data set:
#   var_flightless : variance of the flightless species' values, in units of
#                    the volant variance of the same data set
#   extreme_share  : share of flightless species outside the central 90 % of
#                    volant species of the same data set
# Low observed values relative to the null = constraint after flight loss.
# Reported: observed value, null median and 90 % range, and the one-sided
# share of null data sets at or below the observed value. Separately for all
# flightless, terrestrial and diving species. Traits standardised as in E1.
# Caveat: flightless species are clustered in few clades (penguins, ratites),
# so the effective sample is the number of origins, not species.
# Seed: SEED + 6e6 + 1e4 * trait index. Outputs:
#   extensions/output/tables/E1b_volant_models.csv, E1b_variance_null.csv

source(here::here("extensions", "R", "00_ext_setup.R"))
suppressPackageStartupMessages({
  library(ape)
  library(phylolm)
  library(dplyr)
})

N_SIM <- 2000L
mcc <- readRDS(file.path(PATHS$processed, "tree_mcc.rds"))
DATA <- list(montgomerie = list(d = load_dataset("montgomerie"), traits = MONT_TRAITS),
             stoddard = list(d = load_dataset("stoddard"), traits = STOD_TRAITS))

stats_fn <- function(y, status) {
  v <- y[status == "volant"]; q <- quantile(v, c(0.05, 0.95))
  out <- list()
  for (grp in c("all flightless", "terrestrial", "diving")) {
    f <- if (grp == "all flightless") y[status != "volant"] else y[status == grp]
    out[[grp]] <- c(var_flightless = var(f) / var(v),
                    extreme_share = mean(f < q[1] | f > q[2]), n = length(f))
  }
  out
}

volant_models <- list(); res <- list(); j <- 0
for (ds in names(DATA)) {
  d <- DATA[[ds]]$d |> as.data.frame(); rownames(d) <- d$birdtree_name
  tr_all <- keep.tip(mcc, d$birdtree_name)
  d <- d[tr_all$tip.label, ]
  status <- as.character(d$flight_status)
  vol <- d[status == "volant", ]
  tr_vol <- keep.tip(tr_all, vol$birdtree_name)
  for (t in DATA[[ds]]$traits) {
    j <- j + 1
    y <- as.numeric(scale(d[[t]])); names(y) <- d$birdtree_name
    dv <- data.frame(y = y[vol$birdtree_name], row.names = vol$birdtree_name)
    f_bm <- phylolm(y ~ 1, data = dv, phy = tr_vol, model = "BM")
    ous <- lapply(c(0.005, 0.02, 0.05, 0.2, 1), function(a0) suppressWarnings(
      phylolm(y ~ 1, data = dv, phy = tr_vol, model = "OUfixedRoot",
              starting.value = list(alpha = a0), upper.bound = 50)))
    f_ou <- ous[[which.max(sapply(ous, `[[`, "logLik"))]]
    use_ou <- AIC(f_ou) < AIC(f_bm)
    best <- if (use_ou) f_ou else f_bm
    volant_models[[j]] <- tibble(dataset = ds, trait = t, aic_bm = AIC(f_bm), aic_ou = AIC(f_ou),
                                 chosen = if (use_ou) "OU" else "BM",
                                 alpha = if (use_ou) f_ou$optpar else NA_real_,
                                 sigma2 = best$sigma2, root = unname(coef(best)[1]))
    set.seed(SEED + 6e6 + 1e4 * j)
    sims <- if (use_ou) {
      rTrait(N_SIM, tr_all, model = "OU",
             parameters = list(ancestral.state = coef(f_ou)[[1]], alpha = f_ou$optpar,
                               sigma2 = f_ou$sigma2, optimal.value = coef(f_ou)[[1]]))
    } else {
      rTrait(N_SIM, tr_all, model = "BM",
             parameters = list(ancestral.state = coef(f_bm)[[1]], sigma2 = f_bm$sigma2))
    }
    obs <- stats_fn(y[tr_all$tip.label], status)
    nul <- lapply(seq_len(ncol(sims)), function(k) stats_fn(sims[tr_all$tip.label, k], status))
    for (grp in names(obs)) {
      for (st in c("var_flightless", "extreme_share")) {
        nv <- sapply(nul, function(z) z[[grp]][[st]])
        res[[length(res) + 1]] <- tibble(
          dataset = ds, trait = t, group = grp, n_species = obs[[grp]][["n"]], statistic = st,
          observed = obs[[grp]][[st]], null_median = median(nv),
          null_lo90 = quantile(nv, 0.05), null_hi90 = quantile(nv, 0.95),
          share_null_le_obs = mean(nv <= obs[[grp]][[st]]),
          share_null_ge_obs = mean(nv >= obs[[grp]][[st]]))
      }
    }
  }
}
ext_write_table(bind_rows(volant_models) |> mutate(across(where(is.double), ~ signif(.x, 4))),
                "E1b_volant_models")
out <- bind_rows(res) |> mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(out, "E1b_variance_null")
print(bind_rows(volant_models))
print(out, n = Inf, width = Inf)
