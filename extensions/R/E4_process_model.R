# E4_process_model.R
# Analysis 4: a simple process model of relaxed selection after flight loss.
#
# Each trait is standardised by the SD of volant species (the unit of the
# observed differences), and an Ornstein-Uhlenbeck model (alpha, sigma^2,
# theta) is fitted to volant species only (phylolm, OUfixedRoot, MCC tree
# pruned to volant species). A flightless lineage and its volant sister group
# then split T Myr ago (stem age) from an ancestor drawn from the stationary
# distribution; flight is lost s Myr ago (0 < s <= T). The sister lineage and
# the flightless lineage before the loss evolve under the volant OU. After
# the loss the flightless lineage follows one of:
#   S0 unchanged : same OU (no effect of flight loss)
#   S1 released  : Brownian motion with the same sigma^2 (selection removed)
#   S2 shifted   : same OU, optimum moved by -benchmark (the HWI-predicted
#                  reversion of the main analysis, 0.17 / 0.38 / 0.36 SD)
#   S3 large shift : same OU, optimum moved by -0.75 SD (about the largest
#                  shift the main equivalence tests could not exclude)
# All scenarios are Gaussian, so the predicted difference D = flightless -
# sister has a closed-form mean and variance for given (T, s):
#   a = exp(-alpha * s); b = exp(-alpha * (T - s)); v = sigma^2 / (2 alpha)
#   S0, S2, S3: mean = -delta * (1 - a),  var = 2 v (1 - exp(-2 alpha T))
#   S1:         mean = 0,  var = v (1 - exp(-2 alpha T)) +
#               [v (1 - b^2) + sigma^2 s] + cross terms from the shared ancestor
# (derived in the helper below by tracking the coefficient of the ancestral
# value and the independent variance of each lineage). The time of loss s is
# not known; for each observed lineage it is integrated uniformly over the
# bracket of analysis 2 (crown age to stem age, with T = stem age).
# Outputs per lineage: the predictive mean and 90 % range of D, the percentile
# of the observed D, and the predictive log-density under each scenario.
# Caveats: the observed differences are between clade means, not single
# lineages, so the predictive spread is wider than for a mean of several
# species (comparisons are conservative); the model ignores body mass and
# egg size; 6 lineages cannot separate the scenarios statistically.
# Deterministic (numerical integration, no random numbers).
# Inputs: extensions/output/tables/E2_lineage_differences.csv (run E2 first).
# Outputs: extensions/output/tables/E4_volant_ou.csv, E4_predictions.csv,
#          E4_curves.csv; extensions/output/figures/E4_process_model.{pdf,png}

source(here::here("extensions", "R", "00_ext_setup.R"))
suppressPackageStartupMessages({
  library(ape)
  library(phylolm)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

mcc  <- readRDS(file.path(PATHS$processed, "tree_mcc.rds"))
mont <- load_dataset("montgomerie")
lin  <- read.csv(file.path(EXT$tables, "E2_lineage_differences.csv"))
bench <- read.csv(file.path(PATHS$tables, "equivalence_tests.csv")) |>
  filter(model == "M1_status") |> select(trait, benchmark_sd)
LARGE_SHIFT <- 0.75

# ---- Volant OU fit ---------------------------------------------------------------------
vol <- mont |> filter(flight_status == "volant") |> as.data.frame()
rownames(vol) <- vol$birdtree_name
tr_vol <- keep.tip(mcc, vol$birdtree_name)
ou <- bind_rows(lapply(MONT_TRAITS, function(t) {
  y <- (vol[[t]] - mean(vol[[t]])) / sd(vol[[t]])
  dd <- data.frame(y = y, row.names = vol$birdtree_name)
  # The alpha optimiser has local optima (with the default bounds polar
  # asymmetry stops at a poor one), so several starts are tried and the best
  # likelihood kept.
  fits <- lapply(c(0.005, 0.02, 0.05, 0.2, 1), function(a0) suppressWarnings(
    phylolm(y ~ 1, data = dd, phy = tr_vol, model = "OUfixedRoot",
            starting.value = list(alpha = a0), upper.bound = 50)))
  f_ou <- fits[[which.max(sapply(fits, `[[`, "logLik"))]]
  f_lam <- phylolm(y ~ 1, data = dd, phy = tr_vol, model = "lambda")
  f_bm <- phylolm(y ~ 1, data = dd, phy = tr_vol, model = "BM")
  tibble(trait = t, alpha = f_ou$optpar, sigma2 = f_ou$sigma2,
         theta = unname(coef(f_ou)[1]),
         half_life_myr = log(2) / f_ou$optpar,
         stationary_sd = sqrt(f_ou$sigma2 / (2 * f_ou$optpar)),
         loglik_ou_starts = paste(round(sapply(fits, `[[`, "logLik"), 1), collapse = "/"),
         aic_ou = AIC(f_ou), aic_bm = AIC(f_bm), aic_lambda = AIC(f_lam),
         lambda = f_lam$optpar, n_volant = nrow(dd))
}))
ext_write_table(ou |> mutate(across(where(is.double), ~ signif(.x, 4))), "E4_volant_ou")
print(ou)

# ---- Predicted difference D for given T and s ----------------------------------------------
# Write X_sis = c_s * A + e_s, X_fl = c_f * A + m_f + e_f, A ~ N(theta, v): the
# common ancestor enters both, so var(D) = (c_f - c_s)^2 v + var(e_f) + var(e_s).
pred_D <- function(T, s, alpha, sigma2, scenario, delta) {
  v <- sigma2 / (2 * alpha)
  # sister: OU for T
  c_s <- exp(-alpha * T); var_s <- v * (1 - exp(-2 * alpha * T))
  # flightless before loss: OU for T - s
  c_y <- exp(-alpha * (T - s)); var_y <- v * (1 - exp(-2 * alpha * (T - s)))
  if (scenario == "S1") {                     # BM after loss: no pull
    c_f <- c_y; var_f <- var_y + sigma2 * s; mean_shift <- 0
  } else {                                    # OU after loss, optimum shifted by -delta
    a <- exp(-alpha * s)
    c_f <- c_y * a; var_f <- var_y * a^2 + v * (1 - a^2); mean_shift <- -delta * (1 - a)
  }
  # theta terms: the sister mean is theta; the flightless mean is theta + shift
  list(mean = mean_shift, var = (c_f - c_s)^2 * v + var_f + var_s)
}

SCEN <- c(S0 = "Unchanged OU", S1 = "Released (BM)", S2 = "Shift = HWI benchmark",
          S3 = "Shift = 0.75 SD")
scen_delta <- function(sc, trait) switch(sc, S0 = 0, S1 = 0,
                                         S2 = bench$benchmark_sd[bench$trait == trait],
                                         S3 = LARGE_SHIFT)

# Predictive density of D for a lineage: mixture over s ~ U(crown, stem)
mix <- function(Tst, crown, p, sc, trait, grid_n = 200) {
  s_grid <- if (Tst - crown < 1e-6) Tst else seq(max(crown, 1e-3), Tst, length.out = grid_n)
  comps <- lapply(s_grid, function(s) pred_D(Tst, s, p$alpha, p$sigma2, sc, scen_delta(sc, trait)))
  list(m = sapply(comps, `[[`, "mean"), sd = sqrt(sapply(comps, `[[`, "var")))
}
qmix <- function(pr, mx) {
  uniroot(function(x) mean(pnorm(x, mx$m, mx$sd)) - pr, c(-20, 20))$root
}

preds <- bind_rows(lapply(seq_len(nrow(lin)), function(i) {
  l <- lin[i, ]; p <- ou[ou$trait == l$trait, ]
  bind_rows(lapply(names(SCEN), function(sc) {
    mx <- mix(l$stem_median, l$crown_median, p, sc, l$trait)
    tibble(origin_id = l$origin_id, locomotion = l$locomotion, trait = l$trait,
           stem_myr = l$stem_median, crown_myr = l$crown_median, obs_diff = l$diff_std,
           scenario = sc, scenario_label = SCEN[[sc]],
           pred_mean = mean(mx$m), pred_lo90 = qmix(0.05, mx), pred_hi90 = qmix(0.95, mx),
           obs_percentile = mean(pnorm(l$diff_std, mx$m, mx$sd)),
           log_density = log(mean(dnorm(l$diff_std, mx$m, mx$sd))))
  }))
}))
ext_write_table(preds |> mutate(across(where(is.double), ~ signif(.x, 4))), "E4_predictions")

# Support summed over lineages, by trait and locomotion group
support <- preds |>
  mutate(group = if_else(locomotion == "terrestrial", "terrestrial (4)", "diving (2)")) |>
  bind_rows(preds |> mutate(group = "all (6)")) |>
  group_by(trait, group, scenario, scenario_label) |>
  summarise(sum_log_density = sum(log_density), .groups = "drop") |>
  group_by(trait, group) |>
  mutate(delta_vs_S0 = sum_log_density - sum_log_density[scenario == "S0"]) |>
  ungroup() |> mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(support, "E4_support")
print(support |> filter(group != "diving (2)"), n = Inf)

# ---- Curves for the figure: loss at the split (s = T) -------------------------------------
curves <- bind_rows(lapply(MONT_TRAITS, function(t) {
  p <- ou[ou$trait == t, ]
  bind_rows(lapply(names(SCEN), function(sc) {
    bind_rows(lapply(seq(0.5, 110, by = 0.5), function(s) {
      pr <- pred_D(s, s, p$alpha, p$sigma2, sc, scen_delta(sc, t))
      tibble(trait = t, scenario = sc, scenario_label = SCEN[[sc]], s = s, mean = pr$mean,
             lo90 = pr$mean - qnorm(0.95) * sqrt(pr$var), hi90 = pr$mean + qnorm(0.95) * sqrt(pr$var))
    }))
  }))
}))
ext_write_table(curves |> mutate(across(where(is.double), ~ signif(.x, 4))), "E4_curves")

SC_COL <- c(S0 = "#9A9A9A", S1 = "#009E73", S2 = "#E69F00", S3 = "#CC79A7")
cv <- curves |> mutate(trait = factor(TRAIT_LAB[trait], levels = TRAIT_LAB[MONT_TRAITS]),
                       scenario_label = factor(scenario_label, levels = SCEN))
ob <- lin |> mutate(trait = factor(TRAIT_LAB[trait], levels = TRAIT_LAB[MONT_TRAITS]),
                    lineage = ORIGIN_SHORT[origin_id])
fig <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(data = cv |> filter(scenario %in% c("S0", "S1")),
              aes(x = s, ymin = lo90, ymax = hi90, fill = scenario_label), alpha = 0.18) +
  geom_line(data = cv, aes(x = s, y = mean, colour = scenario_label), linewidth = 0.6) +
  geom_line(data = cv |> filter(scenario == "S1"), aes(x = s, y = lo90), colour = SC_COL[["S1"]],
            linewidth = 0.3, linetype = "dashed") +
  geom_line(data = cv |> filter(scenario == "S1"), aes(x = s, y = hi90), colour = SC_COL[["S1"]],
            linewidth = 0.3, linetype = "dashed") +
  geom_segment(data = ob, aes(x = crown_median, xend = stem_median, y = diff_std, yend = diff_std),
               colour = "black", linewidth = 0.8) +
  geom_point(data = ob, aes(x = (crown_median + stem_median) / 2, y = diff_std, shape = locomotion),
             size = 1.8) +
  ggrepel::geom_text_repel(data = ob, aes(x = (crown_median + stem_median) / 2, y = diff_std,
                                          label = lineage), size = 2, colour = "grey30",
                           min.segment.length = Inf, box.padding = 0.25, seed = 1) +
  facet_wrap(~ trait, nrow = 1) +
  scale_colour_manual(values = setNames(SC_COL, SCEN), name = NULL) +
  scale_fill_manual(values = setNames(SC_COL, SCEN), guide = "none") +
  scale_shape_manual(values = c(terrestrial = 16, diving = 1), name = NULL) +
  scale_x_continuous(limits = c(-12, 110), breaks = c(0, 30, 60, 90)) +
  labs(x = "Time since flight loss (Myr); predictions assume loss at the split",
       y = "Flightless minus flying relative (SD of volant species)") +
  theme_pub() + theme(legend.position = "bottom", legend.box = "vertical")
ext_save_fig(fig, "E4_process_model", width = 180, height = 95)
