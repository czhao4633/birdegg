# E3_insularity.R
# Analysis 3: is "flightless" confounded with "island"?
#
# Insularity source: Sayol, Steinbauer, Blackburn, Antonelli & Faurby (2020)
# Anthropogenic extinctions conceal widespread evolution of flightlessness in
# birds. Science Advances 6(49): eabb6095. doi:10.1126/sciadv.abb6095.
# Data file S2 codes every extant species as IslandEndemic = Yes / No. It is
# the same file the main analysis already uses for flight status
# (data/raw/sayol2020/abb6095_data_file_s2.xlsx, matched to BirdTree names in
# R/02; data/processed/sayol_birdtree.rds). No values are added or edited
# here. Where several Sayol species map to one BirdTree name with different
# codes, the species is left uncoded (NA) and dropped from these models.
# NOTE: the paper's exact definition of "island endemic" (which landmasses
# count as islands) has not been checked against its Methods text.
#
# Models (phylolm, Pagel's lambda; same response, covariates and tree as the
# main model M1 in R/07):
#   M1        trait ~ flight_status + log_mass + log_egg_size   (refit on the
#             species with an island code, for a like-for-like comparison)
#   M1_island trait ~ flight_status + island + log_mass + log_egg_size
#   V_island  volant species only: trait ~ island + log_mass + log_egg_size
#             (control contrast: flighted island vs flighted mainland species)
# Estimates are standardised by the SD of volant species, as in the main
# analysis, and given with 95 % confidence intervals (t distribution).
# Robustness: all models refitted on the 100 posterior trees.
# Deterministic (no random numbers).
# Outputs: extensions/output/tables/E3_island_coding.csv, E3_island_crosstab.csv,
#          E3_island_pgls.csv, E3_island_pgls_posterior.csv;
#          extensions/output/figures/E3_island_effects.{pdf,png}

source(here::here("extensions", "R", "00_ext_setup.R"))
suppressPackageStartupMessages({
  library(ape)
  library(phylolm)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

mcc  <- readRDS(file.path(PATHS$processed, "tree_mcc.rds"))
post <- readRDS(file.path(PATHS$processed, "trees_posterior_100.rds"))
sayol <- readRDS(file.path(PATHS$processed, "sayol_birdtree.rds"))

# ---- Island code per BirdTree name -------------------------------------------------
island_code <- sayol |>
  filter(!is.na(birdtree_name)) |>
  group_by(birdtree_name) |>
  summarise(n_sayol = n(), codes = paste(sort(unique(IslandEndemic)), collapse = "/"),
            .groups = "drop") |>
  mutate(island = case_when(codes == "Yes" ~ TRUE, codes == "No" ~ FALSE, TRUE ~ NA))

DATA <- list(
  montgomerie = list(d = load_dataset("montgomerie"), traits = MONT_TRAITS),
  stoddard    = list(d = load_dataset("stoddard"), traits = STOD_TRAITS)
)
for (ds in names(DATA)) {
  DATA[[ds]]$d <- DATA[[ds]]$d |>
    left_join(island_code |> select(birdtree_name, island, island_codes = codes), by = "birdtree_name")
}

coding <- bind_rows(lapply(names(DATA), function(ds) {
  d <- DATA[[ds]]$d
  tibble(dataset = ds, n_species = nrow(d),
         n_island = sum(d$island %in% TRUE), n_mainland = sum(d$island %in% FALSE),
         n_uncoded = sum(is.na(d$island)),
         uncoded_species = paste(d$birdtree_name[is.na(d$island)], collapse = "; "))
}))
ext_write_table(coding, "E3_island_coding")
print(coding |> select(-uncoded_species))

crosstab <- bind_rows(lapply(names(DATA), function(ds) {
  DATA[[ds]]$d |> filter(!is.na(island)) |>
    count(flight_status, island) |>
    group_by(flight_status) |>
    mutate(share = n / sum(n)) |> ungroup() |>
    mutate(dataset = ds, .before = 1)
})) |> mutate(share = signif(share, 3))
flightless_island <- bind_rows(lapply(names(DATA), function(ds) {
  DATA[[ds]]$d |> filter(flightless) |>
    transmute(dataset = ds, birdtree_name, flight_status, island)
}))
ext_write_table(crosstab, "E3_island_crosstab")
ext_write_table(flightless_island, "E3_flightless_island_codes")
print(crosstab)

# ---- Models ---------------------------------------------------------------------------
FORMULAS <- list(
  M1        = "~ flight_status + log_mass + log_egg_size",
  M1_island = "~ flight_status + island + log_mass + log_egg_size",
  V_island  = "~ island + log_mass + log_egg_size"
)

fit_one <- function(d, tree, trait, model) {
  dd <- d |> filter(!is.na(island))
  if (model == "V_island") dd <- dd |> filter(flight_status == "volant")
  dd <- dd |> mutate(flight_status = droplevels(flight_status)) |> as.data.frame()
  rownames(dd) <- dd$birdtree_name
  tr <- keep.tip(tree, dd$birdtree_name)
  fit <- phylolm(as.formula(paste(trait, FORMULAS[[model]])), data = dd, phy = tr,
                 model = "lambda")
  s <- summary(fit)$coefficients
  sdv <- sd(d[[trait]][d$flight_status == "volant"])
  dfree <- nrow(dd) - nrow(s)
  tibble(term = rownames(s), estimate = s[, "Estimate"], se = s[, "StdErr"],
         p = s[, "p.value"], n = nrow(dd), lambda = fit$optpar, aic = AIC(fit)) |>
    filter(term %in% c("flight_statusterrestrial", "flight_statusdiving", "islandTRUE")) |>
    mutate(std_estimate = estimate / sdv,
           std_lo95 = (estimate - qt(0.975, dfree) * se) / sdv,
           std_hi95 = (estimate + qt(0.975, dfree) * se) / sdv)
}

grid <- bind_rows(lapply(names(DATA), function(ds) {
  expand.grid(dataset = ds, trait = DATA[[ds]]$traits, model = names(FORMULAS),
              stringsAsFactors = FALSE)
}))

main <- bind_rows(lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  fit_one(DATA[[g$dataset]]$d, mcc, g$trait, g$model) |>
    mutate(dataset = g$dataset, trait = g$trait, model = g$model, .before = 1)
}))
ext_write_table(main |> mutate(across(where(is.double), ~ signif(.x, 4))), "E3_island_pgls")
print(main |> select(dataset, trait, model, term, std_estimate, std_lo95, std_hi95, p, n),
      n = Inf, width = Inf)

cache <- file.path(EXT$cache, "E3_posterior.rds")
if (!file.exists(cache)) {
  log_msg("E3: refitting on ", length(post), " posterior trees")
  pst <- bind_rows(lapply(seq_along(post), function(k) {
    bind_rows(lapply(seq_len(nrow(grid)), function(i) {
      g <- grid[i, ]
      fit_one(DATA[[g$dataset]]$d, post[[k]], g$trait, g$model) |>
        mutate(dataset = g$dataset, trait = g$trait, model = g$model, tree = k, .before = 1)
    }))
  }))
  saveRDS(pst, cache)
}
pst <- readRDS(cache)
pst_summ <- pst |>
  group_by(dataset, trait, model, term) |>
  summarise(n_trees = n(),
            std_median = median(std_estimate),
            std_min = min(std_estimate), std_max = max(std_estimate),
            lo95_min = min(std_lo95), hi95_max = max(std_hi95),
            share_p05 = mean(p < 0.05), .groups = "drop") |>
  mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(pst_summ, "E3_island_pgls_posterior")

# ---- Figure: flight-status effect with and without island, and island effects ----------
plot_d <- main |>
  mutate(effect = case_when(term == "flight_statusterrestrial" ~ "Terrestrial vs volant",
                            term == "flight_statusdiving" ~ "Diving vs volant",
                            model == "M1_island" ~ "Island vs mainland (all species)",
                            TRUE ~ "Island vs mainland (volant only)"),
         effect = factor(effect, levels = rev(c("Terrestrial vs volant", "Diving vs volant",
                                                "Island vs mainland (all species)",
                                                "Island vs mainland (volant only)"))),
         adjusted = if_else(model == "M1", "without island term", "with island term"),
         trait = factor(TRAIT_LAB[trait], levels = TRAIT_LAB))
fig <- ggplot(plot_d, aes(x = std_estimate, y = effect, colour = adjusted)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = std_lo95, xmax = std_hi95),
                  position = position_dodge(width = 0.5), size = 0.2, linewidth = 0.4) +
  facet_wrap(~ trait, nrow = 1) +
  scale_colour_manual(values = c("without island term" = "#9A9A9A", "with island term" = "#000000"),
                      name = NULL) +
  labs(x = "Effect (SD of volant species), 95 % CI", y = NULL) +
  theme_pub() + theme(legend.position = "bottom")
ext_save_fig(fig, "E3_island_effects", width = 180, height = 70)
