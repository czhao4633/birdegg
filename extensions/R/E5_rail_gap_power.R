# E5_rail_gap_power.R
# Preliminary analysis for a rail-focused follow-up (Rallidae): which flightless
# rails lack egg-shape data, and how much would measuring them add to power?
#
# Part A: gap inventory
#   * Flightless rails = Rallidae in data/processed/flightless.rds (the extant
#     flightless species of Sayol et al. 2020, with the locomotion classes of
#     R/03: "terrestrial", or "review" where the class is uncertain).
#   * Origins = maximal all-flightless clades (R/00 flightless_clades), on the
#     first tree of the full BirdTree Hackett Stage 2 set, using all 57 extant
#     flightless species, as in R/13. The number of rail origins is also
#     counted on the first 100 Stage 2 trees.
#   * For each rail origin: its sister group on the full tree (volant species
#     only), and whether any of them already has egg data. If none has, one
#     volant reference species is proposed: the alphabetically first sister
#     species with genetic data (a BirdTree Stage 1 tip), else the first
#     sister species. This is a deterministic rule for the simulation, not a
#     sampling recommendation.
#   * Genetic placement: species absent from the Stage 1 tree were placed in
#     BirdTree by taxonomy alone, so their sister relationships are not
#     informed by sequence data.
#
# Part B: power under real tip positions
#   R/14 added extra flightless origins at random volant tips. Here the extra
#   species are the real unsampled flightless species (and their proposed
#   volant references), placed where they are on the tree. Scenarios:
#     now           current Montgomerie species
#     rails_terr    + unsampled rails classed terrestrial (+ references)
#     rails_all     + also rails classed "review", counted as terrestrial
#                     (upper bound)
#     all_extant    + every unsampled extant flightless species classed
#                     terrestrial or review, in any family (upper bound)
#     rails_only    rails only: sampled rails + everything in rails_all;
#                   flightless versus volant within Rallidae
#   Data are simulated on the residual scale: e ~ N(0, sigma2 * [lambda * C +
#   (1 - lambda) * diag(C)]) with sigma2 and lambda from model M1 (R/07
#   formula) refitted on the same tree, plus a terrestrial effect of 0 or of
#   -benchmark (the HWI-predicted reversion, output/tables/equivalence_tests.csv,
#   model M1_status). Each data set is refitted as y ~ status with Pagel's
#   lambda. Mass and egg size are not in the refit because they are unknown
#   for unmeasured species; on the residual scale they would only cost two
#   degrees of freedom.
#   Recorded, as in R/14:
#     power   = P(one-sided p < 0.05 for a negative effect | reversion)
#     exclude = P(one-sided 95 % upper bound of the shift < benchmark | no effect)
#     median_delta_min = median smallest reversion that could be excluded
#                        (SD units) when there is no effect
# Caveats: one tree (Stage 2 tree 1); many rails are placed by taxonomy only;
# rails_only assumes rails share the all-bird residual sigma2 and lambda;
# "review" rails may not be terrestrial.
# Seeds: SEED + 7e6 + 1e5 * trait + 1e4 * scenario + replicate.
# Outputs: extensions/output/tables/E5_rail_species.csv, E5_rail_origins.csv,
#          E5_rail_origin_counts.csv, E5_power_scenarios.csv, E5_power.csv;
#          extensions/output/figures/E5_rail_power.{pdf,png}

# Parallel workers each use one BLAS thread (re-exec with the variables set)
if (Sys.getenv("OPENBLAS_NUM_THREADS") != "1") {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  status <- system2(file.path(R.home("bin"), "Rscript"), script,
                    env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1"))
  quit(save = "no", status = status)
}

source(here::here("extensions", "R", "00_ext_setup.R"))
suppressPackageStartupMessages({
  library(ape)
  library(phylolm)
  library(dplyr)
  library(ggplot2)
  library(parallel)
})

N_REP   <- as.integer(Sys.getenv("EXT_N_REP", "1000"))  # replicates per scenario
N_POST  <- 100L
N_CORES <- max(1L, min(14L, parallel::detectCores() - 1L))

tre_file <- file.path(PATHS$raw, "birdtree", "HackettStage2_0001_1000", "AllBirdsHackett1.tre")
tree_lines <- readLines(tre_file, n = N_POST)
full <- read.tree(text = tree_lines[1])
stage1_file <- file.path(PATHS$raw, "birdtree", "HackettStage1_0001_1000", "HackettStage1Full_1.tre")
genetic_tips <- read.tree(text = readLines(stage1_file, n = 1))$tip.label
tax <- read.csv(file.path(PATHS$raw, "birdtree", "BLIOCPhyloMasterTax.csv"))
fam_of <- setNames(tax$BLFamilyLatin, tax$TipLabel)

fl <- readRDS(file.path(PATHS$processed, "flightless.rds"))
sayol <- readRDS(file.path(PATHS$processed, "sayol_birdtree.rds"))
d_m <- as.data.frame(load_dataset("montgomerie"))
d_s <- load_dataset("stoddard")
egg_spp <- union(d_m$birdtree_name, d_s$birdtree_name)
stopifnot(all(fl$birdtree_name %in% full$tip.label), all(d_m$birdtree_name %in% full$tip.label))

# ---- Part A: inventory ------------------------------------------------------------
rails_fl <- fl |> filter(family == "Rallidae")
rail_tips_all <- full$tip.label[fam_of[full$tip.label] %in% "Rallidae"]

sayol_info <- sayol |> filter(!is.na(birdtree_name)) |>
  group_by(birdtree_name) |>
  summarise(iucn = paste(sort(unique(status)), collapse = "/"),
            island_endemic = paste(sort(unique(IslandEndemic)), collapse = "/"), .groups = "drop")

clades <- flightless_clades(full, fl$birdtree_name)
origin_of <- unlist(lapply(seq_along(clades), function(i) setNames(rep(i, length(clades[[i]])), clades[[i]])))

sister_of <- function(tree, clade) {
  node <- if (length(clade) == 1) which(tree$tip.label == clade) else getMRCA(tree, clade)
  parent <- tree$edge[tree$edge[, 2] == node, 1]
  setdiff(extract.clade(tree, parent)$tip.label, clade)
}

rail_origin_ids <- sort(unique(origin_of[rails_fl$birdtree_name]))
origins <- bind_rows(lapply(rail_origin_ids, function(i) {
  cl <- clades[[i]]
  sis <- setdiff(sister_of(full, cl), fl$birdtree_name)
  sis_egg <- intersect(sis, egg_spp)
  sis_gen <- sort(intersect(sis, genetic_tips))
  ref <- if (length(sis_egg) > 0 || length(sis) == 0) NA_character_ else
    if (length(sis_gen) > 0) sis_gen[1] else sort(sis)[1]
  tibble(origin = i, n_species = length(cl), species = paste(sort(cl), collapse = "; "),
         locomotion = paste(sort(unique(fl$locomotion[fl$birdtree_name %in% cl])), collapse = "/"),
         has_egg_data = any(cl %in% egg_spp),
         n_sister_volant = length(sis), sister_with_egg_data = paste(sort(sis_egg), collapse = "; "),
         n_sister_genetic = length(sis_gen), proposed_reference = ref,
         sister_species = if (length(sis) <= 8) paste(sort(sis), collapse = "; ") else
           paste0(paste(sort(sis)[1:8], collapse = "; "), "; ... (", length(sis), " total)"))
}))

species <- rails_fl |>
  transmute(birdtree_name, sayol_names, locomotion, review_reason,
            genetic_data = birdtree_name %in% genetic_tips,
            in_montgomerie, in_stoddard, origin = unname(origin_of[birdtree_name])) |>
  left_join(sayol_info, by = "birdtree_name") |>
  arrange(origin, birdtree_name)
ext_write_table(species, "E5_rail_species")
ext_write_table(origins, "E5_rail_origins")

# Rail origins across posterior trees
rail_terr <- rails_fl$birdtree_name[rails_fl$locomotion == "terrestrial"]
counts <- bind_rows(lapply(seq_along(tree_lines), function(k) {
  tr <- if (k == 1) full else read.tree(text = tree_lines[k])
  cl <- flightless_clades(tr, fl$birdtree_name)
  is_rail <- sapply(cl, function(x) any(x %in% rails_fl$birdtree_name))
  is_terr <- sapply(cl, function(x) any(x %in% rail_terr))
  tibble(tree = k, rail_origins_all = sum(is_rail), rail_origins_terrestrial = sum(is_rail & is_terr))
}))
count_summ <- counts |>
  summarise(n_trees = n(),
            across(c(rail_origins_all, rail_origins_terrestrial),
                   list(min = min, median = median, max = max)))
ext_write_table(count_summ, "E5_rail_origin_counts")

rail_summary <- tibble(
  rallidae_species_in_birdtree = length(rail_tips_all),
  rallidae_with_genetic_data = sum(rail_tips_all %in% genetic_tips),
  rallidae_in_montgomerie = sum(d_m$birdtree_name %in% rail_tips_all),
  rallidae_in_stoddard = sum(d_s$birdtree_name %in% rail_tips_all),
  flightless_rails = nrow(rails_fl),
  flightless_rails_terrestrial = sum(rails_fl$locomotion == "terrestrial"),
  flightless_rails_with_egg_data = sum(rails_fl$birdtree_name %in% egg_spp),
  flightless_rails_with_genetic_data = sum(rails_fl$birdtree_name %in% genetic_tips),
  rail_origins_tree1 = nrow(origins))
print(as.data.frame(rail_summary))
print(origins |> select(origin, species, locomotion, has_egg_data, sister_with_egg_data, proposed_reference),
      width = Inf)
print(count_summ)

# ---- Part B: power -----------------------------------------------------------------------
bench <- read.csv(file.path(PATHS$tables, "equivalence_tests.csv")) |>
  filter(model == "M1_status") |> select(trait, benchmark_sd)

unsampled <- fl |> filter(!birdtree_name %in% d_m$birdtree_name,
                          locomotion %in% c("terrestrial", "review"))
# Volant references for every unsampled origin (any family), same rule as above
ref_for <- function(cl) {
  sis <- setdiff(sister_of(full, cl), fl$birdtree_name)
  if (length(sis) == 0 || any(sis %in% d_m$birdtree_name)) return(character(0))
  gen <- sort(intersect(sis, genetic_tips))
  if (length(gen) > 0) gen[1] else sort(sis)[1]
}
add_set <- function(fl_spp) {
  ids <- unique(origin_of[fl_spp])
  refs <- unique(unlist(lapply(ids, function(i) ref_for(clades[[i]]))))
  list(flightless = fl_spp, refs = refs)
}
rails_terr_new <- intersect(unsampled$birdtree_name[unsampled$locomotion == "terrestrial"], rails_fl$birdtree_name)
rails_all_new  <- intersect(unsampled$birdtree_name, rails_fl$birdtree_name)
all_new        <- unsampled$birdtree_name

base_status <- setNames(as.character(d_m$flight_status), d_m$birdtree_name)
make_scenario <- function(name, add, rails_only = FALSE) {
  st <- base_status
  st[add$refs] <- "volant"
  st[add$flightless] <- "terrestrial"
  if (rails_only) st <- st[names(st) %in% rail_tips_all]
  list(name = name, status = st)
}
SCEN <- list(
  make_scenario("now", list(flightless = character(0), refs = character(0))),
  make_scenario("rails_terr", add_set(rails_terr_new)),
  make_scenario("rails_all", add_set(rails_all_new)),
  make_scenario("all_extant", add_set(all_new)),
  make_scenario("rails_only", add_set(rails_all_new), rails_only = TRUE)
)
scen_info <- bind_rows(lapply(SCEN, function(s) {
  tr <- keep.tip(full, names(s$status))
  terr <- names(s$status)[s$status == "terrestrial"]
  tibble(scenario = s$name, n_species = length(s$status),
         n_terrestrial_species = length(terr),
         n_terrestrial_origins = length(flightless_clades(tr, terr)),
         n_new_species = sum(!names(s$status) %in% d_m$birdtree_name),
         new_species = paste(sort(setdiff(names(s$status), d_m$birdtree_name)), collapse = "; "))
}))
ext_write_table(scen_info, "E5_power_scenarios")
print(scen_info |> select(-new_species))

# Residual process per trait: M1 refitted on Stage 2 tree 1 (current data)
tr_now <- keep.tip(full, d_m$birdtree_name)
dd_now <- d_m; rownames(dd_now) <- dd_now$birdtree_name
gen <- lapply(setNames(MONT_TRAITS, MONT_TRAITS), function(t) {
  f <- phylolm(as.formula(paste(t, "~ flight_status + log_mass + log_egg_size")),
               data = dd_now, phy = tr_now, model = "lambda")
  list(sigma2 = f$sigma2, lambda = f$optpar,
       sd_vol = sd(d_m[[t]][d_m$flight_status == "volant"]),
       bench = bench$benchmark_sd[bench$trait == t])
})
print(sapply(gen, unlist))

prep <- lapply(SCEN, function(s) {
  tr <- keep.tip(full, names(s$status))
  st <- factor(s$status[tr$tip.label], levels = intersect(c("volant", "terrestrial", "diving"),
                                                           unique(s$status)))
  list(name = s$name, tree = tr, status = st, C = vcv(tr))
})
chols <- lapply(prep, function(p) lapply(gen, function(g)
  t(chol(g$sigma2 * (g$lambda * p$C + (1 - g$lambda) * diag(diag(p$C)))))))

one_rep <- function(ti, si, r) {
  trait <- MONT_TRAITS[ti]; g <- gen[[trait]]; p <- prep[[si]]
  set.seed(SEED + 7e6 + 1e5 * ti + 1e4 * si + r)
  e <- as.vector(chols[[si]][[trait]] %*% rnorm(length(p$status)))
  dd <- data.frame(status = p$status, row.names = p$tree$tip.label)
  out <- list()
  for (sc in c("no_effect", "reversion")) {
    eff <- if (sc == "reversion") -g$bench * g$sd_vol else 0
    dd$y <- eff * (p$status == "terrestrial") + e
    s <- summary(phylolm(y ~ status, data = dd, phy = p$tree, model = "lambda"))$coefficients
    est <- s["statusterrestrial", "Estimate"]; se <- s["statusterrestrial", "StdErr"]
    dfree <- nrow(dd) - nrow(s)
    out[[sc]] <- data.frame(trait = trait, scenario = p$name, rep = r, sim = sc,
                            std_est = est / g$sd_vol, p_one_sided_neg = pt(est / se, dfree),
                            delta_min = (qt(0.95, dfree) * se - est) / g$sd_vol)
  }
  do.call(rbind, out)
}

grid <- expand.grid(r = seq_len(N_REP), si = seq_along(prep), ti = seq_along(MONT_TRAITS))
cache <- file.path(EXT$cache, sprintf("E5_power_n%d.rds", N_REP))
if (!file.exists(cache)) {
  log_msg("E5: ", nrow(grid), " replicates x 2 on ", N_CORES, " cores")
  t0 <- Sys.time()
  res <- mclapply(seq_len(nrow(grid)), function(j)
    tryCatch(one_rep(grid$ti[j], grid$si[j], grid$r[j]), error = function(e) conditionMessage(e)),
    mc.cores = N_CORES)
  bad <- !vapply(res, is.data.frame, logical(1))
  if (any(bad)) stop(sum(bad), " replicates failed; first error: ", res[[which(bad)[1]]])
  sims <- bind_rows(res)
  log_msg("E5 done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  saveRDS(sims, cache)
}
sims <- readRDS(cache)
stopifnot(nrow(sims) == 2 * nrow(grid))

summ <- sims |>
  left_join(bench, by = "trait") |>
  group_by(trait, scenario) |>
  summarise(benchmark_sd = first(benchmark_sd),
            power = mean(p_one_sided_neg[sim == "reversion"] < 0.05),
            exclude = mean(delta_min[sim == "no_effect"] < first(benchmark_sd)),
            median_delta_min = median(delta_min[sim == "no_effect"]),
            n_rep = n() / 2, .groups = "drop") |>
  mutate(mc_se_power = sqrt(power * (1 - power) / n_rep),
         mc_se_exclude = sqrt(exclude * (1 - exclude) / n_rep)) |>
  left_join(scen_info |> select(scenario, n_species, n_terrestrial_origins, n_new_species),
            by = "scenario") |>
  mutate(scenario = factor(scenario, levels = sapply(SCEN, `[[`, "name"))) |>
  arrange(trait, scenario) |>
  mutate(across(where(is.double), ~ signif(.x, 3)))
ext_write_table(summ, "E5_power")
print(as.data.frame(summ))

# ---- Figure --------------------------------------------------------------------------------
lab <- scen_info |>
  mutate(label = paste0(c("Now", "+ terrestrial rails", "+ all flightless rails",
                          "+ all extant flightless", "Rails only (all rails)"),
                        "\n(", n_terrestrial_origins, " origins, +", n_new_species, " species)"))
pd <- summ |>
  mutate(scenario = factor(as.character(scenario), levels = lab$scenario, labels = lab$label),
         trait = factor(TRAIT_LAB[as.character(trait)], levels = TRAIT_LAB[MONT_TRAITS])) |>
  tidyr::pivot_longer(c(power, exclude), names_to = "measure", values_to = "value") |>
  mutate(measure = factor(measure, levels = c("power", "exclude"),
                          labels = c("Power to detect HWI-sized reversion",
                                     "Probability of excluding it if absent")))
TRAIT_COL <- c(Elongation = "#E69F00", Pointedness = "#009E73", `Polar asymmetry` = "#CC79A7")
fig <- ggplot(pd, aes(x = value, y = scenario, colour = trait)) +
  geom_vline(xintercept = 0.8, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_point(size = 1.8, position = position_dodge(width = 0.5)) +
  facet_wrap(~ measure, nrow = 1) +
  scale_colour_manual(values = TRAIT_COL, name = NULL) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL) +
  theme_pub() + theme(legend.position = "bottom")
ext_save_fig(fig, "E5_rail_power", width = 180, height = 85)
