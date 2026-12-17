# E2_time_since_loss.R
# Analysis 2: does the egg-shape difference of a flightless lineage from its
# flying relatives scale with the time since flight loss?
#
# Time since flight loss is not known; it is bracketed by
#   upper bound = stem age of the flightless clade (loss cannot be older than
#                 the split from the volant sister group), and
#   lower bound = crown age of the flightless clade (all its extant members
#                 are flightless, so a single loss must predate their MRCA;
#                 0 for single-species lineages).
# Both are taken from the 100 BirdTree posterior trees (median and 95 %
# range). Crown ages use the flightless members present in the trees, so
# they are conservative (unsampled members could only make them older).
# Two lineages are placed in BirdTree by taxonomy only; for them the main
# analysis uses literature divergence times (Saitta et al. 2025), which are
# used here as the upper bound, with 0 as the lower bound.
#
# Egg-shape differences are those of the main analysis (Montgomerie data,
# output/tables/paired_differences.csv; flightless mean minus sister-group
# mean, in SD of volant species). Two kinds of uncertainty are shown:
#   * within-lineage sampling: species are resampled with replacement within
#     the flightless lineage and within its sister group (N_BOOT times;
#     only possible where a side has more than one species);
#   * the age-matched volant null of the main analysis: the central 90 %
#     range of differences between volant sister clades of similar age
#     (output/tables/paired_null_percentiles.csv, null_abs_q90).
# With 6 lineages this is descriptive: no significance test is made.
#
# Seed: SEED + 5e6. Outputs: extensions/output/tables/E2_time_brackets.csv,
# E2_lineage_differences.csv; extensions/output/figures/E2_time_since_loss.{pdf,png}

source(here::here("extensions", "R", "00_ext_setup.R"))
suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

N_BOOT <- 2000L
post  <- readRDS(file.path(PATHS$processed, "trees_posterior_100.rds"))
pairs <- readRDS(file.path(PATHS$processed, "sister_pairs.rds")) |>
  filter(dataset == "montgomerie", include_paired_test)
fl_all <- readRDS(file.path(PATHS$processed, "flightless.rds")) |>
  filter(locomotion %in% c("terrestrial", "diving"))
mont <- load_dataset("montgomerie")
diffs <- read.csv(file.path(PATHS$tables, "paired_differences.csv"))
nullq <- read.csv(file.path(PATHS$tables, "paired_null_percentiles.csv"))

node_age <- function(tree, node) {        # as in R/05
  depth <- node.depth.edgelength(tree)
  max(depth[seq_len(Ntip(tree))]) - depth[node]
}

# ---- Time brackets ---------------------------------------------------------------
split_taxa <- function(s) trimws(strsplit(s, ",")[[1]])
brackets <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
  p <- pairs[i, ]
  taxa <- split_taxa(p$flightless_taxa)
  if (p$pair_basis == "BirdTree MCC") {
    ages <- t(sapply(post, function(tree) {
      fl_tips <- intersect(fl_all$birdtree_name, tree$tip.label)
      cl <- Filter(function(cl) taxa[1] %in% cl, flightless_clades(tree, fl_tips))[[1]]
      node <- if (length(cl) == 1) which(tree$tip.label == cl) else getMRCA(tree, cl)
      parent <- tree$edge[tree$edge[, 2] == node, 1]
      c(stem = node_age(tree, parent),
        crown = if (length(cl) > 1) node_age(tree, node) else 0,
        n_members = length(cl))
    }))
    tibble(origin_id = p$origin_id, locomotion = p$locomotion,
           bracket_source = "BirdTree posterior (100 trees)",
           n_flightless_in_tree = median(ages[, "n_members"]),
           stem_median = median(ages[, "stem"]),
           stem_lo95 = quantile(ages[, "stem"], 0.025), stem_hi95 = quantile(ages[, "stem"], 0.975),
           crown_median = median(ages[, "crown"]),
           crown_lo95 = quantile(ages[, "crown"], 0.025), crown_hi95 = quantile(ages[, "crown"], 0.975))
  } else {
    tibble(origin_id = p$origin_id, locomotion = p$locomotion,
           bracket_source = p$divergence_source, n_flightless_in_tree = 1,
           stem_median = p$divergence_myr, stem_lo95 = NA_real_, stem_hi95 = NA_real_,
           crown_median = 0, crown_lo95 = NA_real_, crown_hi95 = NA_real_)
  }
}))
ext_write_table(brackets |> mutate(across(where(is.double), ~ signif(.x, 4))), "E2_time_brackets")
print(brackets, width = Inf)

# ---- Within-lineage bootstrap of the differences ----------------------------------------
sd_volant <- sapply(MONT_TRAITS, function(t) sd(mont[[t]][mont$flight_status == "volant"]))
val <- function(sp, tr) mont[[tr]][match(sp, mont$birdtree_name)]
set.seed(SEED + 5e6)
boot <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
  fl <- split_taxa(pairs$flightless_taxa[i]); si <- split_taxa(pairs$sister_taxa[i])
  bind_rows(lapply(MONT_TRAITS, function(tr) {
    b <- replicate(N_BOOT, mean(val(sample(fl, replace = TRUE), tr)) -
                           mean(val(sample(si, replace = TRUE), tr))) / sd_volant[[tr]]
    tibble(origin_id = pairs$origin_id[i], trait = tr,
           n_flightless = length(fl), n_sister = length(si),
           boot_lo95 = quantile(b, 0.025), boot_hi95 = quantile(b, 0.975))
  }))
}))
lin <- diffs |>
  select(origin_id, locomotion, trait, diff_std) |>
  left_join(boot, by = c("origin_id", "trait")) |>
  left_join(nullq |> select(origin_id, trait, null_abs_q90), by = c("origin_id", "trait")) |>
  left_join(brackets, by = c("origin_id", "locomotion")) |>
  mutate(boot_lo95 = if_else(n_flightless == 1 & n_sister == 1, NA_real_, boot_lo95),
         boot_hi95 = if_else(n_flightless == 1 & n_sister == 1, NA_real_, boot_hi95))
ext_write_table(lin |> mutate(across(where(is.double), ~ signif(.x, 4))), "E2_lineage_differences")

# ---- Figure ---------------------------------------------------------------------------
lin_plot <- lin |> mutate(mid = (stem_median + crown_median) / 2,
                          trait = factor(TRAIT_LAB[trait], levels = TRAIT_LAB[MONT_TRAITS]),
                          lineage = ORIGIN_SHORT[origin_id])
fig <- ggplot(lin_plot, aes(y = diff_std)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  # age-matched volant null (central 90 %), drawn behind each lineage
  geom_linerange(aes(x = mid, ymin = -null_abs_q90, ymax = null_abs_q90),
                 colour = "grey85", linewidth = 2.2) +
  # posterior range of the stem and crown ages (thin), bracket (thick)
  geom_segment(aes(x = stem_lo95, xend = stem_hi95, yend = diff_std), colour = "grey50",
               linewidth = 0.3, na.rm = TRUE) +
  geom_segment(aes(x = crown_lo95, xend = crown_hi95, yend = diff_std), colour = "grey50",
               linewidth = 0.3, na.rm = TRUE) +
  geom_segment(aes(x = crown_median, xend = stem_median, yend = diff_std, colour = locomotion),
               linewidth = 1.1) +
  geom_linerange(aes(x = mid, ymin = boot_lo95, ymax = boot_hi95, colour = locomotion),
                 linewidth = 0.5, na.rm = TRUE) +
  geom_point(aes(x = mid, colour = locomotion), size = 1.8) +
  ggrepel::geom_text_repel(aes(x = mid, label = lineage), size = 2, colour = "grey30",
                           min.segment.length = Inf, box.padding = 0.25, seed = 1) +
  facet_wrap(~ trait, nrow = 1) +
  scale_x_continuous(limits = c(-12, 110), breaks = c(0, 30, 60, 90)) +
  scale_colour_manual(values = STATUS_COL[c("terrestrial", "diving")], name = NULL) +
  labs(x = "Time since flight loss (Myr): crown age to stem age",
       y = "Flightless minus flying relatives (SD of volant species)") +
  theme_pub() + theme(legend.position = "bottom")
ext_save_fig(fig, "E2_time_since_loss", width = 180, height = 85)
