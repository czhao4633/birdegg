# 00_ext_setup.R
# Shared settings for the extension analyses. Sources the main project setup
# (paths, SEED, helpers such as flightless_clades()) and adds extension paths.
# The main pipeline (R/) must have been run first: these scripts read its
# processed data and tables but never write to R/, data/ or output/.

source(here::here("R", "00_setup.R"))

EXT <- list(
  root    = here::here("extensions"),
  tables  = here::here("extensions", "output", "tables"),
  figures = here::here("extensions", "output", "figures"),
  cache   = here::here("extensions", "cache")
)
for (p in EXT[-1]) dir.create(p, showWarnings = FALSE, recursive = TRUE)

ext_write_table <- function(x, name) {
  f <- file.path(EXT$tables, paste0(name, ".csv"))
  utils::write.csv(x, f, row.names = FALSE)
  message("Wrote ", f)
  invisible(f)
}

# Round a per-fit table for CSV output. Log-likelihood and AIC columns keep 3
# decimals, so differences between fits can be recomputed from the CSV; other
# doubles are rounded to `digits` significant digits.
round_fit_table <- function(x, digits = 4) {
  dplyr::mutate(x,
    dplyr::across(tidyselect::where(is.double) & !tidyselect::matches("loglik|aic"),
                  ~ signif(.x, digits)),
    dplyr::across(tidyselect::where(is.double) & tidyselect::matches("loglik|aic"),
                  ~ round(.x, 3)))
}

ext_save_fig <- function(p, name, width, height) {
  for (ext in c("pdf", "png")) {
    ggplot2::ggsave(file.path(EXT$figures, paste0(name, ".", ext)), p,
                    width = width, height = height, units = "mm", dpi = 300,
                    device = if (ext == "pdf") grDevices::cairo_pdf else "png", bg = "white")
  }
  message("Wrote ", name, " (.pdf, .png)")
}

MONT_TRAITS <- c("elongation", "pointedness", "polar_asym")
STOD_TRAITS <- c("ellipticity", "asymmetry")

load_dataset <- function(which = c("montgomerie", "stoddard")) {
  which <- match.arg(which)
  readRDS(file.path(PATHS$processed, paste0("analysis_", which, ".rds")))
}

# Binary flight state per tip, named by tip label
flight_state <- function(d) {
  setNames(ifelse(d$flightless, "flightless", "volant"), d$birdtree_name)
}

# Irreversible transition model for stochastic mapping: volant -> flightless
# only, root fixed as volant. Regaining flight is not known in extant birds.
# Rows are "from", columns "to"; the single free rate is volant -> flightless.
SIMMAP_Q <- matrix(0, 2, 2, dimnames = list(c("flightless", "volant"), c("flightless", "volant")))
SIMMAP_Q["volant", "flightless"] <- 1
SIMMAP_PI <- c(flightless = 0, volant = 1)

# Plot style, copied from R/10_figures.R so the figures match the main report
theme_pub <- function(base = 8) {
  ggplot2::theme_classic(base_size = base) +
    ggplot2::theme(axis.line = ggplot2::element_line(linewidth = 0.3, colour = "grey30"),
                   axis.ticks = ggplot2::element_line(linewidth = 0.3, colour = "grey30"),
                   axis.text = ggplot2::element_text(colour = "grey20"),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0),
                   legend.key.size = ggplot2::unit(3, "mm"),
                   plot.tag = ggplot2::element_text(face = "bold"))
}
STATUS_COL <- c(volant = "#9A9A9A", terrestrial = "#D55E00", diving = "#0072B2")
TRAIT_LAB <- c(elongation = "Elongation", pointedness = "Pointedness",
               polar_asym = "Polar asymmetry", ellipticity = "Ellipticity",
               asymmetry = "Asymmetry")
ORIGIN_SHORT <- c(Ratites = "Ratites", Penguins = "Penguins", Strigops_habroptila = "Kakapo",
                  Rhynochetos_jubatus = "Kagu", Gallinula_mortierii = "Tasmanian nativehen",
                  Phalacrocorax_harrisi = "Flightless cormorant")
