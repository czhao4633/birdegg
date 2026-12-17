# E10_penguin_egg_localities.R
# Do museum egg specimens of the penguins in E9 have collection localities,
# and do those localities fall in the regions that E9's genomic data cover?
# This is a feasibility check for a PST-FST comparison (egg-shape
# differentiation between regions vs neutral genomic differentiation). It
# measures no eggs.
#
# Species: the six taxa of E9: Eudyptes moseleyi, E. chrysocome, E. filholi,
# Pygoscelis papua, P. adeliae, P. antarcticus. The egg data of the main
# project (Montgomerie et al.: 10 eggs per species, NHM Tring) give no museum
# number and no locality for any penguin egg, so they cannot be linked here.
#
# Source: GBIF occurrence API (https://api.gbif.org/v1/), queried by GBIF
# species key (records filed under synonyms included), basisOfRecord =
# PRESERVED_SPECIMEN only. Egg and "possible" egg records are identified
# exactly as in E6_rail_egg_holdings.R.
#
# Regions: assigned from the locality text of each record (locality,
# verbatimLocality, island, islandGroup, stateProvince, higherGeography,
# waterBody, country) by the place-name patterns in REGIONS below. Patterns
# are matched in order; the first match wins. The country name "South
# Georgia and the South Sandwich Islands" is masked before matching, because
# GBIF also gives it to records from other places (for example Signy Island,
# South Orkneys); a record that names only that country gets its own region.
# Coordinates are not used to assign regions. Records whose text matches no
# pattern are "unassigned", and their text is kept in the output so it can
# be checked by eye. Whether each species breeds in each region was not
# checked.
#
# Limits: GBIF holds only digitised, published records; a zero does not mean
# no eggs exist. Counts are records (often one clutch or set), not eggs.
# Old collections often filed all rockhoppers as E. chrysocome; the region
# says which taxon a rockhopper egg is likely to be, the record's name may not.
#
# Raw responses are saved, gzipped, under extensions/data/raw/gbif_penguins/
# and reused when present; delete them to re-query. Retrieval date in
# RETRIEVED.txt there. No random numbers.
# Outputs: extensions/output/tables/E10_penguin_egg_records.csv (every egg or
#          possible-egg record), E10_penguin_egg_regions.csv (counts by
#          species and region), E10_penguin_egg_species.csv (per species).
#          Image counts are GBIF media entries of type StillImage; what the
#          images show (egg photographed side-on, with a scale, ...) is not
#          checked here.

source(here::here("extensions", "R", "00_ext_setup.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(jsonlite)
})

RAW <- here::here("extensions", "data", "raw", "gbif_penguins")
dir.create(RAW, showWarnings = FALSE, recursive = TRUE)
API <- "https://api.gbif.org/v1"
EGG_RE <- "\\b(eggs?|egg-?shells?|oolog\\w*|clutch)\\b"
NHMUK_EGG <- "\"collectionKind\": \"Egg\""

SPECIES <- tribble(
  ~species, ~genomic_dataset,
  "Eudyptes moseleyi", "rockhopper",
  "Eudyptes chrysocome", "rockhopper",
  "Eudyptes filholi", "rockhopper",
  "Pygoscelis papua", "gentoo",
  "Pygoscelis adeliae", "adelie",
  "Pygoscelis antarcticus", "chinstrap"
)

# Place-name patterns (case ignored), checked in this order. "in_genomic_data"
# names the E9 colony or published clade the region corresponds to, if any:
# rockhopper colonies from the Frugone et al. popmaps; gentoo clades from
# Clucas et al. 2018 (Falklands, Kerguelen, South Georgia, South Shetlands +
# western Antarctic Peninsula). Adelie and chinstrap colony codes are not
# translated, so no region is marked for them.
REGIONS <- tribble(
  ~region, ~pattern,
  "Nightingale Island", "nightingale",
  "Gough Island", "\\bgough\\b",
  "Tristan da Cunha group (Tristan, Inaccessible, or island not given)", "tristan|inaccessible",
  "Amsterdam Island", "amsterdam",
  "St Paul Island (Indian Ocean)", "\\bst\\.? ?paul\\b|saint[- ]paul",
  "Falkland Islands", "falkland|malvinas",
  "Staten Island", "staten|isla de los estados",
  "Terhalten Island", "terhalten",
  "Southern Chile (Magallanes)", "magallanes|cape horn|cabo de hornos|hornos|tierra del fuego|diego ram[ií]rez|ildefonso|\\bnoir\\b",
  "Marion / Prince Edward Islands", "marion|prince edward",
  "Crozet Islands", "crozet",
  "Kerguelen Islands", "kerguelen",
  "Heard Island", "\\bheard\\b",
  "Macquarie Island", "macquarie",
  "Campbell Island", "campbell",
  "Antipodes Islands", "antipodes",
  "Auckland Islands", "auckland is",
  "Snares Islands", "snares",
  "Bouvet Island", "bouvet",
  "South Georgia", "south georgia|georgia del sur|georgias del sur|s\\. georgia",
  "South Sandwich Islands", "sandwich",
  "South Orkney Islands", "orkney|orcadas|signy|laurie island|coronation island",
  "South Shetland Islands", "shetland|king george|25 de mayo|livingston|deception|elephant island|nelson island|greenwich island|robert island|half moon|admiralty bay",
  "Antarctic Peninsula", "antarctic peninsula|pen[ií]nsula ant[aá]rtica|grahams? ?land|tierra de graham|belgica|peterm+ann?|palmer|anvers|petermann|lockroy|paradise|gerlache|cuverville|wiencke|argentine island|galindez|hope bay|esperanza|marguerite|adelaide island",
  "Ross Sea / Victoria Land", "ross sea|ross is\\b|ross island|ross dependency|mcmurdo|cape royds|cape crozier|cape bird|cap[e]? adare|cape hallett|victoria ?land|beaufort island|franklin island",
  "Adelie Land / East Antarctica", "ad[eé]lie land|terre ad[eé]lie|dumont|commonwealth bay|cape denison|mawson|davis|casey|vestfold|windmill|prydz|mac\\.? ?robertson|enderby|queen maud|dronning maud|princess elizabeth|wilkes",
  "South Georgia or South Sandwich Islands (country only)", "sgssi_country"
)

IN_GENOMIC <- tribble(
  ~genomic_dataset, ~region, ~in_genomic_data,
  "rockhopper", "Nightingale Island", "colony Nightingale",
  "rockhopper", "Amsterdam Island", "colony Amsterdam",
  "rockhopper", "Falkland Islands", "colony Falklands",
  "rockhopper", "Staten Island", "colony Staten",
  "rockhopper", "Terhalten Island", "colony Terhalten",
  "rockhopper", "Marion / Prince Edward Islands", "colony Marion",
  "rockhopper", "Crozet Islands", "colony Crozet",
  "rockhopper", "Kerguelen Islands", "colony Kerguelen",
  "rockhopper", "Macquarie Island", "colony Macquarie",
  "gentoo", "Falkland Islands", "clade Falklands",
  "gentoo", "Kerguelen Islands", "clade Kerguelen",
  "gentoo", "South Georgia", "clade South Georgia",
  "gentoo", "South Shetland Islands", "clade South Shetlands + W Antarctic Peninsula",
  "gentoo", "Antarctic Peninsula", "clade South Shetlands + W Antarctic Peninsula"
)

get_json <- function(url, file) {
  f <- file.path(RAW, file)
  if (!file.exists(f)) {
    txt <- paste(readLines(url, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    con <- gzfile(f, "w"); writeLines(txt, con); close(con)
    Sys.sleep(0.3)
  }
  fromJSON(paste(readLines(gzfile(f), warn = FALSE, encoding = "UTF-8"), collapse = "\n"),
           simplifyVector = FALSE)
}
q <- function(x) utils::URLencode(x, reserved = TRUE)

match_species <- function(nm) {
  m <- get_json(sprintf("%s/species/match?name=%s&class=Aves&strict=true", API, q(nm)),
                paste0("match_", gsub(" ", "_", nm), ".json.gz"))
  stopifnot(identical(m$rank, "SPECIES"), identical(m$matchType, "EXACT"))
  list(key = m$speciesKey, gbif_name = m$canonicalName, status = m$status)
}

fetch_specimens <- function(key) {
  out <- list(); offset <- 0
  repeat {
    r <- get_json(sprintf("%s/occurrence/search?taxonKey=%s&basisOfRecord=PRESERVED_SPECIMEN&limit=300&offset=%d",
                          API, key, offset),
                  sprintf("occ_%s_%05d.json.gz", key, offset))
    out <- c(out, r$results)
    if (isTRUE(r$endOfRecords) || length(r$results) == 0) break
    offset <- offset + 300
  }
  out
}

fld <- function(rec, name) { v <- rec[[name]]; if (is.null(v)) NA_character_ else paste(unlist(v), collapse = " | ") }
FIELDS <- c(gbifID = "gbifID", institution = "institutionCode", collection = "collectionCode",
            catalog = "catalogNumber", name_on_record = "scientificName",
            preparations = "preparations", life_stage = "lifeStage", individual_count = "individualCount",
            remarks_occ = "occurrenceRemarks", dynamic = "dynamicProperties",
            country = "country", country_code = "countryCode", state_province = "stateProvince",
            island = "island", island_group = "islandGroup", locality = "locality",
            verbatim_locality = "verbatimLocality", higher_geography = "higherGeography",
            water_body = "waterBody", lat = "decimalLatitude", lon = "decimalLongitude",
            year = "year", event_date = "eventDate")
n_images <- function(rec) sum(vapply(rec$media, function(m) identical(m$type, "StillImage"), TRUE))
LOC_FIELDS <- c("locality", "verbatim_locality", "island", "island_group", "state_province",
                "higher_geography", "water_body", "country")

assign_region <- function(text) {
  text <- gsub("south georgia and (the )?(south )?sandwich islands", "sgssi_country", text, ignore.case = TRUE)
  out <- rep(NA_character_, length(text))
  for (i in seq_len(nrow(REGIONS))) {
    hit <- is.na(out) & grepl(REGIONS$pattern[i], text, ignore.case = TRUE, perl = TRUE)
    out[hit] <- REGIONS$region[i]
  }
  out
}

recs <- list(); per_species <- list()
for (i in seq_len(nrow(SPECIES))) {
  s <- SPECIES[i, ]
  m <- match_species(s$species)
  sp_recs <- fetch_specimens(m$key)
  r <- as_tibble(lapply(FIELDS, function(f) vapply(sp_recs, fld, "", f)))
  r$n_images <- vapply(sp_recs, n_images, 0L)
  r <- r |> mutate(
    remarks = paste(remarks_occ, dynamic),
    egg = grepl(EGG_RE, preparations, ignore.case = TRUE, perl = TRUE) |
      life_stage %in% "Egg" | grepl(NHMUK_EGG, dynamic, fixed = TRUE),
    possible = !egg & grepl(EGG_RE, remarks, ignore.case = TRUE, perl = TRUE))
  per_species[[i]] <- tibble(s, gbif_name = m$gbif_name, gbif_key = m$key, gbif_status = m$status,
                             n_specimens = nrow(r), n_egg_records = sum(r$egg),
                             n_possible = sum(r$possible))
  recs[[i]] <- r |> filter(egg | possible) |> mutate(species = s$species, .before = 1)
}
records <- bind_rows(recs)

loc_text <- apply(records[LOC_FIELDS], 1, function(x) paste(x[!is.na(x) & x != ""], collapse = " ; "))
records <- records |>
  mutate(locality_text = loc_text,
         has_locality_text = locality_text != "",
         has_coordinates = !is.na(lat) & !is.na(lon),
         region = assign_region(locality_text),
         region = ifelse(is.na(region), ifelse(has_locality_text, "unassigned", "no locality"), region)) |>
  left_join(SPECIES, by = "species") |>
  left_join(IN_GENOMIC, by = c("genomic_dataset", "region")) |>
  select(species, genomic_dataset, egg, possible, institution, collection, catalog, name_on_record,
         preparations, life_stage, individual_count, region, in_genomic_data, locality_text,
         has_locality_text, has_coordinates, lat, lon, n_images, year, gbifID)

regions <- records |> filter(egg) |>
  group_by(species, genomic_dataset, region, in_genomic_data) |>
  summarise(n_egg_records = n(),
            n_with_coordinates = sum(has_coordinates),
            n_with_images = sum(n_images > 0),
            institutions = paste0(names(sort(table(toupper(institution)), decreasing = TRUE)), " (",
                                  sort(table(toupper(institution)), decreasing = TRUE), ")", collapse = "; "),
            years = if (all(is.na(year))) "" else paste(range(as.integer(year), na.rm = TRUE), collapse = "-"),
            .groups = "drop") |>
  arrange(species, desc(n_egg_records))

per_species <- bind_rows(per_species) |>
  left_join(records |> filter(egg) |> group_by(species) |>
              summarise(n_egg_with_locality_text = sum(has_locality_text),
                        n_egg_with_coordinates = sum(has_coordinates),
                        n_egg_with_images = sum(n_images > 0),
                        n_egg_in_region = sum(!region %in% c("unassigned", "no locality")),
                        n_egg_in_genomic_region = sum(!is.na(in_genomic_data)),
                        n_genomic_regions_with_eggs = n_distinct(in_genomic_data[!is.na(in_genomic_data)]),
                        .groups = "drop"),
            by = "species")

stamp <- file.path(RAW, "RETRIEVED.txt")
if (!file.exists(stamp)) {
  writeLines(c(paste("GBIF API first queried:", format(Sys.Date())),
               "Files here are raw API responses (gzipped JSON). Delete them all, and this file, to re-query."),
             stamp)
}
ext_write_table(records, "E10_penguin_egg_records")
ext_write_table(regions, "E10_penguin_egg_regions")
ext_write_table(per_species, "E10_penguin_egg_species")
print(per_species, width = Inf)
print(regions |> select(-institutions), n = Inf, width = Inf)
