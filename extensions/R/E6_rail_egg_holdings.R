# E6_rail_egg_holdings.R
# Do museum collections hold eggs of the rails that E5 says would need to be
# measured? Checks digitised specimen records in GBIF.
#
# Species: the 17 extant flightless rails (E5_rail_species.csv) and the 7
# proposed volant reference species (E5_rail_origins.csv, proposed_reference).
#
# Source: GBIF occurrence API (https://api.gbif.org/v1/), queried by GBIF
# species key, so records filed under synonyms are included. The key is found
# with /species/match, first under the Sayol et al. (2020) name, then under
# the BirdTree name; the match used is recorded. Only records with
# basisOfRecord = PRESERVED_SPECIMEN are fetched.
#
# A record counts as an egg record if its "preparations" field contains the
# word egg(s), eggshell, oology/oological or clutch (case ignored), its
# lifeStage is "Egg", or (NHMUK) its dynamic properties give
# "collectionKind": "Egg". Records whose
# remarks or dynamic properties mention eggs, but whose preparations and life
# stage do not, are counted separately as "possible" and not added to the
# egg count, because such text often describes the bird (for example an ovary
# with eggs), not an egg specimen.
#
# Limits: GBIF holds only digitised, published records. Many egg collections
# (for example large historical oology collections) are not fully digitised
# or not published to GBIF, so a zero here does not mean no eggs exist.
# Egg-shape data can also come from literature measurements or photographs.
# Counts are records (often one clutch or set), not eggs.
#
# Raw responses are saved, gzipped, under extensions/data/raw/gbif/ and reused
# when present; delete them to re-query. Results depend on the retrieval date,
# which is written to extensions/data/raw/gbif/RETRIEVED.txt.
# No random numbers.
# Outputs: extensions/output/tables/E6_rail_egg_holdings.csv (per species),
#          E6_rail_egg_records.csv (every egg or possible-egg record)

source(here::here("extensions", "R", "00_ext_setup.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(jsonlite)
})

RAW <- here::here("extensions", "data", "raw", "gbif")
dir.create(RAW, showWarnings = FALSE, recursive = TRUE)
API <- "https://api.gbif.org/v1"
# Whole words only: a bare "oolog" also matches "Zoology", and "clutch"
# matches the empty "clutchSize" key in NHMUK records.
EGG_RE <- "\\b(eggs?|egg-?shells?|oolog\\w*|clutch)\\b"
NHMUK_EGG <- "\"collectionKind\": \"Egg\""

sp <- read.csv(file.path(EXT$tables, "E5_rail_species.csv"))
orig <- read.csv(file.path(EXT$tables, "E5_rail_origins.csv"))
targets <- bind_rows(
  tibble(birdtree_name = sp$birdtree_name, sayol_name = sp$sayol_names, role = "flightless",
         locomotion = sp$locomotion),
  tibble(birdtree_name = na.omit(orig$proposed_reference), sayol_name = NA_character_,
         role = "volant reference", locomotion = NA_character_)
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

match_species <- function(names) {
  for (nm in names[!is.na(names)]) {
    m <- get_json(sprintf("%s/species/match?name=%s&class=Aves&strict=true", API, q(nm)),
                  paste0("match_", gsub(" ", "_", nm), ".json.gz"))
    if (!is.null(m$speciesKey) && identical(m$rank, "SPECIES"))
      return(list(name_queried = nm, key = m$speciesKey, gbif_name = m$canonicalName,
                  match_type = m$matchType, status = m$status))
  }
  list(name_queried = NA, key = NA, gbif_name = NA, match_type = "NONE", status = NA)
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

rows <- list(); recs <- list()
for (i in seq_len(nrow(targets))) {
  t <- targets[i, ]
  names_try <- unique(c(t$sayol_name, gsub("_", " ", t$birdtree_name)))
  m <- match_species(names_try)
  if (is.na(m$key)) {
    rows[[i]] <- tibble(t, gbif_name = NA, gbif_key = NA, match_type = "NONE",
                        n_specimens = NA, n_egg_records = NA, n_possible = NA,
                        egg_institutions = NA)
    next
  }
  sp_recs <- fetch_specimens(m$key)
  r <- tibble(
    gbifID = vapply(sp_recs, fld, "", "gbifID"),
    institution = vapply(sp_recs, fld, "", "institutionCode"),
    catalog = vapply(sp_recs, fld, "", "catalogNumber"),
    preparations = vapply(sp_recs, fld, "", "preparations"),
    life_stage = vapply(sp_recs, fld, "", "lifeStage"),
    individual_count = vapply(sp_recs, fld, "", "individualCount"),
    remarks = paste(vapply(sp_recs, fld, "", "occurrenceRemarks"),
                    vapply(sp_recs, fld, "", "dynamicProperties")),
    country = vapply(sp_recs, fld, "", "country"),
    year = vapply(sp_recs, fld, "", "year"))
  if (nrow(r) == 0) r <- tibble(gbifID = character(), institution = character(), catalog = character(),
                                preparations = character(), life_stage = character(),
                                individual_count = character(), remarks = character(),
                                country = character(), year = character())
  r <- r |> mutate(
    egg = grepl(EGG_RE, preparations, ignore.case = TRUE, perl = TRUE) |
      life_stage %in% "Egg" | grepl(NHMUK_EGG, remarks, fixed = TRUE),
    possible = !egg & grepl(EGG_RE, remarks, ignore.case = TRUE, perl = TRUE))
  inst <- r |> filter(egg) |> count(institution, sort = TRUE)
  rows[[i]] <- tibble(t, gbif_name = m$gbif_name, gbif_key = m$key, name_queried = m$name_queried,
                      match_type = m$match_type,
                      n_specimens = nrow(r), n_egg_records = sum(r$egg), n_possible = sum(r$possible),
                      egg_institutions = if (nrow(inst) == 0) "" else
                        paste0(toupper(inst$institution), " (", inst$n, ")", collapse = "; "))
  recs[[i]] <- r |> filter(egg | possible) |>
    mutate(birdtree_name = t$birdtree_name, role = t$role, .before = 1)
}
holdings <- bind_rows(rows)
records <- bind_rows(recs)

# Date of the first query; kept when cached responses are reused
stamp <- file.path(RAW, "RETRIEVED.txt")
if (!file.exists(stamp)) {
  writeLines(c(paste("GBIF API first queried:", format(Sys.Date())),
               "Files here are raw API responses (gzipped JSON). Delete them all, and this file, to re-query."),
             stamp)
}
ext_write_table(holdings, "E6_rail_egg_holdings")
ext_write_table(records, "E6_rail_egg_records")
print(holdings |> select(birdtree_name, role, gbif_name, match_type, n_specimens, n_egg_records,
                         n_possible, egg_institutions), n = Inf, width = Inf)
