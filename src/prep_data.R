suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(tigris)
  library(tidycensus)
  library(jsonlite)
})
options(tigris_use_cache = TRUE)
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)

#projected CRS in meters: NAD83 / Maryland State Plane, the one DC GIS uses.
#point-pattern methods need distances in meters, not lat/long degrees.
crs_m <- 26985

#census year for ALL boundaries and population
census_year <- 2024


# the area the project is looking at: DMV jurisdictions with Capital Bikeshare
# county FIPS codes (state code + county code)
study_geoids <- c(
  "11001",  # District of Columbia
  "51013",  # Arlington County, VA
  "51510",  # City of Alexandria, VA
  "51610"   # City of Falls Church, VA
)

study_counties <- counties(cb = TRUE, year = census_year, progress_bar = FALSE) |>
  filter(GEOID %in% study_geoids) |>
  st_transform(crs_m)

# Land-only version (removes the Potomac, Anacostia, reservoirs, etc.), so
# simulated docks don't land in water. This is the OBSERVATION WINDOW.
# Can take a minute or two. Falls back to the full area if it fails.
study_land <- tryCatch(
  erase_water(study_counties, year = census_year),
  error = function(e) {
    message("erase_water() failed; using full county boundaries instead")
    study_counties
  }
)
study_land <- st_sf(geometry = st_make_valid(st_union(study_land)))


#Capital Bikeshare docks (GBFS live feed)
gbfs_urls <- c(
  "https://gbfs.capitalbikeshare.com/gbfs/en/station_information.json",
  "https://gbfs.lyft.com/gbfs/2.3/dca-cabi/en/station_information.json"
)
stations <- NULL
for (u in gbfs_urls) {
  stations <- tryCatch(fromJSON(u)$data$stations, error = function(e) NULL)
  if (!is.null(stations)) {
    message("Docks downloaded from: ", u)
    break
  }
}
if (is.null(stations)) {
  stop("Couldn't reach the GBFS feed. Download 'Capital Bikeshare Locations' ",
       "from opendata.dc.gov as GeoJSON into data/raw/ instead.")
}

stations <- stations |> select(station_id, name, capacity, lon, lat)
#the live feed is always changing so this records what i used
write_csv(stations, paste0("data/raw/cabi_stations_", Sys.Date(), ".csv"))

docks <- stations |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_transform(crs_m) |>
  st_filter(study_land)


#Metro stations (DC Open Data, "Metro Stations Regional")
metro_url  <- "https://opendata.dc.gov/api/download/v1/items/e3896b58a4e741d48ddcda03dae9d21b/geojson?layers=51"
metro_file <- "data/raw/metro_stations_regional.geojson"
if (!file.exists(metro_file)) download.file(metro_url, metro_file, mode = "wb")

# metro_all:every station in the system (used for distances, so a dock near the edge of the study area can be closest to a station just outside it, e.g. Huntington or Silver Spring)
# metro_study: stations inside the study area (used for maps and the
#              point-pattern analysis)
metro_all   <- st_read(metro_file, quiet = TRUE) |> st_transform(crs_m)
metro_study <- metro_all |> st_filter(study_counties)


#Distance from each dock to its nearest Metro station
nearest <- st_nearest_feature(docks, metro_all)
docks <- docks |>
  mutate(dist_metro_m = as.numeric(
    st_distance(geometry, metro_all[nearest, ], by_element = TRUE)
  ))


# --- 5. Census tracts with population -----------------------------------------
geoids_by_state <- split(study_geoids, substr(study_geoids, 1, 2))

# Tract boundaries from tigris (one state at a time)
tract_geo <- lapply(geoids_by_state, function(g) {
  tracts(state = substr(g[1], 1, 2), county = substr(g, 3, 5),
         cb = TRUE, year = census_year, progress_bar = FALSE)
}) |>
  do.call(what = rbind)

# Population: ACS 5-year, table B01003, downloaded from data.census.gov
pop_file <- list.files("data/raw", pattern = "B01003.*-Data\\.csv$", full.names = TRUE)[1]

pop <- read_csv(pop_file, show_col_types = FALSE) |>
  slice(-1) |>                                    # row 2 is descriptive labels
  transmute(GEOID = str_remove(GEO_ID, "^1400000US"),
            pop   = as.numeric(B01003_001E))

# Join population onto the boundaries
tracts <- tract_geo |>
  st_transform(crs_m) |>
  select(GEOID) |>
  left_join(pop, by = "GEOID") |>
  mutate(
    area_km2    = as.numeric(st_area(geometry)) / 1e6,
    pop_density = pop / area_km2,                          # people per km^2
    n_docks     = lengths(st_intersects(geometry, docks))  # for Moran's I
  )
# save da files 
saveRDS(study_counties, "data/study_counties.rds")
saveRDS(study_land,     "data/study_land.rds")
saveRDS(docks,          "data/docks.rds")
saveRDS(metro_all,      "data/metro_all.rds")
saveRDS(metro_study,    "data/metro_study.rds")
saveRDS(tracts,         "data/tracts.rds")

message("\nDone!")
message("  Jurisdictions:                 ", nrow(study_counties))
message("  Bikeshare docks:               ", nrow(docks))
message("  Metro stations in study area:  ", nrow(metro_study),
        " (", nrow(metro_all), " system-wide)")
message("  Census tracts:                 ", nrow(tracts))
message("  Median dock-to-Metro distance: ", round(median(docks$dist_metro_m)), " m")
