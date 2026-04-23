### =========================================================================
### VISCERAL LEISHMANIASIS (VL) DISTRIBUTION MODELING - KENYA
### HPC-READY FULL PIPELINE WITH UNZIPPING LOGIC
### =========================================================================

## Setting Working Directory
# Update this path to match your specific directory on hpc02
setwd("/home/user/VL_Project/") 

# -------------------------------------------------------------------------
# NEW: UNZIPPING DATA ASSETS
# -------------------------------------------------------------------------
cat("\n--- Initializing Data Extraction ---\n")

# Unzip Environmental Covariates
if(file.exists("covariates.zip")) {
  unzip("covariates.zip", exdir = ".")
  cat("Success: covariates.zip unzipped.\n")
} else {
  cat("Warning: covariates.zip not found in working directory.\n")
}

# Unzip Shapefiles
if(file.exists("Shapesfiles.zip")) {
  unzip("Shapesfiles.zip", exdir = "./covariates/Shapesfiles")
  cat("Success: Shapesfiles.zip unzipped.\n")
} else {
  cat("Warning: Shapesfiles.zip not found.\n")
}

# -------------------------------------------------------------------------
# LOADING REQUIRED PACKAGES
# -------------------------------------------------------------------------
# Installing if not already installed (Note: HPC may require pre-installed modules)
# install.packages(c("sf", "terra", "dplyr", "readr", "exactextractr", "ggplot2", "tidyterra", "lubridate", "MASS", "corrplot", "tmap", "spatstat.geom", "spatstat.explore", "spdep", "car"))

library(sf)
library(terra)
library(dplyr)
library(readr)
library(exactextractr)
library(ggplot2)
library(tidyterra)
library(lubridate)
library(MASS)
library(corrplot)
library(tmap)
library(spatstat.geom)
library(spatstat.explore)
library(spdep)
library(car)

#### STEP 1:  Importing Epidata csv file
csv_path <- "./covariates/Kenya EpiData Complete.csv"
epidata <- read_csv(csv_path)

#### STEP 2:  Importing Kenya Shapefiles
subcounty_shapefile <- "./covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"
subcounties <- st_read(subcounty_shapefile)

# Converting the CSV points to an sf object
epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"),
  crs = 4326,
  remove = FALSE
)

# Keeping only points within Kenya boundaries
epidata_kenya <- epidata_sf %>%
  st_join(subcounties, join = st_within) %>%
  filter(!is.na(NAME_2))

#### STEP 3: Jittering the epidiomological points
set.seed(123)
coords <- st_coordinates(epidata_kenya)
coords_jittered <- coords + matrix(
  runif(n = nrow(coords) * 2, min = -0.00005, max = 0.00005),
  ncol = 2
)

epidata_kenya_jittered <- st_set_geometry(
  epidata_kenya,
  st_sfc(lapply(1:nrow(coords_jittered), function(i) {
    st_point(coords_jittered[i, ])
  }), crs = st_crs(epidata_kenya))
)

# Filtering years 2020–2025
epidata_kenya_2020_2025 <- epidata_kenya %>%
  filter(`Diagnosis Year` >= 2020 & `Diagnosis Year` <= 2025)

epidata_kenya_2020_2025_sf <- st_as_sf(
  epidata_kenya_2020_2025,
  coords = c("Longitude", "Latitude"),
  crs = 4326
)

set.seed(123)
epidata_kenya_2020_2025_sf$geometry <- st_jitter(
  epidata_kenya_2020_2025_sf$geometry,
  factor = 0.00005
)

####  STEP 4: Importing the Covariate Data
cov1 <- "./covariates/Environemtal covariates 1"
files1 <- list.files(cov1, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE)

raster_list <- lapply(files1, rast)
problem_files <- sapply(raster_list, function(r) {
  tryCatch({ values(r, mat = FALSE); FALSE }, error = function(e) TRUE)
})

raster_list_clean <- raster_list[!problem_files]
raster_files_clean <- files1[!problem_files]
raster_files_clean <- raster_files_clean[!duplicated(basename(raster_files_clean))]
raster_files_clean <- raster_files_clean[!grepl("^NDVI", basename(raster_files_clean), ignore.case = TRUE)]

#### STEP 5: CLEANING AND FIXING RASTER FILE
kenya_vect <- vect(subcounties)
base_names <- tools::file_path_sans_ext(basename(raster_files_clean))
new_names <- sapply(base_names, function(x){
  x_cap <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  if(!grepl("_\\d{4}$", x_cap)) x_cap <- paste0(x_cap, "_2025")
  return(x_cap)
})

template <- raster_list_clean[[1]]
aligned_list <- lapply(raster_list_clean, function(r){
  if (!compareGeom(r, template, stopOnError = FALSE)) resample(r, template, method = "bilinear") else r
})

kenya_list <- lapply(aligned_list, function(r){
  mask(crop(r, kenya_vect), kenya_vect)
})

cov_cols <- c("Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")
years <- 2020:2025
raster_stack_by_year <- list()

for (yr in years) {
  yr_layers <- list()
  for (var in cov_cols) {
    search_name <- paste0(var, "_", yr)
    idx <- which(new_names[!problem_files] == search_name)
    if (length(idx) == 0) next
    r <- kenya_list[[idx[1]]]
    names(r) <- var
    yr_layers[[var]] <- r
  }
  raster_stack_by_year[[as.character(yr)]] <- rast(yr_layers)
}

###  PART 3: LOADING SOCIOECONOMIC DATA
covariates_path <- "./covariates"
kenya_shapefile <- "./covariates/Shapesfiles/Shapesfiles/gadm41_KEN_0.shp"
ken_border <- st_read(kenya_shapefile, quiet = TRUE)

ken_pop <- rast(file.path(covariates_path, "ken_pop_2025_CN_100m_R2025A_v1.tif")) %>% crop(ken_border) %>% mask(ken_border)
names(ken_pop) <- "Population"

ken_cattle <- rast(file.path(covariates_path, "GLW4-2020.D-DA.CTL.tif")) %>% crop(ken_border) %>% mask(ken_border)
names(ken_cattle) <- "Cattle_Density"

ken_poverty <- read.csv(file.path(covariates_path, "ken_mpi.csv")) %>%
  mutate(across(c(MPI, Headcount.Ratio, Intensity.of.Deprivation, Vulnerable.to.Poverty, In.Severe.Poverty), as.numeric))

ken_mobility <- read.csv(file.path(covariates_path, "Global_Mobility_Report.csv")) %>% filter(country_region == "Kenya")

###  PART 4: COVARIATE DATA EXTRACTION
epi_vect <- vect(epidata_kenya_2020_2025)
template_raster <- raster_stack_by_year[["2020"]][["Brightness"]]
ken_pop_align <- resample(ken_pop, template_raster)
ken_cattle_align <- resample(ken_cattle, template_raster)

extracted_data_list <- list()
for (yr in 2020:2025) {
  pts_yr <- epi_vect[epi_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts_yr) > 0) {
    env_vals <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals <- terra::extract(ken_pop_align, pts_yr)[, -1]
    cattle_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]
    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population <- pop_vals
    pts_combined$Cattle_Density <- cattle_vals
    extracted_data_list[[as.character(yr)]] <- pts_combined
  }
}

epi_data_cov <- bind_rows(extracted_data_list) %>%
  left_join(ken_poverty, by=c("NAME_1"="Admin.1.Name"))

####  PHASE 2 — CREATE PSEUDO-ABSENCE DATA
n_presence <- nrow(epi_data_cov)
ken_vect <- vect(ken_border)
set.seed(42)
pseudo_points_vect <- spatSample(ken_vect, size = n_presence * 2, method = "random")
pseudo_points_sf <- st_as_sf(pseudo_points_vect)
coords_p <- st_coordinates(pseudo_points_sf)
pseudo_points_sf$Longitude <- coords_p[,1]; pseudo_points_sf$Latitude <- coords_p[,2]
pseudo_points_sf <- st_join(pseudo_points_sf, subcounties %>% select(NAME_1, NAME_2))
pseudo_points_sf$Presence <- 0
set.seed(123)
pseudo_points_sf$`Diagnosis Year` <- sample(2020:2025, size = nrow(pseudo_points_sf), replace = TRUE)

pseudo_vect <- vect(pseudo_points_sf)
pseudo_extracted_list <- list()
for (yr in 2020:2025) {
  pts_yr <- pseudo_vect[pseudo_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts_yr) > 0) {
    env_vals <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals <- terra::extract(ken_pop_align, pts_yr)[, -1]
    cattle_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]
    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population <- pop_vals; pts_combined$Cattle_Density <- cattle_vals
    pseudo_extracted_list[[as.character(yr)]] <- pts_combined
  }
}

pseudo_data_cov <- bind_rows(pseudo_extracted_list) %>% left_join(ken_poverty, by=c("NAME_1"="Admin.1.Name"))
model_data_full <- bind_rows(st_drop_geometry(epi_data_cov), st_drop_geometry(pseudo_data_cov))

#### STEP 6: SAFE TEMPORAL LAG CALCULATION
model_data_full <- model_data_full %>%
  mutate(Diagnosis_Date = make_date(`Diagnosis Year`, sample(1:12, n(), replace=T), 1),
         Lag_3_Date = Diagnosis_Date %m-% months(3),
         Lag_3_Year = year(Lag_3_Date), Lag_3_Month = month(Lag_3_Date))

#### STEP 7: NEGATIVE BINOMIAL EDA
monthly_cases <- model_data_full %>% filter(Presence == 1) %>% group_by(`Diagnosis Year`, Diagnosis_Date) %>% summarise(cases = n(), .groups = "drop")
nb_model <- glm.nb(cases ~ `Diagnosis Year` + as.factor(month(Diagnosis_Date)), data = monthly_cases)

#### STEP 8: SPATIAL AUTOCORRELATION & LISA
ken_admin1 <- st_transform(subcounties, 4326)
cases_by_region <- model_data_full %>% filter(Presence == 1) %>% group_by(NAME_1) %>% summarise(cases_count = n())
ken_admin1 <- ken_admin1 %>% left_join(cases_by_region, by = "NAME_1") %>% mutate(cases = ifelse(is.na(cases_count), 0, cases_count))
nb <- poly2nb(ken_admin1, queen = TRUE); lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
moran_perm <- moran.mc(ken_admin1$cases, lw, nsim = 999, zero.policy = TRUE)

#### STEP 8: FEATURE ENGINEERING
model_data_full <- model_data_full %>%
  mutate(Rain_Temp_Interact = Rainfall * Temperature, Wet_Humid_Interact = Wetness * RH)
final_features <- c("Population", "Cattle_Density", "MPI", "Brightness", "Greenness", "Rainfall", "Temperature", "RH", "Wetness", "Rain_Temp_Interact", "Wet_Humid_Interact")
model_data_full[final_features] <- scale(model_data_full[final_features])

cat("\nPipeline Complete: Data is unzipped, extracted, and ready for modeling on HPC.\n")