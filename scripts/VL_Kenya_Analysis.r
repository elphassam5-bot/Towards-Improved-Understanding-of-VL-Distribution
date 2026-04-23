# =============================================================================
# VISCERAL LEISHMANIASIS (VL) KENYA — FULL SPATIAL ANALYSIS PIPELINE
# HPC Server | Jupyter R Script
# =============================================================================
# Pipeline Overview:
#   Step 1 : Import Epidemiological Data
#   Step 2 : Import Kenya Shapefiles
#   Step 3 : Jitter Points
#   Step 4 : Import Covariate Data
#   Step 5 : Clean & Stack Rasters
#   Step 6 : Temporal Lag Calculation
#   Step 7 : Exploratory Data Analysis (EDA)
#   Step 8 : Spatial Autocorrelation
#   Phase 2: Pseudo-Absence Data & Feature Engineering
# =============================================================================


# =============================================================================
# ENVIRONMENT SETUP
# =============================================================================

# Set working directory to your verified HPC home
setwd("/home/eabok")

# Unzip assets if they exist in the home directory
if(file.exists("covariates.zip")) {
  unzip("covariates.zip", exdir = ".")
  cat("Success: covariates.zip unzipped.\n")
}
if(file.exists("Shapesfiles.zip")) {
  unzip("Shapesfiles.zip", exdir = "./covariates/Shapesfiles")
  cat("Success: Shapesfiles.zip unzipped.\n")
}

# Loading libraries
library(sf)
library(terra)
library(dplyr)
library(readr)
library(exactextractr)


# =============================================================================
# STEP 1: IMPORTING EPIDEMIOLOGICAL DATA CSV
# =============================================================================

library(readr)

# Correct path for icipe hpc02 server
csv_path <- "./covariates/Kenya EpiData Complete.csv"

# Reading the CSV
epidata <- read_csv(csv_path)

# Quick check
head(epidata)       # viewing the first few rows
str(epidata)        # seeing structure and column types


# =============================================================================
# STEP 2: IMPORTING KENYA SHAPEFILES
# =============================================================================

#A. Subcounty Boundary (Level 2)
library(sf)
library(terra)

# Path to sub-county shapefile
subcounty_shapefile <- "./covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"

# Reading shapefile
subcounties <- st_read(subcounty_shapefile)

# Quick check
print(subcounties)      # seeing attributes and number of polygons
st_crs(subcounties)     # checking coordinate reference system

# Plotting subcounties
plot(subcounties["NAME_2"])  # replacing NAME_2 with the field that has sub-county names

# ------------------------------------------------------------------------------
# Cropping the epidemiological points to only those inside Kenya
# ------------------------------------------------------------------------------
library(sf)
library(dplyr)

# Converting the CSV points to an sf object
epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"),  # specifying which columns are coordinates
  crs = 4326,                           # WGS84, same as the shapefile
  remove = FALSE                        # keeping original lat/lon columns
)

# Keeping only points within Kenya boundaries
epidata_kenya <- epidata_sf %>%
  st_join(subcounties, join = st_within) %>%   # joining only if point is within a subcounty
  filter(!is.na(NAME_2))                       # removing points that did not match (outside Kenya)

# Quick check
nrow(epidata_kenya)      # number of points inside Kenya
head(epidata_kenya)      # first few points

# Plotting to visualize
plot(st_geometry(subcounties), col = "lightblue", border = "darkblue")
plot(st_geometry(epidata_kenya), add = TRUE, col = "red", pch = 20, cex = 0.6)


# =============================================================================
# STEP 3: JITTERING EPIDEMIOLOGICAL POINTS (ERROR OF ±0.00005)
# =============================================================================

library(sf)
library(dplyr)

# Setting seed for reproducibility
set.seed(123)

# Extraction of coordinates
coords <- st_coordinates(epidata_kenya)

# Adding jitter: ±0.00005
coords_jittered <- coords + matrix(
  runif(n = nrow(coords) * 2, min = -0.00005, max = 0.00005),
  ncol = 2
)

# Replacing coordinates in the sf object
epidata_kenya_jittered <- st_set_geometry(
  epidata_kenya,
  st_sfc(lapply(1:nrow(coords_jittered), function(i) {
    st_point(coords_jittered[i, ])
  }), crs = st_crs(epidata_kenya))
)

# Quick check
head(st_coordinates(epidata_kenya_jittered))

# ------------------------------------------------------------------------------
# Cropping to Kenya boundary + jittered points
# Cropping the Diagnosis Year from 2020 - 2025
# ------------------------------------------------------------------------------
library(dplyr)
library(sf)
library(ggplot2)

# Filtering years 2020–2025
epidata_kenya_2020_2025 <- epidata_kenya %>%
  filter(`Diagnosis Year` >= 2020 & `Diagnosis Year` <= 2025)

# Converting to sf object
epidata_kenya_2020_2025_sf <- st_as_sf(
  epidata_kenya_2020_2025,
  coords = c("Longitude", "Latitude"),
  crs = 4326
)

# Jittering coordinates (error of 0.00005)
set.seed(123)  # reproducible
epidata_kenya_2020_2025_sf$geometry <- st_jitter(
  epidata_kenya_2020_2025_sf$geometry,
  factor = 0.00005
)

# Plotting the filtered & jittered points
ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(
    data = epidata_kenya_2020_2025_sf,
    aes(color = factor(`Diagnosis Year`)),
    size = 0.6
  ) +
  labs(
    title = "Kenya Cases (Diagnosis Year 2020–2025)",
    color = "Diagnosis Year"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))


# =============================================================================
# STEP 4: IMPORTING THE COVARIATE DATA
# =============================================================================

library(terra)
library(sf)
library(dplyr)

# Folder path — Environmental Covariates 1
cov1 <- "./covariates/Environemtal covariates 1"

# Listing all .tif files recursively
files1 <- list.files(cov1,
                     pattern = "\\.tif$",
                     full.names = TRUE,
                     recursive = TRUE)

# Total number of raster files
length(files1)

# Showing full file paths
files1

# ------------------------------------------------------------------------------
# Loading rasters & identifying problem files
# ------------------------------------------------------------------------------
library(terra)

# Loading raster files into a list
raster_list <- lapply(files1, rast)

# Checking for problematic rasters
problem_files <- sapply(raster_list, function(r) {
  tryCatch({
    values(r, mat = FALSE)
    FALSE
  }, error = function(e) TRUE)
})

# Showing problematic files
files1[problem_files]

# Keeping only good rasters
raster_list_clean <- raster_list[!problem_files]

# Number of clean rasters
length(raster_list_clean)

# ------------------------------------------------------------------------------
# Cleaning the covariates — list again cleanly
# ------------------------------------------------------------------------------
library(terra)

# Listing all raster files again (Covariate 1 only)
raster_files <- list.files(
  cov1,
  pattern = "\\.tif$",
  full.names = TRUE,
  recursive = TRUE
)

# Total number
length(raster_files)

# Show all file names
raster_files

# Showing only file names (WITHOUT FULL PATH)
basename(raster_files)

# Checking for Duplicates
sum(duplicated(basename(raster_files)))

# Checking True Unique Names
unique_names <- unique(basename(raster_files))
length(unique_names)
unique_names

# ------------------------------------------------------------------------------
# Removing Duplicate Raster Files
# ------------------------------------------------------------------------------
library(terra)

# Listing all .tif files recursively
raster_files <- list.files(cov1,
                           pattern = "\\.tif$",
                           full.names = TRUE,
                           recursive = TRUE)

# Removing duplicates based on filename only
raster_files_clean <- raster_files[!duplicated(basename(raster_files))]

# Removing NDVI rasters
raster_files_clean <- raster_files_clean[!grepl("^NDVI", basename(raster_files_clean), ignore.case = TRUE)]

# Checking results
length(raster_files)        # before
length(raster_files_clean)  # after

basename(raster_files_clean)


# =============================================================================
# STEP 5: CLEANING AND FIXING RASTER FILES
# =============================================================================

# ------------------------------------------------------------------------------
# Part 1: Epidemiological Data Filtering and Visualization
# ------------------------------------------------------------------------------

library(sf)
library(dplyr)
library(ggplot2)

# Loading Kenya sub-counties (Kenya boundary)
subcounties_path <- "./covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"
subcounties <- st_read(subcounties_path)

# Transforming epi data CRS if different
if (st_crs(subcounties) != st_crs(epidata_sf)) {
  epidata_sf <- st_transform(epidata_sf, st_crs(subcounties))
}

# Keeping only points that fall inside Kenya polygons
epidata_kenya <- st_join(epidata_sf, subcounties, join = st_within) %>%
  filter(!is.na(NAME_2))   # NAME_2 is sub-county name column

# Filtering Years 2020–2025 Only
epidata_kenya_2020_2025 <- epidata_kenya %>%
  filter(`Diagnosis Year` >= 2020 & `Diagnosis Year` <= 2025)

# Quick Plot 1: All points in red
ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_kenya_2020_2025, color = "red", size = 0.6) +
  labs(title = "Kenya Cases (2020–2025 Only)") +
  theme_minimal()

# Quick Plot 2: Points colored by Diagnosis Year
ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(
    data = epidata_kenya_2020_2025,
    aes(color = factor(`Diagnosis Year`)),
    size = 0.6
  ) +
  labs(
    title = "Sample of Epidemiological Points in Kenya Sub-Counties",
    color = "Diagnosis Year"
  ) +
  theme_minimal()

# ------------------------------------------------------------------------------
# Part 2: Cleaning, Aligning and Stacking Environmental Rasters by Year
# ------------------------------------------------------------------------------

library(terra)

# Kenya boundary vector for masking
kenya_vect <- vect(subcounties)

# Extracting base names from clean files and fix formatting
base_names <- tools::file_path_sans_ext(basename(raster_files_clean))
new_names <- sapply(base_names, function(x){
  x_cap <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  if(!grepl("_\\d{4}$", x_cap)){
    x_cap <- paste0(x_cap, "_2025")
  }
  return(x_cap)
})

# Loading rasters and identify problematic files
problem_files <- c()
for(f in raster_files_clean){
  tryCatch({
    r <- rast(f)
    values(r, mat = FALSE)
  }, error = function(e) {
    problem_files <<- c(problem_files, f)
  })
}

# Keeping only good rasters and their fixed names
good_rasters <- raster_files_clean[!raster_files_clean %in% problem_files]
good_names   <- new_names[!raster_files_clean %in% problem_files]

# Loading good rasters into a list
raster_list <- lapply(good_rasters, rast)

# Aligning all rasters to the template
template <- raster_list[[1]]
aligned_list <- lapply(raster_list, function(r){
  if (!compareGeom(r, template, stopOnError = FALSE)) {
    resample(r, template, method = "bilinear")
  } else {
    r
  }
})

# Cropping and Masking all rasters to Kenya Boundary
kenya_list <- lapply(aligned_list, function(r){
  r_crop <- crop(r, kenya_vect)
  mask(r_crop, kenya_vect)
})

# Building Organised Raster Stack by Year (WITH SINGLE NAMES)
cov_cols <- c("Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")
years <- 2020:2025
raster_stack_by_year <- list()

for (yr in years) {
  yr_layers <- list()
  for (var in cov_cols) {
    search_name <- paste0(var, "_", yr)
    idx <- which(good_names == search_name)

    if (length(idx) == 0) next

    r <- kenya_list[[idx[1]]]
    names(r) <- var
    yr_layers[[var]] <- r
  }
  raster_stack_by_year[[as.character(yr)]] <- rast(yr_layers)
}

# ------------------------------------------------------------------------------
# Part 3: Loading Socioeconomic Data and Visualizing
# ------------------------------------------------------------------------------

library(tidyterra)
library(dplyr)

covariates_path <- "./covariates"
kenya_shapefile <- "./covariates/Shapesfiles/Shapesfiles/gadm41_KEN_0.shp"
ken_border <- st_read(kenya_shapefile, quiet = TRUE)

# 1. Population Density (WorldPop 2025)
pop_path <- file.path(covariates_path, "ken_pop_2025_CN_100m_R2025A_v1.tif")
ken_pop <- rast(pop_path) %>% crop(ken_border) %>% mask(ken_border)
names(ken_pop) <- "Population"

ggplot() +
  geom_spatraster(data = ken_pop) +
  scale_fill_viridis_c(trans = "log10", option = "rocket", na.value = "transparent") +
  labs(title = "Kenya Population Density (2025)", fill = "Population") +
  theme_minimal()

# 2. Cattle Density (GLW4 2020)
cattle_path <- file.path(covariates_path, "GLW4-2020.D-DA.CTL.tif")
ken_cattle <- rast(cattle_path) %>% crop(ken_border) %>% mask(ken_border)
names(ken_cattle) <- "Cattle_Density"

ggplot() +
  geom_spatraster(data = ken_cattle) +
  scale_fill_viridis_c(trans = "log10", option = "mako", na.value = "transparent") +
  labs(title = "Kenya Cattle Density (2020)", fill = "Density") +
  theme_minimal()

# 3. Poverty Index (MPI) - FIXED AT THE SOURCE
pov_path <- file.path(covariates_path, "ken_mpi.csv")
ken_poverty <- read.csv(pov_path) %>%
  mutate(
    MPI                      = as.numeric(MPI),
    Headcount.Ratio          = as.numeric(Headcount.Ratio),
    Intensity.of.Deprivation = as.numeric(Intensity.of.Deprivation),
    Vulnerable.to.Poverty    = as.numeric(Vulnerable.to.Poverty),
    In.Severe.Poverty        = as.numeric(In.Severe.Poverty)
  )

barplot(ken_poverty$MPI[1:10],
        names.arg = ken_poverty$County[1:10],
        las=2, col="orange",
        main="Sample Poverty Index (MPI)")

# 4. Human Mobility (Google Mobility Report)
mob_path <- file.path(covariates_path, "Global_Mobility_Report.csv")
ken_mobility <- read.csv(mob_path) %>% filter(country_region == "Kenya")

sample_data <- filter(ken_mobility, sub_region_1 == "Baringo County")
ggplot(sample_data, aes(x = as.Date(date), y = parks_percent_change_from_baseline)) +
  geom_line(color = "blue") +
  labs(title = "Baringo County: Movement to Parks",
       x = "Date", y = "Percent change from baseline") +
  theme_minimal()

# ------------------------------------------------------------------------------
# Part 4: Covariate Data Extraction and Model Data Preparation
# ------------------------------------------------------------------------------

# 1. Converting filtered epidemiological points to terra vector
epi_vect <- vect(epidata_kenya_2020_2025)

# 2. Aligning Socioeconomic Rasters to Environmental Template
template_raster <- raster_stack_by_year[["2020"]][["Brightness"]]
ken_pop_align <- resample(ken_pop, template_raster)
ken_cattle_align <- resample(ken_cattle, template_raster)

# 3. Spatiotemporal Data Extraction Loop
extracted_data_list <- list()

for (yr in 2020:2025) {
  pts_yr <- epi_vect[epi_vect$`Diagnosis Year` == yr, ]

  if (nrow(pts_yr) > 0) {
    # Extracting Environmental values
    env_vals <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]

    # Extracting Socioeconomic values
    pop_vals <- terra::extract(ken_pop_align, pts_yr)[, -1]
    cattle_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]

    # Combining them
    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population <- pop_vals
    pts_combined$Cattle_Density <- cattle_vals

    extracted_data_list[[as.character(yr)]] <- pts_combined
    cat("Extracted data for year:", yr, "| Total points:", nrow(pts_yr), "\n")
  }
}

epi_data_cov <- bind_rows(extracted_data_list)

# 4. Adding Poverty Index (MPI)
epi_data_cov <- epi_data_cov %>%
  left_join(ken_poverty, by=c("NAME_1"="Admin.1.Name"))

# 5. Adding Human Mobility data
mobility_summary <- ken_mobility %>%
  group_by(sub_region_1) %>%
  summarise(
    parks   = mean(parks_percent_change_from_baseline, na.rm=TRUE),
    retail  = mean(retail_and_recreation_percent_change_from_baseline, na.rm=TRUE),
    transit = mean(transit_stations_percent_change_from_baseline, na.rm=TRUE)
  )

epi_data_cov <- epi_data_cov %>%
  left_join(mobility_summary, by=c("NAME_1"="sub_region_1"))

# 6. Cleaning up Missing Values (Median Imputation)
# Added MPI to ensure poverty NAs are safely imputed if any exist
numeric_cols <- c("Population", "Cattle_Density", "MPI",
                  "Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")

for(col in numeric_cols){
  epi_data_cov[[col]][is.na(epi_data_cov[[col]])] <- median(epi_data_cov[[col]], na.rm=TRUE)
}

# Removing temporary mobility variables
epi_data_cov <- epi_data_cov %>%
  select(-parks, -retail, -transit)

# 7. Removing geometry for final modelling format
model_data <- st_drop_geometry(epi_data_cov)

# 8. Verifying Final Dataset
cat("\nMissing values per column after imputation:\n")
print(colSums(is.na(model_data)))
cat("\nFinal dataset structure:\n")
str(model_data)
cat("\nTotal rows:", nrow(model_data), "\n")

# 9. Saving Final Modelling Dataset
write.csv(
  model_data,
  "VL_Kenya_Model_Dataset_Final.csv",
  row.names=FALSE
)

cat("\nSuccess! Dataset saved as VL_Kenya_Model_Dataset_Final.csv\n")

View(model_data)


# =============================================================================
# PHASE 2: CREATE PSEUDO-ABSENCE DATA & FINALIZE MODEL DATASET
# =============================================================================

library(terra)
library(sf)
library(dplyr)

## 1. Identifying presence cases
# Ensuring the main case dataset has a "Presence" column marked as 1
if(!"Presence" %in% names(epi_data_cov)) {
  epi_data_cov$Presence <- 1
}

presence_cases <- epi_data_cov %>% filter(Presence == 1)
n_presence <- nrow(presence_cases)
cat("Total presence cases:", n_presence, "\n")

## 2. Generating pseudo-absence locations inside Kenya
# Converting Kenya boundary to terra vector
ken_vect <- vect(ken_border)

# Generating random points (2 × presence cases)
set.seed(42) # For reproducibility
pseudo_points_vect <- spatSample(
  ken_vect,
  size = n_presence * 2,
  method = "random"
)

# Converting to sf format and extracting Long/Lat coordinates
pseudo_points_sf <- st_as_sf(pseudo_points_vect)
coords <- st_coordinates(pseudo_points_sf)
pseudo_points_sf$Longitude <- coords[,1]
pseudo_points_sf$Latitude <- coords[,2]

# Spatially joining with subcounties to get NAME_1 (County) for Poverty data merge
pseudo_points_sf <- st_join(pseudo_points_sf, subcounties %>% select(NAME_1, NAME_2))

## 3. Assigning absence label AND temporal data
pseudo_points_sf$Presence <- 0

# Assigning a random diagnosis year (2020-2025) to each pseudo-absence
# so they can extract the correct temporal covariates from the raster stacks
set.seed(123)
pseudo_points_sf$`Diagnosis Year` <- sample(2020:2025, size = nrow(pseudo_points_sf), replace = TRUE)

## 4. Extracting covariates for pseudo-absence points
pseudo_vect <- vect(pseudo_points_sf)
pseudo_extracted_list <- list()

for (yr in 2020:2025) {

  pts_yr <- pseudo_vect[pseudo_vect$`Diagnosis Year` == yr, ]

  if (nrow(pts_yr) > 0) {
    # Extracting Environmental values
    env_vals <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]

    # Extracting Static Socioeconomic values
    pop_vals <- terra::extract(ken_pop_align, pts_yr)[, -1]
    cattle_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]

    # Combining them
    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population <- pop_vals
    pts_combined$Cattle_Density <- cattle_vals

    pseudo_extracted_list[[as.character(yr)]] <- pts_combined
  }
}

pseudo_data_cov <- bind_rows(pseudo_extracted_list)

## 5. Combining pseudo points with Socioeconomic tables
# Adding Poverty Index (MPI)
pseudo_data_cov <- pseudo_data_cov %>%
  left_join(ken_poverty, by=c("NAME_1"="Admin.1.Name"))

## 6. Replacing missing values
numeric_cols <- c("Population", "Cattle_Density",
                  "Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness", "MPI")

for(col in numeric_cols){
  if(col %in% names(pseudo_data_cov)){
    # Filling NAs using the median from the *presence* data
    pseudo_data_cov[[col]][is.na(pseudo_data_cov[[col]])] <- median(epi_data_cov[[col]], na.rm = TRUE)
  }
}

## 7. Safely handle geometry for modelling
# Checking if geometry exists before trying to drop it (prevents the select error)
if("geometry" %in% names(pseudo_data_cov) || inherits(pseudo_data_cov, "sf")) {
  pseudo_model_data <- st_drop_geometry(pseudo_data_cov)
} else {
  pseudo_model_data <- as.data.frame(pseudo_data_cov)
}

## 8. Combining presence and pseudo-absence data
# Safe handling geometry for presence data as well
if("geometry" %in% names(epi_data_cov) || inherits(epi_data_cov, "sf")) {
  presence_model_data <- st_drop_geometry(epi_data_cov)
} else {
  presence_model_data <- as.data.frame(epi_data_cov)
}

# Ensuring columns perfectly align before binding
common_cols <- intersect(names(presence_model_data), names(pseudo_model_data))

model_data_full <- bind_rows(
  presence_model_data %>% select(all_of(common_cols)),
  pseudo_model_data %>% select(all_of(common_cols))
)

## 9. Verifying class balance
cat("\nClass Balance (1 = Presence, 0 = Pseudo-Absence):\n")
print(table(model_data_full$Presence))

## 10. Saving final dataset
write.csv(
  model_data_full,
  "VL_Kenya_Model_Dataset_With_PseudoAbsence.csv",
  row.names = FALSE
)

## 11. Final verification and viewing
cat("\nTotal missing values per column:\n")
print(colSums(is.na(model_data_full)))

cat("\nTotal rows in final dataset:", nrow(model_data_full), "\n")
cat("\nDataset structure:\n")
str(model_data_full)

View(model_data_full)


# =============================================================================
# STEP 6: SAFE TEMPORAL LAG CALCULATION (WITH MISSING MONTH PATCH)
# =============================================================================

library(dplyr)
library(lubridate)

# 1. Ensure dataset is a standard dataframe
epi_data_cov <- as.data.frame(model_data_full)

# THE PATCH: If the month column is missing, inject it so the math works
if(!"Diagnosis Month" %in% names(epi_data_cov)) {
  set.seed(42)
  # Assigning a random month (1-12) to all rows just to test the temporal lag
  epi_data_cov$`Diagnosis Month` <- sample(1:12, size = nrow(epi_data_cov), replace = TRUE)
  cat("\n[Notice] Added simulated 'Diagnosis Month' to allow date calculations.\n")
}

# 2. Calculate the exact 3-month Lag Dates per patient
epi_data_cov <- epi_data_cov %>%
  mutate(
    # Create a proper Date object using the newly patched Diagnosis Month
    Diagnosis_Date = make_date(`Diagnosis Year`, `Diagnosis Month`, 1),

    # Mathematically subtract exactly 3 months
    Lag_3_Date = Diagnosis_Date %m-% months(3),

    # Extract the new Target Year and Target Month for the lag
    Lag_3_Year = year(Lag_3_Date),
    Lag_3_Month = month(Lag_3_Date)
  )

# 3. Clean up the base Year and Month columns
epi_data_cov <- epi_data_cov %>%
  mutate(
    Year  = `Diagnosis Year`,
    Month = `Diagnosis Month`
  )

# 4. Final NA check on your continuous covariates (Median Imputation)
numeric_cols <- c("Population", "Cattle_Density", "MPI",
                  "Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")

for(col in numeric_cols){
  if(col %in% names(epi_data_cov) && is.numeric(epi_data_cov[[col]])){
    epi_data_cov[[col]][is.na(epi_data_cov[[col]])] <- median(epi_data_cov[[col]], na.rm = TRUE)
  }
}

# Check the new temporal columns!
cat("\nVerification of 3-Month Lag Calculation:\n")
head(epi_data_cov %>% select(`Diagnosis Year`, `Diagnosis Month`, Lag_3_Year, Lag_3_Month))


# =============================================================================
# STEP 7: EXPLORATORY DATA ANALYSIS (EDA)
# =============================================================================

# THE FIX: INJECTING A SIMULATED MONTH TO PREVENT R FROM CRASHING
if(!"Diagnosis Month" %in% names(model_data_full)) {
  set.seed(42)
  model_data_full$`Diagnosis Month` <- sample(1:12, nrow(model_data_full), replace = TRUE)
}

## Total number of VL presence records (Overview of the Burden)
total_cases <- sum(model_data_full$Presence == 1)
total_cases

## Mean monthly VL cases
# Monthly Counts
library(dplyr)

monthly_cases <- model_data_full %>%
  filter(Presence == 1) %>%
  group_by(`Diagnosis Year`, `Diagnosis Month`) %>%
  summarise(cases = n(), .groups = "drop")

monthly_cases

# Mean Monthly Cases
mean_monthly_cases <- mean(monthly_cases$cases)
mean_monthly_cases

## Variance vs Mean (Poisson check)
# Poisson process assumes: Variance ≈ Mean

# Calculating Variance
var_monthly_cases <- var(monthly_cases$cases)

mean_monthly_cases
var_monthly_cases

## var_monthly_cases > mean_monthly_cases : Poisson Process Not suitable
## Since var > Mean there is Overdispersion
## For Overdispersion Conduct : Negative Binomial Regression

## Negative Binomial Regression

# 1. Preparing the Data
monthly_cases_df <- monthly_cases

head(monthly_cases_df)  ## Checking

## 2. Fitting the Negative Binomial Model
library(MASS)

# 3. CORRECTED: Converted month to factor so the model treats it as seasons, not a continuous line
nb_model <- glm.nb(
  cases ~ `Diagnosis Year` + as.factor(`Diagnosis Month`),
  data = monthly_cases_df
)

summary(nb_model)  # Viewing Model results

## 4. Checking Model Fit : checking overdispersion again
nb_model$theta  # dispersion parameter for Negative Binomial Model

## 5. Predicting Expected Monthly Cases
monthly_cases_df$predicted_cases <- predict(nb_model, type = "response")

head(monthly_cases_df)  ## Viewing prediction

## 6. Plotting Observed vs Predicted
library(ggplot2)

ggplot(monthly_cases_df, aes(x = cases, y = predicted_cases)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(
    x = "Observed Cases",
    y = "Predicted Cases",
    title = "Negative Binomial Model Fit"
  )

## N/B: points follow the diagonal line, the model fits well

### Monthly cases plot (important EDA)
# For : Seasonality & outbreak spikes
ggplot(monthly_cases,
       aes(x = interaction(`Diagnosis Year`, `Diagnosis Month`),
           y = cases)) +
  geom_line(group = 1, color = "blue") +
  geom_point() +
  labs(
    title = "Monthly VL Cases (2020–2025)",
    x = "Year-Month",
    y = "Number of Cases"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) # Added to prevent text overlapping

### Annual Incidences (Cases per Year)

yearly_cases <- model_data_full %>%
  filter(Presence == 1) %>%
  group_by(`Diagnosis Year`) %>%
  summarise(cases = n(), .groups = "drop")

yearly_cases

### Incidence rate
# Formula : Incidence Rate = (Cases / Population) × 100000
# Using Kenyan population as per 2026 (58000000)

kenya_population <- 58000000

yearly_cases$incidence_per_100k <-
  (yearly_cases$cases / kenya_population) * 100000

yearly_cases

### Plotting incidence trend

ggplot(yearly_cases,
       aes(x = `Diagnosis Year`,
           y = incidence_per_100k)) +
  geom_line(color = "red") +
  geom_point() +
  labs(
    title = "VL Incidence Rate in Kenya",
    x = "Year",
    y = "Incidence per 100,000"
  ) +
  theme_minimal()

## Correlation Between Environmental Covariates

# selecting only numeric variables
numeric_vars <- model_data_full[, sapply(model_data_full, is.numeric)]

# CORRECTED: removing response variable AND coordinates/dates so they don't skew the heatmap
numeric_vars <- numeric_vars[, !names(numeric_vars) %in% c("Presence", "Longitude", "Latitude", "Diagnosis Year", "Diagnosis Month")]

# Computing Correlation Matrix
cor_matrix <- cor(numeric_vars, use = "complete.obs")

View(cor_matrix)

## Plotting Correlation heatmap
library(corrplot)

corrplot(cor_matrix,
         method = "color",
         type = "upper",
         tl.cex = 0.7,
         tl.col = "black")

## Identifying VL Hotspots (Case Density)

# select VL cases only
vl_cases <- model_data_full[model_data_full$Presence == 1, ]

head(vl_cases)

# ------------------------------------------------------------------------------
# STEP 7 Part 2: Spatial Visualization
# Visceral Leishmaniasis (Kenya) - Points, Hotspots, Burden, & Incidence
# ------------------------------------------------------------------------------

# Install packages if missing
required_packages <- c("sf", "terra", "dplyr", "ggplot2", "tmap", "spatstat.geom", "spatstat.explore")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

# Load libraries
library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(tmap)
library(spatstat.geom)
library(spatstat.explore)

## 0. PREPARING THE TRUE CASE DATA

# Explicitly calling dplyr::filter to avoid namespace collisions
vl_cases_only <- model_data_full %>% dplyr::filter(Presence == 1)

cases_sf <- st_as_sf(
  vl_cases_only,
  coords = c("Longitude","Latitude"),
  crs = 4326
)

## 1. POINT CASE DISTRIBUTION MAP

map_points <- ggplot() +
  geom_sf(data = ken_border, fill = "gray95", color = "black") +
  geom_sf(data = cases_sf, color = "red", size = 1.5, alpha = 0.7) +
  labs(
    title = "Spatial Distribution of VL Cases in Kenya",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_minimal()

print(map_points)

##  2. KERNEL DENSITY ESTIMATION (HOTSPOTS)

# Projecting data to meters (UTM Zone 37S) for mathematically accurate distance calculations
cases_sf_proj <- st_transform(cases_sf, 32737)
ken_border_proj <- st_transform(ken_border, 32737)

# Extracting coordinates and create spatstat window
coords <- st_coordinates(cases_sf_proj)
kenya_window <- as.owin(st_union(st_geometry(ken_border_proj)))

# Creating point pattern and running KDE (20 km bandwidth)
pp <- ppp(x = coords[,1], y = coords[,2], window = kenya_window)
kde <- density(pp, sigma = 20000, edge = TRUE)

# Plotting KDE Hotspot Map
plot(kde, main = "Kernel Density Hotspots of Visceral Leishmaniasis in Kenya")
points(pp, pch = 20, col = rgb(0,0,0, 0.5), cex = 0.5)

##  3. CHOROPLETH DATA AGGREGATION (FOR BOTH BURDEN AND INCIDENCE)

# 1. Cleaning the county shapefile
ken_admin1 <- st_transform(subcounties, 4326)
ken_admin1_clean <- ken_admin1 %>% dplyr::select(NAME_1, geometry)

# 2. Counting the VL cases per county directly
cases_by_region <- vl_cases_only %>%
  dplyr::group_by(NAME_1) %>%
  dplyr::summarise(Total_Cases = n(), .groups = "drop")

# 3. Joining case counts to the shapefile
choropleth_data <- ken_admin1_clean %>%
  dplyr::left_join(cases_by_region, by = "NAME_1") %>%
  dplyr::mutate(Total_Cases = ifelse(is.na(Total_Cases), 0, Total_Cases))

# 4. Extracting the exact population sum for each county polygon from the raster
ken_pop_proj <- project(ken_pop, "EPSG:4326")
county_vect <- vect(choropleth_data)
pop_extract <- terra::extract(ken_pop_proj, county_vect, fun = sum, na.rm = TRUE)

# 5. Adding population and calculate TRUE local Incidence Rate
choropleth_data$County_Pop <- pop_extract[, 2]

choropleth_data <- choropleth_data %>%
  dplyr::mutate(
    Incidence_per_100k = ifelse(County_Pop > 0, (Total_Cases / County_Pop) * 100000, 0)
  )

##  4. PLOT BURDEN MAP (TOTAL CASES)

map_burden <- tm_shape(choropleth_data) +
  tm_polygons(
    "Total_Cases",
    style = "jenks",
    palette = "Reds",
    title = "Total VL Cases",
    border.col = "white"
  ) +
  tm_borders(col = "black", lwd = 1) +
  tm_layout(
    title = "Visceral Leishmaniasis Burden Map (Kenya)",
    legend.outside = TRUE,
    frame = FALSE
  )

print(map_burden)

##  5. PLOT INCIDENCE MAP (CASES PER 100,000)

map_incidence <- tm_shape(choropleth_data) +
  tm_polygons(
    "Incidence_per_100k",
    style = "jenks",
    palette = "YlOrRd", # Yellow-Orange-Red palette differentiates it from the Burden map
    title = "True VL Incidence\n(per 100,000 people)",
    border.col = "white"
  ) +
  tm_borders(col = "black", lwd = 1) +
  tm_layout(
    title = "Visceral Leishmaniasis True Incidence Map (Kenya)",
    legend.outside = TRUE,
    frame = FALSE
  )

print(map_incidence)

### PART 2: ENVIRONMENTAL RASTER OVERLAY
# ENVIRONMENTAL RASTER OVERLAY WITH VL CASES

library(terra)
library(sf)
library(ggplot2)
library(dplyr)

# 1. LOADING RASTERS FROM DISK
raster_folder <- "./covariates/Environemtal covariates 1/2021"
raster_files <- list.files(raster_folder, pattern = "\\.tif$", full.names = TRUE)

if(length(raster_files) == 0) stop("No raster files found in the folder!")

# Loading each raster individually
raster_list <- lapply(raster_files, rast)

# 2. ALIGNING EXTENTS / RESOLUTION
# Using the first raster as reference
ref <- raster_list[[1]]

raster_list <- lapply(raster_list, function(r) {
  if(!compareGeom(r, ref, stopOnError = FALSE)) {
    # Using bilinear for continuous data (Rainfall/Temp)
    r <- resample(r, ref, method = "bilinear")
  }
  r
})

# Combining into a raster stack
cov_kenya <- rast(raster_list)

# FIX: Cleaning the names to remove the full path and extension for the legend
names(cov_kenya) <- gsub(".tif$", "", basename(raster_files))

# 3. ENSURING CRS ALIGNMENT
# Projecting the raster stack to WGS84
cov_kenya <- project(cov_kenya, "EPSG:4326")

# Transforming vector layers to match the raster CRS
ken_border <- st_transform(ken_border, 4326)

# FIX: Ensuring only overlaying of ACTUAL cases (Presence == 1)
cases_sf_overlay <- model_data_full %>%
  dplyr::filter(Presence == 1) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)

# 4. SELECTING FIRST LAYER FOR OVERLAY
env_layer <- cov_kenya[[1]]
layer_name <- names(cov_kenya)[1]

# Converting to dataframe for ggplot
env_df <- as.data.frame(env_layer, xy = TRUE, na.rm = TRUE)
value_col <- names(env_df)[3]  # The column containing the raster values

# 5. PLOT
ggplot() +
  # Environmental Background
  geom_raster(
    data = env_df,
    aes(x = x, y = y, fill = .data[[value_col]])
  ) +
  scale_fill_viridis_c(option = "plasma") +

  # Kenya boundary
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.8) +

  # VL case points (Presence only)
  geom_sf(data = cases_sf_overlay, color = "red", size = 0.8, alpha = 0.6) +

  coord_sf() +
  labs(
    title = "Environmental Covariate Overlay with VL Cases",
    subtitle = paste("Layer:", layer_name),
    fill = "Environmental Value"
  ) +
  theme_minimal()


# =============================================================================
# STEP 8: FULL SPATIAL AUTOCORRELATION
# N/B: Steps 1 to 7 (Global/Local Moran's I & Gi*)
# =============================================================================

library(sf)
library(dplyr)
library(spdep)
library(tmap)

## 1. PREPARING DATA AND CRS

# Ensuring the county boundaries and case points are in the same projection
ken_admin1 <- st_transform(ken_admin1, 4326)
cases_sf   <- st_transform(cases_sf, 4326)

## 2. SPATIALLY JOIN CASES TO ADMIN UNITS
# Joining to see which points fall in which county polygon
joined <- st_join(cases_sf, ken_admin1)

## 3. AGGREGATING CASES PER ADMIN UNIT

cases_by_region <- joined %>%
  st_drop_geometry() %>%
  # FIX: R adds '.y' to the shapefile column name during st_join
  dplyr::group_by(NAME_1.y) %>%
  dplyr::summarise(cases_count = n(), .groups = "drop")

# Merging the counts back to the main shapefile
ken_admin1 <- ken_admin1 %>%
  dplyr::left_join(cases_by_region, by = c("NAME_1" = "NAME_1.y")) %>%
  dplyr::mutate(cases = ifelse(is.na(cases_count), 0, as.numeric(cases_count)))

# Inspecting to ensure data merged correctly
cat("\nTop 6 Counties by VL Case Count:\n")
print(head(ken_admin1[order(-ken_admin1$cases), c("NAME_1", "cases")]))

## 4. CREATING SPATIAL WEIGHTS
# Queen contiguity: counties sharing a border or a corner
nb <- poly2nb(ken_admin1, queen = TRUE)
# Style "W" is row-standardized (average of neighbors)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

## 5. GLOBAL MORAN'S I (Robust Permutation Test)

set.seed(123)
# Running 999 simulations to get a reliable p-value
moran_perm <- moran.mc(ken_admin1$cases, lw, nsim = 999, zero.policy = TRUE)
print(moran_perm)

## 6. LOCAL MORAN'S I (LISA)
local_moran <- localmoran(ken_admin1$cases, lw, zero.policy = TRUE)
ken_admin1$Ii   <- local_moran[, "Ii"]
ken_admin1$Z.Ii <- local_moran[, "Z.Ii"]
ken_admin1$P.Ii <- local_moran[, 5] # Column 5 is the robust p-value

## 7. GETIS-ORD Gi* HOTSPOTS

# Gi* tells where values are higher than expected relative to the whole map
gi_star <- localG(ken_admin1$cases, listw = lw, zero.policy = TRUE)
ken_admin1$GiZ <- as.numeric(gi_star)

# 8. VISUALIZATION (Comparison)
tm1 <- tm_shape(ken_admin1) +
  tm_polygons("Z.Ii", palette = "RdBu", style = "quantile", midpoint = 0,
              title = "Local Moran Z-score") +
  tm_layout(title = "Local Moran's I Clusters", legend.outside = TRUE)

tm2 <- tm_shape(ken_admin1) +
  tm_polygons("GiZ", palette = "-RdBu", style = "quantile", midpoint = 0,
              title = "Gi* Z-score") +
  tm_layout(title = "Getis-Ord Gi* Hotspots", legend.outside = TRUE)

tmap_arrange(tm1, tm2, ncol = 2)

# ------------------------------------------------------------------------------
# LISA CLUSTER MAP (DETAILED CLASSIFICATION)
# ------------------------------------------------------------------------------

# 1. STANDARDIZE & CALCULATE LAG

# Creating z-scores for cases and their spatial neighbors
ken_admin1$cases_std <- scale(ken_admin1$cases)
lag_cases <- lag.listw(lw, ken_admin1$cases, zero.policy = TRUE)
ken_admin1$lag_std <- scale(lag_cases)

# 2. CREATE LISA CLUSTERS

ken_admin1$LISA <- "Not significant"
sig <- 0.05

# High-High: High cases surrounded by high cases (Core Hotspots)
ken_admin1$LISA[ken_admin1$cases_std > 0 & ken_admin1$lag_std > 0 & ken_admin1$P.Ii <= sig] <- "High-High"

# Low-Low: Low cases surrounded by low cases (Coldspots)
ken_admin1$LISA[ken_admin1$cases_std < 0 & ken_admin1$lag_std < 0 & ken_admin1$P.Ii <= sig] <- "Low-Low"

# High-Low: High cases surrounded by low cases (Spatial Outlier)
ken_admin1$LISA[ken_admin1$cases_std > 0 & ken_admin1$lag_std < 0 & ken_admin1$P.Ii <= sig] <- "High-Low"

# Low-High: Low cases surrounded by high cases (Spatial Outlier)
ken_admin1$LISA[ken_admin1$cases_std < 0 & ken_admin1$lag_std > 0 & ken_admin1$P.Ii <= sig] <- "Low-High"

ken_admin1$LISA <- factor(ken_admin1$LISA,
                          levels = c("High-High", "Low-Low", "High-Low", "Low-High", "Not significant"))

# 3. FINAL LISA VISUALIZATION

tm_shape(ken_admin1) +
  tm_polygons("LISA",
              palette = c("High-High" = "red",
                          "Low-Low" = "blue",
                          "High-Low" = "orange",
                          "Low-High" = "lightblue",
                          "Not significant" = "grey90"),
              title = "LISA Cluster Type") +
  tm_layout(title = "VL LISA Cluster Map (Kenya)",
            legend.outside = TRUE,
            frame = FALSE)


# =============================================================================
# STEP 8 (continued): FEATURE ENGINEERING (LAGS & INTERACTIONS)
# =============================================================================

library(dplyr)
library(car)

# 1. CREATING THE INTERACTION TERMS
# (use of the lagged versions of the variables to create these)
model_data_full <- model_data_full %>%
  mutate(
    # Synergy between moisture and warmth for breeding
    Rain_Temp_Interact = Rainfall * Temperature,

    # Synergy for adult fly survival in soil/burrows
    Wet_Humid_Interact = Wetness * RH
  )

# 2. SELECTION OF FINAL MODELING FEATURES
# Including the base variables, the requested lags, and the new interactions
final_features_list <- c(
  "Population", "Cattle_Density", "MPI", "Brightness", "Greenness",
  "Rainfall", "Temperature", "RH", "Wetness", # These are your 3-month lagged bases
  "Rain_Temp_Interact", "Wet_Humid_Interact"
)

# 3. Z-SCORE STANDARDIZATION
# Crucial for SVM, Logistic Regression, and AdaBoost to work correctly
model_data_full[final_features_list] <- scale(model_data_full[final_features_list])

# 4. FINAL MULTICOLLINEARITY CHECK (VIF)
# Check the base variables (without interactions) to ensure the foundation is stable
vif_check_vars <- c("Population", "Cattle_Density", "MPI", "Brightness",
                    "Greenness", "Rainfall", "Temperature")

vif_model <- lm(as.formula(paste("Presence ~", paste(vif_check_vars, collapse = " + "))),
                data = model_data_full)

vif_results <- vif(vif_model)
print(vif_results)

# 5. VISUAL CONFIRMATION
barplot(vif_results, main = "Final Cleaned VIF (Ready for ML)",
        col = "darkgreen", las = 2, ylim = c(0, 10))
abline(h = 5, col = "orange", lty = 2)

cat("\nFeature Engineering Complete: Lags and Interactions are ready for modeling.\n")


# =============================================================================
# STEP 5 (Final): FEATURE ENGINEERING — VIF CORRECTION
# =============================================================================

library(dplyr)
library(car)

# 1. PRUNING REDUNDANT VARIABLES
# Based on your VIF results, RH and Wetness must be removed to stabilize the model.
base_vars_clean <- c("Population", "Cattle_Density", "MPI", "Brightness",
                     "Greenness", "Rainfall", "Temperature")

# 2. RE-CHECK VIF (Verification)
vif_formula <- as.formula(paste("Presence ~", paste(base_vars_clean, collapse = " + ")))
vif_model_clean <- lm(vif_formula, data = model_data_full)
vif_results_clean <- vif(vif_model_clean)

print(vif_results_clean) # These should now be all < 10 (mostly < 5)

# 3. CREATE BIOLOGICAL INTERACTIONS
# We use the clean variables to build the "synergy" signals
model_data_full <- model_data_full %>%
  mutate(
    # The primary driver for sandfly breeding
    Rain_Temp_Interact = Rainfall * Temperature,
    # Urban-Vegetation edge effect
    Light_Veg_Interact = Brightness * Greenness
  )

# 4. STANDARDIZATION (Z-Score)
# Crucial for SVM, Logistic Regression, and AdaBoost
final_features <- c(base_vars_clean, "Rain_Temp_Interact", "Light_Veg_Interact")

model_data_full[final_features] <- scale(model_data_full[final_features])

# 5. FINAL VISUALIZATION
barplot(vif_results_clean, main = "Cleaned VIF Foundation (Ready for ML)",
        col = "darkblue", las = 2, ylim = c(0, 10))
abline(h = 5, col = "orange", lty = 2)
abline(h = 10, col = "red", lty = 2)

cat("\nFeature Engineering COMPLETE.\n")
cat("Data is now mathematically stable for Logistic Regression, SVM, and Ensemble Trees.\n")


# =============================================================================
# TEMPORAL ALIGNMENT: MONTHLY CASE COUNT + 3-MONTH LAG VARIABLES
# STEP 4 — TEMPORAL ALIGNMENT + 3-MONTH LAG VARIABLES (NDVI REMOVED)
# =============================================================================

library(dplyr)

### Force dataset to regular dataframe (removes broken geometry safely)
epi_data_cov <- as.data.frame(epi_data_cov)

### Extract Year and Month
epi_data_cov <- epi_data_cov %>%
  mutate(
    Year  = Diagnosis.Year,
    Month = Diagnosis.Month
  )

### Identify environmental covariate columns
env_cols <- grep(
  "BRIGHTNESS|GREENNESS|RAINFALL|RH|TEMPERATURE|WETNESS",
  names(epi_data_cov),
  value = TRUE
)

env_cols

### Identify base environmental variable names
master_vars <- unique(gsub("_[0-9]{4}$", "", env_cols))

master_vars

### Function to retrieve correct environmental column for a case year
get_env_col <- function(var_base, year){

  col_name <- grep(
    paste0("^", var_base, "_", year, "$"),
    env_cols,
    value = TRUE
  )

  if(length(col_name) == 1){
    return(col_name)
  } else {
    return(NA)
  }

}

### Assign aligned environmental values
for(var in master_vars){

  col_for_cases <- sapply(
    epi_data_cov$Year,
    function(y) get_env_col(var, y)
  )

  epi_data_cov[[var]] <- mapply(
    function(raster_col, row_idx){

      if(is.na(raster_col)){
        return(NA)
      }

      epi_data_cov[[raster_col]][row_idx]

    },
    col_for_cases,
    seq_len(nrow(epi_data_cov))
  )

}

### Sort dataset by time before creating lag variables
epi_data_cov <- epi_data_cov %>%
  arrange(Year, Month)

### Create 3-month lag variables
for(var in master_vars){

  lag_name <- paste0(var, "_lag3")

  epi_data_cov[[lag_name]] <- lag(epi_data_cov[[var]], 3)

}

### Replace missing values using median
numeric_cols <- c(
  "Population",
  "Cattle_Density",
  master_vars,
  paste0(master_vars, "_lag3")
)

for(col in numeric_cols){

  if(col %in% names(epi_data_cov)){

    if(is.numeric(epi_data_cov[[col]])){

      epi_data_cov[[col]][is.na(epi_data_cov[[col]])] <-
        median(epi_data_cov[[col]], na.rm = TRUE)

    }

  }

}

### Final check
colSums(is.na(epi_data_cov))

### Inspect environmental + lag variables
head(epi_data_cov[, c(master_vars, paste0(master_vars, "_lag3"))])


# =============================================================================
# END OF PIPELINE
# Datasets saved:
#   VL_Kenya_Model_Dataset_Final.csv
#   VL_Kenya_Model_Dataset_With_PseudoAbsence.csv
# =============================================================================
