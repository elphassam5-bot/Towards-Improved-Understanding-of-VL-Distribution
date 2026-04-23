##Setting Working Directory
setwd("C:/Users/ADMIN/Downloads/")

#Loading Required Packages
# Install if not already installed
install.packages(c("sf", "terra", "dplyr", "readr", "exactextractr"))

# Load libraries
library(sf)
library(terra)
library(dplyr)
library(readr)
library(exactextractr)

## Import Epidata csv file
library(readr)

# Correct full path
csv_path <- "C:/Users/ADMIN/Downloads/covariates/Kenya EpiData Complete.csv"

# Read the CSV
epidata <- read_csv(csv_path)

# Quick check
head(epidata)       # see the first few rows
str(epidata)        # see structure and column types

##2️⃣ Import Kenya Shapefiles
#A. Subcounty Boundary (Level 2)
# Path to shapefile
# Load libraries
library(sf)
library(terra)

# Path to sub-county shapefile
subcounty_shapefile <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"

# Read shapefile
subcounties <- st_read(subcounty_shapefile)

# Quick check
print(subcounties)      # see attributes and number of polygons
st_crs(subcounties)     # check coordinate reference system

# Optional: Plot subcounties
plot(subcounties["NAME_2"])  # replace NAME_2 with the field that has sub-county names

## Importing the Covariate Data

#Load the Libraries
library(terra)   # for raster handling
library(sf)      # for shapefiles
library(dplyr)   # for data manipulation

#list all the Raster File 
#The Enviromenta Covariates 1 & 2
# Folder paths
cov1 <- "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1/Environemtal covariates"
cov2 <- "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 2/Environemtal covariates"

# List all .tif files recursively
files1 <- list.files(cov1, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE)
files2 <- list.files(cov2, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE)

# Combine all raster paths
all_rasters <- c(files1, files2)
length(all_rasters)  # check total number of files

# Load Raster and Identify problem Files
# Load raster files into a list
raster_list <- lapply(all_rasters, rast)

# Check for problematic rasters
problem_files <- sapply(raster_list, function(r) {
  tryCatch({
    values(r, mat = FALSE)
    FALSE
  }, error = function(e) TRUE)
})

# Show problematic files
all_rasters[problem_files]

# Keep only good rasters
raster_list_clean <- raster_list[!problem_files]
length(raster_list_clean)

###CLEANING THE COVARIATES(RASTER FILES) DATA
#STEP 1: List All RAster Files
library(terra)

files1 <- list.files("covariates/Environemtal covariates 1",
                     pattern="\\.tif$",
                     full.names=TRUE,
                     recursive=TRUE)

files2 <- list.files("covariates/Environemtal covariates 2",
                     pattern="\\.tif$",
                     full.names=TRUE,
                     recursive=TRUE)

raster_files <- c(files1, files2)

length(raster_files)

raster_files  ##Showing All File Names

##Showing Only File Names (Cleaned, Without Full Path)
basename(raster_files)

##Checking for Duplicates
sum(duplicated(basename(raster_files)))

##hecking for True Unique Names
unique_names <- unique(basename(raster_files))
length(unique_names)
unique_names

##PART 1 — Jitter Coordinates (±0.00005)
set.seed(123)  # reproducible

cases_df$longitude_jit <- jitter(cases_df$longitude, amount = 0.00005)
cases_df$latitude_jit  <- jitter(cases_df$latitude,  amount = 0.00005)







#4️⃣ Align Rasters to a Reference
#Rasters must have the same extent, resolution, and CRS to be stacked
# Choose the first raster as reference
reference <- raster_list_clean[[1]]

# Align all rasters
aligned_list <- lapply(raster_list_clean, function(r) {
  # Reproject if CRS differs
  if (crs(r) != crs(reference)) {
    r <- project(r, reference)
  }
  # Resample to match reference grid
  resample(r, reference, method = "bilinear")
})

# Stack rasters
env_stack <- rast(aligned_list)
env_stack
nlyr(env_stack)  # check number of layers

#5️⃣ Crop and Mask to Kenya Subcounties
# Crop and mask
aligned <- lapply(aligned_list, function(r) {
  r_crop <- crop(r, subcounties)
  r_mask <- mask(r_crop, subcounties)
  return(r_mask)
})

# Stack the cleaned and aligned rasters
env_stack_clean <- rast(aligned)
env_stack_clean

#6️⃣N/B: Now env_stack_clean contains only valid, aligned raster layers cropped to Kenya sub-counties.
# And can now extract raster values to your epidata points using extract() or exact_extract() from exactextractr.

#Linking EpiData points with cleaned Environmental Covariates for  Dateset to be ready for Analysis
#1️⃣ Load Required Libraries
library(terra)          # raster handling
library(sf)             # shapefiles
library(dplyr)          # data manipulation
library(exactextractr)  # precise raster extraction

#2️⃣ Convert epidata to Spatial Points
#Convert it into an sf object with the same CRS as the raster stack
# Convert to sf object
epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"),
  crs = 4326  # WGS 84, same as your rasters
)

# Quick check
head(epidata_sf)

#3️⃣ Extract Raster Values for Each Point
#We can use terra::extract() or exactextractr::exact_extract()

## Step 1: Make sure your rasters are on disk and not corrupted
#Check if TIF file Exist
# List all rasters
raster_files1 <- list.files(
  "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1/Environemtal covariates",
  pattern = "\\.tif$",
  full.names = TRUE,
  recursive = TRUE
)

raster_files2 <- list.files(
  "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 2/Environemtal covariates",
  pattern = "\\.tif$",
  full.names = TRUE,
  recursive = TRUE
)

all_rasters <- c(raster_files1, raster_files2)
length(all_rasters)   # should match how many files you expect

#Step 2: Remove the known problematic files
problem_files <- c(
  "2022/greenness.tif",
  "2024/greenness.tif",
  "2025/wetness.tif"
)

all_rasters_clean <- all_rasters[!grepl(paste(problem_files, collapse="|"), all_rasters)]
length(all_rasters_clean)  # should be slightly fewer than total

#Step 3: Load the rasters without stacking everything in memory
library(terra)

# Load rasters one by one into a list
raster_list <- lapply(all_rasters_clean, rast)

# Optional: check the first raster
raster_list[[1]]

##Step 4: Align rasters to a reference
# Use the first raster as reference
template <- raster_list[[1]]

aligned_list <- lapply(raster_list, function(r) {
  if (!compareGeom(r, template, stopOnError = FALSE)) {
    r <- resample(r, template, method = "bilinear")
  }
  r
})

# Stack after alignment
env_stack_clean <- rast(aligned_list)
env_stack_clean

##Step 5: Convert your epi data to sf points
library(sf)
epidata_sf <- st_as_sf(epidata, coords = c("Longitude", "Latitude"), crs = 4326)

##Step 6: Extract raster values
library(terra)

# Extract values at point locations
raster_values <- terra::extract(env_stack_clean, vect(epidata_sf))

# Combine with original epi data
epidata_raster <- cbind(epidata, raster_values[, -1])


head(epidata_raster)


# ==============================================================================
# PURPOSE: Load EpiData, clean/align raster covariates, and extract values.
# NOTE: Optimized raster handling to avoid previous pointer and "no space" issues.
# ==============================================================================
# ───────────────────────────────────────────────────────────────
# FULL R SCRIPT: Prepare Epi Data with Environmental Covariates
# ───────────────────────────────────────────────────────────────

# 1️⃣ Set working directory
setwd("C:/Users/ADMIN/Downloads/")

# 2️⃣ Load required libraries
install.packages(c("terra", "sf", "readr", "dplyr"), dependencies = TRUE)
library(terra)
library(sf)
library(readr)
library(dplyr)

# 3️⃣ Load epi data
csv_path <- "C:/Users/ADMIN/Downloads/covariates/Kenya EpiData Complete.csv"
epidata <- read_csv(csv_path)

# Quick check
head(epidata)
str(epidata)

# Convert epi data to sf points
epidata_sf <- st_as_sf(epidata, coords = c("Longitude", "Latitude"), crs = 4326)

# 4️⃣ List raster files from both covariate folders
raster_files1 <- list.files(
  "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1/Environemtal covariates",
  pattern = "\\.tif$",
  full.names = TRUE,
  recursive = TRUE
)
raster_files2 <- list.files(
  "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 2/Environemtal covariates",
  pattern = "\\.tif$",
  full.names = TRUE,
  recursive = TRUE
)

all_rasters <- c(raster_files1, raster_files2)

# 5️⃣ Remove known problematic files
problem_files <- c("2022/greenness.tif", "2024/greenness.tif", "2025/wetness.tif")
all_rasters_clean <- all_rasters[!grepl(paste(problem_files, collapse = "|"), all_rasters)]
length(all_rasters_clean)  # confirm number of files

# 6️⃣ Load rasters as a list
raster_list <- lapply(all_rasters_clean, rast)

# 7️⃣ Align rasters to a reference (first raster)
template <- raster_list[[1]]

aligned_list <- lapply(raster_list, function(r) {
  # Reproject if geometry differs
  if (!compareGeom(r, template, stopOnError = FALSE)) {
    r <- project(r, template)
  }
  # Resample to template grid
  if (!all(res(r) == res(template))) {
    r <- resample(r, template, method = "bilinear")
  }
  r
})

# 8️⃣ Stack aligned rasters
env_stack_clean <- rast(aligned_list)
env_stack_clean  # check summary

# 9️⃣ Extract raster values at epi point locations
raster_values <- terra::extract(env_stack_clean, vect(epidata_sf))

# 10️⃣ Combine raster values with epi data
epidata_raster <- cbind(epidata, raster_values[, -1])  # remove ID column added by extract
head(epidata_raster)

# 11️⃣ Optional: Save combined dataset for analysis
write_csv(epidata_raster, "C:/Users/ADMIN/Downloads/covariates/epidata_with_covariates.csv")

# ───────────────────────────────────────────────────────────────
# ✅ Ready for analysis: epidata_raster contains epi data + raster covariates
# ───────────────────────────────────────────────────────────────

# ───────────────────────────────────────────────────────────────
# FULL R SCRIPT: Prepare Epi Data with Environmental Covariates
# ───────────────────────────────────────────────────────────────

# 1️⃣ Set working directory
setwd("C:/Users/ADMIN/Downloads/")

# 2️⃣ Load required libraries
if(!require(terra)) install.packages("terra", dependencies = TRUE)
if(!require(sf)) install.packages("sf", dependencies = TRUE)
if(!require(readr)) install.packages("readr", dependencies = TRUE)
if(!require(dplyr)) install.packages("dplyr", dependencies = TRUE)

library(terra)
library(sf)
library(readr)
library(dplyr)

# 3️⃣ Load epi data
csv_path <- "C:/Users/ADMIN/Downloads/covariates/Kenya EpiData Complete.csv"
epidata <- read_csv(csv_path, show_col_types = FALSE)

# Convert epi data to sf points
epidata_sf <- st_as_sf(epidata, coords = c("Longitude", "Latitude"), crs = 4326)

# 4️⃣ List raster files from both covariate folders
raster_files1 <- list.files(
  "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1/Environemtal covariates",
  pattern = "\\.tif$", full.names = TRUE, recursive = TRUE
)
raster_files2 <- list.files(
  "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 2/Environemtal covariates",
  pattern = "\\.tif$", full.names = TRUE, recursive = TRUE
)

all_rasters <- c(raster_files1, raster_files2)

# 5️⃣ Remove known problematic files
problem_files <- c("2022/greenness.tif", "2024/greenness.tif", "2025/wetness.tif")
all_rasters_clean <- all_rasters[!grepl(paste(problem_files, collapse = "|"), all_rasters)]
length(all_rasters_clean)  # confirm number of files

# 6️⃣ Load rasters as a list safely
raster_list <- lapply(all_rasters_clean, function(x) {
  tryCatch({
    rast(x)
  }, error = function(e) {
    message("Error loading: ", x)
    return(NULL)
  })
})
raster_list <- raster_list[!sapply(raster_list, is.null)]

# 7️⃣ Align rasters to reference (first raster)
template <- raster_list[[1]]
aligned_list <- lapply(raster_list, function(r) {
  if (!compareGeom(r, template, stopOnError = FALSE)) {
    r <- project(r, template)
  }
  if (!all(res(r) == res(template))) {
    r <- resample(r, template, method = "bilinear")
  }
  r
})

# 8️⃣ Stack aligned rasters
env_stack_clean <- rast(aligned_list)

# 9️⃣ Crop and mask rasters to Kenya sub-counties
subcounties_path <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"
subcounties <- st_read(subcounties_path)
env_stack_crop <- crop(env_stack_clean, vect(subcounties))
env_stack_mask <- mask(env_stack_crop, vect(subcounties))

# 10️⃣ Extract raster values at epi point locations
raster_values <- terra::extract(env_stack_mask, vect(epidata_sf))
raster_values <- raster_values[, -1]  # remove ID column added by extract

# 11️⃣ Combine raster values with epi data
epidata_raster <- cbind(epidata, raster_values)
head(epidata_raster)

# 12️⃣ Save combined dataset for analysis
write_csv(epidata_raster, "C:/Users/ADMIN/Downloads/covariates/epidata_with_covariates.csv")

# 13️⃣ Optional: Quick plot of epi points on sub-counties
library(ggplot2)
ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_sf, aes(color = factor(`Diagnosis Year`)), size = 1, alpha = 0.7) +
  labs(title = "Epidemiological Points on Kenya Sub-Counties", color = "Diagnosis Year") +
  theme_minimal()

library(ggplot2)

ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_sf, aes(color = factor(`Diagnosis Year`)), size = 0.5) +
  labs(title = "Epidemiological Points on Kenya Sub-Counties", color = "Diagnosis Year") +
  theme_minimal()

set.seed(123)
epidata_sample <- epidata_sf %>% sample_n(1000)  # randomly pick 1000 points

ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_sample, aes(color = factor(`Diagnosis Year`)), size = 0.8) +
  labs(title = "Sample of Epidemiological Points on Kenya Sub-Counties", color = "Diagnosis Year") +
  theme_minimal()

plot(st_geometry(subcounties), col = "lightblue", border = "darkblue")
plot(st_geometry(epidata_sf), add = TRUE, col = "red", pch = 16, cex = 0.5)

##Cropping the cases and Time to Kenya boundaries and from (2020 - 2025)
#Step 1: Load Kenya Boundary (Country Level)
library(sf)
library(dplyr)

# Load Kenya sub-counties (Kenya boundary)
subcounties_path <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"
subcounties <- st_read(subcounties_path)

# Ensure CRS matches epi data
st_crs(subcounties)
st_crs(epidata_sf)

# If different, transform epi data
epidata_sf <- st_transform(epidata_sf, st_crs(subcounties))

#Step 2: Keep Only Points Inside Kenya
# Keep only points that fall inside Kenya polygons
epidata_kenya <- st_join(epidata_sf, subcounties, join = st_within)

# Remove points that did not match any sub-county
epidata_kenya <- epidata_kenya %>%
  filter(!is.na(NAME_2))   # NAME_2 is sub-county name column

nrow(epidata_sf)      # before
nrow(epidata_kenya)   # after

##Step 3: Filter Years 2020–2025 Only
epidata_kenya_2020_2025 <- epidata_kenya %>%
  filter(`Diagnosis Year` >= 2020 &
           `Diagnosis Year` <= 2025)

table(epidata_kenya_2020_2025$`Diagnosis Year`)

##Step 5: Quick Plot to Confirm
library(ggplot2)

library(ggplot2)

ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_kenya_2020_2025, color = "red", size = 0.6) +
  labs(title = "Kenya Cases (2020–2025 Only)") +
  theme_minimal()

library(ggplot2)

ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(
    data = epidata_kenya_2020_2025,
    aes(color = factor(`Diagnosis Year`)),  # map color to year
    size = 0.6
  ) +
  labs(
    title = "Sample of Epidemiological Points in Kenya Sub-Counties",
    color = "Diagnosis Year"
  ) +
  theme_minimal()

###LOADING THE SOCIOECONOMIC DATA AND VISUALIZING THE 
##POPULATION DENSITY (Worldpop hub)
# Path and filename
pop_path <- file.path(covariates_path, "ken_pop_2025_CN_100m_R2025A_v1.tif")

if (file.exists(pop_path)) {
  ken_pop_raster <- rast(pop_path)
  ken_border <- geodata::gadm(country = "KEN", level = 0, path = covariates_path)
  
  # Crop and Mask
  ken_pop_final <- crop(ken_pop_raster, ken_border)
  ken_pop_final <- mask(ken_pop_final, ken_border)
  
  message("1. Population density loaded: 'ken_pop_final'")
  plot(ken_pop_final, main = "Kenya Population Density (2025)")
}

##LIVESTOCK-(Cattle) DENSITY (FAO.ORG)
# Path and filename (Adjust name if your downloaded file differs)
cattle_path <- file.path(covariates_path, "5_Ct_2015_Da.tif") 

if (file.exists(cattle_path)) {
  ken_cattle_raster <- rast(cattle_path)
  
  # Crop and Mask using the same border
  ken_cattle_final <- crop(ken_cattle_raster, ken_border)
  ken_cattle_final <- mask(ken_cattle_final, ken_border)
  
  message("2. Cattle density loaded: 'ken_cattle_final'")
  plot(ken_cattle_final, main = "Kenya Cattle Density (VL Vector Habitat)")
}

##POVERTY INDEX(Kenya MPI and Partial indices (csv))
# Path and filename
poverty_path <- file.path(covariates_path, "ken_mpi.csv")

if (file.exists(poverty_path)) {
  ken_poverty <- read.csv(poverty_path)
  
  message("3. Poverty Index loaded: 'ken_poverty'")
  # Quick barplot of the first 10 counties to verify
  barplot(ken_poverty$MPI[1:10], names.arg = ken_poverty$County[1:10], 
          las=2, col="orange", main="Sample Poverty Index (MPI)")
}

##HUMAN MOBILITY(CSV)
#google.com/covid19/mobility/
# Path and filename
mobility_path <- file.path(covariates_path, "Global_Mobility_Report.csv")

if (file.exists(mobility_path)) {
  # Filtering for Kenya immediately to avoid memory lag
  library(dplyr)
  ken_mobility <- read.csv(mobility_path) %>% filter(country_region == "Kenya")
  
  message("4. Kenya Mobility data loaded: 'ken_mobility'")
  # Simple plot of mobility to 'Parks' (grazing areas) for a sample county
  sample_data <- filter(ken_mobility, sub_region_1 == "Baringo County")
  plot(as.Date(sample_data$date), sample_data$parks_percent_change_from_baseline, 
       type="l", col="blue", main="Baringo: Movement to Grazing Lands")
}

##Visualization (spacial comparisoon between Cattle density and population density)
# Map 1: Cattle Density (Environmental Reservoir)
# 1. Setup Environment
if (!require("pacman")) install.packages("pacman")
pacman::p_load(terra, geodata, dplyr, ggplot2, tidyterra, patchwork, readxl)

# 2. Define Path and Base Map
covariates_path <- "C:/Users/ADMIN/Downloads/covariates"
# Get Kenya border once to use for all layers
ken_border <- gadm(country = "KEN", level = 0, path = covariates_path)

# --- LOAD & PROCESS ALL COVARIATES ---

# A. Population Density (100m)
pop_path <- file.path(covariates_path, "ken_pop_2025_CN_100m_R2025A_v1.tif")
if (file.exists(pop_path)) {
  ken_pop <- rast(pop_path) %>% crop(ken_border) %>% mask(ken_border)
  names(ken_pop) <- "Population"
}

# B. Cattle Density (GLW4)
# Searching for any .tif that isn't the population file to find Cattle
cattle_file <- list.files(covariates_path, pattern = "\\.tif$", full.names = TRUE)
cattle_file <- cattle_file[!grepl("pop", cattle_file)][1] 

if (!is.na(cattle_file)) {
  ken_cattle <- rast(cattle_file) %>% crop(ken_border) %>% mask(ken_border)
  # Match resolution of Cattle to Population for comparison
  ken_cattle <- resample(ken_cattle, ken_pop) 
  names(ken_cattle) <- "Cattle_Density"
}

# C. Poverty Index (CSV)
pov_path <- file.path(covariates_path, "ken_mpi.csv")
if (file.exists(pov_path)) {
  ken_poverty <- read.csv(pov_path)
}

# D. Mobility Report (CSV)
mob_path <- file.path(covariates_path, "Global_Mobility_Report.csv")
if (file.exists(mob_path)) {
  ken_mobility <- read.csv(mob_path) %>% filter(country_region == "Kenya")
}

# --- VISUALIZATION DASHBOARD ---

map1 <- ggplot() +
  geom_spatraster(data = ken_cattle) +
  scale_fill_viridis_c(trans = "log10", na.value = "transparent", name = "Cattle", option = "mako") +
  labs(title = "Cattle Density (Log)", subtitle = "Vector Reservoir Proxy") +
  theme_minimal()

map2 <- ggplot() +
  geom_spatraster(data = ken_pop) +
  scale_fill_viridis_c(trans = "log10", na.value = "transparent", name = "Pop", option = "rocket") +
  labs(title = "Population 2025 (Log)", subtitle = "Human Host Distribution") +
  theme_minimal()

# Display the side-by-side Dashboard
(map1 | map2) + 
  plot_annotation(title = "Kenya Visceral Leishmaniasis Distribution Analysis",
                  caption = "Data Source: WorldPop, FAO GLW4, and KNBS")

