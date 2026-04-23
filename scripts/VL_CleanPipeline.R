# PROJECT: The Epidemiology of Visceral Leishmaniasis: 
#          Uncovering Transmission Dynamics

# DESCRIPTION: Full analytical pipeline from raw data to modelling dataset


# Section 1: Load all required libraries 
# Install any missing packages before loading
packages <- c("sf", "terra", "dplyr", "ggplot2", "readr")

installed <- packages %in% rownames(installed.packages())
if (any(!installed)) {
  install.packages(packages[!installed])
}

library(sf)       # Vector spatial data (shapefiles, points)
library(terra)    # Raster spatial data operations
library(dplyr)    # Data manipulation
library(ggplot2)  # Visualisation
library(readr)    # Fast CSV reading

cat("All libraries loaded successfully\n")


# Section 2: Set Working Directory
setwd("C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/outputs")
cat("Working directory set to:", getwd(), "\n")


# Section 3: Load Epidemiological Data
csv_path <- "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/Kenya EpiData Complete.csv"
epidata <- read_csv(csv_path)

# Standardise column names by replacing spaces with dots
names(epidata) <- gsub(" ", ".", names(epidata))

# Confirm new column names
cat("Standardised column names:\n")
print(names(epidata))

# Quick checks
cat("Total records loaded:", nrow(epidata), "\n")
cat("Column names:\n")
print(names(epidata))
head(epidata)


# Section 4: Load Shapefiles
kenya_0 <- st_read("C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/shapefiles_folder/Shapesfiles/gadm41_KEN_0.shp")
kenya_1 <- st_read("C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/shapefiles_folder/Shapesfiles/gadm41_KEN_1.shp")
kenya_2 <- st_read("C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/shapefiles_folder/Shapesfiles/gadm41_KEN_2.shp")

cat("Shapefiles loaded successfully\n")
cat("Number of counties (kenya_1):", nrow(kenya_1), "\n")
cat("Number of sub-counties (kenya_2):", nrow(kenya_2), "\n")


# Section 5: Load and Filter Raster Files
# List only properly named raster files excluding NDVI and aux.xml files
raster_files <- list.files(
  path = "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/covariates_folder/Environemtal covariates",
  pattern = "^[A-Z][a-zA-Z]+_[0-9]{4}\\.tif$",
  recursive = TRUE,
  full.names = TRUE
)

# Remove NDVI files per supervisor instruction
raster_files <- raster_files[!grepl("NDVI", raster_files)]

cat("Total raster files after removing NDVI:", length(raster_files), "\n")
print(basename(raster_files))

# Check all files in the 2025 folder regardless of naming pattern
list.files(
  path = "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/covariates_folder/Environemtal covariates/2025",
  full.names = FALSE,
  recursive = TRUE
)

# Section 5b: Rename 2025 lowercase rasters to match naming convention
path_2025 <- "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/covariates_folder/Environemtal covariates/2025"

# Define the renaming pairs — old name to new name
files_to_rename <- list(
  "brightness.tif" = "Brightness_2025.tif",
  "greenness.tif"  = "Greenness_2025.tif",
  "wetness.tif"    = "Wetness_2025.tif"
)

# Rename each file
for (old_name in names(files_to_rename)) {
  old_path <- file.path(path_2025, old_name)
  new_path <- file.path(path_2025, files_to_rename[[old_name]])
  
  if (file.exists(old_path)) {
    file.rename(old_path, new_path)
    cat("Renamed:", old_name, "to", files_to_rename[[old_name]], "\n")
  } else {
    cat("File not found:", old_name, "\n")
  }
}

# Re-run the raster file listing to confirm all 36 files are now picked up
raster_files <- list.files(
  path = "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/covariates_folder/Environemtal covariates",
  pattern = "^[A-Z][a-zA-Z]+_[0-9]{4}\\.tif$",
  recursive = TRUE,
  full.names = TRUE
)


# Remove NDVI files per Maurine's instruction
raster_files <- raster_files[!grepl("NDVI", raster_files)]

cat("Total raster files after renaming:", length(raster_files), "\n")
print(basename(raster_files))

tack_kenya) <- names(raster_stack_by_year)

cat("Cropping complete\n")
cat("Layers per year after masking:", sapply(raster_stack_kenya, nlyr), "\n")


# Section 9: Epidata Processing
# Convert full epidata to spatial object
epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"),
  crs = 4326,
  remove = FALSE
)

# Step 1: Crop to Kenya boundary first
epidata_kenya <- epidata_sf[
  st_within(epidata_sf, st_union(kenya_0), sparse = FALSE), ]

cat("Records before Kenya crop:", nrow(epidata_sf), "\n")
cat("Records after Kenya crop:", nrow(epidata_kenya), "\n")

# Step 2: Filter
# Section 6: Load and Align All Rasters

# Load all 36 rasters into a list
raster_list <- lapply(raster_files, rast)

# Use first raster as alignment reference template
reference_raster <- raster_list[[1]]

# Align all rasters to the reference grid to correct floating point mismatches
raster_list_aligned <- lapply(raster_list, function(r) {
  if (!compareGeom(r, reference_raster, stopOnError = FALSE)) {
    resample(r, reference_raster, method = "bilinear")
  } else {
    r
  }
})

# Confirm all rasters now share identical dimensions
dims_check <- sapply(raster_list_aligned, function(r) paste(nrow(r), ncol(r)))
cat("Unique dimensions after alignment:", length(unique(dims_check)), "\n")
cat("Total aligned rasters:", length(raster_list_aligned), "\n")



# Section 7: Build Organised Raster Stack by Year

# Updated covariate list with NDVI removed per supervisor instruction
cov_cols <- c("Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")

# Define years
years <- 2020:2025

# Initialise empty list to store one raster stack per year
raster_stack_by_year <- list()

for (yr in years) {
  
  yr_layers <- list()
  
  for (var in cov_cols) {
    
    layer_name <- paste0(var, "_", yr)
    
    # Find matching raster in aligned list using exact filename
    idx <- grep(paste0("^", layer_name, "\\.tif$"), basename(raster_files))
    
    if (length(idx) == 0) {
      cat("Year:", yr, "| Variable:", var, "| NOT FOUND\n")
      next
    }
    
    r <- raster_list_aligned[[idx]]
    names(r) <- layer_name
    yr_layers[[var]] <- r
    cat("Year:", yr, "| Variable:", var, "| Loaded\n")
  }
  
  # Stack all 6 variables for this year
  raster_stack_by_year[[as.character(yr)]] <- rast(yr_layers)
  cat("Year", yr, "stack complete:", 
      nlyr(raster_stack_by_year[[as.character(yr)]]), "layers\n\n")
}

# Confirm final structure
cat("Years in stack:", names(raster_stack_by_year), "\n")
cat("Layers per year:", sapply(raster_stack_by_year, nlyr), "\n")

# Confirm all critical objects are present before proceeding
required_objects <- c("epidata", "kenya_0", "kenya_1", "kenya_2", 
                      "raster_files", "raster_list_aligned", 
                      "raster_stack_by_year")

missing_objects <- required_objects[!required_objects %in% ls()]

if (length(missing_objects) > 0) {
  cat("WARNING: These objects are missing and need to be recreated:\n")
  print(missing_objects)
} else {
  cat("All required objects present. Safe to proceed.\n")
}


# Section 8: Crop and Mask Raster Stacks to Kenya Boundary

# Convert Kenya national boundary to terra vector format
kenya_vect <- vect(kenya_0)

# Crop and mask each year's stack to Kenya boundary
raster_stack_kenya <- lapply(names(raster_stack_by_year), function(yr) {
  cat("Cropping and masking year:", yr, "\n")
  r_crop <- crop(raster_stack_by_year[[yr]], kenya_vect)
  r_mask <- mask(r_crop, kenya_vect)
  return(r_mask)
})

# Restore year names on the list
names(raster_s to 2020-2025
epidata_kenya_2020 <- epidata_kenya %>%
  filter(Diagnosis.Year >= 2020 & Diagnosis.Year <= 2025)

# Check exact column names in epidata
names(epidata)

cat("Records after year filter:", nrow(epidata_kenya_2020), "\n")
table(epidata_kenya_2020$Diagnosis.Year)

# Step 3: Jitter coordinates to eliminate spatial duplicates
set.seed(123)
epidata_final <- st_jitter(epidata_kenya_2020, amount = 0.00005)

# Confirm zero duplicates after jittering
coords_check <- st_coordinates(epidata_final)
cat("Duplicate coordinates after jittering:", sum(duplicated(coords_check)), "\n")

# Section 10: Matched Year-to-Covariate Extraction
# Convert jittered sf points to terra vector
epi_vect <- vect(epidata_final)

# Initialise list to store extraction results per year
extracted_list <- list()

for (yr in 2020:2025) {
  
  cat("Extracting covariates for year:", yr, "\n")
  
  # Subset case points for this year
  pts_yr <- epi_vect[epi_vect$Diagnosis.Year == yr, ]
  cat("  Cases in", yr, ":", length(pts_yr), "\n")
  
  # Get Kenya masked raster stack for this year
  stack_yr <- raster_stack_kenya[[as.character(yr)]]
  
  # Extract covariate values using bilinear interpolation
  extracted_yr <- terra::extract(stack_yr, pts_yr, method = "bilinear")
  
  # Remove auto-generated ID column
  extracted_yr <- extracted_yr[, -1]
  
  # Bind extracted values back to case data
  cases_yr <- as.data.frame(pts_yr)
  result_yr <- cbind(cases_yr, extracted_yr)
  
  extracted_list[[as.character(yr)]] <- result_yr
  cat("  Covariates extracted:", ncol(extracted_yr), "\n\n")
}

# Section 11: Combine All Years into Final Dataset
model_data <- bind_rows(extracted_list)

cat("Final dataset dimensions:", nrow(model_data), "rows x", ncol(model_data), "cols\n")
cat("Column names:\n")
print(names(model_data))
cat("Missing values per column:\n")
print(colSums(is.na(model_data)))

# Section 12: Save Final Modelling Dataset
write.csv(
  model_data,
  "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/outputs/VL_Kenya_Model_Dataset_v2.csv",
  row.names = FALSE
)

cat("Dataset saved successfully as VL_Kenya_Model_Dataset_v2.csv\n")


# Section 13: Load and Process Healthcare Facility Data
library(readr)
library(dplyr)
library(sf)

# Load the enriched epidata file
facility_data <- read_csv("C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/Kenya EpiData Complete 2.csv")

# Standardise column names
names(facility_data) <- gsub(" ", ".", gsub("/", ".", names(facility_data)))
cat("Columns in facility data:\n")
print(names(facility_data))

# Extract unique facility locations with coordinates
facilities <- facility_data %>%
  select(Health_facility, County_of_facility, 
         Subcounty_of_facility, Latitude, Longitude) %>%
  distinct(Health_facility, .keep_all = TRUE) %>%
  filter(!is.na(Latitude) & !is.na(Longitude))

cat("\nUnique VL treatment facilities:", nrow(facilities), "\n")
print(facilities[, c("Health_facility", "County_of_facility", "Latitude", "Longitude")])

# Convert to spatial object
facilities_sf <- st_as_sf(
  facilities,
  coords = c("Longitude", "Latitude"),
  crs = 4326
)

# Plot facilities over Kenya map
plot(st_geometry(kenya_1), border = "grey60", 
     main = "VL Treatment Facilities in Kenya")
plot(st_geometry(facilities_sf), add = TRUE, 
     col = "blue", pch = 17, cex = 1.2)


# Section 14: Compute Distance to Nearest VL Treatment Facility Raster

# Convert facilities sf object to terra vector format
facilities_vect <- vect(facilities_sf)

# Use our reference raster as the template grid
# Every pixel will get the distance to the nearest facility in metres
cat("Computing distance raster - this may take a minute...\n")

distance_raster <- terra::distance(
  reference_raster,   # Template defining Kenya grid resolution and extent
  facilities_vect     # Target points to measure distance from
)

# Convert distance from metres to kilometres for interpretability
distance_raster_km <- distance_raster / 1000
names(distance_raster_km) <- "Healthcare_Access_km"

# Crop and mask to Kenya boundary
distance_crop <- crop(distance_raster_km, kenya_vect)
distance_kenya <- mask(distance_crop, kenya_vect)

# Quick check
cat("Distance raster created successfully\n")
cat("Min distance to facility:", round(min(values(distance_kenya), na.rm = TRUE), 2), "km\n")
cat("Max distance to facility:", round(max(values(distance_kenya), na.rm = TRUE), 2), "km\n")
cat("Mean distance to facility:", round(mean(values(distance_kenya), na.rm = TRUE), 2), "km\n")

# Visualise the distance raster
plot(distance_kenya, 
     main = "Distance to Nearest VL Treatment Facility (km)",
     col = rev(terrain.colors(100)))
plot(st_geometry(kenya_1), add = TRUE, border = "white", lwd = 0.5)
plot(st_geometry(facilities_sf), add = TRUE, 
     col = "red", pch = 17, cex = 0.8)


# Section 15: Extract Healthcare Access Values at Case Locations
# and Add to Modelling Dataset

# Extract distance to facility values at all case locations
healthcare_vals <- terra::extract(
  distance_kenya,
  epi_vect,
  method = "bilinear"
)

# Remove auto-generated ID column
healthcare_vals <- healthcare_vals[, -1]

# Add to existing model dataset
model_data$Healthcare_Access_km <- healthcare_vals

# Confirm extraction worked correctly
cat("Healthcare access column added\n")
cat("Summary of healthcare access values:\n")
print(summary(model_data$Healthcare_Access_km))
cat("Any missing values:", sum(is.na(model_data$Healthcare_Access_km)), "\n")

# Updated dataset dimensions
cat("Updated dataset dimensions:", 
    nrow(model_data), "rows x", ncol(model_data), "cols\n")
cat("Column names:\n")
print(names(model_data))


# Section 16: Save Updated Modelling Dataset with Healthcare Access
write.csv(
  model_data,
  "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/outputs/VL_Kenya_Model_Dataset_v3.csv",
  row.names = FALSE
)

cat("Dataset saved as VL_Kenya_Model_Dataset_v3.csv\n")
cat("Current predictors:", 
    paste(names(model_data)[7:13], collapse = ", "), "\n")


# Inspect the HydroRIVERS geodatabase contents (Distance to water bodies predictor)
library(sf)

# First unzip the file
unzip(
  "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/HydroRIVERS_v10_af.gdb.zip",
  exdir = "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/hydro_folder"
)

# List layers inside the geodatabase
gdb_path <- "C:/Users/hp/OneDrive/Documents/ENEZA Data Science/Visceral_Leishmaniasis_Project/hydro_folder/HydroRIVERS_v10_af.gdb"

layers <- st_layers(gdb_path)
print(layers)

