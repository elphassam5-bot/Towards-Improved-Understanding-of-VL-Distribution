# Loading Kenya VL Epi Data and examining dataframe
data<-read.csv("C:\\Users\\hp\\OneDrive\\Documents\\ENEZA Data Science\\Visceral_Leishmaniasis_Project\\Kenya EpiData Complete.csv")
head(data)
names(data)
nrow(data)

summary(data[, c("Latitude", "Longitude")])
range(data$Diagnosis.Year, na.rm = TRUE)

# Checking for spatial duplicates where multiple cases come from the exact same coordinates
dupes <- data[duplicated(data[, c("Latitude", "Longitude")]), ]
nrow(dupes)

# Getting a quick visual before anything else
plot(data$Longitude, data$Latitude, pch=20, cex=0.3, 
     xlab="Longitude", ylab="Latitude",
     main="VL Case Locations")

# Determining the number of unique VL presence locations
unique_locs <- data[!duplicated(data[, c("Latitude", "Longitude")]), ]
nrow(unique_locs)

# Unzipping shape file
# Unzip first
unzip("Shapesfiles.zip", exdir = "shapefiles_folder")

# See what's inside
list.files("shapefiles_folder", recursive = TRUE)

# Install and Load the sf library for handling spatial vector data (shapefiles)
library(sf)

# Load Kenya national boundary (Admin Level 0) - used for masking and study area definition
kenya_0 <- st_read("shapefiles_folder/Shapesfiles/gadm41_KEN_0.shp")

# Load Kenya county boundaries (Admin Level 1) - 47 counties, to be used for visualization and summaries
kenya_1 <- st_read("shapefiles_folder/Shapesfiles/gadm41_KEN_1.shp")

# Plot county boundaries as the base map with a subtle grey border
plot(st_geometry(kenya_1), 
     border = "grey",       # County boundary color
     main = "VL Case Locations in Kenya")  # Map title

# Overlay the 853 unique VL presence locations on the map
points(unique_locs$Longitude,   # x-axis: longitude
       unique_locs$Latitude,    # y-axis: latitude
       pch = 20,                # Solid circle point shape
       cex = 0.5,               # Point size
       col = "red")             # Point color

# Check contents of our environmental covariate zip files
unzip("Environmental covariates 1.zip", exdir = "covariates_folder")
unzip("Environmental covariates 2.zip", exdir = "covariates_folder")

# List all files extracted to see what variables you have
list.files("covariates_folder", recursive = TRUE)

# Load required libraries
library(terra)   # For raster operations
library(sf)      # For vector/shapefile operations

# List all clean, properly named raster files 
# Pattern matches files like: NDVI_2020.tif, Temperature_2021.tif etc.
# Excludes lowercase duplicates and .aux.xml metadata files
raster_files <- list.files(
  path = "covariates_folder/Environemtal covariates",
  pattern = "^[A-Z][a-zA-Z]+_[0-9]{4}\\.tif$",
  recursive = TRUE,
  full.names = TRUE
)

# Confirm how many clean raster files were found
cat("Total raster files found:", length(raster_files), "\n")
print(raster_files)


# Quality checks on the uploaded raster files
# Load all 38 rasters into a list
raster_list <- lapply(raster_files, rast)

# Extract key properties from each raster for comparison
raster_info <- data.frame(
  file     = basename(raster_files),              # Just the filename for readability
  crs      = sapply(raster_list, function(r) crs(r, describe = TRUE)$name),  # CRS name
  res_x    = sapply(raster_list, function(r) res(r)[1]),   # Horizontal resolution
  res_y    = sapply(raster_list, function(r) res(r)[2]),   # Vertical resolution
  nrows    = sapply(raster_list, nrow),            # Number of rows
  ncols    = sapply(raster_list, ncol),            # Number of columns
  has_na   = sapply(raster_list, function(r) any(is.na(values(r))))  # Any NA values?
)

# Print the summary table 
print(raster_info)

# Quick check: are ALL rasters sharing the same CRS?
cat("\nUnique CRS values found:", length(unique(raster_info$crs)), "\n")
cat("Unique resolutions found:", length(unique(paste(raster_info$res_x, raster_info$res_y))), "\n")
cat("Unique dimensions found:", length(unique(paste(raster_info$nrows, raster_info$ncols))), "\n")


#Housekeeping
# ─── Count ALL tif files including the lowercase duplicates ───────────────────
all_tifs <- list.files(
  path = "covariates_folder/Environemtal covariates",
  pattern = "\\.tif$",        # Any .tif file
  recursive = TRUE,
  full.names = FALSE
)

# See the difference in counts 
cat("All tif files (including duplicates):", length(all_tifs), "\n")
cat("Clean named files only:", length(raster_files), "\n")

# See exactly which ones were excluded 
excluded <- all_tifs[!all_tifs %in% basename(raster_files)]
print(excluded)

# See the resolution and dimension combinations present 
table(paste(raster_info$res_x, raster_info$res_y))

# Print which files belong to each resolution group 
raster_info$res_group <- paste(raster_info$res_x, raster_info$res_y)

# Show file names grouped by their resolution 
split(raster_info$file, raster_info$res_group)


# Use the first raster as our reference template (belongs to majority group) 
reference_raster <- raster_list[[1]]

# Resample all rasters to match the reference grid exactly 
# Method "bilinear" is appropriate for continuous variables like temperature, NDVI
# This corrects the floating point precision mismatch across all 38 rasters
raster_list_aligned <- lapply(raster_list, function(r) {
  if (!compareGeom(r, reference_raster, stopOnError = FALSE)) {
    resample(r, reference_raster, method = "bilinear")  # Snap to reference grid
  } else {
    r  # Already matches, keep as is
  }
})

# Confirm all rasters now share identical dimensions 
dims_after <- sapply(raster_list_aligned, function(r) paste(nrow(r), ncol(r)))
cat("Unique dimensions after alignment:", length(unique(dims_after)), "\n")
# Should return 1

