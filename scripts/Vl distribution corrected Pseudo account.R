#Setting Working Directory
setwd("C:/Users/ADMIN/Downloads/")

#Loading Required Packages
install.packages(c(
  "sf", "terra", "dplyr", "readr", "exactextractr",
  "lubridate", "MASS", "ggplot2", "tmap",
  "spatstat.geom", "spatstat.explore", "spdep",
  "car", "corrplot"
))

# Loading libraries
library(sf)
library(terra)
library(dplyr)
library(readr)
library(exactextractr)
library(lubridate)
library(ggplot2)


#### STEP 1: Importing Epidata csv file
# Correct full path
csv_path <- "C:/Users/ADMIN/Downloads/covariates/Kenya EpiData Complete.csv"

# Reading the CSV
epidata <- read_csv(csv_path)

# Quick check
head(epidata) # viewing the first few rows
str(epidata)# seeing structure and column types


#### STEP 2: Importing Kenya Shapefiles
#A. Subcounty Boundary (Level 2)
# Path to sub-county shapefile
subcounty_shapefile <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"

# Reading shapefile
subcounties <- st_read(subcounty_shapefile)

# Quick check
print(subcounties) # seeing attributes and number of polygons
st_crs(subcounties) # checking coordinate reference system

# Plotting subcounties
plot(subcounties["NAME_2"])  # replacing NAME_2 with the field that has sub-county names

##cropping the epidemiological points to only those inside Kenya
# Converting the CSV points to an sf object
epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"), # specifying which columns are coordinates
  crs = 4326,             # WGS84, same as the shapefile
  remove = FALSE # keeping original lat/lon columns
)

# Keeping only points within Kenya boundaries
epidata_kenya <- epidata_sf %>%
  st_join(subcounties, join = st_within) %>% # joining only if point is within a subcounty
  filter(!is.na(NAME_2)) # removing points that did not match (outside Kenya)

# Quick check
nrow(epidata_kenya) # number of points inside Kenya
head(epidata_kenya) # first few points

# plotting to visualize
plot(st_geometry(subcounties), col = "lightblue", border = "darkblue")
plot(st_geometry(epidata_kenya), add = TRUE, col = "red", pch = 20, cex = 0.6)


#### STEP 3: Jittering the epidiomological points of Kenya to an Error of e0.00005 to Avoid/reduce Overlapping/ Duplication

# Setting seed for reproducibility
set.seed(123)

# Extraction of coordinates
coords <- st_coordinates(epidata_kenya)

# Adding jitter: ±0.00005
coords_jittered <- coords + matrix(
  runif(n = nrow(coords) * 2, min = -0.00005, max = 0.00005),
  ncol = 2
)

# Replaceing coordinates in the sf object
epidata_kenya_jittered <- st_set_geometry(
  epidata_kenya,
  st_sfc(lapply(1:nrow(coords_jittered), function(i) {
    st_point(coords_jittered[i, ])
  }), crs = st_crs(epidata_kenya))
)

# Quick check
head(st_coordinates(epidata_kenya_jittered))

## Cropping the Diagnosis Year from 2020 - 2025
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
set.seed(123) # reproducible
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


#### STEP 4: Importing the Covariate Data

#listing all the Raster File
#The Environmental Covariates 1

# Folder path
cov1 <- "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1"

# Listing all .tif files recursively
files1 <- list.files(cov1,
                     pattern = "\\.tif$",
                     full.names = TRUE,
                     recursive = TRUE)

# Total number of raster files
length(files1)

# Showing full file paths
files1

##LOADING RASTERS & IDENTIFY PROBLEM FILES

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

##CLEANING THE COVARIATES (STEP 1: LISTING AGAIN CLEANLY)
# Listing all raster files again (Covariate 1 only)
raster_files <- list.files(
  cov1,
  pattern = "\\.tif$",
  full.names = TRUE,
  recursive = TRUE
)

# Total number
length(raster_files)

# ShowING all file names
raster_files

##Showing only file names(WITHOUT FULL PATH)
basename(raster_files)

##Checking for Duplicates
sum(duplicated(basename(raster_files)))

##Ckecking True Unique Names
unique_names <- unique(basename(raster_files))
length(unique_names)
unique_names

## Removing Duplicate Raster Files
# Folder path (Covariate 1 only)
cov1 <- "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1"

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
length(raster_files) # before
length(raster_files_clean) # after

basename(raster_files_clean)


#### STEP 5: CLEANING AND FIXING RASTER FILE

## ALIGNING AND STACKING THE FILE THEN CROPPING/ MASKING TO KENYA
### PART 1: EPIDEMIOLOGICAL DATA FILTERING AND VISUALIZATION

# Quick Plot 1: All points in red
ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_kenya_2020_2025_sf, color = "red", size = 0.6) +
  labs(title = "Kenya Cases (2020–2025 Only)") +
  theme_minimal()

# Quick Plot 2: Points colored by Diagnosis Year
ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(
    data = epidata_kenya_2020_2025_sf,
    aes(color = factor(`Diagnosis Year`)),
    size = 0.6
  ) +
  labs(
    title = "Sample of Epidemiological Points in Kenya Sub-Counties",
    color = "Diagnosis Year"
  ) +
  theme_minimal()


### PART 2: CLEANING, ALIGNING AND STACKING ENVIRONMENTAL RASTERS BY YEAR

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
good_names <- new_names[!raster_files_clean %in% problem_files]

# Clean and standardize names to match cov_cols loop below
good_names <- gsub("Relativehumidity", "RH", good_names, ignore.case = TRUE)
good_names <- gsub("Wetness_index", "Wetness", good_names, ignore.case = TRUE)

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
    
    # Log missing layers to avoid silent data loss
    if (length(idx) == 0) {
      cat("⚠️ WARNING - Missing Raster Layer:", search_name, "\n")
      next
    }
    
    r <- kenya_list[[idx[1]]]
    names(r) <- var
    yr_layers[[var]] <- r
  }
  raster_stack_by_year[[as.character(yr)]] <- rast(yr_layers)
}


### PART 3: LOADING SOCIOECONOMIC DATA AND VISUALIZING
library(tidyterra)

covariates_path <- "C:/Users/ADMIN/Downloads/covariates"
kenya_shapefile <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_0.shp"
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

# 3. Multidimensional Poverty Index (MPI) - library(dplyr)
library(ggplot2)
library(scales)

# 1. Load the MPI Data
pov_path <- file.path(covariates_path, "ken_mpi.csv")
ken_poverty_raw <- read.csv(pov_path)

# 2. DYNAMIC COLUMN FINDER
actual_names <- names(ken_poverty_raw)
col_code <- grep("county|admin|id|code", actual_names, ignore.case = TRUE, value = TRUE)[1]
col_mpi <- grep("^mpi$|score", actual_names, ignore.case = TRUE, value = TRUE)[1]

# 3. MASTER MAPPING (Translating KE_ Codes to Official Names)
poverty_mapping <- c(
  "KE023" = "Turkana",
  "KE009" = "Mandera",
  "KE025" = "Samburu",
  "KE008" = "Marsabit",
  "KE004" = "Garissa",
  "KE024" = "Wajir",
  "KE010" = "Isiolo",
  "KE007" = "Tana River",
  "KE030" = "Baringo",
  "KE002" = "Kwale"
)

# 4. CLEANING & TRANSLATION
ken_poverty_clean <- ken_poverty_raw %>%
  rename(Raw_Code = !!col_code, MPI_Score = !!col_mpi) %>%
  mutate(
    Raw_Code = as.character(Raw_Code),
    # Swap the codes for names using the mapping above
    County_Name = ifelse(Raw_Code %in% names(poverty_mapping),
                         poverty_mapping[Raw_Code],
                         Raw_Code),
    # Ensure numeric format
    MPI_Score = as.numeric(gsub(",", "", MPI_Score))
  ) %>%
  filter(!is.na(MPI_Score)) %>%
  arrange(desc(MPI_Score))

# 5. VISUALIZATION: TOP 10 COUNTIES
top_10_mpi_final <- ken_poverty_clean %>% slice_head(n = 10)

ggplot(top_10_mpi_final, aes(x = reorder(County_Name, MPI_Score), y = MPI_Score)) +
  geom_col(fill = "orange", color = "darkorange", alpha = 0.8) +
  coord_flip() +
  labs(
    title = "Top 10 Counties by Multidimensional Poverty (MPI)",
    subtitle = "Higher scores indicate greater health and living standard deprivation",
    x = "County",
    y = "MPI Score"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, color = "gray30"),
    axis.text.y = element_text(face = "bold", color = "black", size = 11),
    panel.grid.minor = element_blank()
  )

# 6. CONSOLE VERIFICATION
cat("\n--- MPI COUNTY NAME VERIFICATION ---\n")
print(top_10_mpi_final %>% select(County_Name, MPI_Score))


### PART 4: COVARIATE DATA EXTRACTION AND MODEL DATA PREPARATION

# Convert the JITTERED epidemiological points to terra vector (NOT dropping suffix)
epi_vect <- vect(epidata_kenya_2020_2025_sf)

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

# Clean up any duplicate names from previous runs to prevent errors
epi_data_cov <- epi_data_cov[, !duplicated(colnames(epi_data_cov))]
epi_data_cov <- epi_data_cov %>% select(-any_of(c("MPI", "MPI_Score")))

# Join using the cleaned County_Name from your Section 3
epi_data_cov <- epi_data_cov %>%
  left_join(ken_poverty_clean %>% select(County_Name, MPI_Score),
            by = c("NAME_1" = "County_Name")) %>%
  rename(MPI = MPI_Score) # Rename to 'MPI' for the numeric_cols list below

# 5. Cleaning up Missing Values (Grouped Median Imputation)

numeric_cols <- c("Population", "Cattle_Density", "MPI",
                  "Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")

epi_data_cov <- epi_data_cov %>%
  group_by(NAME_1) %>%
  mutate(across(any_of(numeric_cols), ~ ifelse(is.na(.), median(., na.rm=TRUE), .))) %>%
  ungroup() %>%
  # Fallback for any entire county that is completely NA
  mutate(across(any_of(numeric_cols), ~ ifelse(is.na(.), median(., na.rm=TRUE), .)))

# 6. Removing geometry for final modelling format
model_data <- st_drop_geometry(epi_data_cov)

# 6.5 Remove constant 'NA' variables (columns) that contain no information
model_data <- model_data %>% 
  select(where(~ !all(is.na(.))))

# 7. Verifying Final Dataset

cat("\nMissing values per column after imputation:\n")
print(colSums(is.na(model_data)))
cat("\nFinal dataset structure:\n")
str(model_data)
cat("\nTotal rows:", nrow(model_data), "\n")

# 8. Saving Final Modelling Dataset

write.csv(
  model_data,
  "VL_Kenya_Model_Dataset_Final.csv",
  row.names = FALSE
)

cat("\nSuccess! Dataset saved as VL_Kenya_Model_Dataset_Final.csv\n")
View(model_data)


