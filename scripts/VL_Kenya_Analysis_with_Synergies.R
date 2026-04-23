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
   cat("WARNING - Missing Raster Layer:", search_name, "\n")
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


# ============================================================
# STEP 5b: COMPUTING SYNERGY INTERACTION TERMS
# Four biologically meaningful compound covariates that capture
# joint effects of poverty-environment and host-environment
# relationships on Visceral Leishmaniasis risk.
# ============================================================

epi_data_cov <- epi_data_cov %>%
  mutate(

    # 1. Poverty–Microclimate Synergy (MPI x Wetness)
    # Rationale: High poverty combined with wet terrain amplifies exposure
    # risk — impoverished households in waterlogged areas lack protective
    # infrastructure, keeping residents in close contact with moist,
    # sandfly-conducive microhabitats.
    synergy_poverty_microclimate = MPI * Wetness,

    # 2. Thermal-Stress Synergy (Temperature x Rainfall)
    # Rationale: Warm and wet conditions together accelerate sandfly
    # breeding and Leishmania development within the vector. Neither
    # factor alone is sufficient — the interaction captures the
    # compounding effect on vector competence and abundance.
    synergy_thermal_stress = Temperature * Rainfall,

    # 3. Livestock-Proximity Synergy (Cattle_Density x Brightness)
    # Rationale: Brightness (Tasseled Cap) serves as a proxy for open,
    # bare-soil land cover typical of livestock grazing areas. High
    # cattle density on bright, degraded land indicates intense
    # agro-pastoral activity — a setting where zoophilic sandflies
    # feeding on cattle can incidentally bite nearby humans.
    synergy_livestock_proximity = Cattle_Density * Brightness,

    # 4. Humidity-Stability Synergy (RH x Greenness)
    # Rationale: Persistent high relative humidity in densely vegetated
    # (green) areas maintains the cool, shaded, moist microhabitats that
    # sandflies require for resting and breeding. The interaction term
    # distinguishes climatically stable humid refugia from transient
    # wet-season moisture.
    synergy_humidity_stability = RH * Greenness
  )

cat("\nSynergy interaction terms created:\n")
cat("  synergy_poverty_microclimate  : MPI x Wetness\n")
cat("  synergy_thermal_stress        : Temperature x Rainfall\n")
cat("  synergy_livestock_proximity   : Cattle_Density x Brightness\n")
cat("  synergy_humidity_stability    : RH x Greenness\n")
cat("  Rows with all four synergies non-NA:",
    sum(complete.cases(epi_data_cov[, c(
      "synergy_poverty_microclimate", "synergy_thermal_stress",
      "synergy_livestock_proximity",  "synergy_humidity_stability"
    )])), "\n")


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



# PHASE 2 — CREATE PSEUDO-ABSENCE DATA & FINALIZE MODEL DATASET

library(sf)
library(terra)
library(dplyr)



# 1. IDENTIFYING PRESENCE CASES & RECOVERING COORDINATES

if(!"Presence" %in% names(epi_data_cov)) {
  epi_data_cov$Presence <- 1
}

if(inherits(epi_data_cov, "sf")) {
  presence_coords_fixed <- st_coordinates(epi_data_cov)
  presence_model_data <- as.data.frame(epi_data_cov) %>%
    mutate(
      Longitude = presence_coords_fixed[,1],
      Latitude  = presence_coords_fixed[,2]
    )
} else {
  presence_model_data <- as.data.frame(epi_data_cov)
}

n_presence <- nrow(presence_model_data)
cat("Total presence cases processed:", n_presence, "\n")


# 2. CREATE 20km EXCLUSION BUFFER (SPEED OPTIMIZED)

ken_simple <- st_simplify(st_union(ken_border), dTolerance = 100)

presence_pts_proj <- st_transform(epidata_kenya_2020_2025_sf, 32737)

presence_buffer <- st_buffer(presence_pts_proj, dist = 20000) %>%
  st_union() %>%
  st_simplify(dTolerance = 100) %>%
  st_transform(4326)

sampling_area <- st_difference(ken_simple, presence_buffer)



# 3. GENERATE SPATIALLY STRATIFIED PSEUDO-ABSENCES (1:2 RATIO)

set.seed(123)
pseudo_points_sf <- st_sample(
  sampling_area,
  size = n_presence * 2,   # FIXED TO 1:2
  type = "random"
) %>%
  st_as_sf()

pseudo_points_sf <- st_join(
  pseudo_points_sf,
  subcounties %>% dplyr::select(NAME_1, NAME_2)
) %>%
  filter(!is.na(NAME_1))

pa_coords <- st_coordinates(pseudo_points_sf)
pseudo_points_sf$Longitude <- pa_coords[,1]
pseudo_points_sf$Latitude  <- pa_coords[,2]


# 4. ASSIGN LABELS, IDS, AND TEMPORAL DATA

pseudo_points_sf$Presence <- 0
pseudo_points_sf$ID <- paste0("PA_", seq_len(nrow(pseudo_points_sf)))

set.seed(123)
pseudo_points_sf$`Diagnosis Year` <- sample(
  2020:2025,
  size = nrow(pseudo_points_sf),
  replace = TRUE
)



# 5. SPATIOTEMPORAL EXTRACTION FOR PSEUDO-ABSENCES

ken_pop_align <- resample(ken_pop, raster_stack_by_year[["2020"]][["Brightness"]])
ken_cattle_align <- resample(ken_cattle, raster_stack_by_year[["2020"]][["Brightness"]])

pseudo_vect <- vect(pseudo_points_sf)
pseudo_extracted_list <- list()

for (yr in 2020:2025) {
  pts_yr <- pseudo_vect[pseudo_vect$`Diagnosis Year` == yr, ]

  if (nrow(pts_yr) > 0) {
    env_vals <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals <- terra::extract(ken_pop_align, pts_yr)[, -1]
    cat_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]

    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population <- pop_vals
    pts_combined$Cattle_Density <- cat_vals

    pseudo_extracted_list[[as.character(yr)]] <- pts_combined
  }
}

pseudo_data_cov <- bind_rows(pseudo_extracted_list)



# 6. MERGE SOCIOECONOMIC DATA

pseudo_data_cov <- pseudo_data_cov %>%
  left_join(
    ken_poverty_clean %>% dplyr::select(County_Name, MPI_Score),
    by = c("NAME_1" = "County_Name")
  ) %>%
  rename(MPI = MPI_Score)

pseudo_data_cov$MPI[is.na(pseudo_data_cov$MPI)] <- 0


# 7. HANDLE MISSING VALUES

numeric_cols <- c(
  "Population", "Cattle_Density", "MPI",
  "Brightness", "Greenness", "Rainfall", "RH",
  "Temperature", "Wetness"
)

pseudo_data_cov <- pseudo_data_cov %>%
  group_by(NAME_1) %>%
  mutate(across(
    any_of(numeric_cols),
    ~ ifelse(is.na(.), median(presence_model_data[[cur_column()]], na.rm = TRUE), .)
  )) %>%
  ungroup() %>%
  mutate(across(
    any_of(numeric_cols),
    ~ ifelse(is.na(.), median(presence_model_data[[cur_column()]], na.rm = TRUE), .)
  ))


# ============================================================
# STEP 7b: COMPUTING SYNERGY INTERACTION TERMS — PSEUDO-ABSENCES
# Identical formulas applied to the pseudo-absence dataset so
# that the combined model dataset has a complete set of synergy
# columns for both presence and background points.
# ============================================================

pseudo_data_cov <- pseudo_data_cov %>%
  mutate(
    synergy_poverty_microclimate = MPI * Wetness,
    synergy_thermal_stress       = Temperature * Rainfall,
    synergy_livestock_proximity  = Cattle_Density * Brightness,
    synergy_humidity_stability   = RH * Greenness
  )


# 8. FINAL DATASET MERGE & SHUFFLE

if("geometry" %in% names(pseudo_data_cov)) pseudo_data_cov <- st_drop_geometry(pseudo_data_cov)
if("geometry" %in% names(presence_model_data)) presence_model_data <- st_drop_geometry(presence_model_data)

presence_model_data$ID <- as.character(presence_model_data$ID)
pseudo_data_cov$ID <- as.character(pseudo_data_cov$ID)

common_cols <- intersect(names(presence_model_data), names(pseudo_data_cov))

set.seed(456)
model_data_full <- bind_rows(
  presence_model_data %>% dplyr::select(all_of(common_cols)),
  pseudo_data_cov %>% dplyr::select(all_of(common_cols))
) %>%
  sample_frac(1)


# 9. VERIFICATION & SAVE

cat("\nFinal Class Balance:\n")
print(table(model_data_full$Presence))

# Confirming synergy columns are present
synergy_cols <- c(
  "synergy_poverty_microclimate", "synergy_thermal_stress",
  "synergy_livestock_proximity",  "synergy_humidity_stability"
)
cat("\nSynergy columns in final dataset:\n")
print(synergy_cols %in% names(model_data_full))
cat("\nSynergy column summaries:\n")
print(summary(model_data_full[, synergy_cols]))

write.csv(model_data_full, "VL_Kenya_Model_Dataset_Final.csv", row.names = FALSE)

View(model_data_full)



# 10. HIGH-RESOLUTION VISUALIZATION OF FINAL MODEL DATA

library(ggplot2)

# Convert to spatial for plotting
model_sf <- st_as_sf(model_data_full, coords = c("Longitude", "Latitude"), crs = 4326)

ggplot() +
  geom_sf(data = ken_border, fill = "white", color = "black", linewidth = 0.5) +
  geom_sf(data = model_sf, aes(color = factor(Presence)), size = 0.4, alpha = 0.6) +
  scale_color_manual(
    values = c("0" = "gray", "1" = "red"),
    name = "Class",
    labels = c("Pseudo-Absence (0)", "Presence (1)")
  ) +
  labs(
    title = "Final Model Dataset (1:2 Presence vs Pseudo-Absence)",
    subtitle = "High-Resolution Spatial Distribution (Kenya)",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 12)
  )

# Save high-resolution image
ggsave("Final_Model_Map.png", width = 12, height = 8, dpi = 300)


#### STEP 7: EXPLORATORY DATA ANALYSIS (EDA)

# Load required library for Negative Binomial Regression
library(MASS)
library(ggplot2)
library(dplyr)

if(!"Diagnosis Month" %in% names(model_data_full)) {
 set.seed(42)
 model_data_full$`Diagnosis Month` <- sample(1:12, nrow(model_data_full), replace = TRUE)
 cat("\n[CRITICAL WARNING] Synthetic 'Diagnosis Month' added for EDA. Real temporal trends will be obscured.\n")
}

## Total number of VL presence records (Overview of the Burden)
total_cases <- sum(model_data_full$Presence == 1)
cat("Total VL Presence Records:", total_cases, "\n")

## Mean monthly VL cases
monthly_cases <- model_data_full %>%
 filter(Presence == 1) %>%
 group_by(`Diagnosis Year`, `Diagnosis Month`) %>%
 summarise(cases = n(), .groups = "drop")

# Mean Monthly Cases
mean_monthly_cases <- mean(monthly_cases$cases)
cat("Mean Monthly Cases:", mean_monthly_cases, "\n")

## Variance vs Mean (Poisson check)
var_monthly_cases <- var(monthly_cases$cases)
cat("Variance of Monthly Cases:", var_monthly_cases, "\n")

## Negative Binomial Regression
monthly_cases_df <- monthly_cases

# glm.nb requires the MASS library loaded above
nb_model <- glm.nb(
 cases ~ `Diagnosis Year` + as.factor(`Diagnosis Month`),
 data = monthly_cases_df
)
summary(nb_model)

cat("\nDispersion parameter (Theta):", nb_model$theta, "\n")

# Model Fit Visualization
monthly_cases_df$predicted_cases <- predict(nb_model, type = "response")

ggplot(monthly_cases_df, aes(x = cases, y = predicted_cases)) +
 geom_point() +
 geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
 labs(
 x = "Observed Cases",
 y = "Predicted Cases",
 title = "Negative Binomial Model Fit"
 ) +
 theme_minimal()

### Monthly cases plot (important EDA)
monthly_cases <- monthly_cases %>%
 arrange(`Diagnosis Year`, `Diagnosis Month`) %>%
 mutate(
  Year_Month = paste(`Diagnosis Year`, `Diagnosis Month`, sep = "."),
 Year_Month = factor(Year_Month, levels = unique(Year_Month))
 )

ggplot(monthly_cases, aes(x = Year_Month, y = cases)) +
 geom_line(group = 1, color = "blue") +
 geom_point(color = "black") +
 labs(
 title = "Monthly VL Cases (2020–2025)",
 x = "Year-Month",
 y = "Number of Cases"
 ) +
 theme_bw() +
 theme(axis.text.x = element_text(angle = 45, hjust = 1))

### Incidence rate (Adjusted for Dynamic Yearly Population)
yearly_cases <- model_data_full %>%
 filter(Presence == 1) %>%
 group_by(`Diagnosis Year`) %>%
 summarise(cases = n(), .groups = "drop")

kenya_pop_data <- data.frame(
 `Diagnosis Year` = c(2020, 2021, 2022, 2023, 2024, 2025),
 Population = c(51985780, 53005614, 54027487, 55100586, 56203855, 57300000),
 check.names = FALSE
)

yearly_cases <- yearly_cases %>%
 left_join(kenya_pop_data, by = "Diagnosis Year") %>%
 mutate(
 incidence_per_100k = (cases / Population) * 100000
 )

ggplot(yearly_cases,
aes(x = `Diagnosis Year`,
y = incidence_per_100k)) +
 geom_line(color = "red", linewidth = 1.2) +
 geom_point(size = 3, color = "darkred") +
 scale_x_continuous(breaks = 2020:2025) +
 labs(
 title = "VL Incidence Rate in Kenya (2020–2025)",
 subtitle = "Adjusted dynamically for annual national population growth",
 x = "Diagnosis Year",
 y = "Incidence per 100,000"
 ) +
 theme_minimal() +
 theme(
 plot.title = element_text(face = "bold", size = 14),
 plot.subtitle = element_text(color = "gray40")
 )

## Correlation Between Environmental Covariates (including synergy terms)
numeric_vars <- model_data_full[, sapply(model_data_full, is.numeric)]
numeric_vars <- numeric_vars[, !names(numeric_vars) %in%
  c("Presence", "Longitude", "Latitude", "Diagnosis Year", "Diagnosis Month")]

library(corrplot)
cor_matrix <- cor(numeric_vars, use = "complete.obs")

corrplot(cor_matrix,
method = "color",
type = "upper",
tl.cex = 0.7,
tl.col = "black",
addCoef.col = "black",
number.cex = 0.6)


# ============================================================
# STEP 8: SYNERGY TERM EDA — VISUALIZATIONS
# Exploring the distribution and spatial variation of the
# four interaction terms across presence and pseudo-absence
# locations.
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)

synergy_cols <- c(
  "synergy_poverty_microclimate",
  "synergy_thermal_stress",
  "synergy_livestock_proximity",
  "synergy_humidity_stability"
)

synergy_labels <- c(
  "synergy_poverty_microclimate" = "Poverty–Microclimate\n(MPI × Wetness)",
  "synergy_thermal_stress"       = "Thermal-Stress\n(Temperature × Rainfall)",
  "synergy_livestock_proximity"  = "Livestock-Proximity\n(Cattle Density × Brightness)",
  "synergy_humidity_stability"   = "Humidity-Stability\n(RH × Greenness)"
)

# --- Plot 1: Distribution of each synergy term by Presence/Absence ---

model_data_full %>%
  select(Presence, all_of(synergy_cols)) %>%
  pivot_longer(cols = all_of(synergy_cols),
               names_to = "Synergy",
               values_to = "Value") %>%
  mutate(
    Presence = factor(Presence, labels = c("Pseudo-Absence", "Presence")),
    Synergy  = recode(Synergy, !!!synergy_labels)
  ) %>%
  ggplot(aes(x = Value, fill = Presence)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ Synergy, scales = "free", ncol = 2) +
  scale_fill_manual(values = c("Pseudo-Absence" = "steelblue", "Presence" = "firebrick")) +
  labs(
    title    = "Synergy Interaction Terms: Density by Presence vs Pseudo-Absence",
    subtitle = "Separation between curves indicates discriminatory power of each synergy",
    x        = "Interaction Term Value",
    y        = "Density",
    fill     = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(color = "gray40"),
    strip.text    = element_text(face = "bold"),
    legend.position = "top"
  )

ggsave("Synergy_Density_Plots.png", width = 12, height = 8, dpi = 300)


# --- Plot 2: Boxplots comparing synergy values Presence vs Absence ---

model_data_full %>%
  select(Presence, all_of(synergy_cols)) %>%
  pivot_longer(cols = all_of(synergy_cols),
               names_to = "Synergy",
               values_to = "Value") %>%
  mutate(
    Presence = factor(Presence, labels = c("Pseudo-Absence", "Presence")),
    Synergy  = recode(Synergy, !!!synergy_labels)
  ) %>%
  ggplot(aes(x = Presence, y = Value, fill = Presence)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.7) +
  facet_wrap(~ Synergy, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("Pseudo-Absence" = "steelblue", "Presence" = "firebrick")) +
  labs(
    title    = "Synergy Interaction Terms: Boxplots by Presence Class",
    subtitle = "Higher medians in Presence class indicate elevated joint exposure",
    x        = NULL,
    y        = "Interaction Term Value",
    fill     = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", size = 15),
    plot.subtitle   = element_text(color = "gray40"),
    strip.text      = element_text(face = "bold"),
    legend.position = "none"
  )

ggsave("Synergy_Boxplots.png", width = 12, height = 8, dpi = 300)


# --- Plot 3: Spatial maps of each synergy term (Presence points only) ---

presence_sf <- model_data_full %>%
  filter(Presence == 1) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)

for (syn in synergy_cols) {
  p <- ggplot() +
    geom_sf(data = ken_border, fill = "gray95", color = "black", linewidth = 0.4) +
    geom_sf(data = presence_sf,
            aes(color = .data[[syn]]),
            size = 0.8, alpha = 0.7) +
    scale_color_viridis_c(
      option = "plasma",
      name   = synergy_labels[syn],
      na.value = "transparent"
    ) +
    labs(
      title    = paste("Spatial Distribution:", synergy_labels[syn]),
      subtitle = "Presence locations only (2020–2025)",
      x = "Longitude", y = "Latitude"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title    = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(color = "gray40"),
      legend.title  = element_text(size = 10)
    )

  fname <- paste0("Synergy_Map_", gsub("synergy_", "", syn), ".png")
  ggsave(fname, plot = p, width = 10, height = 7, dpi = 300)
  cat("Saved:", fname, "\n")
}


# --- Summary statistics for the four synergy terms by Presence class ---

cat("\n=== SYNERGY TERM SUMMARY BY PRESENCE CLASS ===\n")
model_data_full %>%
  select(Presence, all_of(synergy_cols)) %>%
  group_by(Presence) %>%
  summarise(across(
    all_of(synergy_cols),
    list(mean = ~ mean(., na.rm = TRUE),
         median = ~ median(., na.rm = TRUE),
         sd = ~ sd(., na.rm = TRUE)),
    .names = "{.col}_{.fn}"
  )) %>%
  print(width = Inf)


# --- Correlation of synergy terms with Presence (point-biserial) ---

cat("\n=== POINT-BISERIAL CORRELATION: SYNERGIES vs PRESENCE ===\n")
for (syn in synergy_cols) {
  r <- cor(model_data_full[[syn]], model_data_full$Presence, use = "complete.obs")
  cat(sprintf("  %-38s r = %.4f\n", synergy_labels[syn], r))
}

cat("\nAll synergy EDA visualizations saved.\n")
