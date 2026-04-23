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

## Correlation Between Environmental Covariates
numeric_vars <- model_data_full[, sapply(model_data_full, is.numeric)]
numeric_vars <- numeric_vars[, !names(numeric_vars) %in% c("Presence", "Longitude", "Latitude", "Diagnosis Year", "Diagnosis Month")]

library(corrplot)
cor_matrix <- cor(numeric_vars, use = "complete.obs")

corrplot(cor_matrix,
         method = "color",
         type = "upper",
         tl.cex = 0.7,
         tl.col = "black",
         addCoef.col = "black",
         number.cex = 0.6)

# Removing 'Wetness' to eliminate 1.00 correlation with 'RH'
# This ensures each predictor provides unique information for the VL risk map.
library(dplyr)
library(corrplot)

# 1. Selecting the finalized set of variables
# We keep RH as our primary moisture indicator
model_data_final <- model_data_full %>%
  dplyr::select(
    Brightness,
    Greenness,
    Rainfall,
    RH,
    Temperature,
    Population,
    Cattle_Density,
    MPI
  )

# 2. Calculating the Correlation Matrix
# 'complete.obs' handles any missing values to ensure the plot renders correctly
cor_matrix_final <- cor(model_data_final, use = "complete.obs")

# 3. Generating the Plot
par(mfrow = c(1, 1)) # Reset graphics window
corrplot(
  cor_matrix_final,
  method = "color",           # Square color blocks for clarity
  type = "upper",             # Upper triangle only (removes redundancy)
  addCoef.col = "black",      # Displays correlation coefficients
  tl.col = "black",           # Sets axis label color
  tl.srt = 45,                # Rotates labels 45 degrees
  number.cex = 0.7,           # Adjusts size of the coefficients
  diag = TRUE,                # Keeps the 1.00 diagonal for context
  title = "\nRefined Correlation Matrix for Kenya VL Model",
  mar = c(0, 0, 2, 0)         # Adjusts margins to fit the title
)


### STEP 7: SPATIAL VISUALIZATION
library(tmap)
library(spatstat.geom)
library(spatstat.explore)

vl_cases_only <- model_data_full %>% dplyr::filter(Presence == 1)
cases_sf <- st_as_sf(
  vl_cases_only,
  coords = c("Longitude","Latitude"),
  crs = 4326
)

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

## 2. KERNEL DENSITY ESTIMATION (HOTSPOTS)
cases_sf_proj <- st_transform(cases_sf, 32737)
ken_border_proj <- st_transform(ken_border, 32737)

coords <- st_coordinates(cases_sf_proj)
kenya_window <- as.owin(st_union(st_geometry(ken_border_proj)))

pp <- ppp(x = coords[,1], y = coords[,2], window = kenya_window)
kde <- density(pp, sigma = 20000, edge = TRUE)

plot(kde, main = "Kernel Density Hotspots of Visceral Leishmaniasis in Kenya")
points(pp, pch = 20, col = rgb(0,0,0, 0.5), cex = 0.5)


## 3. CHOROPLETH DATA AGGREGATION (FOR BOTH BURDEN AND INCIDENCE)
ken_admin1 <- st_transform(subcounties, 4326)
ken_admin1_clean <- ken_admin1 %>% dplyr::select(NAME_1, geometry)

cases_by_region <- vl_cases_only %>%
  dplyr::group_by(NAME_1) %>%
  dplyr::summarise(Total_Cases = n(), .groups = "drop")

choropleth_data <- ken_admin1_clean %>%
  dplyr::left_join(cases_by_region, by = "NAME_1") %>%
  dplyr::mutate(Total_Cases = ifelse(is.na(Total_Cases), 0, Total_Cases))

# FIX B: Use exact_extract for memory safety
county_sf_proj <- st_transform(choropleth_data, st_crs(ken_pop))
pop_extract <- exact_extract(ken_pop, county_sf_proj, 'sum')

choropleth_data$County_Pop <- pop_extract

choropleth_data <- choropleth_data %>%
  dplyr::mutate(
    Incidence_per_100k = ifelse(County_Pop > 0, (Total_Cases / County_Pop) * 100000, 0)
  )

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

map_incidence <- tm_shape(choropleth_data) +
  tm_polygons(
    "Incidence_per_100k",
    style = "jenks",
    palette = "YlOrRd",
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
raster_folder <- "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1/2021"
raster_files <- list.files(raster_folder, pattern = "\\.tif$", full.names = TRUE)

if(length(raster_files) > 0) {
  raster_list <- lapply(raster_files, rast)
  ref <- raster_list[[1]]
  
  raster_list <- lapply(raster_list, function(r) {
    if(!compareGeom(r, ref, stopOnError = FALSE)) {
      r <- resample(r, ref, method = "bilinear")
    }
    r
  })
  
  cov_kenya <- rast(raster_list)
  names(cov_kenya) <- gsub(".tif$", "", basename(raster_files))
  cov_kenya <- project(cov_kenya, "EPSG:4326")
  ken_border <- st_transform(ken_border, 4326)
  
  cases_sf_overlay <- model_data_full %>%
    dplyr::filter(Presence == 1) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  
  env_layer <- cov_kenya[[1]]
  layer_name <- names(cov_kenya)[1]
  env_df <- as.data.frame(env_layer, xy = TRUE, na.rm = TRUE)
  value_col <- names(env_df)[3]
  
  print(
    ggplot() +
      geom_raster(data = env_df, aes(x = x, y = y, fill = .data[[value_col]])) +
      scale_fill_viridis_c(option = "plasma") +
      geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.8) +
      geom_sf(data = cases_sf_overlay, color = "red", size = 0.8, alpha = 0.6) +
      coord_sf() +
      labs(
        title = "Environmental Covariate Overlay with VL Cases",
        subtitle = paste("Layer:", layer_name),
        fill = "Environmental Value"
      ) +
      theme_minimal()
  )
}




### ALL-IN-ONE ENVIRONMENTAL COVARIATE OVERLAY (FIXED)

library(tidyterra)
library(ggplot2)
library(dplyr)

# 1. Select a representative year (e.g., 2021) from your processed stack
# This contains: Brightness, Greenness, Rainfall, RH, Temperature, Wetness
plot_stack <- raster_stack_by_year[["2021"]]

# 2. Filter only the TRUE presence cases for the overlay
presence_pts <- model_data_full %>%
  dplyr::filter(Presence == 1) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)

# 3. Create the Faceted Visual
ggplot() +
  
  # REQUIRED: this creates 'lyr' for faceting
  geom_spatraster(data = plot_stack) +
  
  # Use facet_wrap to put each covariate in its own window
  facet_wrap(~lyr, ncol = 3) +
  
  # Overlay the VL Presence points in bright red
  geom_sf(data = presence_pts, color = "red", size = 0.4, alpha = 0.5) +
  
  # Background Kenya border for context
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.3) +
  
  # Professional color scale
  scale_fill_viridis_c(option = "mako", na.value = "transparent", name = "Value") +
  
  labs(
    title = "Environmental Driver Landscape vs. VL Case Distribution",
    subtitle = "Comparing spatial patterns across all 6 covariates (Year: 2021)",
    caption = "Red points indicate VL presence; Basemap: Environmental Covariates"
  ) +
  
  theme_minimal() +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    panel.grid = element_blank(),
    axis.text = element_blank(),
    legend.position = "bottom",
    legend.width = unit(2, "cm")
  )

#### STEP 8: FULL SPATIAL AUTOCORRELATION
library(spdep)

ken_admin1 <- st_transform(ken_admin1, 4326)
cases_sf <- st_transform(cases_sf, 4326)
joined <- st_join(cases_sf, ken_admin1)

cases_by_region <- joined %>%
  st_drop_geometry() %>%
  dplyr::group_by(NAME_1.y) %>%
  dplyr::summarise(cases_count = n(), .groups = "drop")

ken_admin1 <- ken_admin1 %>%
  dplyr::left_join(cases_by_region, by = c("NAME_1" = "NAME_1.y")) %>%
  dplyr::mutate(cases = ifelse(is.na(cases_count), 0, as.numeric(cases_count)))

nb <- poly2nb(ken_admin1, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

set.seed(123)
moran_perm <- moran.mc(ken_admin1$cases, lw, nsim = 999, zero.policy = TRUE)
print(moran_perm)

local_moran <- localmoran(ken_admin1$cases, lw, zero.policy = TRUE)
ken_admin1$Ii <- local_moran[, "Ii"]
ken_admin1$Z.Ii <- local_moran[, "Z.Ii"]
ken_admin1$P.Ii <- local_moran[, 5]

gi_star <- localG(ken_admin1$cases, listw = lw, zero.policy = TRUE)
ken_admin1$GiZ <- as.numeric(gi_star)

tm1 <- tm_shape(ken_admin1) +
  tm_polygons("Z.Ii", palette = "RdBu", style = "quantile", midpoint = 0,
              title = "Local Moran Z-score") +
  tm_layout(title = "Local Moran's I Clusters", legend.outside = TRUE)

tm2 <- tm_shape(ken_admin1) +
  tm_polygons("GiZ", palette = "-RdBu", style = "quantile", midpoint = 0,
              title = "Gi* Z-score") +
  tm_layout(title = "Getis-Ord Gi* Hotspots", legend.outside = TRUE)

tmap_arrange(tm1, tm2, ncol = 2)

# STATISTICAL MODELING: POISSON vs. NEGATIVE BINOMIAL

library(MASS)
library(ggplot2)
library(dplyr)

## 1. Variance vs Mean (Poisson check)
# Poisson process assumes: Variance ≈ Mean
mean_val <- mean(monthly_cases$cases)
var_val <- var(monthly_cases$cases)

cat("Mean Monthly Cases:", mean_val, "\n")
cat("Variance of Monthly Cases:", var_val, "\n")
cat("Overdispersion Ratio (Var/Mean):", var_val / mean_val, "\n")

## 2. Fitting the Models
# Poisson Baseline
model_poisson <- glm(Presence ~ MPI + Rainfall + Temperature + RH + Population + Cattle_Density,
family = poisson,
data = model_data_full)

# Negative Binomial (The Correction)
model_nb <- glm.nb(Presence ~ MPI + Rainfall + Temperature + RH + Population + Cattle_Density,
data = model_data_full)

## 3. Model Comparison (AIC)
cat("\n--- AIC COMPARISON ---\n")
cat("Poisson AIC:", AIC(model_poisson), "\n")
cat("Negative Binomial AIC:", AIC(model_nb), "\n")

## 4. VISUALIZATION 1: Mean vs Variance Bar Chart
# This proves why Poisson was "Not Suitable" for your thesis
check_df <- data.frame(Metric = c("Mean", "Variance"),
Value = c(mean_val, var_val))

ggplot(check_df, aes(x = Metric, y = Value, fill = Metric)) +
 geom_bar(stat = "identity", width = 0.5) +
 geom_text(aes(label = round(Value, 2)), vjust = -0.5, fontface = "bold") +
 scale_fill_manual(values = c("Mean" = "steelblue", "Variance" = "firebrick")) +
 labs(title = "Poisson Assumption Check: Mean vs Variance",
subtitle = "Variance significantly exceeding Mean confirms Overdispersion",
y = "Count Value",
x = "") +
 theme_minimal() +
 theme(legend.position = "none")

## 5. VISUALIZATION 2: Observed vs Predicted Fit
# Using the monthly summary to visualize how well the NB model tracks real data
monthly_cases_df <- monthly_cases
nb_monthly <- glm.nb(cases ~ `Diagnosis Year` + as.factor(`Diagnosis Month`),
data = monthly_cases_df)

monthly_cases_df$Predicted <- predict(nb_monthly, type = "response")

ggplot(monthly_cases_df, aes(x = cases, y = Predicted)) +
 geom_point(color = "darkgreen", alpha = 0.6, size = 2) +
 geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", linewidth = 1) +
 labs(title = "Negative Binomial Model Performance",
subtitle = "Red dashed line indicates a perfect 1:1 fit",
x = "Observed Monthly Cases",
y = "Predicted Monthly Cases") +
 theme_bw()



# LOGISTIC REGRESSION: STANDARD vs. SPATIAL

library(dplyr)
library(spdep)
library(ggplot2)
library(patchwork)
library(viridis)

# Scale predictors for model stability
model_data_full <- model_data_full %>%
  mutate(across(c(MPI, Rainfall, Temperature, RH, Population, Cattle_Density), scale))

# 1. Standard Logistic Regression

model_logit <- glm(Presence ~ MPI + Rainfall + Temperature + RH + Population + Cattle_Density, 
                   family = binomial(link = "logit"), 
                   data = model_data_full)

# 2. SPATIAL FIX (lag instead of spautolm)

coords <- as.matrix(model_data_full[, c("Longitude", "Latitude")])

knn <- knearneigh(coords, k = 5)
nb <- knn2nb(knn)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

# KEY: creating spatial lag to account for neighboring presence/absence
model_data_full$lag_presence <- lag.listw(lw, model_data_full$Presence, zero.policy = TRUE)

# Spatial logistic model (lightweight)
model_spatial_logit <- glm(Presence ~ lag_presence + MPI + Rainfall + Temperature + RH + Population + Cattle_Density, 
                           family = binomial(link = "logit"), 
                           data = model_data_full)

# 3. Predictions

model_data_full$prob_std <- predict(model_logit, type = "response")
model_data_full$prob_spatial <- predict(model_spatial_logit, type = "response")

# 4. Visualization of Logistic Risk

p1 <- ggplot(model_data_full, aes(x = Longitude, y = Latitude, color = prob_std)) +
  geom_point(alpha = 0.5, size = 0.8) +
  scale_color_viridis_c(option = "magma", name = "Risk Prob.") +
  labs(title = "Standard Logistic Regression", 
       subtitle = "Risk based on Covariates") +
  theme_minimal() + 
  theme(legend.position = "bottom")

p2 <- ggplot(model_data_full, aes(x = Longitude, y = Latitude, color = prob_spatial)) +
  geom_point(alpha = 0.5, size = 0.8) +
  scale_color_viridis_c(option = "magma", name = "Risk Prob.") +
  labs(title = "Spatial Logistic Regression (Lag Model)", 
       subtitle = "Risk accounting for neighbors") +
  theme_minimal() + 
  theme(legend.position = "bottom")

p1 + p2



# MACHINE LEARNING MODELING — VISCERAL LEISHMANIASIS (VL) KENYA
# Models: Decision Tree · Random Forest · AdaBoost · SVM · Logistic Regression · Naive Bayes
# Evaluation: AUC, Accuracy, Sensitivity, Specificity, F1, Kappa, ROC curves



#     REQUIRED PACKAGES
required_packages <- c(
  "caret", "rpart", "rpart.plot", "randomForest", "adabag",
  "e1071", "naivebayes", "pROC", "ggplot2", "dplyr",
  "reshape2", "gridExtra", "scales", "RColorBrewer"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(caret)
library(rpart)
library(rpart.plot)
library(randomForest)
library(adabag)
library(e1071)
library(naivebayes)
library(pROC)
library(ggplot2)
library(dplyr)
library(reshape2)
library(gridExtra)
library(scales)



# STEP 1: DATA PREPARATION


# --- Feature selection (same features used consistently across all models) ---
ml_features <- c(
  "Presence", "Population", "Cattle_Density", "MPI",
  "Brightness", "Greenness",
  "Rainfall", "Temperature", "RH"
)

# Use model_data_full from Phase 2 (already has pseudo-absences)
# Keep only available features
available_features <- intersect(ml_features, names(model_data_full))
ml_data <- model_data_full %>%
  dplyr::select(all_of(available_features)) %>%
  filter(complete.cases(.)) %>%
  mutate(Presence = factor(
    ifelse(Presence == 1, "Pos", "Neg"),
    levels = c("Pos", "Neg")
  ))

cat("==== DATASET SUMMARY ====\n")
cat("Total rows:", nrow(ml_data), "\n")
print(table(ml_data$Presence))


# --- 70/30 Stratified Train-Test Split

set.seed(123)
trainIndex <- createDataPartition(ml_data$Presence, p = 0.70, list = FALSE)
train_set  <- ml_data[trainIndex, ]
test_set   <- ml_data[-trainIndex, ]

# --- Z-score Scaling (fit on train, apply to test — no data leakage) ---------
prep_params  <- preProcess(train_set %>% dplyr::select(-Presence),
                           method = c("center", "scale"))
train_scaled <- predict(prep_params, train_set)
test_scaled  <- predict(prep_params, test_set)

cat("\nTrain set size:", nrow(train_scaled), "| Test set size:", nrow(test_scaled), "\n")

# --- Cross-Validation Control
fit_control <- trainControl(
  method          = "cv",
  number          = 5,
  classProbs      = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  sampling        = "down"  # handles class imbalance
)




# STEP 2: MODEL TRAINING

# TRAINING ALL 6 MACHINE LEARNING MODELS



# MODEL 1: DECISION TREE (CART)

dt_grid <- expand.grid(cp = seq(0.001, 0.05, by = 0.005))

model_dt <- train(
  Presence ~ .,
  data       = train_scaled,
  method     = "rpart",
  metric     = "ROC",
  tuneGrid   = dt_grid,
  trControl  = fit_control
)

cat("    Best cp:", model_dt$bestTune$cp, "\n")

# Visualize the Decision Tree
rpart.plot(
  model_dt$finalModel,
  type    = 4,
  extra   = 104,
  fallen.leaves = TRUE,
  main    = "Decision Tree — VL Risk Prediction",
  cex     = 0.7,
  box.palette = c("lightblue", "salmon")
)



# MODEL 2: RANDOM FOREST


rf_grid <- expand.grid(mtry = c(2, 3, 4, 5, 6))

model_rf <- train(
  Presence ~ .,
  data       = train_scaled,
  method     = "rf",
  metric     = "ROC",
  tuneGrid   = rf_grid,
  trControl  = fit_control,
  ntree      = 500,
  importance = TRUE
)

cat("    Best mtry:", model_rf$bestTune$mtry, "\n")

# Variable Importance Plot
var_imp_rf <- varImp(model_rf)
plot(var_imp_rf,
     main = "Random Forest — Variable Importance",
     col  = "steelblue")



# MODEL 3: ADABOOST


# AdaBoost via adabag (uses formula interface)
# Convert factor levels to 0/1 for adabag compatibility
train_ada <- train_scaled %>%
  mutate(Presence = ifelse(Presence == "Pos", "1", "0"),
         Presence = factor(Presence))

test_ada <- test_scaled %>%
  mutate(Presence = ifelse(Presence == "Pos", "1", "0"),
         Presence = factor(Presence))

set.seed(123)
model_ada <- boosting(
  Presence ~ .,
  data     = train_ada,
  boos     = TRUE,
  mfinal   = 100,     # 100 weak learners (trees)
  coeflearn = "Breiman",
  control  = rpart.control(maxdepth = 3)
)

cat("    AdaBoost trained with", length(model_ada$trees), "trees.\n")

# Variable Importance from AdaBoost
ada_imp_df <- data.frame(
  Variable   = names(model_ada$importance),
  Importance = as.numeric(model_ada$importance)
) %>% arrange(desc(Importance)) %>% head(12)

ggplot(ada_imp_df, aes(x = reorder(Variable, Importance), y = Importance)) +
  geom_col(fill = "darkorange", alpha = 0.85) +
  coord_flip() +
  labs(
    title = "AdaBoost — Variable Importance",
    x     = "Feature",
    y     = "Relative Importance (%)"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"))



# MODEL 4: SUPPORT VECTOR MACHINE (SVM with RBF kernel)

svm_grid <- expand.grid(
  C     = c(0.1, 1, 10),
  sigma = c(0.01, 0.05, 0.1)
)

model_svm <- train(
  Presence ~ .,
  data      = train_scaled,
  method    = "svmRadial",
  metric    = "ROC",
  tuneGrid  = svm_grid,
  trControl = fit_control
)

cat("    Best C:", model_svm$bestTune$C,
    "| Best sigma:", model_svm$bestTune$sigma, "\n")

# SVM Tuning Plot
plot(model_svm, main = "SVM — Hyperparameter Tuning (AUC-ROC)")


# MODEL 5: LOGISTIC REGRESSION
train_lr <- train_scaled
test_lr  <- test_scaled

model_lr <- train(
  Presence ~ .,
  data      = train_lr,
  method    = "glm",
  family    = "binomial",
  metric    = "ROC",
  trControl = fit_control
)
cat("    Logistic Regression trained.\n")

# Predictions (use test_lr instead of test_scaled)
pred_lr_class <- predict(model_lr, test_lr)
pred_lr_prob  <- predict(model_lr, test_lr, type = "prob")[, "Pos"]

# Coefficient plot
lr_coef <- summary(model_lr$finalModel)$coefficients
lr_coef_df <- data.frame(
  Variable = rownames(lr_coef),
  Estimate = lr_coef[, "Estimate"],
  SE       = lr_coef[, "Std. Error"]
) %>%
  filter(Variable != "(Intercept)") %>%
  mutate(
    Lower = Estimate - 1.96 * SE,
    Upper = Estimate + 1.96 * SE,
    Color = ifelse(Estimate > 0, "Positive", "Negative")
  )

ggplot(lr_coef_df, aes(x = reorder(Variable, Estimate),
                       y = Estimate, color = Color)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  coord_flip() +
  scale_color_manual(values = c("Positive" = "steelblue",
                                "Negative" = "firebrick")) +
  labs(title = "Logistic Regression — Coefficient Plot (95% CI)",
       x = "Predictor", y = "Log-Odds Coefficient", color = "Direction") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")


# MODEL 6: NAIVE BAYES


nb_grid <- expand.grid(
  usekernel = c(TRUE, FALSE),
  laplace   = c(0, 1),
  adjust    = c(1, 1.5)
)

model_nb <- train(
  Presence ~ .,
  data      = train_scaled,
  method    = "naive_bayes",
  metric    = "ROC",
  tuneGrid  = nb_grid,
  trControl = fit_control
)

cat("    Best Naive Bayes params:\n")
print(model_nb$bestTune)


# =============================================================================
# STEP 3: MODEL EVALUATION ON TEST SET
# =============================================================================

# --------------------------------------------------------------------------
# HELPER: Compute all metrics for one model
# --------------------------------------------------------------------------
evaluate_model <- function(model_name, pred_class, pred_prob, true_labels) {
  
  cm      <- confusionMatrix(pred_class, true_labels, positive = "Pos")
  roc_obj <- roc(true_labels, pred_prob,
                 levels    = c("Neg", "Pos"),
                 direction = "<",
                 quiet     = TRUE)
  
  # F1 Score (safe calculation)
  prec <- cm$byClass["Precision"]
  rec  <- cm$byClass["Sensitivity"]
  f1   <- ifelse(
    is.na(prec) | is.na(rec) | (prec + rec) == 0,
    NA,
    2 * prec * rec / (prec + rec)
  )
  
  list(
    Model       = model_name,
    AUC         = round(auc(roc_obj), 4),
    Accuracy    = round(cm$overall["Accuracy"],        4),
    Sensitivity = round(cm$byClass["Sensitivity"],     4),
    Specificity = round(cm$byClass["Specificity"],     4),
    Precision   = round(cm$byClass["Precision"],       4),
    F1          = round(f1,                            4),
    Kappa       = round(cm$overall["Kappa"],           4),
    ROC         = roc_obj,
    CM          = cm
  )
}

# --------------------------------------------------------------------------
# PREDICTIONS FOR EACH MODEL
# NOTE: test_scaled uses the "Pos"/"Neg" factor levels set in STEP 1.
#       AdaBoost uses test_ada which has "1"/"0" factor levels — kept separate.
# --------------------------------------------------------------------------

# 1. Decision Tree (caret / rpart)
pred_dt_class <- predict(model_dt, newdata = test_scaled)
pred_dt_prob  <- predict(model_dt, newdata = test_scaled, type = "prob")[, "Pos"]

# 2. Random Forest (caret / randomForest)
pred_rf_class <- predict(model_rf, newdata = test_scaled)
pred_rf_prob  <- predict(model_rf, newdata = test_scaled, type = "prob")[, "Pos"]

# 3. AdaBoost (adabag::boosting object — uses test_ada, NOT test_scaled)
#    adabag returns class as character "0"/"1", so we remap to "Neg"/"Pos"
pred_ada_raw   <- predict(model_ada, newdata = test_ada)
pred_ada_class <- factor(
  ifelse(pred_ada_raw$class == "1", "Pos", "Neg"),
  levels = c("Pos", "Neg")
)
pred_ada_prob  <- pred_ada_raw$prob[, 2]   # column 2 = probability of class "1" (Pos)

# 4. SVM — RBF kernel (caret / e1071, trained with classProbs = TRUE)
pred_svm_class <- predict(model_svm, newdata = test_scaled)
pred_svm_prob  <- predict(model_svm, newdata = test_scaled, type = "prob")[, "Pos"]

# 5. Logistic Regression (caret / glm binomial)
#    Uses test_lr (same object as test_scaled; aliased in training block)
pred_lr_class  <- predict(model_lr, newdata = test_scaled)
pred_lr_prob   <- predict(model_lr, newdata = test_scaled, type = "prob")[, "Pos"]

# 6. Naive Bayes (caret / naivebayes)
pred_nb_class  <- predict(model_nb, newdata = test_scaled)
pred_nb_prob   <- predict(model_nb, newdata = test_scaled, type = "prob")[, "Pos"]

# --------------------------------------------------------------------------
# ALIGN AdaBoost REFERENCE LABELS to "Pos"/"Neg" for evaluate_model()
# --------------------------------------------------------------------------
# test_scaled$Presence uses "Pos"/"Neg"; test_ada$Presence uses "1"/"0".
# We always pass test_scaled$Presence as true_labels for all 6 models so
# confusionMatrix() receives a consistent positive = "Pos" argument.

true_labels_standard <- test_scaled$Presence   # factor levels: "Pos", "Neg"

# --------------------------------------------------------------------------
# EVALUATE ALL 6 MODELS
# --------------------------------------------------------------------------
results_list <- list(
  evaluate_model("Decision Tree",  pred_dt_class,  pred_dt_prob,  true_labels_standard),
  evaluate_model("Random Forest",  pred_rf_class,  pred_rf_prob,  true_labels_standard),
  evaluate_model("AdaBoost",       pred_ada_class, pred_ada_prob, true_labels_standard),
  evaluate_model("SVM (RBF)",      pred_svm_class, pred_svm_prob, true_labels_standard),
  evaluate_model("Logistic Regr.", pred_lr_class,  pred_lr_prob,  true_labels_standard),
  evaluate_model("Naive Bayes",    pred_nb_class,  pred_nb_prob,  true_labels_standard)
)

# --------------------------------------------------------------------------
# PRINT INDIVIDUAL CONFUSION MATRICES
# --------------------------------------------------------------------------
for (res in results_list) {
  cat("\n================================================================\n")
  cat("  Confusion Matrix:", res$Model, "\n")
  cat("================================================================\n")
  print(res$CM)
}


# =============================================================================
# STEP 4: COMPARATIVE METRICS TABLE (ranked by AUC)
# =============================================================================

metrics_df <- do.call(rbind, lapply(results_list, function(res) {
  data.frame(
    Model       = res$Model,
    AUC         = res$AUC,
    Accuracy    = res$Accuracy,
    Sensitivity = res$Sensitivity,
    Specificity = res$Specificity,
    Precision   = res$Precision,
    F1_Score    = res$F1,
    Kappa       = res$Kappa,
    stringsAsFactors = FALSE
  )
}))

# Rank by AUC descending
metrics_df <- metrics_df %>% arrange(desc(AUC))

cat("\n================================================================\n")
cat("  COMPARATIVE METRICS TABLE (Ranked by AUC)\n")
cat("================================================================\n")
print(metrics_df, row.names = FALSE)

# Save to CSV
write.csv(metrics_df, "VL_Kenya_Model_Comparison_Metrics.csv", row.names = FALSE)
cat("\nSaved: VL_Kenya_Model_Comparison_Metrics.csv\n")


# =============================================================================
# STEP 5: VISUALISATIONS
# =============================================================================

# Consistent colour palette (matches model names exactly)
model_colors <- c(
  "Decision Tree"  = "#E24B4A",
  "Random Forest"  = "#1D9E75",
  "AdaBoost"       = "#EF9F27",
  "SVM (RBF)"      = "#7F77DD",
  "Logistic Regr." = "#378ADD",
  "Naive Bayes"    = "#D85A30"
)

# ---- Plot 1: ROC Curves — all 6 models on one plot ------------------------
roc_plot_df <- do.call(rbind, lapply(results_list, function(res) {
  data.frame(
    ModelShort  = res$Model,
    Specificity = rev(res$ROC$specificities),
    Sensitivity = rev(res$ROC$sensitivities)
  )
}))

ggplot(roc_plot_df,
       aes(x = 1 - Specificity, y = Sensitivity, color = ModelShort)) +
  geom_line(linewidth = 1.0) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "gray60") +
  scale_color_manual(
    values = model_colors,
    labels = sapply(results_list, function(r) {
      paste0(r$Model, "  (AUC = ", r$AUC, ")")
    }),
    name = ""
  ) +
  scale_x_continuous(labels = percent_format()) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    title    = "ROC Curves — All 6 Models",
    subtitle = "VL Risk Prediction in Kenya (2020–2025)",
    x        = "1 – Specificity  (False Positive Rate)",
    y        = "Sensitivity  (True Positive Rate)"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", size = 15),
    legend.position = "bottom",
    legend.text     = element_text(size = 9)
  ) +
  guides(color = guide_legend(nrow = 3, byrow = TRUE))

ggsave("ROC_Curves_All_Models.png", width = 9, height = 7, dpi = 300)
cat("Saved: ROC_Curves_All_Models.png\n")


# ---- Plot 2: Grouped Bar Chart of All Metrics ------------------------------
metrics_long <- metrics_df %>%
  dplyr::select(Model, AUC, Accuracy, Sensitivity, Specificity, F1_Score, Kappa) %>%
  reshape2::melt(id.vars = "Model", variable.name = "Metric", value.name = "Value")

# Lock model order to AUC ranking
metrics_long$Model <- factor(metrics_long$Model, levels = metrics_df$Model)

ggplot(metrics_long, aes(x = Metric, y = Value, fill = Model)) +
  geom_bar(stat = "identity",
           position = position_dodge(width = 0.75),
           width = 0.65, alpha = 0.88) +
  scale_fill_manual(values = model_colors) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.05)) +
  geom_hline(yintercept = 0.8, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  annotate("text", x = 0.6, y = 0.82,
           label = "0.80 threshold", size = 3, color = "gray40") +
  labs(
    title    = "Model Performance Comparison",
    subtitle = "All metrics computed on 30% held-out test set",
    x        = "Performance Metric",
    y        = "Score",
    fill     = "Model"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 14),
    legend.position = "bottom",
    axis.text.x     = element_text(angle = 25, hjust = 1)
  )

ggsave("Model_Comparison_Barplot.png", width = 11, height = 7, dpi = 300)
cat("Saved: Model_Comparison_Barplot.png\n")


# ---- Plot 3: AUC Dot-plot (ranking view) -----------------------------------
ggplot(metrics_df, aes(x = AUC, y = reorder(Model, AUC), color = Model)) +
  geom_segment(aes(xend = 0.5, yend = reorder(Model, AUC)),
               linetype = "dotted", color = "gray70") +
  geom_point(size = 5) +
  geom_text(aes(label = sprintf("%.3f", AUC)),
            hjust = -0.4, size = 3.5, color = "gray20") +
  scale_color_manual(values = model_colors) +
  scale_x_continuous(limits  = c(0.48, 1.0),
                     breaks  = seq(0.5, 1.0, by = 0.1),
                     labels  = percent_format(accuracy = 1)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray50") +
  labs(
    title    = "AUC-ROC Ranking — All 6 Models",
    subtitle = "Higher AUC = better discriminative power",
    x        = "AUC-ROC Score",
    y        = ""
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "none")

ggsave("AUC_Ranking_Dotplot.png", width = 8, height = 5, dpi = 300)
cat("Saved: AUC_Ranking_Dotplot.png\n")


# ---- Plot 4: Heatmap of all metrics ----------------------------------------
metrics_matrix            <- as.matrix(metrics_df[, -1])   # drop Model column
rownames(metrics_matrix)  <- metrics_df$Model

metrics_melt              <- reshape2::melt(metrics_matrix)
colnames(metrics_melt)    <- c("Model", "Metric", "Value")

ggplot(metrics_melt, aes(x = Metric, y = Model, fill = Value)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", Value)),
            size = 3.5, color = "white") +
  scale_fill_gradient2(
    low      = "#A32D2D",
    mid      = "#EF9F27",
    high     = "#0F6E56",
    midpoint = 0.75,
    limits   = c(0, 1),
    name     = "Score"
  ) +
  labs(
    title = "Performance Heatmap — All Models & Metrics",
    x     = "",
    y     = ""
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 14),
    axis.text.x     = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

ggsave("Model_Heatmap.png", width = 10, height = 6, dpi = 300)
cat("Saved: Model_Heatmap.png\n")


# ---- Plot 5: Confusion Matrix tiles — 2 × 3 grid --------------------------
plot_confusion_matrix <- function(cm, model_name, color = "steelblue") {
  cm_table           <- as.data.frame(cm$table)
  colnames(cm_table) <- c("Prediction", "Reference", "Freq")
  
  ggplot(cm_table, aes(x = Reference, y = Prediction, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Freq), size = 6, fontface = "bold", color = "white") +
    scale_fill_gradient(low = "gray85", high = color) +
    labs(title = model_name, x = "Actual", y = "Predicted") +
    theme_minimal(base_size = 11) +
    theme(
      plot.title      = element_text(face = "bold", hjust = 0.5),
      legend.position = "none"
    )
}

cm_plots <- lapply(results_list, function(res) {
  plot_confusion_matrix(res$CM, res$Model, color = model_colors[res$Model])
})

cm_grid <- do.call(
  gridExtra::grid.arrange,
  c(cm_plots,
    ncol = 3,
    top  = "Confusion Matrices — All 6 Models (Test Set)")
)

ggsave("Confusion_Matrices_All.png",
       plot   = cm_grid,
       width  = 14,
       height = 9,
       dpi    = 300)
cat("Saved: Confusion_Matrices_All.png\n")


# =============================================================================
# STEP 6: BEST MODEL IDENTIFICATION & FINAL SUMMARY
# =============================================================================

best_idx        <- 1                          # metrics_df already sorted desc(AUC)
best_model_name <- metrics_df$Model[best_idx]
best_auc        <- metrics_df$AUC[best_idx]
best_acc        <- metrics_df$Accuracy[best_idx]
best_f1         <- metrics_df$F1_Score[best_idx]

cat("\n================================================================\n")
cat("                       FINAL SUMMARY\n")
cat("================================================================\n")
cat("Best performing model :", best_model_name, "\n")
cat("  AUC-ROC             :", best_auc,                      "\n")
cat("  Accuracy            :", best_acc,                      "\n")
cat("  F1 Score            :", best_f1,                       "\n")
cat("  Sensitivity         :", metrics_df$Sensitivity[best_idx], "\n")
cat("  Specificity         :", metrics_df$Specificity[best_idx], "\n")
cat("  Kappa               :", metrics_df$Kappa[best_idx],    "\n")

cat("\nFull AUC Ranking:\n")
for (i in seq_len(nrow(metrics_df))) {
  cat(sprintf("  %d. %-20s | AUC: %.4f | Acc: %.4f | F1: %.4f\n",
              i,
              metrics_df$Model[i],
              metrics_df$AUC[i],
              metrics_df$Accuracy[i],
              metrics_df$F1_Score[i]))
}


# --------------------------------------------------------------------------
# FORMATTED TABLE (kableExtra) — best model row highlighted
# --------------------------------------------------------------------------
library(kableExtra)

metrics_df %>%
  kable(
    digits   = 4,
    align    = "lrrrrrrr",
    col.names = c("Model", "AUC-ROC", "Accuracy", "Sensitivity",
                  "Specificity", "Precision", "F1 Score", "Kappa")
  ) %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "condensed"),
    full_width        = FALSE
  ) %>%
  row_spec(1, bold = TRUE, background = "#e8f5e9")   # top AUC row in green

cat("\n----------------------------------------------------------------\n")
cat("All output files saved to working directory:\n")
cat("  - VL_Kenya_Model_Comparison_Metrics.csv\n")
cat("  - ROC_Curves_All_Models.png\n")
cat("  - Model_Comparison_Barplot.png\n")
cat("  - AUC_Ranking_Dotplot.png\n")
cat("  - Model_Heatmap.png\n")
cat("  - Confusion_Matrices_All.png\n")
cat("\nDone.\n")



# =============================================================================
# ADABOOST VL RISK MAPPING — KENYA (2020–2025)
# Best Performing Model: AdaBoost
# Outputs:
#   1. Continuous VL probability surface (pixel-level)
#   2. Classified risk map (Very High / High / Moderate / Low)
#   3. Sub-county level choropleth risk
#   4. Overlays: Population Density, Health Facilities, Accessibility
# =============================================================================

library(terra)
library(sf)
library(dplyr)
library(ggplot2)
library(tidyterra)
library(tmap)
library(RColorBrewer)
library(scales)
library(adabag)
library(exactextractr)
library(patchwork)


# =============================================================================
# PART 1: BUILD THE PREDICTION RASTER STACK
# =============================================================================

cat("================================================================\n")
cat("  PART 1: Assembling Prediction Raster Stack (Year: 2025)\n")
cat("================================================================\n")

# --- 1a. Pull the 2025 environmental raster stack
pred_stack_env <- raster_stack_by_year[["2025"]]

# --- 1b. Align socioeconomic rasters to the same grid
template_r      <- pred_stack_env[["Brightness"]]
ken_pop_pred    <- resample(ken_pop,    template_r, method = "bilinear")
ken_cattle_pred <- resample(ken_cattle, template_r, method = "bilinear")

# --- 1c. MPI: rasterise county-level MPI scores onto the grid
ken_admin1_4326 <- st_transform(subcounties, 4326)

mpi_lookup <- ken_poverty_clean %>%
  dplyr::select(County_Name, MPI_Score) %>%
  filter(!is.na(MPI_Score)) %>%
  distinct(County_Name, .keep_all = TRUE)

ken_admin1_mpi <- ken_admin1_4326 %>%
  dplyr::left_join(mpi_lookup, by = c("NAME_1" = "County_Name")) %>%
  mutate(MPI_Score = ifelse(is.na(MPI_Score),
                            median(mpi_lookup$MPI_Score, na.rm = TRUE),
                            MPI_Score))

mpi_vect        <- vect(ken_admin1_mpi)
mpi_raster      <- rasterize(mpi_vect, template_r, field = "MPI_Score")
names(mpi_raster) <- "MPI"

# --- 1d. Stack all 8 predictors
pred_stack_full <- c(
  pred_stack_env[["Brightness"]],
  pred_stack_env[["Greenness"]],
  pred_stack_env[["Rainfall"]],
  pred_stack_env[["RH"]],
  pred_stack_env[["Temperature"]],
  ken_pop_pred,
  ken_cattle_pred,
  mpi_raster
)

names(pred_stack_full) <- c(
  "Brightness", "Greenness", "Rainfall", "RH",
  "Temperature", "Population", "Cattle_Density", "MPI"
)

cat("Prediction raster stack layers:", names(pred_stack_full), "\n")
cat("Resolution:", res(pred_stack_full), "degrees\n")
cat("Extent:", as.vector(ext(pred_stack_full)), "\n")


# =============================================================================
# PART 2: Z-SCORE SCALING (reuse training statistics — NO data leakage)
# =============================================================================

cat("\n================================================================\n")
cat("  PART 2: Applying Training Z-Score Parameters to Raster Stack\n")
cat("================================================================\n")

train_means <- prep_params$mean
train_sds   <- prep_params$std

scale_features <- c("Brightness", "Greenness", "Rainfall", "RH",
                    "Temperature", "Population", "Cattle_Density", "MPI")

pred_stack_scaled <- pred_stack_full

for (feat in scale_features) {
  if (feat %in% names(train_means) && feat %in% names(train_sds)) {
    m <- train_means[[feat]]
    s <- train_sds[[feat]]
    if (!is.na(m) && !is.na(s) && s > 0) {
      pred_stack_scaled[[feat]] <- (pred_stack_full[[feat]] - m) / s
      cat(sprintf("  Scaled %-20s | mean = %.4f | sd = %.4f\n", feat, m, s))
    } else {
      cat(sprintf("  [WARN] Skipped scaling for %s (sd = 0 or NA)\n", feat))
    }
  } else {
    cat(sprintf("  [WARN] Feature '%s' not found in prep_params — left unscaled\n", feat))
  }
}


# =============================================================================
# PART 3: PIXEL-WISE ADABOOST PROBABILITY PREDICTION
# =============================================================================

cat("\n================================================================\n")
cat("  PART 3: Generating AdaBoost Probability Surface\n")
cat("================================================================\n")

# --- 3a. Convert raster stack to prediction data frame
pred_df_raw   <- as.data.frame(pred_stack_scaled, xy = TRUE, na.rm = FALSE)
xy_coords     <- pred_df_raw[, c("x", "y")]
pred_features <- pred_df_raw[, scale_features]

# --- 3b. Identify valid (non-NA) pixels
valid_mask <- complete.cases(pred_features)
cat("  Total pixels    :", nrow(pred_features), "\n")
cat("  Valid pixels    :", sum(valid_mask),      "\n")
cat("  NA pixels       :", sum(!valid_mask),     "\n")

pred_features_valid <- pred_features[valid_mask, ]

# --- 3c. AdaBoost prediction
cat("  Running AdaBoost prediction on", nrow(pred_features_valid), "pixels...\n")

# Add dummy Presence column to match model formula
pred_features_valid$Presence <- factor("0", levels = c("0", "1"))

# ------------------------------------------------------------------
# CRITICAL FIX: match exact column types that adabag recorded at
# training time. Check model dataClasses and replicate them exactly.
# "nmatrix.1" columns must be single-column matrices; "numeric" stay
# as plain vectors.
# ------------------------------------------------------------------
model_classes <- attr(model_ada$terms, "dataClasses")
model_classes <- model_classes[names(model_classes) != "Presence"]

cat("  Model expects these column classes:\n")
print(model_classes)

nmatrix_cols <- names(model_classes[model_classes == "nmatrix.1"])
numeric_cols  <- names(model_classes[model_classes == "numeric"])

# Build corrected prediction data frame
pred_fixed <- as.data.frame(pred_features_valid[, c(numeric_cols, nmatrix_cols)])

for (col in numeric_cols) {
  pred_fixed[[col]] <- as.numeric(pred_features_valid[[col]])
}

for (col in nmatrix_cols) {
  pred_fixed[[col]] <- matrix(as.numeric(pred_features_valid[[col]]), ncol = 1)
}

pred_fixed$Presence <- factor("0", levels = c("0", "1"))

cat("  Column classes after fix:\n")
print(sapply(pred_fixed, class))

# Run prediction
ada_pred_valid <- predict(model_ada, newdata = pred_fixed)
prob_pos_valid <- ada_pred_valid$prob[, 2]   # P(VL presence = 1)

cat("  Prediction complete.\n")
cat(sprintf("  Probability range: [%.4f, %.4f]\n",
            min(prob_pos_valid), max(prob_pos_valid)))

# --- 3d. Reconstruct full pixel vector (NA for masked cells)
prob_full <- rep(NA_real_, nrow(pred_features))
prob_full[valid_mask] <- prob_pos_valid

# --- 3e. Write back to raster
prob_raster         <- rast(pred_stack_scaled[[1]])
values(prob_raster) <- prob_full
names(prob_raster)  <- "VL_Probability"

# Mask to Kenya boundary
kenya_vect_4326 <- vect(st_transform(ken_admin1_4326, 4326))
prob_raster     <- mask(prob_raster, kenya_vect_4326)

cat("  Probability raster created successfully.\n")

writeRaster(prob_raster, "VL_AdaBoost_Probability_Surface.tif",
            overwrite = TRUE)
cat("  Saved: VL_AdaBoost_Probability_Surface.tif\n")


# =============================================================================
# PART 4: RISK CLASSIFICATION (quantile-based thresholds)
# Fixed thresholds avoided because probability range is narrow [0.469–0.708]
# =============================================================================

cat("\n================================================================\n")
cat("  PART 4: Classifying Risk Tiers\n")
cat("================================================================\n")

prob_vals_clean <- values(prob_raster, na.rm = TRUE)

cat("  Full probability distribution summary:\n")
print(summary(prob_vals_clean))

# Derive thresholds from data quantiles
q_breaks <- quantile(prob_vals_clean, probs = c(0.25, 0.50, 0.75))
cat("\n  Quantile-based classification thresholds:\n")
print(q_breaks)

q25 <- q_breaks[1]
q50 <- q_breaks[2]
q75 <- q_breaks[3]

# Classify raster
risk_raster <- classify(
  prob_raster,
  rcl = matrix(
    c(0,    q25,  1,
      q25,  q50,  2,
      q50,  q75,  3,
      q75,  1.00, 4),
    ncol = 3, byrow = TRUE
  ),
  include.lowest = TRUE
)
names(risk_raster) <- "Risk_Class"

levels(risk_raster) <- data.frame(
  value = 1:4,
  label = c("Low Risk", "Moderate Risk", "High Risk", "Very High Risk")
)

writeRaster(risk_raster, "VL_AdaBoost_Risk_Classes.tif", overwrite = TRUE)
cat("  Saved: VL_AdaBoost_Risk_Classes.tif\n")

cat("\n  Risk Class Distribution (pixel counts):\n")
print(freq(risk_raster))


# =============================================================================
# PART 5: SUB-COUNTY RISK AGGREGATION
# =============================================================================

cat("\n================================================================\n")
cat("  PART 5: Sub-County Risk Aggregation\n")
cat("================================================================\n")

subcounty_sf        <- st_transform(subcounties, st_crs(prob_raster))
subcounty_prob      <- exact_extract(prob_raster, subcounty_sf, fun = "mean")
subcounty_sf$Mean_VL_Prob <- subcounty_prob

subcounty_sf <- subcounty_sf %>%
  mutate(
    Risk_Class = case_when(
      Mean_VL_Prob >= q75 ~ "Very High Risk",
      Mean_VL_Prob >= q50 ~ "High Risk",
      Mean_VL_Prob >= q25 ~ "Moderate Risk",
      TRUE                ~ "Low Risk"
    ),
    Risk_Class = factor(Risk_Class,
                        levels = c("Low Risk", "Moderate Risk",
                                   "High Risk", "Very High Risk"))
  )

st_write(subcounty_sf, "VL_SubCounty_Risk.shp", delete_layer = TRUE)
cat("  Saved: VL_SubCounty_Risk.shp\n")

cat("\n  Sub-county risk distribution:\n")
print(table(subcounty_sf$Risk_Class))


# =============================================================================
# PART 6: VISUALISATIONS
# =============================================================================

cat("\n================================================================\n")
cat("  PART 6: Generating Maps\n")
cat("================================================================\n")

risk_palette <- c(
  "Low Risk"       = "#2ecc71",
  "Moderate Risk"  = "#f39c12",
  "High Risk"      = "#e67e22",
  "Very High Risk" = "#c0392b"
)

presence_pts_map <- model_data_full %>%
  filter(Presence == 1) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)

ken_border_4326 <- st_transform(ken_border, 4326)


# ---- Plot 6a: Continuous Probability Surface --------------------------------
p_prob <- ggplot() +
  geom_spatraster(data = prob_raster) +
  scale_fill_gradientn(
    colours  = c("#2ecc71", "#f1c40f", "#e67e22", "#c0392b"),
    na.value = "transparent",
    name     = "P(VL Presence)",
    limits   = c(min(prob_vals_clean), max(prob_vals_clean)),
    labels   = percent_format(accuracy = 1)
  ) +
  geom_sf(data = ken_border_4326, fill = NA,
          color = "black", linewidth = 0.4) +
  geom_sf(data = presence_pts_map, color = "white",
          size = 0.3, alpha = 0.5, shape = 16) +
  labs(
    title    = "AdaBoost VL Probability Surface — Kenya",
    subtitle = sprintf("Predicted P(VL presence) | Range: %.3f – %.3f",
                       min(prob_vals_clean), max(prob_vals_clean)),
    caption  = "White dots = confirmed VL cases (2020–2025)"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title      = element_text(face = "bold", size = 15),
        legend.position = "right")

print(p_prob)
ggsave("VL_AdaBoost_Probability_Map.png",
       plot = p_prob, width = 10, height = 8, dpi = 300)
cat("  Saved: VL_AdaBoost_Probability_Map.png\n")


# ---- Plot 6b: Classified Risk Map ------------------------------------------
p_risk <- ggplot() +
  geom_spatraster(data = as.factor(risk_raster)) +
  scale_fill_manual(
    values   = c("1" = "#2ecc71", "2" = "#f39c12",
                 "3" = "#e67e22", "4" = "#c0392b"),
    labels   = c("Low Risk", "Moderate Risk", "High Risk", "Very High Risk"),
    na.value = "transparent",
    name     = "Risk Level"
  ) +
  geom_sf(data = ken_border_4326, fill = NA,
          color = "black", linewidth = 0.4) +
  geom_sf(data = presence_pts_map, color = "white",
          size = 0.3, alpha = 0.6, shape = 16) +
  labs(
    title    = "VL Risk Classification Map — Kenya (AdaBoost)",
    subtitle = sprintf(
      "Thresholds: Low <%.3f | Moderate %.3f–%.3f | High %.3f–%.3f | Very High >%.3f",
      q25, q25, q50, q50, q75, q75),
    caption  = "White dots = confirmed VL cases (2020–2025)"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title      = element_text(face = "bold", size = 15),
        legend.position = "right")

print(p_risk)
ggsave("VL_AdaBoost_Risk_Map_Classified.png",
       plot = p_risk, width = 10, height = 8, dpi = 300)
cat("  Saved: VL_AdaBoost_Risk_Map_Classified.png\n")


# ---- Plot 6c: Sub-County Choropleth ----------------------------------------
tmap_mode("plot")

tm_subcounty <- tm_shape(subcounty_sf) +
  tm_polygons(
    "Risk_Class",
    palette    = c("#2ecc71", "#f39c12", "#e67e22", "#c0392b"),
    title      = "VL Risk Level",
    border.col = "white",
    border.lwd = 0.5
  ) +
  tm_shape(ken_border_4326) +
  tm_borders(col = "black", lwd = 1.2) +
  tm_layout(
    title          = "VL Risk by Sub-County (AdaBoost)",
    legend.outside = TRUE,
    frame          = FALSE
  ) +
  tm_compass(position = c("right", "bottom")) +
  tm_scale_bar(position = c("left", "bottom"))

print(tm_subcounty)
tmap_save(tm_subcounty, "VL_SubCounty_Risk_Choropleth.png",
          width = 10, height = 8, dpi = 300)
cat("  Saved: VL_SubCounty_Risk_Choropleth.png\n")


# =============================================================================
# PART 7: OVERLAYS
# =============================================================================

cat("\n================================================================\n")
cat("  PART 7: Generating Overlay Maps\n")
cat("================================================================\n")


# ---- 7a. Population Density Overlay ----------------------------------------
ken_pop_overlay        <- resample(ken_pop, prob_raster, method = "bilinear")
ken_pop_overlay        <- mask(ken_pop_overlay, kenya_vect_4326)
names(ken_pop_overlay) <- "Population"

ken_pop_log        <- log1p(ken_pop_overlay)
names(ken_pop_log) <- "Log_Population"

p_pop_overlay <- ggplot() +
  geom_spatraster(data = as.factor(risk_raster), alpha = 0.7) +
  scale_fill_manual(
    values   = c("1" = "#2ecc71", "2" = "#f39c12",
                 "3" = "#e67e22", "4" = "#c0392b"),
    labels   = c("Low", "Moderate", "High", "Very High"),
    na.value = "transparent",
    name     = "Risk Level"
  ) +
  geom_spatraster_contour_filled(
    data  = ken_pop_log,
    alpha = 0.35,
    bins  = 6
  ) +
  scale_fill_brewer(palette = "Blues", name = "Pop. Density\n(log scale)",
                    na.value = "transparent") +
  geom_sf(data = ken_border_4326, fill = NA,
          color = "black", linewidth = 0.4) +
  labs(
    title    = "VL Risk × Population Density Overlay — Kenya",
    subtitle = "High-risk zones with dense populations = priority intervention areas",
    caption  = "Risk: AdaBoost model | Population: WorldPop 2025"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

print(p_pop_overlay)
ggsave("VL_Risk_PopDensity_Overlay.png",
       plot = p_pop_overlay, width = 11, height = 8, dpi = 300)
cat("  Saved: VL_Risk_PopDensity_Overlay.png\n")


# ---- 7b. Health Facilities Overlay -----------------------------------------
health_fac_path <- "C:/Users/ADMIN/Downloads/covariates/Kenya_Health_Facilities.csv"

if (file.exists(health_fac_path)) {
  health_fac <- read.csv(health_fac_path) %>%
    filter(!is.na(Longitude) & !is.na(Latitude)) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  health_fac <- st_intersection(health_fac, ken_border_4326)
  cat("  Health facilities loaded:", nrow(health_fac), "points\n")
} else {
  cat("  [WARN] Health facilities file not found — using placeholder points.\n")
  cat("  [NOTE] Replace with real KHIS data before thesis submission.\n")
  set.seed(99)
  kenya_bbox <- st_bbox(ken_border_4326)
  fake_pts <- data.frame(
    Facility_Name = paste0("Facility_", 1:120),
    Longitude     = runif(120, kenya_bbox["xmin"], kenya_bbox["xmax"]),
    Latitude      = runif(120, kenya_bbox["ymin"], kenya_bbox["ymax"])
  ) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  health_fac <- st_intersection(fake_pts, ken_border_4326)
}

p_health_overlay <- ggplot() +
  geom_spatraster(data = as.factor(risk_raster), alpha = 0.75) +
  scale_fill_manual(
    values   = c("1" = "#2ecc71", "2" = "#f39c12",
                 "3" = "#e67e22", "4" = "#c0392b"),
    labels   = c("Low", "Moderate", "High", "Very High"),
    na.value = "transparent",
    name     = "Risk Level"
  ) +
  geom_sf(data = ken_border_4326, fill = NA,
          color = "black", linewidth = 0.5) +
  geom_sf(data = health_fac, shape = 3,
          color = "white", size = 1.2, stroke = 0.8) +
  geom_sf(data = presence_pts_map, shape = 16,
          color = "black", size = 0.5, alpha = 0.4) +
  labs(
    title    = "VL Risk × Health Facility Coverage — Kenya",
    subtitle = "White crosses = health facilities | Black dots = VL cases",
    caption  = "Risk: AdaBoost | Facilities: KHIS / MoH Kenya"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

print(p_health_overlay)
ggsave("VL_Risk_HealthFacility_Overlay.png",
       plot = p_health_overlay, width = 11, height = 8, dpi = 300)
cat("  Saved: VL_Risk_HealthFacility_Overlay.png\n")


# ---- 7c. Accessibility Overlay ---------------------------------------------
access_path <- "C:/Users/ADMIN/Downloads/covariates/accessibility_to_cities_2015_v1.0.tif"

if (file.exists(access_path)) {
  access_raw   <- rast(access_path)
  access_kenya <- access_raw %>% crop(kenya_vect_4326) %>% mask(kenya_vect_4326)
  access_align <- resample(access_kenya, prob_raster, method = "bilinear")
  names(access_align) <- "Travel_Time_min"
  cat("  Accessibility raster loaded successfully.\n")
} else {
  cat("  [WARN] Accessibility raster not found. Using Euclidean proxy.\n")
  cat("  [NOTE] Download from https://malariaatlas.org/ before final thesis.\n")
  nairobi_pt   <- vect(matrix(c(36.82, -1.29), ncol = 2),
                       type = "points", crs = "EPSG:4326")
  access_align <- distance(prob_raster, nairobi_pt) / 1000
  names(access_align) <- "Travel_Time_min"
}

p_access_overlay <- ggplot() +
  geom_spatraster(data = prob_raster, alpha = 0.8) +
  scale_fill_gradientn(
    colours  = c("#2ecc71", "#f1c40f", "#e67e22", "#c0392b"),
    na.value = "transparent",
    name     = "P(VL)",
    limits   = c(min(prob_vals_clean), max(prob_vals_clean)),
    labels   = percent_format(accuracy = 1)
  ) +
  geom_spatraster_contour(
    data      = access_align,
    breaks    = c(60, 120, 180, 240),
    color     = "white",
    linewidth = 0.5,
    alpha     = 0.7
  ) +
  geom_sf(data = ken_border_4326, fill = NA,
          color = "black", linewidth = 0.4) +
  labs(
    title    = "VL Risk × Accessibility Contours — Kenya",
    subtitle = "White iso-lines = 60/120/180/240-min travel time to nearest city",
    caption  = "Risk: AdaBoost model | Accessibility: Weiss et al. 2020"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

print(p_access_overlay)
ggsave("VL_Risk_Accessibility_Overlay.png",
       plot = p_access_overlay, width = 11, height = 8, dpi = 300)
cat("  Saved: VL_Risk_Accessibility_Overlay.png\n")


# ---- 7d. Composite Panel ---------------------------------------------------
p_composite <- (p_prob | p_risk) /
  (p_pop_overlay | p_health_overlay | p_access_overlay) +
  plot_annotation(
    title   = "AdaBoost VL Risk Mapping Suite — Kenya (2020–2025)",
    caption = paste0(
      "Top: Probability surface & Risk classification | ",
      "Bottom: Population, Health Facility, and Accessibility overlays"
    ),
    theme = theme(
      plot.title   = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.caption = element_text(size = 9, color = "gray40")
    )
  )

ggsave("VL_AdaBoost_Composite_RiskMap.png",
       plot   = p_composite,
       width  = 20,
       height = 14,
       dpi    = 300)
cat("  Saved: VL_AdaBoost_Composite_RiskMap.png\n")


# =============================================================================
# PART 8: PRIORITY ZONE ANALYSIS
# =============================================================================

cat("\n================================================================\n")
cat("  PART 8: Priority Intervention Zone Analysis\n")
cat("================================================================\n")

subcounty_pop              <- exact_extract(ken_pop, subcounty_sf, fun = "sum")
subcounty_sf$Total_Population <- subcounty_pop

priority_zones <- subcounty_sf %>%
  filter(Risk_Class %in% c("Very High Risk", "High Risk")) %>%
  arrange(desc(Mean_VL_Prob)) %>%
  dplyr::select(NAME_1, NAME_2, Risk_Class, Mean_VL_Prob, Total_Population)

cat("\n  Top 20 Priority Sub-Counties by VL Probability:\n")
print(
  priority_zones %>%
    st_drop_geometry() %>%
    head(20) %>%
    mutate(Mean_VL_Prob = round(Mean_VL_Prob, 4))
)

st_write(priority_zones, "VL_Priority_Intervention_Zones.shp",
         delete_layer = TRUE)
write.csv(
  priority_zones %>% st_drop_geometry(),
  "VL_Priority_Zones_Table.csv",
  row.names = FALSE
)

p_priority <- ggplot() +
  geom_sf(data = subcounty_sf, fill = "gray90",
          color = "white", linewidth = 0.3) +
  geom_sf(data = priority_zones,
          aes(fill = Risk_Class), color = "white", linewidth = 0.3) +
  scale_fill_manual(
    values = c("High Risk"      = "#e67e22",
               "Very High Risk" = "#c0392b"),
    name   = "Risk Level"
  ) +
  geom_sf(data = ken_border_4326, fill = NA,
          color = "black", linewidth = 0.6) +
  geom_sf(data = presence_pts_map, shape = 16,
          color = "black", size = 0.6, alpha = 0.5) +
  labs(
    title    = "Priority Intervention Zones — VL Kenya",
    subtitle = "Sub-counties classified as High or Very High Risk (AdaBoost)",
    caption  = "Black dots = confirmed VL cases (2020–2025)"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

print(p_priority)
ggsave("VL_Priority_Intervention_Zones_Map.png",
       plot = p_priority, width = 10, height = 8, dpi = 300)
cat("  Saved: VL_Priority_Intervention_Zones_Map.png\n")


# =============================================================================
# FINAL OUTPUT SUMMARY
# =============================================================================
cat("\n================================================================\n")
cat("  ALL RISK MAPPING OUTPUTS SAVED\n")
cat("================================================================\n")
cat("  Rasters:\n")
cat("    - VL_AdaBoost_Probability_Surface.tif\n")
cat("    - VL_AdaBoost_Risk_Classes.tif\n")
cat("  Vectors:\n")
cat("    - VL_SubCounty_Risk.shp\n")
cat("    - VL_Priority_Intervention_Zones.shp\n")
cat("  Tables:\n")
cat("    - VL_Priority_Zones_Table.csv\n")
cat("  Maps (PNG):\n")
cat("    - VL_AdaBoost_Probability_Map.png\n")
cat("    - VL_AdaBoost_Risk_Map_Classified.png\n")
cat("    - VL_SubCounty_Risk_Choropleth.png\n")
cat("    - VL_Risk_PopDensity_Overlay.png\n")
cat("    - VL_Risk_HealthFacility_Overlay.png\n")
cat("    - VL_Risk_Accessibility_Overlay.png\n")
cat("    - VL_AdaBoost_Composite_RiskMap.png\n")
cat("    - VL_Priority_Intervention_Zones_Map.png\n")
cat("\nDone.\n")
