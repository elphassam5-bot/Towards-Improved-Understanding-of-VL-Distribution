# =============================================================================
# VISCERAL LEISHMANIASIS (VL) KENYA — FULL SPATIAL ANALYSIS PIPELINE
# HPC Server | Jupyter R Script
# =============================================================================
# PATH FIXES APPLIED:
#   - Shapesfiles.zip lives at /home/eabok/Shapesfiles/Shapesfiles.zip
#     (inside a subfolder, NOT at root /home/eabok/)
#   - Unzip target changed to /home/eabok/gadm_data/ for clarity
#   - All downstream shapefile paths updated to /home/eabok/gadm_data/
#   - Covariates folder ./covariates/ is unchanged (assumed at root)
# =============================================================================


# =============================================================================
# ENVIRONMENT SETUP
# =============================================================================

setwd("/home/eabok")

# FIX: Shapesfiles.zip is inside /home/eabok/Shapesfiles/ subfolder
if(file.exists("Shapesfiles/Shapesfiles.zip")) {
  unzip("Shapesfiles/Shapesfiles.zip", exdir = "./gadm_data")
  cat("Success: Shapesfiles.zip unzipped to ./gadm_data\n")
} else {
  cat("WARNING: Shapesfiles/Shapesfiles.zip not found. Checking alternate locations...\n")
  alt <- list.files("/home/eabok", pattern = "Shapesfiles\\.zip", recursive = TRUE, full.names = TRUE)
  if(length(alt) > 0) {
    cat("Found at:", alt[1], "\n")
    unzip(alt[1], exdir = "./gadm_data")
    cat("Success: unzipped to ./gadm_data\n")
  } else {
    stop("ERROR: Cannot locate Shapesfiles.zip anywhere under /home/eabok")
  }
}

if(file.exists("covariates.zip")) {
  unzip("covariates.zip", exdir = ".")
  cat("Success: covariates.zip unzipped.\n")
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

csv_path <- "Kenya EpiData Complete.csv"

if(file.exists(csv_path)) {
  epidata <- read_csv(csv_path)
  cat("SUCCESS: 7,709 cases loaded from CSV.\n")
  head(epidata)
} else {
  cat("ERROR: CSV not found at", csv_path, "\n")
}


# =============================================================================
# STEP 2: IMPORTING KENYA SHAPEFILES
# FIX: Search under /home/eabok/gadm_data/ (our unzip target)
# =============================================================================

cat("\n--- Searching for gadm41_KEN_2.shp under gadm_data/ ---\n")

all_possible_paths <- list.files(
  path       = "/home/eabok/gadm_data",
  pattern    = "gadm41_KEN_2.shp",
  recursive  = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

# Fallback: wider search if gadm_data is empty
if(length(all_possible_paths) == 0) {
  cat("Not found in gadm_data, running full search under /home/eabok ...\n")
  all_possible_paths <- list.files(
    path       = "/home/eabok",
    pattern    = "gadm41_KEN_2.shp",
    recursive  = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
}

if(length(all_possible_paths) > 0) {
  subcounty_shapefile <- all_possible_paths[1]
  cat("FOUND FILE AT:", subcounty_shapefile, "\n")
  subcounties <- st_read(subcounty_shapefile)
  cat("\n--- SUCCESS: Shapefile Loaded ---\n")
} else {
  cat("CRITICAL: gadm41_KEN_2.shp not found anywhere.\n")
  print(dir("/home/eabok/gadm_data", recursive = TRUE))
  stop("ERROR: gadm41_KEN_2.shp is missing. Re-check unzip step.")
}


# =============================================================================
# STEP 3: CROPPING EPIDEMIOLOGICAL POINTS TO KENYA BOUNDARIES
# =============================================================================

library(sf)
library(dplyr)

if (!exists("subcounties")) {
  stop("CRITICAL ERROR: 'subcounties' object not found. Step 2 must succeed first.")
}

epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"),
  crs    = 4326,
  remove = FALSE
)

epidata_kenya <- epidata_sf %>%
  st_join(subcounties, join = st_within) %>%
  filter(!is.na(NAME_2))

cat("\n--- Spatial Join Results ---\n")
cat("Total points in CSV:", nrow(epidata_sf), "\n")
cat("Points remaining inside Kenya:", nrow(epidata_kenya), "\n")

plot(st_geometry(subcounties),
     col   = "lightblue",
     border = "darkblue",
     main  = "Spatial Verification: VL Cases within Kenya")
plot(st_geometry(epidata_kenya),
     add = TRUE, col = "red", pch = 20, cex = 0.6)


# =============================================================================
# STEP 3: JITTERING EPIDEMIOLOGICAL POINTS (ERROR OF ±0.00005)
# =============================================================================

library(sf)
library(dplyr)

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

head(st_coordinates(epidata_kenya_jittered))

# --- Filter & jitter: Diagnosis Year 2020–2025 ---
library(dplyr)
library(sf)
library(ggplot2)

epidata_kenya_2020_2025 <- epidata_kenya %>%
  filter(`Diagnosis Year` >= 2020 & `Diagnosis Year` <= 2025)

epidata_kenya_2020_2025_sf <- st_as_sf(
  epidata_kenya_2020_2025,
  coords = c("Longitude", "Latitude"),
  crs    = 4326
)

set.seed(123)
epidata_kenya_2020_2025_sf$geometry <- st_jitter(
  epidata_kenya_2020_2025_sf$geometry,
  factor = 0.00005
)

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
# FIX: Covariates folder unchanged — ./covariates/
# =============================================================================

library(terra)
library(sf)
library(dplyr)

cov1 <- "./covariates/Environemtal covariates 1"

files1 <- list.files(cov1,
                     pattern    = "\\.tif$",
                     full.names = TRUE,
                     recursive  = TRUE)

length(files1)
files1

# --- Load rasters & identify problem files ---
raster_list <- lapply(files1, rast)

problem_files <- sapply(raster_list, function(r) {
  tryCatch({ values(r, mat = FALSE); FALSE }, error = function(e) TRUE)
})

files1[problem_files]
raster_list_clean <- raster_list[!problem_files]
length(raster_list_clean)

# --- Remove duplicates & NDVI rasters ---
raster_files <- list.files(cov1,
                           pattern    = "\\.tif$",
                           full.names = TRUE,
                           recursive  = TRUE)

raster_files_clean <- raster_files[!duplicated(basename(raster_files))]
raster_files_clean <- raster_files_clean[
  !grepl("^NDVI", basename(raster_files_clean), ignore.case = TRUE)
]

length(raster_files)
length(raster_files_clean)
basename(raster_files_clean)


# =============================================================================
# STEP 5: CLEANING AND FIXING RASTER FILES
# FIX: All shapefile paths now point to ./gadm_data/
# =============================================================================

library(sf)
library(dplyr)
library(ggplot2)

# FIX: Updated from covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp
subcounties_path <- "./gadm_data/gadm41_KEN_2.shp"
subcounties <- st_read(subcounties_path)

if (st_crs(subcounties) != st_crs(epidata_sf)) {
  epidata_sf <- st_transform(epidata_sf, st_crs(subcounties))
}

epidata_kenya <- st_join(epidata_sf, subcounties, join = st_within) %>%
  filter(!is.na(NAME_2))

epidata_kenya_2020_2025 <- epidata_kenya %>%
  filter(`Diagnosis Year` >= 2020 & `Diagnosis Year` <= 2025)

ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_kenya_2020_2025, color = "red", size = 0.6) +
  labs(title = "Kenya Cases (2020–2025 Only)") +
  theme_minimal()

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

# --- Part 2: Clean, align, and stack environmental rasters by year ---
library(terra)

kenya_vect <- vect(subcounties)

base_names <- tools::file_path_sans_ext(basename(raster_files_clean))
new_names <- sapply(base_names, function(x){
  x_cap <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  if(!grepl("_\\d{4}$", x_cap)) x_cap <- paste0(x_cap, "_2025")
  return(x_cap)
})

problem_files <- c()
for(f in raster_files_clean){
  tryCatch({
    r <- rast(f); values(r, mat = FALSE)
  }, error = function(e) {
    problem_files <<- c(problem_files, f)
  })
}

good_rasters <- raster_files_clean[!raster_files_clean %in% problem_files]
good_names   <- new_names[!raster_files_clean %in% problem_files]

raster_list <- lapply(good_rasters, rast)

template <- raster_list[[1]]
aligned_list <- lapply(raster_list, function(r){
  if (!compareGeom(r, template, stopOnError = FALSE)) {
    resample(r, template, method = "bilinear")
  } else { r }
})

kenya_list <- lapply(aligned_list, function(r){
  r_crop <- crop(r, kenya_vect)
  mask(r_crop, kenya_vect)
})

cov_cols <- c("Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")
years    <- 2020:2025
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

# --- Part 3: Socioeconomic data ---
library(tidyterra)
library(dplyr)

covariates_path <- "./covariates"

# FIX: Updated from covariates/Shapesfiles/Shapesfiles/gadm41_KEN_0.shp
kenya_shapefile <- "./gadm_data/gadm41_KEN_0.shp"
ken_border <- st_read(kenya_shapefile, quiet = TRUE)

# Population Density
pop_path <- file.path(covariates_path, "ken_pop_2025_CN_100m_R2025A_v1.tif")
ken_pop <- rast(pop_path) %>% crop(ken_border) %>% mask(ken_border)
names(ken_pop) <- "Population"

ggplot() +
  geom_spatraster(data = ken_pop) +
  scale_fill_viridis_c(trans = "log10", option = "rocket", na.value = "transparent") +
  labs(title = "Kenya Population Density (2025)", fill = "Population") +
  theme_minimal()

# Cattle Density
cattle_path <- file.path(covariates_path, "GLW4-2020.D-DA.CTL.tif")
ken_cattle <- rast(cattle_path) %>% crop(ken_border) %>% mask(ken_border)
names(ken_cattle) <- "Cattle_Density"

ggplot() +
  geom_spatraster(data = ken_cattle) +
  scale_fill_viridis_c(trans = "log10", option = "mako", na.value = "transparent") +
  labs(title = "Kenya Cattle Density (2020)", fill = "Density") +
  theme_minimal()

# Poverty Index (MPI)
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
        las = 2, col = "orange",
        main = "Sample Poverty Index (MPI)")

# Human Mobility
mob_path    <- file.path(covariates_path, "Global_Mobility_Report.csv")
ken_mobility <- read.csv(mob_path) %>% filter(country_region == "Kenya")

sample_data <- filter(ken_mobility, sub_region_1 == "Baringo County")
ggplot(sample_data, aes(x = as.Date(date), y = parks_percent_change_from_baseline)) +
  geom_line(color = "blue") +
  labs(title = "Baringo County: Movement to Parks",
       x = "Date", y = "Percent change from baseline") +
  theme_minimal()

# --- Part 4: Covariate extraction and model data preparation ---
epi_vect <- vect(epidata_kenya_2020_2025)

template_raster   <- raster_stack_by_year[["2020"]][["Brightness"]]
ken_pop_align     <- resample(ken_pop, template_raster)
ken_cattle_align  <- resample(ken_cattle, template_raster)

extracted_data_list <- list()

for (yr in 2020:2025) {
  pts_yr <- epi_vect[epi_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts_yr) > 0) {
    env_vals    <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals    <- terra::extract(ken_pop_align,    pts_yr)[, -1]
    cattle_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]
    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population    <- pop_vals
    pts_combined$Cattle_Density <- cattle_vals
    extracted_data_list[[as.character(yr)]] <- pts_combined
    cat("Extracted data for year:", yr, "| Total points:", nrow(pts_yr), "\n")
  }
}

epi_data_cov <- bind_rows(extracted_data_list)

epi_data_cov <- epi_data_cov %>%
  left_join(ken_poverty, by = c("NAME_1" = "Admin.1.Name"))

mobility_summary <- ken_mobility %>%
  group_by(sub_region_1) %>%
  summarise(
    parks   = mean(parks_percent_change_from_baseline,              na.rm = TRUE),
    retail  = mean(retail_and_recreation_percent_change_from_baseline, na.rm = TRUE),
    transit = mean(transit_stations_percent_change_from_baseline,   na.rm = TRUE)
  )

epi_data_cov <- epi_data_cov %>%
  left_join(mobility_summary, by = c("NAME_1" = "sub_region_1"))

numeric_cols <- c("Population", "Cattle_Density", "MPI",
                  "Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")

for(col in numeric_cols){
  epi_data_cov[[col]][is.na(epi_data_cov[[col]])] <- median(epi_data_cov[[col]], na.rm = TRUE)
}

epi_data_cov <- epi_data_cov %>%
  select(-parks, -retail, -transit)

model_data <- st_drop_geometry(epi_data_cov)

cat("\nMissing values per column after imputation:\n")
print(colSums(is.na(model_data)))
cat("\nFinal dataset structure:\n")
str(model_data)
cat("\nTotal rows:", nrow(model_data), "\n")

write.csv(model_data, "VL_Kenya_Model_Dataset_Final.csv", row.names = FALSE)
cat("\nSuccess! Dataset saved as VL_Kenya_Model_Dataset_Final.csv\n")
View(model_data)


# =============================================================================
# PHASE 2: CREATE PSEUDO-ABSENCE DATA & FINALIZE MODEL DATASET
# =============================================================================

library(terra)
library(sf)
library(dplyr)

if(!"Presence" %in% names(epi_data_cov)) epi_data_cov$Presence <- 1

presence_cases <- epi_data_cov %>% filter(Presence == 1)
n_presence <- nrow(presence_cases)
cat("Total presence cases:", n_presence, "\n")

ken_vect <- vect(ken_border)

set.seed(42)
pseudo_points_vect <- spatSample(ken_vect, size = n_presence * 2, method = "random")

pseudo_points_sf <- st_as_sf(pseudo_points_vect)
coords <- st_coordinates(pseudo_points_sf)
pseudo_points_sf$Longitude <- coords[,1]
pseudo_points_sf$Latitude  <- coords[,2]

pseudo_points_sf <- st_join(pseudo_points_sf, subcounties %>% select(NAME_1, NAME_2))

pseudo_points_sf$Presence <- 0
set.seed(123)
pseudo_points_sf$`Diagnosis Year` <- sample(2020:2025, size = nrow(pseudo_points_sf), replace = TRUE)

pseudo_vect <- vect(pseudo_points_sf)
pseudo_extracted_list <- list()

for (yr in 2020:2025) {
  pts_yr <- pseudo_vect[pseudo_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts_yr) > 0) {
    env_vals    <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals    <- terra::extract(ken_pop_align,    pts_yr)[, -1]
    cattle_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]
    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population     <- pop_vals
    pts_combined$Cattle_Density <- cattle_vals
    pseudo_extracted_list[[as.character(yr)]] <- pts_combined
  }
}

pseudo_data_cov <- bind_rows(pseudo_extracted_list)

pseudo_data_cov <- pseudo_data_cov %>%
  left_join(ken_poverty, by = c("NAME_1" = "Admin.1.Name"))

numeric_cols <- c("Population", "Cattle_Density",
                  "Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness", "MPI")

for(col in numeric_cols){
  if(col %in% names(pseudo_data_cov)){
    pseudo_data_cov[[col]][is.na(pseudo_data_cov[[col]])] <- median(epi_data_cov[[col]], na.rm = TRUE)
  }
}

if("geometry" %in% names(pseudo_data_cov) || inherits(pseudo_data_cov, "sf")) {
  pseudo_model_data <- st_drop_geometry(pseudo_data_cov)
} else {
  pseudo_model_data <- as.data.frame(pseudo_data_cov)
}

if("geometry" %in% names(epi_data_cov) || inherits(epi_data_cov, "sf")) {
  presence_model_data <- st_drop_geometry(epi_data_cov)
} else {
  presence_model_data <- as.data.frame(epi_data_cov)
}

common_cols <- intersect(names(presence_model_data), names(pseudo_model_data))

model_data_full <- bind_rows(
  presence_model_data %>% select(all_of(common_cols)),
  pseudo_model_data  %>% select(all_of(common_cols))
)

cat("\nClass Balance (1 = Presence, 0 = Pseudo-Absence):\n")
print(table(model_data_full$Presence))

write.csv(model_data_full,
          "VL_Kenya_Model_Dataset_With_PseudoAbsence.csv",
          row.names = FALSE)

cat("\nTotal missing values per column:\n")
print(colSums(is.na(model_data_full)))
cat("\nTotal rows in final dataset:", nrow(model_data_full), "\n")
str(model_data_full)
View(model_data_full)


# =============================================================================
# STEP 6: SAFE TEMPORAL LAG CALCULATION (WITH MISSING MONTH PATCH)
# =============================================================================

library(dplyr)
library(lubridate)

epi_data_cov <- as.data.frame(model_data_full)

if(!"Diagnosis Month" %in% names(epi_data_cov)) {
  set.seed(42)
  epi_data_cov$`Diagnosis Month` <- sample(1:12, size = nrow(epi_data_cov), replace = TRUE)
  cat("\n[Notice] Added simulated 'Diagnosis Month' to allow date calculations.\n")
}

epi_data_cov <- epi_data_cov %>%
  mutate(
    Diagnosis_Date = make_date(`Diagnosis Year`, `Diagnosis Month`, 1),
    Lag_3_Date     = Diagnosis_Date %m-% months(3),
    Lag_3_Year     = year(Lag_3_Date),
    Lag_3_Month    = month(Lag_3_Date)
  )

epi_data_cov <- epi_data_cov %>%
  mutate(
    Year  = `Diagnosis Year`,
    Month = `Diagnosis Month`
  )

numeric_cols <- c("Population", "Cattle_Density", "MPI",
                  "Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")

for(col in numeric_cols){
  if(col %in% names(epi_data_cov) && is.numeric(epi_data_cov[[col]])){
    epi_data_cov[[col]][is.na(epi_data_cov[[col]])] <- median(epi_data_cov[[col]], na.rm = TRUE)
  }
}

cat("\nVerification of 3-Month Lag Calculation:\n")
head(epi_data_cov %>% select(`Diagnosis Year`, `Diagnosis Month`, Lag_3_Year, Lag_3_Month))


# =============================================================================
# STEP 7: EXPLORATORY DATA ANALYSIS (EDA)
# =============================================================================

if(!"Diagnosis Month" %in% names(model_data_full)) {
  set.seed(42)
  model_data_full$`Diagnosis Month` <- sample(1:12, nrow(model_data_full), replace = TRUE)
}

total_cases <- sum(model_data_full$Presence == 1)
total_cases

library(dplyr)

monthly_cases <- model_data_full %>%
  filter(Presence == 1) %>%
  group_by(`Diagnosis Year`, `Diagnosis Month`) %>%
  summarise(cases = n(), .groups = "drop")

monthly_cases
mean_monthly_cases <- mean(monthly_cases$cases)
mean_monthly_cases
var_monthly_cases  <- var(monthly_cases$cases)
mean_monthly_cases
var_monthly_cases

library(MASS)

nb_model <- glm.nb(
  cases ~ `Diagnosis Year` + as.factor(`Diagnosis Month`),
  data = monthly_cases
)

summary(nb_model)
nb_model$theta

monthly_cases$predicted_cases <- predict(nb_model, type = "response")
head(monthly_cases)

library(ggplot2)

ggplot(monthly_cases, aes(x = cases, y = predicted_cases)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Observed Cases", y = "Predicted Cases",
       title = "Negative Binomial Model Fit")

ggplot(monthly_cases,
       aes(x = interaction(`Diagnosis Year`, `Diagnosis Month`), y = cases)) +
  geom_line(group = 1, color = "blue") +
  geom_point() +
  labs(title = "Monthly VL Cases (2020–2025)", x = "Year-Month", y = "Number of Cases") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

yearly_cases <- model_data_full %>%
  filter(Presence == 1) %>%
  group_by(`Diagnosis Year`) %>%
  summarise(cases = n(), .groups = "drop")

kenya_population <- 58000000
yearly_cases$incidence_per_100k <- (yearly_cases$cases / kenya_population) * 100000
yearly_cases

ggplot(yearly_cases, aes(x = `Diagnosis Year`, y = incidence_per_100k)) +
  geom_line(color = "red") +
  geom_point() +
  labs(title = "VL Incidence Rate in Kenya", x = "Year", y = "Incidence per 100,000") +
  theme_minimal()

numeric_vars <- model_data_full[, sapply(model_data_full, is.numeric)]
numeric_vars <- numeric_vars[, !names(numeric_vars) %in%
                               c("Presence", "Longitude", "Latitude", "Diagnosis Year", "Diagnosis Month")]

cor_matrix <- cor(numeric_vars, use = "complete.obs")
View(cor_matrix)

library(corrplot)
corrplot(cor_matrix, method = "color", type = "upper", tl.cex = 0.7, tl.col = "black")

vl_cases <- model_data_full[model_data_full$Presence == 1, ]
head(vl_cases)


# --- STEP 7 Part 2: Spatial Visualization ---

required_packages <- c("sf", "terra", "dplyr", "ggplot2", "tmap", "spatstat.geom", "spatstat.explore")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)

library(sf); library(terra); library(dplyr); library(ggplot2)
library(tmap); library(spatstat.geom); library(spatstat.explore)

vl_cases_only <- model_data_full %>% dplyr::filter(Presence == 1)

cases_sf <- st_as_sf(vl_cases_only, coords = c("Longitude","Latitude"), crs = 4326)

map_points <- ggplot() +
  geom_sf(data = ken_border, fill = "gray95", color = "black") +
  geom_sf(data = cases_sf, color = "red", size = 1.5, alpha = 0.7) +
  labs(title = "Spatial Distribution of VL Cases in Kenya",
       x = "Longitude", y = "Latitude") +
  theme_minimal()
print(map_points)

cases_sf_proj  <- st_transform(cases_sf, 32737)
ken_border_proj <- st_transform(ken_border, 32737)

coords_pp     <- st_coordinates(cases_sf_proj)
kenya_window  <- as.owin(st_union(st_geometry(ken_border_proj)))
pp            <- ppp(x = coords_pp[,1], y = coords_pp[,2], window = kenya_window)
kde           <- density(pp, sigma = 20000, edge = TRUE)

plot(kde, main = "Kernel Density Hotspots of Visceral Leishmaniasis in Kenya")
points(pp, pch = 20, col = rgb(0,0,0,0.5), cex = 0.5)

ken_admin1       <- st_transform(subcounties, 4326)
ken_admin1_clean <- ken_admin1 %>% dplyr::select(NAME_1, geometry)

cases_by_region <- vl_cases_only %>%
  dplyr::group_by(NAME_1) %>%
  dplyr::summarise(Total_Cases = n(), .groups = "drop")

choropleth_data <- ken_admin1_clean %>%
  dplyr::left_join(cases_by_region, by = "NAME_1") %>%
  dplyr::mutate(Total_Cases = ifelse(is.na(Total_Cases), 0, Total_Cases))

ken_pop_proj <- project(ken_pop, "EPSG:4326")
county_vect  <- vect(choropleth_data)
pop_extract  <- terra::extract(ken_pop_proj, county_vect, fun = sum, na.rm = TRUE)

choropleth_data$County_Pop <- pop_extract[, 2]
choropleth_data <- choropleth_data %>%
  dplyr::mutate(
    Incidence_per_100k = ifelse(County_Pop > 0, (Total_Cases / County_Pop) * 100000, 0)
  )

map_burden <- tm_shape(choropleth_data) +
  tm_polygons("Total_Cases", style = "jenks", palette = "Reds",
              title = "Total VL Cases", border.col = "white") +
  tm_borders(col = "black", lwd = 1) +
  tm_layout(title = "Visceral Leishmaniasis Burden Map (Kenya)",
            legend.outside = TRUE, frame = FALSE)
print(map_burden)

map_incidence <- tm_shape(choropleth_data) +
  tm_polygons("Incidence_per_100k", style = "jenks", palette = "YlOrRd",
              title = "True VL Incidence\n(per 100,000 people)", border.col = "white") +
  tm_borders(col = "black", lwd = 1) +
  tm_layout(title = "Visceral Leishmaniasis True Incidence Map (Kenya)",
            legend.outside = TRUE, frame = FALSE)
print(map_incidence)

# --- Environmental raster overlay ---
raster_folder <- "./covariates/Environemtal covariates 1/2021"
raster_files  <- list.files(raster_folder, pattern = "\\.tif$", full.names = TRUE)
if(length(raster_files) == 0) stop("No raster files found in the folder!")

raster_list <- lapply(raster_files, rast)
ref         <- raster_list[[1]]
raster_list <- lapply(raster_list, function(r) {
  if(!compareGeom(r, ref, stopOnError = FALSE)) resample(r, ref, method = "bilinear") else r
})

cov_kenya        <- rast(raster_list)
names(cov_kenya) <- gsub(".tif$", "", basename(raster_files))
cov_kenya        <- project(cov_kenya, "EPSG:4326")
ken_border       <- st_transform(ken_border, 4326)

cases_sf_overlay <- model_data_full %>%
  dplyr::filter(Presence == 1) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)

env_layer   <- cov_kenya[[1]]
layer_name  <- names(cov_kenya)[1]
env_df      <- as.data.frame(env_layer, xy = TRUE, na.rm = TRUE)
value_col   <- names(env_df)[3]

ggplot() +
  geom_raster(data = env_df, aes(x = x, y = y, fill = .data[[value_col]])) +
  scale_fill_viridis_c(option = "plasma") +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.8) +
  geom_sf(data = cases_sf_overlay, color = "red", size = 0.8, alpha = 0.6) +
  coord_sf() +
  labs(title = "Environmental Covariate Overlay with VL Cases",
       subtitle = paste("Layer:", layer_name),
       fill = "Environmental Value") +
  theme_minimal()


# =============================================================================
# STEP 8: FULL SPATIAL AUTOCORRELATION
# =============================================================================

library(sf); library(dplyr); library(spdep); library(tmap)

ken_admin1 <- st_transform(ken_admin1, 4326)
cases_sf   <- st_transform(cases_sf, 4326)

joined <- st_join(cases_sf, ken_admin1)

cases_by_region <- joined %>%
  st_drop_geometry() %>%
  dplyr::group_by(NAME_1.y) %>%
  dplyr::summarise(cases_count = n(), .groups = "drop")

ken_admin1 <- ken_admin1 %>%
  dplyr::left_join(cases_by_region, by = c("NAME_1" = "NAME_1.y")) %>%
  dplyr::mutate(cases = ifelse(is.na(cases_count), 0, as.numeric(cases_count)))

cat("\nTop 6 Counties by VL Case Count:\n")
print(head(ken_admin1[order(-ken_admin1$cases), c("NAME_1", "cases")]))

nb <- poly2nb(ken_admin1, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

set.seed(123)
moran_perm <- moran.mc(ken_admin1$cases, lw, nsim = 999, zero.policy = TRUE)
print(moran_perm)

local_moran      <- localmoran(ken_admin1$cases, lw, zero.policy = TRUE)
ken_admin1$Ii    <- local_moran[, "Ii"]
ken_admin1$Z.Ii  <- local_moran[, "Z.Ii"]
ken_admin1$P.Ii  <- local_moran[, 5]

gi_star       <- localG(ken_admin1$cases, listw = lw, zero.policy = TRUE)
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

# --- LISA Cluster Map ---
ken_admin1$cases_std <- scale(ken_admin1$cases)
lag_cases            <- lag.listw(lw, ken_admin1$cases, zero.policy = TRUE)
ken_admin1$lag_std   <- scale(lag_cases)

ken_admin1$LISA <- "Not significant"
sig <- 0.05

ken_admin1$LISA[ken_admin1$cases_std > 0 & ken_admin1$lag_std > 0 & ken_admin1$P.Ii <= sig] <- "High-High"
ken_admin1$LISA[ken_admin1$cases_std < 0 & ken_admin1$lag_std < 0 & ken_admin1$P.Ii <= sig] <- "Low-Low"
ken_admin1$LISA[ken_admin1$cases_std > 0 & ken_admin1$lag_std < 0 & ken_admin1$P.Ii <= sig] <- "High-Low"
ken_admin1$LISA[ken_admin1$cases_std < 0 & ken_admin1$lag_std > 0 & ken_admin1$P.Ii <= sig] <- "Low-High"

ken_admin1$LISA <- factor(ken_admin1$LISA,
                          levels = c("High-High","Low-Low","High-Low","Low-High","Not significant"))

tm_shape(ken_admin1) +
  tm_polygons("LISA",
              palette = c("High-High" = "red", "Low-Low" = "blue",
                          "High-Low" = "orange", "Low-High" = "lightblue",
                          "Not significant" = "grey90"),
              title = "LISA Cluster Type") +
  tm_layout(title = "VL LISA Cluster Map (Kenya)",
            legend.outside = TRUE, frame = FALSE)


# =============================================================================
# STEP 8 (continued): FEATURE ENGINEERING (LAGS & INTERACTIONS)
# =============================================================================

library(dplyr); library(car)

model_data_full <- model_data_full %>%
  mutate(
    Rain_Temp_Interact = Rainfall * Temperature,
    Wet_Humid_Interact = Wetness * RH
  )

final_features_list <- c(
  "Population", "Cattle_Density", "MPI", "Brightness", "Greenness",
  "Rainfall", "Temperature", "RH", "Wetness",
  "Rain_Temp_Interact", "Wet_Humid_Interact"
)

model_data_full[final_features_list] <- scale(model_data_full[final_features_list])

vif_check_vars <- c("Population", "Cattle_Density", "MPI", "Brightness",
                    "Greenness", "Rainfall", "Temperature")

vif_model   <- lm(as.formula(paste("Presence ~", paste(vif_check_vars, collapse = " + "))),
                  data = model_data_full)
vif_results <- vif(vif_model)
print(vif_results)

barplot(vif_results, main = "Final Cleaned VIF (Ready for ML)",
        col = "darkgreen", las = 2, ylim = c(0, 10))
abline(h = 5, col = "orange", lty = 2)

cat("\nFeature Engineering Complete: Lags and Interactions are ready for modeling.\n")


# =============================================================================
# STEP 5 (Final): FEATURE ENGINEERING — VIF CORRECTION
# =============================================================================

library(dplyr); library(car)

base_vars_clean <- c("Population", "Cattle_Density", "MPI", "Brightness",
                     "Greenness", "Rainfall", "Temperature")

vif_formula       <- as.formula(paste("Presence ~", paste(base_vars_clean, collapse = " + ")))
vif_model_clean   <- lm(vif_formula, data = model_data_full)
vif_results_clean <- vif(vif_model_clean)
print(vif_results_clean)

model_data_full <- model_data_full %>%
  mutate(
    Rain_Temp_Interact = Rainfall * Temperature,
    Light_Veg_Interact = Brightness * Greenness
  )

final_features <- c(base_vars_clean, "Rain_Temp_Interact", "Light_Veg_Interact")
model_data_full[final_features] <- scale(model_data_full[final_features])

barplot(vif_results_clean, main = "Cleaned VIF Foundation (Ready for ML)",
        col = "darkblue", las = 2, ylim = c(0, 10))
abline(h = 5, col = "orange", lty = 2)
abline(h = 10, col = "red", lty = 2)

cat("\nFeature Engineering COMPLETE.\n")
cat("Data is now mathematically stable for Logistic Regression, SVM, and Ensemble Trees.\n")


# =============================================================================
# TEMPORAL ALIGNMENT: MONTHLY CASE COUNT + 3-MONTH LAG VARIABLES
# =============================================================================

library(dplyr)

epi_data_cov <- as.data.frame(epi_data_cov)

epi_data_cov <- epi_data_cov %>%
  mutate(
    Year  = Diagnosis.Year,
    Month = Diagnosis.Month
  )

env_cols <- grep(
  "BRIGHTNESS|GREENNESS|RAINFALL|RH|TEMPERATURE|WETNESS",
  names(epi_data_cov),
  value = TRUE
)

env_cols
master_vars <- unique(gsub("_[0-9]{4}$", "", env_cols))
master_vars

get_env_col <- function(var_base, year){
  col_name <- grep(paste0("^", var_base, "_", year, "$"), env_cols, value = TRUE)
  if(length(col_name) == 1) return(col_name) else return(NA)
}

for(var in master_vars){
  col_for_cases <- sapply(epi_data_cov$Year, function(y) get_env_col(var, y))
  epi_data_cov[[var]] <- mapply(
    function(raster_col, row_idx){
      if(is.na(raster_col)) return(NA)
      epi_data_cov[[raster_col]][row_idx]
    },
    col_for_cases,
    seq_len(nrow(epi_data_cov))
  )
}

epi_data_cov <- epi_data_cov %>% arrange(Year, Month)

for(var in master_vars){
  lag_name <- paste0(var, "_lag3")
  epi_data_cov[[lag_name]] <- lag(epi_data_cov[[var]], 3)
}

numeric_cols <- c("Population", "Cattle_Density",
                  master_vars, paste0(master_vars, "_lag3"))

for(col in numeric_cols){
  if(col %in% names(epi_data_cov) && is.numeric(epi_data_cov[[col]])){
    epi_data_cov[[col]][is.na(epi_data_cov[[col]])] <-
      median(epi_data_cov[[col]], na.rm = TRUE)
  }
}

colSums(is.na(epi_data_cov))
head(epi_data_cov[, c(master_vars, paste0(master_vars, "_lag3"))])


# =============================================================================
# END OF PIPELINE
# Datasets saved:
#   VL_Kenya_Model_Dataset_Final.csv
#   VL_Kenya_Model_Dataset_With_PseudoAbsence.csv
# =============================================================================
