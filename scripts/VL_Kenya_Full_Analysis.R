# =============================================================================
# VISCERAL LEISHMANIASIS (VL) SPATIAL RISK ANALYSIS - KENYA (2020-2025)
# Full Pipeline: Data Import → Covariate Extraction → EDA → Interaction Plots
# =============================================================================

# Setting Working Directory
setwd("C:/Users/ADMIN/Downloads/")

# Loading Required Packages
install.packages(c(
  "sf", "terra", "dplyr", "readr", "exactextractr",
  "lubridate", "MASS", "ggplot2", "tmap",
  "spatstat.geom", "spatstat.explore", "spdep",
  "car", "corrplot", "tidyterra", "scales"
))

# Loading libraries
library(sf)
library(terra)
library(dplyr)
library(readr)
library(exactextractr)
library(lubridate)
library(ggplot2)
library(tidyterra)
library(scales)
library(MASS)
library(corrplot)


# =============================================================================
# STEP 1: IMPORTING EPIDEMIOLOGICAL DATA
# =============================================================================

csv_path <- "C:/Users/ADMIN/Downloads/covariates/Kenya EpiData Complete.csv"
epidata   <- read_csv(csv_path)

head(epidata)
str(epidata)


# =============================================================================
# STEP 2: IMPORTING KENYA SHAPEFILES
# =============================================================================

# Sub-county boundary (Admin Level 2)
subcounty_shapefile <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"
subcounties <- st_read(subcounty_shapefile)

print(subcounties)
st_crs(subcounties)

plot(subcounties["NAME_2"])

# Converting CSV points to sf object
epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"),
  crs    = 4326,
  remove = FALSE
)

# Keeping only points within Kenya boundaries
epidata_kenya <- epidata_sf %>%
  st_join(subcounties, join = st_within) %>%
  filter(!is.na(NAME_2))

nrow(epidata_kenya)
head(epidata_kenya)

plot(st_geometry(subcounties), col = "lightblue", border = "darkblue")
plot(st_geometry(epidata_kenya), add = TRUE, col = "red", pch = 20, cex = 0.6)


# =============================================================================
# STEP 3: JITTERING POINTS & FILTERING TO 2020-2025
# =============================================================================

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

# Filtering years 2020-2025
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
    title = "Kenya Cases (Diagnosis Year 2020-2025)",
    color  = "Diagnosis Year"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))


# =============================================================================
# STEP 4: IMPORTING ENVIRONMENTAL COVARIATE RASTERS
# =============================================================================

cov1 <- "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1"

raster_files <- list.files(cov1, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE)
length(raster_files)
raster_files

# Removing duplicates and NDVI rasters
raster_files_clean <- raster_files[!duplicated(basename(raster_files))]
raster_files_clean <- raster_files_clean[!grepl("^NDVI", basename(raster_files_clean), ignore.case = TRUE)]

length(raster_files)       # before
length(raster_files_clean) # after
basename(raster_files_clean)


# =============================================================================
# STEP 5: CLEANING, ALIGNING & STACKING RASTERS
# =============================================================================

# Kenya boundary vector
kenya_shapefile <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_0.shp"
ken_border      <- st_read(kenya_shapefile, quiet = TRUE)
kenya_vect      <- vect(subcounties)

# Building standardised names
base_names <- tools::file_path_sans_ext(basename(raster_files_clean))
new_names  <- sapply(base_names, function(x) {
  x_cap <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  if (!grepl("_\\d{4}$", x_cap)) x_cap <- paste0(x_cap, "_2025")
  return(x_cap)
})

# Detecting problematic rasters
problem_files <- c()
for (f in raster_files_clean) {
  tryCatch({
    r <- rast(f)
    values(r, mat = FALSE)
  }, error = function(e) {
    problem_files <<- c(problem_files, f)
  })
}

good_rasters <- raster_files_clean[!raster_files_clean %in% problem_files]
good_names   <- new_names[!raster_files_clean %in% problem_files]

# Standardising variable names
good_names <- gsub("Relativehumidity", "RH",      good_names, ignore.case = TRUE)
good_names <- gsub("Wetness_index",    "Wetness",  good_names, ignore.case = TRUE)

# Loading and aligning to template
raster_list  <- lapply(good_rasters, rast)
template     <- raster_list[[1]]

aligned_list <- lapply(raster_list, function(r) {
  if (!compareGeom(r, template, stopOnError = FALSE)) {
    resample(r, template, method = "bilinear")
  } else {
    r
  }
})

# Cropping and masking to Kenya
kenya_list <- lapply(aligned_list, function(r) {
  r_crop <- crop(r, kenya_vect)
  mask(r_crop, kenya_vect)
})

# Building organised raster stack by year
cov_cols <- c("Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")
years    <- 2020:2025
raster_stack_by_year <- list()

for (yr in years) {
  yr_layers <- list()
  for (var in cov_cols) {
    search_name <- paste0(var, "_", yr)
    idx <- which(good_names == search_name)
    if (length(idx) == 0) {
      cat("WARNING - Missing Raster Layer:", search_name, "\n")
      next
    }
    r        <- kenya_list[[idx[1]]]
    names(r) <- var
    yr_layers[[var]] <- r
  }
  raster_stack_by_year[[as.character(yr)]] <- rast(yr_layers)
}


# =============================================================================
# STEP 6 (PART 1): EPIDEMIOLOGICAL VISUALISATION
# =============================================================================

ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_kenya_2020_2025_sf, color = "red", size = 0.6) +
  labs(title = "Kenya Cases (2020-2025 Only)") +
  theme_minimal()

ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(
    data = epidata_kenya_2020_2025_sf,
    aes(color = factor(`Diagnosis Year`)),
    size = 0.6
  ) +
  labs(
    title = "Sample of Epidemiological Points in Kenya Sub-Counties",
    color  = "Diagnosis Year"
  ) +
  theme_minimal()


# =============================================================================
# STEP 6 (PART 2): SOCIOECONOMIC COVARIATES
# =============================================================================

covariates_path <- "C:/Users/ADMIN/Downloads/covariates"

# 1. Population Density (WorldPop 2025)
pop_path <- file.path(covariates_path, "ken_pop_2025_CN_100m_R2025A_v1.tif")
ken_pop  <- rast(pop_path) %>% crop(ken_border) %>% mask(ken_border)
names(ken_pop) <- "Population"

ggplot() +
  geom_spatraster(data = ken_pop) +
  scale_fill_viridis_c(trans = "log10", option = "rocket", na.value = "transparent") +
  labs(title = "Kenya Population Density (2025)", fill = "Population") +
  theme_minimal()

# 2. Cattle Density (GLW4 2020)
cattle_path <- file.path(covariates_path, "GLW4-2020.D-DA.CTL.tif")
ken_cattle  <- rast(cattle_path) %>% crop(ken_border) %>% mask(ken_border)
names(ken_cattle) <- "Cattle_Density"

ggplot() +
  geom_spatraster(data = ken_cattle) +
  scale_fill_viridis_c(trans = "log10", option = "mako", na.value = "transparent") +
  labs(title = "Kenya Cattle Density (2020)", fill = "Density") +
  theme_minimal()

# 3. Multidimensional Poverty Index (MPI)
pov_path        <- file.path(covariates_path, "ken_mpi.csv")
ken_poverty_raw <- read.csv(pov_path)

actual_names <- names(ken_poverty_raw)
col_code     <- grep("county|admin|id|code", actual_names, ignore.case = TRUE, value = TRUE)[1]
col_mpi      <- grep("^mpi$|score",          actual_names, ignore.case = TRUE, value = TRUE)[1]

poverty_mapping <- c(
  "KE023" = "Turkana",  "KE009" = "Mandera", "KE025" = "Samburu",
  "KE008" = "Marsabit", "KE004" = "Garissa", "KE024" = "Wajir",
  "KE010" = "Isiolo",   "KE007" = "Tana River", "KE030" = "Baringo",
  "KE002" = "Kwale"
)

ken_poverty_clean <- ken_poverty_raw %>%
  rename(Raw_Code = !!col_code, MPI_Score = !!col_mpi) %>%
  mutate(
    Raw_Code    = as.character(Raw_Code),
    County_Name = ifelse(Raw_Code %in% names(poverty_mapping),
                         poverty_mapping[Raw_Code], Raw_Code),
    MPI_Score   = as.numeric(gsub(",", "", MPI_Score))
  ) %>%
  filter(!is.na(MPI_Score)) %>%
  arrange(desc(MPI_Score))

top_10_mpi_final <- ken_poverty_clean %>% slice_head(n = 10)

ggplot(top_10_mpi_final, aes(x = reorder(County_Name, MPI_Score), y = MPI_Score)) +
  geom_col(fill = "orange", color = "darkorange", alpha = 0.8) +
  coord_flip() +
  labs(
    title    = "Top 10 Counties by Multidimensional Poverty (MPI)",
    subtitle = "Higher scores indicate greater health and living standard deprivation",
    x = "County", y = "MPI Score"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, color = "gray30"),
    axis.text.y   = element_text(face = "bold", color = "black", size = 11),
    panel.grid.minor = element_blank()
  )

cat("\n--- MPI COUNTY NAME VERIFICATION ---\n")
print(top_10_mpi_final %>% select(County_Name, MPI_Score))


# =============================================================================
# STEP 6 (PART 3): COVARIATE EXTRACTION — PRESENCE POINTS
# =============================================================================

epi_vect <- vect(epidata_kenya_2020_2025_sf)

template_raster  <- raster_stack_by_year[["2020"]][["Brightness"]]
ken_pop_align    <- resample(ken_pop,    template_raster)
ken_cattle_align <- resample(ken_cattle, template_raster)

extracted_data_list <- list()

for (yr in 2020:2025) {
  pts_yr <- epi_vect[epi_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts_yr) > 0) {
    env_vals    <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals    <- terra::extract(ken_pop_align,    pts_yr)[, -1]
    cattle_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]

    pts_combined              <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population   <- pop_vals
    pts_combined$Cattle_Density <- cattle_vals

    extracted_data_list[[as.character(yr)]] <- pts_combined
    cat("Extracted data for year:", yr, "| Total points:", nrow(pts_yr), "\n")
  }
}

epi_data_cov <- bind_rows(extracted_data_list)

# Adding MPI
epi_data_cov <- epi_data_cov[, !duplicated(colnames(epi_data_cov))]
epi_data_cov <- epi_data_cov %>% select(-any_of(c("MPI", "MPI_Score")))

epi_data_cov <- epi_data_cov %>%
  left_join(ken_poverty_clean %>% select(County_Name, MPI_Score),
            by = c("NAME_1" = "County_Name")) %>%
  rename(MPI = MPI_Score)

# Grouped median imputation
numeric_cols <- c("Population", "Cattle_Density", "MPI",
                  "Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")

epi_data_cov <- epi_data_cov %>%
  group_by(NAME_1) %>%
  mutate(across(any_of(numeric_cols), ~ ifelse(is.na(.), median(., na.rm = TRUE), .))) %>%
  ungroup() %>%
  mutate(across(any_of(numeric_cols), ~ ifelse(is.na(.), median(., na.rm = TRUE), .)))

model_data <- st_drop_geometry(epi_data_cov)
model_data <- model_data %>% select(where(~ !all(is.na(.))))

cat("\nMissing values per column after imputation:\n")
print(colSums(is.na(model_data)))
cat("\nFinal dataset structure:\n")
str(model_data)
cat("\nTotal rows:", nrow(model_data), "\n")

write.csv(model_data, "VL_Kenya_Model_Dataset_Final.csv", row.names = FALSE)
cat("\nSuccess! Dataset saved as VL_Kenya_Model_Dataset_Final.csv\n")
View(model_data)


# =============================================================================
# PHASE 2: PSEUDO-ABSENCE GENERATION & FINAL DATASET
# =============================================================================

# 1. Identifying presence cases & recovering coordinates
if (!"Presence" %in% names(epi_data_cov)) epi_data_cov$Presence <- 1

if (inherits(epi_data_cov, "sf")) {
  presence_coords_fixed <- st_coordinates(epi_data_cov)
  presence_model_data   <- as.data.frame(epi_data_cov) %>%
    mutate(Longitude = presence_coords_fixed[, 1],
           Latitude  = presence_coords_fixed[, 2])
} else {
  presence_model_data <- as.data.frame(epi_data_cov)
}

n_presence <- nrow(presence_model_data)
cat("Total presence cases processed:", n_presence, "\n")

# 2. Creating 20 km exclusion buffer
ken_simple        <- st_simplify(st_union(ken_border), dTolerance = 100)
presence_pts_proj <- st_transform(epidata_kenya_2020_2025_sf, 32737)

presence_buffer <- st_buffer(presence_pts_proj, dist = 20000) %>%
  st_union() %>%
  st_simplify(dTolerance = 100) %>%
  st_transform(4326)

sampling_area <- st_difference(ken_simple, presence_buffer)

# 3. Generating spatially stratified pseudo-absences (1:2 ratio)
set.seed(123)
pseudo_points_sf <- st_sample(sampling_area, size = n_presence * 2, type = "random") %>%
  st_as_sf()

pseudo_points_sf <- st_join(
  pseudo_points_sf,
  subcounties %>% dplyr::select(NAME_1, NAME_2)
) %>%
  filter(!is.na(NAME_1))

pa_coords                  <- st_coordinates(pseudo_points_sf)
pseudo_points_sf$Longitude <- pa_coords[, 1]
pseudo_points_sf$Latitude  <- pa_coords[, 2]

# 4. Assigning labels, IDs, and temporal data
pseudo_points_sf$Presence <- 0
pseudo_points_sf$ID       <- paste0("PA_", seq_len(nrow(pseudo_points_sf)))

set.seed(123)
pseudo_points_sf$`Diagnosis Year` <- sample(2020:2025, size = nrow(pseudo_points_sf), replace = TRUE)

# 5. Spatiotemporal extraction for pseudo-absences
pseudo_vect            <- vect(pseudo_points_sf)
pseudo_extracted_list  <- list()

for (yr in 2020:2025) {
  pts_yr <- pseudo_vect[pseudo_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts_yr) > 0) {
    env_vals    <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals    <- terra::extract(ken_pop_align,    pts_yr)[, -1]
    cat_vals    <- terra::extract(ken_cattle_align, pts_yr)[, -1]

    pts_combined                <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population     <- pop_vals
    pts_combined$Cattle_Density <- cat_vals

    pseudo_extracted_list[[as.character(yr)]] <- pts_combined
  }
}

pseudo_data_cov <- bind_rows(pseudo_extracted_list)

# 6. Merging socioeconomic data
pseudo_data_cov <- pseudo_data_cov %>%
  left_join(ken_poverty_clean %>% dplyr::select(County_Name, MPI_Score),
            by = c("NAME_1" = "County_Name")) %>%
  rename(MPI = MPI_Score)

pseudo_data_cov$MPI[is.na(pseudo_data_cov$MPI)] <- 0

# 7. Handling missing values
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

# 8. Final dataset merge & shuffle
if ("geometry" %in% names(pseudo_data_cov))    pseudo_data_cov    <- st_drop_geometry(pseudo_data_cov)
if ("geometry" %in% names(presence_model_data)) presence_model_data <- st_drop_geometry(presence_model_data)

presence_model_data$ID <- as.character(presence_model_data$ID)
pseudo_data_cov$ID     <- as.character(pseudo_data_cov$ID)

common_cols <- intersect(names(presence_model_data), names(pseudo_data_cov))

set.seed(456)
model_data_full <- bind_rows(
  presence_model_data %>% dplyr::select(all_of(common_cols)),
  pseudo_data_cov     %>% dplyr::select(all_of(common_cols))
) %>%
  sample_frac(1)

# 9. Verification & save
cat("\nFinal Class Balance:\n")
print(table(model_data_full$Presence))

write.csv(model_data_full, "VL_Kenya_Model_Dataset_Final.csv", row.names = FALSE)
View(model_data_full)

# 10. High-resolution map of final model data
model_sf <- st_as_sf(model_data_full, coords = c("Longitude", "Latitude"), crs = 4326)

ggplot() +
  geom_sf(data = ken_border, fill = "white", color = "black", linewidth = 0.5) +
  geom_sf(data = model_sf, aes(color = factor(Presence)), size = 0.4, alpha = 0.6) +
  scale_color_manual(
    values = c("0" = "gray", "1" = "red"),
    name   = "Class",
    labels = c("Pseudo-Absence (0)", "Presence (1)")
  ) +
  labs(
    title    = "Final Model Dataset (1:2 Presence vs Pseudo-Absence)",
    subtitle = "High-Resolution Spatial Distribution (Kenya)",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    plot.title      = element_text(face = "bold", size = 16),
    plot.subtitle   = element_text(size = 12)
  )

ggsave("Final_Model_Map.png", width = 12, height = 8, dpi = 300)


# =============================================================================
# STEP 7: EXPLORATORY DATA ANALYSIS (EDA)
# =============================================================================

# Synthetic month — only if not present in original data
if (!"Diagnosis Month" %in% names(model_data_full)) {
  set.seed(42)
  model_data_full$`Diagnosis Month` <- sample(1:12, nrow(model_data_full), replace = TRUE)
  cat("\n[CRITICAL WARNING] Synthetic 'Diagnosis Month' added for EDA. Real temporal trends will be obscured.\n")
}

# --- Overview of burden ---
total_cases <- sum(model_data_full$Presence == 1)
cat("Total VL Presence Records:", total_cases, "\n")

# --- Monthly cases ---
monthly_cases <- model_data_full %>%
  filter(Presence == 1) %>%
  group_by(`Diagnosis Year`, `Diagnosis Month`) %>%
  summarise(cases = n(), .groups = "drop")

mean_monthly_cases <- mean(monthly_cases$cases)
var_monthly_cases  <- var(monthly_cases$cases)
cat("Mean Monthly Cases:",     mean_monthly_cases, "\n")
cat("Variance Monthly Cases:", var_monthly_cases,  "\n")

# --- Negative Binomial Regression ---
nb_model <- glm.nb(
  cases ~ `Diagnosis Year` + as.factor(`Diagnosis Month`),
  data = monthly_cases
)
summary(nb_model)
cat("\nDispersion parameter (Theta):", nb_model$theta, "\n")

monthly_cases$predicted_cases <- predict(nb_model, type = "response")

ggplot(monthly_cases, aes(x = cases, y = predicted_cases)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Observed Cases", y = "Predicted Cases",
       title = "Negative Binomial Model Fit") +
  theme_minimal()

# --- Monthly trend plot ---
monthly_cases <- monthly_cases %>%
  arrange(`Diagnosis Year`, `Diagnosis Month`) %>%
  mutate(
    Year_Month = paste(`Diagnosis Year`, `Diagnosis Month`, sep = "."),
    Year_Month = factor(Year_Month, levels = unique(Year_Month))
  )

ggplot(monthly_cases, aes(x = Year_Month, y = cases)) +
  geom_line(group = 1, color = "blue") +
  geom_point(color = "black") +
  labs(title = "Monthly VL Cases (2020-2025)", x = "Year-Month", y = "Number of Cases") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# --- Incidence rate (adjusted for dynamic yearly population) ---
yearly_cases <- model_data_full %>%
  filter(Presence == 1) %>%
  group_by(`Diagnosis Year`) %>%
  summarise(cases = n(), .groups = "drop")

kenya_pop_data <- data.frame(
  `Diagnosis Year` = c(2020, 2021, 2022, 2023, 2024, 2025),
  Population       = c(51985780, 53005614, 54027487, 55100586, 56203855, 57300000),
  check.names      = FALSE
)

yearly_cases <- yearly_cases %>%
  left_join(kenya_pop_data, by = "Diagnosis Year") %>%
  mutate(incidence_per_100k = (cases / Population) * 100000)

ggplot(yearly_cases, aes(x = `Diagnosis Year`, y = incidence_per_100k)) +
  geom_line(color = "red", linewidth = 1.2) +
  geom_point(size = 3, color = "darkred") +
  scale_x_continuous(breaks = 2020:2025) +
  labs(
    title    = "VL Incidence Rate in Kenya (2020-2025)",
    subtitle = "Adjusted dynamically for annual national population growth",
    x = "Diagnosis Year", y = "Incidence per 100,000"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "gray40")
  )

# --- Correlation matrix (all numeric covariates) ---
numeric_vars <- model_data_full[, sapply(model_data_full, is.numeric)]
numeric_vars <- numeric_vars[, !names(numeric_vars) %in%
                               c("Presence", "Longitude", "Latitude",
                                 "Diagnosis Year", "Diagnosis Month")]

cor_matrix <- cor(numeric_vars, use = "complete.obs")

corrplot(
  cor_matrix,
  method        = "color",
  type          = "upper",
  tl.cex        = 0.7,
  tl.col        = "black",
  addCoef.col   = "black",
  number.cex    = 0.6
)


# =============================================================================
# STEP 7 (CONTINUED): PAIRWISE INTERACTION PLOTS
# =============================================================================
# Subsetting to presence points only for ecological interpretation.
# Relationships reflect genuine environmental conditions at VL case locations.

presence_only <- model_data_full %>% filter(Presence == 1)

# --- Interaction 1: Temperature & Rainfall ---
ggplot(presence_only, aes(x = Temperature, y = Rainfall)) +
  geom_point(alpha = 0.4, color = "#1D9E75", size = 1.2) +
  geom_smooth(method = "loess", color = "#0F6E56", se = TRUE, linewidth = 1) +
  labs(
    title    = "Temperature vs Rainfall at VL Presence Points",
    subtitle = "Loess smoother showing joint environmental conditions",
    x = "Temperature (°C)",
    y = "Rainfall (mm)"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(color = "gray40", size = 11)
  )

# --- Interaction 2: Cattle Density & Brightness ---
# Log1p x-axis: cattle counts are zero-inflated and right-skewed;
# log1p keeps zeroes visible while spreading the dense lower tail.
ggplot(presence_only, aes(x = Cattle_Density, y = Brightness)) +
  geom_point(alpha = 0.4, color = "#D85A30", size = 1.2) +
  geom_smooth(method = "loess", color = "#993C1D", se = TRUE, linewidth = 1) +
  scale_x_continuous(
    trans  = "log1p",
    labels = scales::comma,
    breaks = c(0, 10, 50, 200, 500)
  ) +
  labs(
    title    = "Cattle Density vs Tasseled Cap Brightness at VL Presence Points",
    subtitle = "Log-scaled x-axis (log1p) to handle zero-inflated cattle counts",
    x = "Cattle Density (log1p scale)",
    y = "Brightness (Tasseled Cap)"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(color = "gray40", size = 11)
  )

# --- Interaction 3: Relative Humidity & Greenness ---
ggplot(presence_only, aes(x = RH, y = Greenness)) +
  geom_point(alpha = 0.4, color = "#378ADD", size = 1.2) +
  geom_smooth(method = "loess", color = "#185FA5", se = TRUE, linewidth = 1) +
  labs(
    title    = "Relative Humidity vs Greenness at VL Presence Points",
    subtitle = "Tasseled Cap Greenness as proxy for vegetation moisture",
    x = "Relative Humidity (%)",
    y = "Greenness (Tasseled Cap)"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(color = "gray40", size = 11)
  )

# =============================================================================
# END OF SCRIPT
# =============================================================================
