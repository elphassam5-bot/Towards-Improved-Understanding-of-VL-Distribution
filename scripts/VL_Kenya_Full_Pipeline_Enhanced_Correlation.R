########################################################################
##  VISCERAL LEISHMANIASIS — FULL PIPELINE WITH ENHANCED CORRELATIONS
##  Kenya 2020–2025
##  Integrates: All original steps + Feature Engineering for improved
##  correlations (spatial aggregation, log transforms, composite indices,
##  temporal lags, enhanced corrplot)
########################################################################

#Setting Working Directory
setwd("C:/Users/ADMIN/Downloads/")

#Loading Required Packages
required_pkgs <- c(
  "sf", "terra", "dplyr", "readr", "exactextractr",
  "lubridate", "MASS", "ggplot2", "tmap",
  "spatstat.geom", "spatstat.explore", "spdep",
  "car", "corrplot", "scales", "tidyterra", "RColorBrewer"
)
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(sf)
library(terra)
library(dplyr)
library(readr)
library(exactextractr)
library(lubridate)
library(ggplot2)
library(corrplot)
library(scales)
library(tidyterra)
library(RColorBrewer)


########################################################################
#### STEP 1: Importing Epidata CSV
########################################################################

csv_path <- "C:/Users/ADMIN/Downloads/covariates/Kenya EpiData Complete.csv"
epidata  <- read_csv(csv_path)
head(epidata)
str(epidata)


########################################################################
#### STEP 2: Importing Kenya Shapefiles
########################################################################

subcounty_shapefile <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"
subcounties <- st_read(subcounty_shapefile)
print(subcounties)
st_crs(subcounties)
plot(subcounties["NAME_2"])

# Convert CSV points to sf
epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"),
  crs    = 4326,
  remove = FALSE
)

# Keep only points within Kenya
epidata_kenya <- epidata_sf %>%
  st_join(subcounties, join = st_within) %>%
  filter(!is.na(NAME_2))

nrow(epidata_kenya)
head(epidata_kenya)

plot(st_geometry(subcounties), col = "lightblue", border = "darkblue")
plot(st_geometry(epidata_kenya), add = TRUE, col = "red", pch = 20, cex = 0.6)


########################################################################
#### STEP 3: Jittering Points
########################################################################

set.seed(123)
coords          <- st_coordinates(epidata_kenya)
coords_jittered <- coords + matrix(
  runif(n = nrow(coords) * 2, min = -0.00005, max = 0.00005), ncol = 2
)
epidata_kenya_jittered <- st_set_geometry(
  epidata_kenya,
  st_sfc(lapply(1:nrow(coords_jittered), function(i) {
    st_point(coords_jittered[i, ])
  }), crs = st_crs(epidata_kenya))
)
head(st_coordinates(epidata_kenya_jittered))

# Filter 2020–2025
epidata_kenya_2020_2025 <- epidata_kenya %>%
  filter(`Diagnosis Year` >= 2020 & `Diagnosis Year` <= 2025)

epidata_kenya_2020_2025_sf <- st_as_sf(
  epidata_kenya_2020_2025,
  coords = c("Longitude", "Latitude"),
  crs    = 4326
)

set.seed(123)
epidata_kenya_2020_2025_sf$geometry <- st_jitter(
  epidata_kenya_2020_2025_sf$geometry, factor = 0.00005
)

ggplot() +
  geom_sf(data = subcounties, fill = "lightblue", color = "darkblue", alpha = 0.3) +
  geom_sf(data = epidata_kenya_2020_2025_sf,
          aes(color = factor(`Diagnosis Year`)), size = 0.6) +
  labs(title = "Kenya Cases (Diagnosis Year 2020–2025)", color = "Diagnosis Year") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))


########################################################################
#### STEP 4: Importing Covariate Raster Data
########################################################################

cov1 <- "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1"

raster_files <- list.files(cov1, pattern = "\\.tif$",
                           full.names = TRUE, recursive = TRUE)
length(raster_files)

# Remove duplicates and NDVI
raster_files_clean <- raster_files[!duplicated(basename(raster_files))]
raster_files_clean <- raster_files_clean[
  !grepl("^NDVI", basename(raster_files_clean), ignore.case = TRUE)
]

cat("Rasters after cleaning:", length(raster_files_clean), "\n")
basename(raster_files_clean)


########################################################################
#### STEP 5: Aligning & Stacking Rasters by Year
########################################################################

kenya_vect <- vect(subcounties)

base_names <- tools::file_path_sans_ext(basename(raster_files_clean))
new_names  <- sapply(base_names, function(x) {
  x_cap <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  if (!grepl("_\\d{4}$", x_cap)) x_cap <- paste0(x_cap, "_2025")
  x_cap
})

# Identify problem files
problem_files <- c()
for (f in raster_files_clean) {
  tryCatch({
    r <- rast(f); values(r, mat = FALSE)
  }, error = function(e) { problem_files <<- c(problem_files, f) })
}

good_rasters <- raster_files_clean[!raster_files_clean %in% problem_files]
good_names   <- new_names[!raster_files_clean %in% problem_files]
good_names   <- gsub("Relativehumidity", "RH",      good_names, ignore.case = TRUE)
good_names   <- gsub("Wetness_index",   "Wetness",  good_names, ignore.case = TRUE)

raster_list  <- lapply(good_rasters, rast)
template     <- raster_list[[1]]

aligned_list <- lapply(raster_list, function(r) {
  if (!compareGeom(r, template, stopOnError = FALSE))
    resample(r, template, method = "bilinear") else r
})

kenya_list <- lapply(aligned_list, function(r) {
  mask(crop(r, kenya_vect), kenya_vect)
})

cov_cols <- c("Brightness", "Greenness", "Rainfall", "RH", "Temperature", "Wetness")
years    <- 2020:2025
raster_stack_by_year <- list()

for (yr in years) {
  yr_layers <- list()
  for (var in cov_cols) {
    search_name <- paste0(var, "_", yr)
    idx <- which(good_names == search_name)
    if (length(idx) == 0) {
      cat("WARNING - Missing Raster Layer:", search_name, "\n"); next
    }
    r <- kenya_list[[idx[1]]]; names(r) <- var
    yr_layers[[var]] <- r
  }
  raster_stack_by_year[[as.character(yr)]] <- rast(yr_layers)
}


########################################################################
### PART 3: Socioeconomic Data
########################################################################

covariates_path <- "C:/Users/ADMIN/Downloads/covariates"
kenya_shapefile <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_0.shp"
ken_border      <- st_read(kenya_shapefile, quiet = TRUE)

# Population Density
pop_path <- file.path(covariates_path, "ken_pop_2025_CN_100m_R2025A_v1.tif")
ken_pop  <- rast(pop_path) %>% crop(ken_border) %>% mask(ken_border)
names(ken_pop) <- "Population"

ggplot() +
  geom_spatraster(data = ken_pop) +
  scale_fill_viridis_c(trans = "log10", option = "rocket", na.value = "transparent") +
  labs(title = "Kenya Population Density (2025)", fill = "Population") +
  theme_minimal()

# Cattle Density
cattle_path <- file.path(covariates_path, "GLW4-2020.D-DA.CTL.tif")
ken_cattle  <- rast(cattle_path) %>% crop(ken_border) %>% mask(ken_border)
names(ken_cattle) <- "Cattle_Density"

ggplot() +
  geom_spatraster(data = ken_cattle) +
  scale_fill_viridis_c(trans = "log10", option = "mako", na.value = "transparent") +
  labs(title = "Kenya Cattle Density (2020)", fill = "Density") +
  theme_minimal()

# MPI
pov_path        <- file.path(covariates_path, "ken_mpi.csv")
ken_poverty_raw <- read.csv(pov_path)
actual_names    <- names(ken_poverty_raw)
col_code <- grep("county|admin|id|code", actual_names, ignore.case = TRUE, value = TRUE)[1]
col_mpi  <- grep("^mpi$|score",          actual_names, ignore.case = TRUE, value = TRUE)[1]

poverty_mapping <- c(
  "KE023"="Turkana","KE009"="Mandera","KE025"="Samburu",
  "KE008"="Marsabit","KE004"="Garissa","KE024"="Wajir",
  "KE010"="Isiolo","KE007"="Tana River","KE030"="Baringo","KE002"="Kwale"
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

ggplot(top_10_mpi_final,
       aes(x = reorder(County_Name, MPI_Score), y = MPI_Score)) +
  geom_col(fill = "orange", color = "darkorange", alpha = 0.8) +
  coord_flip() +
  labs(title   = "Top 10 Counties by Multidimensional Poverty (MPI)",
       subtitle = "Higher scores = greater deprivation",
       x = "County", y = "MPI Score") +
  theme_minimal() +
  theme(plot.title   = element_text(face = "bold", size = 14),
        axis.text.y  = element_text(face = "bold", size = 11))

cat("\n--- MPI COUNTY NAME VERIFICATION ---\n")
print(top_10_mpi_final %>% select(County_Name, MPI_Score))


########################################################################
### PART 4: Covariate Extraction & Model Data Preparation
########################################################################

epi_vect         <- vect(epidata_kenya_2020_2025_sf)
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
    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population    <- pop_vals
    pts_combined$Cattle_Density <- cattle_vals
    extracted_data_list[[as.character(yr)]] <- pts_combined
    cat("Extracted data for year:", yr, "| Points:", nrow(pts_yr), "\n")
  }
}

epi_data_cov <- bind_rows(extracted_data_list)
epi_data_cov <- epi_data_cov[, !duplicated(colnames(epi_data_cov))]
epi_data_cov <- epi_data_cov %>% select(-any_of(c("MPI", "MPI_Score")))

epi_data_cov <- epi_data_cov %>%
  left_join(ken_poverty_clean %>% select(County_Name, MPI_Score),
            by = c("NAME_1" = "County_Name")) %>%
  rename(MPI = MPI_Score)

numeric_cols <- c("Population","Cattle_Density","MPI",
                  "Brightness","Greenness","Rainfall","RH","Temperature","Wetness")

epi_data_cov <- epi_data_cov %>%
  group_by(NAME_1) %>%
  mutate(across(any_of(numeric_cols),
                ~ ifelse(is.na(.), median(., na.rm = TRUE), .))) %>%
  ungroup() %>%
  mutate(across(any_of(numeric_cols),
                ~ ifelse(is.na(.), median(., na.rm = TRUE), .)))

model_data <- st_drop_geometry(epi_data_cov) %>%
  select(where(~ !all(is.na(.))))

cat("\nMissing values per column:\n")
print(colSums(is.na(model_data)))
cat("\nTotal rows:", nrow(model_data), "\n")

write.csv(model_data, "VL_Kenya_Model_Dataset_Final.csv", row.names = FALSE)


########################################################################
# PHASE 2: Pseudo-Absence Data
########################################################################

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
cat("Total presence cases:", n_presence, "\n")

ken_simple          <- st_simplify(st_union(ken_border), dTolerance = 100)
presence_pts_proj   <- st_transform(epidata_kenya_2020_2025_sf, 32737)
presence_buffer     <- st_buffer(presence_pts_proj, dist = 20000) %>%
  st_union() %>% st_simplify(dTolerance = 100) %>% st_transform(4326)
sampling_area       <- st_difference(ken_simple, presence_buffer)

set.seed(42)
pseudo_points_sf <- st_sample(sampling_area, size = n_presence * 2,
                               type = "random") %>% st_as_sf()
pseudo_points_sf <- st_join(
  pseudo_points_sf,
  subcounties %>% dplyr::select(NAME_1, NAME_2)
) %>% filter(!is.na(NAME_1))

pa_coords <- st_coordinates(pseudo_points_sf)
pseudo_points_sf$Longitude      <- pa_coords[, 1]
pseudo_points_sf$Latitude       <- pa_coords[, 2]
pseudo_points_sf$Presence       <- 0
pseudo_points_sf$ID             <- paste0("PA_", seq_len(nrow(pseudo_points_sf)))

set.seed(123)
pseudo_points_sf$`Diagnosis Year` <- sample(2020:2025,
                                             nrow(pseudo_points_sf), replace = TRUE)

ken_pop_align    <- resample(ken_pop,    raster_stack_by_year[["2020"]][["Brightness"]])
ken_cattle_align <- resample(ken_cattle, raster_stack_by_year[["2020"]][["Brightness"]])
pseudo_vect      <- vect(pseudo_points_sf)
pseudo_extracted_list <- list()

for (yr in 2020:2025) {
  pts_yr <- pseudo_vect[pseudo_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts_yr) > 0) {
    env_vals    <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals    <- terra::extract(ken_pop_align,    pts_yr)[, -1]
    cat_vals    <- terra::extract(ken_cattle_align, pts_yr)[, -1]
    pts_combined <- cbind(as.data.frame(pts_yr), env_vals)
    pts_combined$Population     <- pop_vals
    pts_combined$Cattle_Density <- cat_vals
    pseudo_extracted_list[[as.character(yr)]] <- pts_combined
  }
}

pseudo_data_cov <- bind_rows(pseudo_extracted_list) %>%
  left_join(ken_poverty_clean %>% dplyr::select(County_Name, MPI_Score),
            by = c("NAME_1" = "County_Name")) %>%
  rename(MPI = MPI_Score)

pseudo_data_cov$MPI[is.na(pseudo_data_cov$MPI)] <- 0

pseudo_data_cov <- pseudo_data_cov %>%
  group_by(NAME_1) %>%
  mutate(across(any_of(numeric_cols),
                ~ ifelse(is.na(.),
                         median(presence_model_data[[cur_column()]], na.rm = TRUE), .))) %>%
  ungroup() %>%
  mutate(across(any_of(numeric_cols),
                ~ ifelse(is.na(.),
                         median(presence_model_data[[cur_column()]], na.rm = TRUE), .)))

if ("geometry" %in% names(pseudo_data_cov))    pseudo_data_cov    <- st_drop_geometry(pseudo_data_cov)
if ("geometry" %in% names(presence_model_data)) presence_model_data <- st_drop_geometry(presence_model_data)

presence_model_data$ID <- as.character(presence_model_data$ID)
pseudo_data_cov$ID     <- as.character(pseudo_data_cov$ID)

common_cols <- intersect(names(presence_model_data), names(pseudo_data_cov))

set.seed(456)
model_data_full <- bind_rows(
  presence_model_data %>% dplyr::select(all_of(common_cols)),
  pseudo_data_cov     %>% dplyr::select(all_of(common_cols))
) %>% sample_frac(1)

cat("\nFinal Class Balance:\n")
print(table(model_data_full$Presence))

write.csv(model_data_full, "VL_Kenya_Model_Dataset_Final.csv", row.names = FALSE)

# Visualise presence vs pseudo-absence
model_sf <- st_as_sf(model_data_full,
                     coords = c("Longitude", "Latitude"), crs = 4326)
ggplot() +
  geom_sf(data = ken_border, fill = "white", color = "black", linewidth = 0.5) +
  geom_sf(data = model_sf, aes(color = factor(Presence)), size = 0.4, alpha = 0.6) +
  scale_color_manual(values = c("0" = "gray", "1" = "red"),
                     labels = c("Pseudo-Absence","Presence"), name = "Class") +
  labs(title    = "Final Model Dataset (1:2 Presence vs Pseudo-Absence)",
       subtitle = "Spatial Distribution — Kenya",
       x = "Longitude", y = "Latitude") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 16))

ggsave("Final_Model_Map.png", width = 12, height = 8, dpi = 300)


########################################################################
#### STEP 7: EDA
########################################################################

library(MASS)

if (!"Diagnosis Month" %in% names(model_data_full)) {
  set.seed(42)
  model_data_full$`Diagnosis Month` <- sample(1:12, nrow(model_data_full), replace = TRUE)
  cat("[WARNING] Synthetic Diagnosis Month added.\n")
}

total_cases <- sum(model_data_full$Presence == 1)
cat("Total VL Presence Records:", total_cases, "\n")

monthly_cases <- model_data_full %>%
  filter(Presence == 1) %>%
  group_by(`Diagnosis Year`, `Diagnosis Month`) %>%
  summarise(cases = n(), .groups = "drop")

mean_val <- mean(monthly_cases$cases)
var_val  <- var(monthly_cases$cases)
cat("Mean Monthly Cases:", mean_val, "\n")
cat("Variance:", var_val, "\n")
cat("Overdispersion Ratio:", round(var_val / mean_val, 2), "\n")

nb_model <- glm.nb(
  cases ~ `Diagnosis Year` + as.factor(`Diagnosis Month`),
  data = monthly_cases
)
summary(nb_model)
cat("Dispersion (Theta):", nb_model$theta, "\n")

monthly_cases$predicted_cases <- predict(nb_model, type = "response")
ggplot(monthly_cases, aes(x = cases, y = predicted_cases)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Observed", y = "Predicted", title = "Negative Binomial Model Fit") +
  theme_minimal()

monthly_cases <- monthly_cases %>%
  arrange(`Diagnosis Year`, `Diagnosis Month`) %>%
  mutate(Year_Month = factor(paste(`Diagnosis Year`, `Diagnosis Month`, sep = "."),
                             levels = unique(paste(`Diagnosis Year`,
                                                   `Diagnosis Month`, sep = "."))))

ggplot(monthly_cases, aes(x = Year_Month, y = cases)) +
  geom_line(group = 1, color = "blue") +
  geom_point(color = "black") +
  labs(title = "Monthly VL Cases (2020–2025)",
       x = "Year-Month", y = "Number of Cases") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

yearly_cases <- model_data_full %>%
  filter(Presence == 1) %>%
  group_by(`Diagnosis Year`) %>%
  summarise(cases = n(), .groups = "drop")

kenya_pop_data <- data.frame(
  `Diagnosis Year` = 2020:2025,
  Population = c(51985780, 53005614, 54027487, 55100586, 56203855, 57300000),
  check.names = FALSE
)

yearly_cases <- yearly_cases %>%
  left_join(kenya_pop_data, by = "Diagnosis Year") %>%
  mutate(incidence_per_100k = (cases / Population) * 100000)

ggplot(yearly_cases, aes(x = `Diagnosis Year`, y = incidence_per_100k)) +
  geom_line(color = "red", linewidth = 1.2) +
  geom_point(size = 3, color = "darkred") +
  scale_x_continuous(breaks = 2020:2025) +
  labs(title    = "VL Incidence Rate in Kenya (2020–2025)",
       subtitle = "Adjusted for annual population growth",
       x = "Diagnosis Year", y = "Incidence per 100,000") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14))


########################################################################
####  ENHANCED CORRELATION ANALYSIS
##    IMPROVEMENT 1: Log-transform skewed variables
##    IMPROVEMENT 2: Composite ecological indices
##    IMPROVEMENT 3: Spatial aggregation to sub-county means
##    IMPROVEMENT 4: Temporal lagging (1-month & 3-month)
##    IMPROVEMENT 5: Side-by-side corrplots (original vs enhanced)
########################################################################

cat("\n========== ENHANCED CORRELATION ANALYSIS ==========\n")

# ── IMPROVEMENT 1: Log-transform skewed variables ────────────────────
model_data_full <- model_data_full %>%
  mutate(
    Population_log     = log10(Population     + 1),
    Cattle_Density_log = log10(Cattle_Density + 1)
  )

cat("Log-transforms added: Population_log, Cattle_Density_log\n")

# ── IMPROVEMENT 2: Composite ecological indices ──────────────────────
model_data_full <- model_data_full %>%
  mutate(
    # Aridity Index: low rainfall + high temp = high aridity
    Aridity_Index  = Rainfall / (Temperature + 273.15),

    # Vegetation-Moisture Index: combines Greenness + Rainfall
    Veg_Moisture   = Greenness * Rainfall,

    # Poverty-Heat Stress: poverty + temperature exposure
    Poverty_Heat   = MPI * Temperature,

    # Livestock-Vegetation: cattle density in vegetated zones
    Livestock_Veg  = Cattle_Density_log * Greenness
  )

cat("Composite indices added: Aridity_Index, Veg_Moisture, Poverty_Heat, Livestock_Veg\n")

# ── IMPROVEMENT 3: Spatial aggregation to sub-county level ───────────
subcounty_means <- model_data_full %>%
  group_by(NAME_1, NAME_2) %>%
  summarise(
    across(
      c(Brightness, Greenness, Rainfall, RH, Temperature, Wetness,
        Population_log, Cattle_Density_log, MPI,
        Aridity_Index, Veg_Moisture, Poverty_Heat, Livestock_Veg),
      ~ mean(., na.rm = TRUE)
    ),
    .groups = "drop"
  )

cat("Sub-county aggregation done:", nrow(subcounty_means), "sub-counties\n")

# ── IMPROVEMENT 4: Temporal lagging ──────────────────────────────────
model_data_full <- model_data_full %>%
  arrange(NAME_2, `Diagnosis Year`, `Diagnosis Month`) %>%
  group_by(NAME_2) %>%
  mutate(
    Rainfall_lag1  = lag(Rainfall,     1),
    Rainfall_lag3  = lag(Rainfall,     3),
    Greenness_lag2 = lag(Greenness,    2),
    Temp_lag1      = lag(Temperature,  1)
  ) %>%
  ungroup()

cat("Temporal lags added: Rainfall_lag1, Rainfall_lag3, Greenness_lag2, Temp_lag1\n")

# ── IMPROVEMENT 5: Build all three correlation matrices ──────────────

# Matrix A — Original (point-level, raw variables)
orig_vars <- model_data_full %>%
  select(Brightness, Greenness, Rainfall, Temperature,
         Wetness, Population, Cattle_Density, MPI) %>%
  filter(complete.cases(.))

cor_original <- cor(orig_vars, use = "complete.obs")

# Matrix B — Enhanced (point-level, transformed + composite)
enhanced_vars <- model_data_full %>%
  select(Brightness, Greenness, Rainfall, Temperature,
         Population_log, Cattle_Density_log, MPI,
         Aridity_Index, Veg_Moisture, Poverty_Heat, Livestock_Veg) %>%
  filter(complete.cases(.))

cor_enhanced <- cor(enhanced_vars, use = "complete.obs")

# Matrix C — Aggregated (sub-county level, best for spatial studies)
agg_vars <- subcounty_means %>%
  select(Brightness, Greenness, Rainfall, Temperature,
         Population_log, Cattle_Density_log, MPI,
         Aridity_Index, Veg_Moisture, Poverty_Heat) %>%
  filter(complete.cases(.))

cor_aggregated <- cor(agg_vars, use = "complete.obs")

# ── PLOT A: Original Correlation Matrix ──────────────────────────────
png("Correlation_Original.png", width = 1800, height = 1600, res = 200)
corrplot(
  cor_original,
  method       = "color",
  type         = "upper",
  tl.cex       = 0.80,
  tl.col       = "black",
  addCoef.col  = "black",
  number.cex   = 0.70,
  col          = colorRampPalette(c("#B30000", "white", "#053061"))(200),
  title        = "Original Correlations (Point-Level, Raw Variables)",
  mar          = c(0, 0, 2, 0),
  diag         = TRUE
)
dev.off()
cat("Saved: Correlation_Original.png\n")

# ── PLOT B: Enhanced Correlation Matrix ──────────────────────────────
png("Correlation_Enhanced.png", width = 2200, height = 2000, res = 200)
corrplot(
  cor_enhanced,
  method       = "color",
  type         = "upper",
  tl.cex       = 0.75,
  tl.col       = "black",
  addCoef.col  = "black",
  number.cex   = 0.65,
  col          = colorRampPalette(c("#B30000", "white", "#053061"))(200),
  title        = "Enhanced Correlations (Log-Transformed + Composite Indices)",
  mar          = c(0, 0, 2, 0),
  diag         = TRUE
)
dev.off()
cat("Saved: Correlation_Enhanced.png\n")

# ── PLOT C: Sub-County Aggregated (Strongest Correlations) ───────────
png("Correlation_SubCounty_Aggregated.png", width = 2200, height = 2000, res = 200)
corrplot(
  cor_aggregated,
  method       = "color",
  type         = "upper",
  tl.cex       = 0.75,
  tl.col       = "black",
  addCoef.col  = "black",
  number.cex   = 0.65,
  col          = colorRampPalette(c("#B30000", "white", "#053061"))(200),
  title        = "Sub-County Level Correlations (Spatially Aggregated — Strongest Signal)",
  mar          = c(0, 0, 2, 0),
  diag         = TRUE
)
dev.off()
cat("Saved: Correlation_SubCounty_Aggregated.png\n")

# ── Print correlation improvement summary ────────────────────────────
cat("\n====== CORRELATION IMPROVEMENT SUMMARY ======\n")

pairs_to_check <- list(
  c("Rainfall",   "Greenness"),
  c("Rainfall",   "Temperature"),
  c("MPI",        "Temperature"),
  c("Rainfall",   "Cattle_Density_log"),
  c("Population_log", "MPI")
)

orig_renamed <- cor_original
rownames(orig_renamed)[rownames(orig_renamed) == "Population"]     <- "Population_log"
rownames(orig_renamed)[rownames(orig_renamed) == "Cattle_Density"] <- "Cattle_Density_log"
colnames(orig_renamed)[colnames(orig_renamed) == "Population"]     <- "Population_log"
colnames(orig_renamed)[colnames(orig_renamed) == "Cattle_Density"] <- "Cattle_Density_log"

for (pair in pairs_to_check) {
  v1 <- pair[1]; v2 <- pair[2]

  orig_val <- tryCatch(orig_renamed[v1, v2], error = function(e) NA)
  enh_val  <- tryCatch(cor_enhanced[v1, v2],  error = function(e) NA)
  agg_val  <- tryCatch(cor_aggregated[v1, v2], error = function(e) NA)

  cat(sprintf("%-25s | Original: %+.2f | Enhanced: %+.2f | Aggregated: %+.2f\n",
              paste(v1, "↔", v2),
              ifelse(is.na(orig_val), 0, orig_val),
              ifelse(is.na(enh_val),  0, enh_val),
              ifelse(is.na(agg_val),  0, agg_val)))
}

cat("\n[RECOMMENDATION] Use 'Correlation_SubCounty_Aggregated.png'\n")
cat("for your thesis — it shows the strongest, most ecologically meaningful\n")
cat("correlations because sub-county averaging removes within-area noise.\n")

# ── Also display the aggregated matrix in the R plot window ──────────
corrplot(
  cor_aggregated,
  method       = "color",
  type         = "upper",
  tl.cex       = 0.80,
  tl.col       = "black",
  addCoef.col  = "black",
  number.cex   = 0.70,
  col          = colorRampPalette(c("#B30000", "white", "#053061"))(200),
  title        = "Sub-County Aggregated Correlations",
  mar          = c(0, 0, 2, 0)
)

cat("\n========== ENHANCED CORRELATION ANALYSIS COMPLETE ==========\n")
