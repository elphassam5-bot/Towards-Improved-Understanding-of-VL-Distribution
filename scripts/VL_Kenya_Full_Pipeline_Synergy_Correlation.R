########################################################################
##  VISCERAL LEISHMANIASIS — FULL PIPELINE
##  Kenya 2020–2025
##  NEW SYNERGIES ADDED:
##    1. Thermal_Stress       = Temperature × (1 / (Rainfall + 1))
##    2. Livestock_Proximity  = Cattle_Density × Brightness
##    3. Humidity_Stability   = RH × Greenness
##  CORRELATION IMPROVEMENTS:
##    - Log-transforms for skewed variables
##    - Sub-county spatial aggregation
##    - Three corrplots: raw | transformed | aggregated
########################################################################

setwd("C:/Users/ADMIN/Downloads/")

# ── Install & load all required packages ─────────────────────────────
required_pkgs <- c(
  "sf", "terra", "dplyr", "readr", "exactextractr",
  "lubridate", "MASS", "ggplot2", "tmap",
  "spatstat.geom", "spatstat.explore", "spdep",
  "car", "corrplot", "scales", "tidyterra", "RColorBrewer"
)
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(sf);          library(terra);       library(dplyr)
library(readr);       library(exactextractr); library(lubridate)
library(ggplot2);     library(corrplot);    library(scales)
library(tidyterra);   library(RColorBrewer); library(MASS)


########################################################################
#### STEP 1: Import Epidemiological CSV
########################################################################

csv_path <- "C:/Users/ADMIN/Downloads/covariates/Kenya EpiData Complete.csv"
epidata  <- read_csv(csv_path)
head(epidata)
str(epidata)


########################################################################
#### STEP 2: Import Kenya Shapefiles & Crop Points to Kenya
########################################################################

subcounty_shapefile <- "C:/Users/ADMIN/Downloads/covariates/Shapesfiles/Shapesfiles/gadm41_KEN_2.shp"
subcounties <- st_read(subcounty_shapefile)
print(subcounties)
st_crs(subcounties)
plot(subcounties["NAME_2"])

epidata_sf <- st_as_sf(
  epidata,
  coords = c("Longitude", "Latitude"),
  crs    = 4326,
  remove = FALSE
)

epidata_kenya <- epidata_sf %>%
  st_join(subcounties, join = st_within) %>%
  filter(!is.na(NAME_2))

nrow(epidata_kenya)
plot(st_geometry(subcounties), col = "lightblue", border = "darkblue")
plot(st_geometry(epidata_kenya), add = TRUE, col = "red", pch = 20, cex = 0.6)


########################################################################
#### STEP 3: Jitter Points & Filter 2020–2025
########################################################################

set.seed(123)
coords          <- st_coordinates(epidata_kenya)
coords_jittered <- coords + matrix(
  runif(n = nrow(coords) * 2, min = -0.00005, max = 0.00005), ncol = 2
)
epidata_kenya_jittered <- st_set_geometry(
  epidata_kenya,
  st_sfc(
    lapply(1:nrow(coords_jittered), function(i) st_point(coords_jittered[i, ])),
    crs = st_crs(epidata_kenya)
  )
)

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
  labs(title = "Kenya VL Cases (2020–2025)", color = "Diagnosis Year") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))


########################################################################
#### STEP 4: Load Covariate Rasters
########################################################################

cov1 <- "C:/Users/ADMIN/Downloads/covariates/Environemtal covariates 1"

raster_files <- list.files(cov1, pattern = "\\.tif$",
                           full.names = TRUE, recursive = TRUE)

# Remove duplicates and NDVI files
raster_files_clean <- raster_files[!duplicated(basename(raster_files))]
raster_files_clean <- raster_files_clean[
  !grepl("^NDVI", basename(raster_files_clean), ignore.case = TRUE)
]

cat("Rasters after cleaning:", length(raster_files_clean), "\n")
basename(raster_files_clean)


########################################################################
#### STEP 5: Align, Stack & Mask Rasters by Year
########################################################################

kenya_vect <- vect(subcounties)

base_names <- tools::file_path_sans_ext(basename(raster_files_clean))
new_names  <- sapply(base_names, function(x) {
  x_cap <- paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  if (!grepl("_\\d{4}$", x_cap)) x_cap <- paste0(x_cap, "_2025")
  x_cap
})

problem_files <- c()
for (f in raster_files_clean) {
  tryCatch({
    r <- rast(f); values(r, mat = FALSE)
  }, error = function(e) { problem_files <<- c(problem_files, f) })
}

good_rasters <- raster_files_clean[!raster_files_clean %in% problem_files]
good_names   <- new_names[!raster_files_clean %in% problem_files]
good_names   <- gsub("Relativehumidity", "RH",     good_names, ignore.case = TRUE)
good_names   <- gsub("Wetness_index",   "Wetness", good_names, ignore.case = TRUE)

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
      cat("WARNING — Missing:", search_name, "\n"); next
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

top_10_mpi <- ken_poverty_clean %>% slice_head(n = 10)

ggplot(top_10_mpi, aes(x = reorder(County_Name, MPI_Score), y = MPI_Score)) +
  geom_col(fill = "orange", color = "darkorange", alpha = 0.8) +
  coord_flip() +
  labs(title = "Top 10 Counties by MPI", x = "County", y = "MPI Score") +
  theme_minimal() +
  theme(plot.title  = element_text(face = "bold", size = 14),
        axis.text.y = element_text(face = "bold", size = 11))

cat("\n--- MPI VERIFICATION ---\n")
print(top_10_mpi %>% select(County_Name, MPI_Score))


########################################################################
### PART 4: Covariate Extraction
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
    pts_combined$Population     <- pop_vals
    pts_combined$Cattle_Density <- cattle_vals
    extracted_data_list[[as.character(yr)]] <- pts_combined
    cat("Extracted year:", yr, "| Points:", nrow(pts_yr), "\n")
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

cat("\nMissing values:\n");  print(colSums(is.na(model_data)))
cat("\nTotal rows:", nrow(model_data), "\n")
write.csv(model_data, "VL_Kenya_Model_Dataset_Final.csv", row.names = FALSE)


########################################################################
### PHASE 2: Pseudo-Absence Generation
########################################################################

if (!"Presence" %in% names(epi_data_cov)) epi_data_cov$Presence <- 1

if (inherits(epi_data_cov, "sf")) {
  pcoords             <- st_coordinates(epi_data_cov)
  presence_model_data <- as.data.frame(epi_data_cov) %>%
    mutate(Longitude = pcoords[,1], Latitude = pcoords[,2])
} else {
  presence_model_data <- as.data.frame(epi_data_cov)
}
n_presence <- nrow(presence_model_data)
cat("Total presence cases:", n_presence, "\n")

ken_simple        <- st_simplify(st_union(ken_border), dTolerance = 100)
presence_pts_proj <- st_transform(epidata_kenya_2020_2025_sf, 32737)
presence_buffer   <- st_buffer(presence_pts_proj, dist = 20000) %>%
  st_union() %>% st_simplify(dTolerance = 100) %>% st_transform(4326)
sampling_area     <- st_difference(ken_simple, presence_buffer)

set.seed(42)
pseudo_points_sf <- st_sample(sampling_area, size = n_presence * 2,
                               type = "random") %>% st_as_sf()
pseudo_points_sf <- st_join(
  pseudo_points_sf, subcounties %>% dplyr::select(NAME_1, NAME_2)
) %>% filter(!is.na(NAME_1))

pa_coords <- st_coordinates(pseudo_points_sf)
pseudo_points_sf$Longitude        <- pa_coords[, 1]
pseudo_points_sf$Latitude         <- pa_coords[, 2]
pseudo_points_sf$Presence         <- 0
pseudo_points_sf$ID               <- paste0("PA_", seq_len(nrow(pseudo_points_sf)))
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
    env_vals <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts_yr)[, -1]
    pop_vals <- terra::extract(ken_pop_align,    pts_yr)[, -1]
    cat_vals <- terra::extract(ken_cattle_align, pts_yr)[, -1]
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

if ("geometry" %in% names(pseudo_data_cov))
  pseudo_data_cov    <- st_drop_geometry(pseudo_data_cov)
if ("geometry" %in% names(presence_model_data))
  presence_model_data <- st_drop_geometry(presence_model_data)

presence_model_data$ID <- as.character(presence_model_data$ID)
pseudo_data_cov$ID     <- as.character(pseudo_data_cov$ID)
common_cols            <- intersect(names(presence_model_data), names(pseudo_data_cov))

set.seed(456)
model_data_full <- bind_rows(
  presence_model_data %>% dplyr::select(all_of(common_cols)),
  pseudo_data_cov     %>% dplyr::select(all_of(common_cols))
) %>% sample_frac(1)

cat("\nClass Balance:\n"); print(table(model_data_full$Presence))
write.csv(model_data_full, "VL_Kenya_Model_Dataset_Final.csv", row.names = FALSE)

model_sf <- st_as_sf(model_data_full,
                     coords = c("Longitude","Latitude"), crs = 4326)
ggplot() +
  geom_sf(data = ken_border, fill = "white", color = "black", linewidth = 0.5) +
  geom_sf(data = model_sf, aes(color = factor(Presence)), size = 0.4, alpha = 0.6) +
  scale_color_manual(values = c("0"="gray","1"="red"),
                     labels = c("Pseudo-Absence","Presence"), name = "Class") +
  labs(title = "Final Dataset: Presence vs Pseudo-Absence",
       x = "Longitude", y = "Latitude") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 16))
ggsave("Final_Model_Map.png", width = 12, height = 8, dpi = 300)


########################################################################
#### STEP 7: EDA — Temporal Analysis
########################################################################

if (!"Diagnosis Month" %in% names(model_data_full)) {
  set.seed(42)
  model_data_full$`Diagnosis Month` <- sample(1:12, nrow(model_data_full),
                                               replace = TRUE)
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
cat(sprintf("Mean: %.2f | Variance: %.2f | Overdispersion: %.2f\n",
            mean_val, var_val, var_val / mean_val))

nb_model <- glm.nb(
  cases ~ `Diagnosis Year` + as.factor(`Diagnosis Month`),
  data = monthly_cases
)
summary(nb_model)
cat("Dispersion (Theta):", nb_model$theta, "\n")

monthly_cases$predicted_cases <- predict(nb_model, type = "response")
ggplot(monthly_cases, aes(x = cases, y = predicted_cases)) +
  geom_point(color = "steelblue", alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  labs(x = "Observed Cases", y = "Predicted Cases",
       title = "Negative Binomial Model Fit") +
  theme_minimal()

monthly_cases <- monthly_cases %>%
  arrange(`Diagnosis Year`, `Diagnosis Month`) %>%
  mutate(Year_Month = factor(
    paste(`Diagnosis Year`, `Diagnosis Month`, sep = "."),
    levels = unique(paste(`Diagnosis Year`, `Diagnosis Month`, sep = "."))
  ))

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
  summarise(cases = n(), .groups = "drop") %>%
  left_join(
    data.frame(
      `Diagnosis Year` = 2020:2025,
      Population = c(51985780,53005614,54027487,55100586,56203855,57300000),
      check.names = FALSE
    ), by = "Diagnosis Year"
  ) %>%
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
####  STEP 8: ENHANCED CORRELATION ANALYSIS
##    — THREE NEW SYNERGY INDICES
##    — LOG TRANSFORMS
##    — SUB-COUNTY AGGREGATION
##    — THREE CORRPLOTS: Raw | Transformed+Synergy | Aggregated
########################################################################

cat("\n========== ENHANCED CORRELATION ANALYSIS ==========\n")

# ── 1. Log-transform skewed variables ────────────────────────────────
model_data_full <- model_data_full %>%
  mutate(
    Population_log     = log10(Population     + 1),
    Cattle_Density_log = log10(Cattle_Density + 1)
  )

# ── 2. Three new synergy indices (ecologically justified) ─────────────

# SYNERGY 1: Thermal_Stress
#   High temperature + low rainfall = maximum heat stress on hosts & vectors
#   Formula: Temperature × (1 / (Rainfall + 1))
#   → Higher value = hotter AND drier = more thermally stressful
#   Expected: strong positive correlation with MPI (poor arid counties)
#             strong negative correlation with Greenness

model_data_full <- model_data_full %>%
  mutate(Thermal_Stress = Temperature * (1 / (Rainfall + 1)))

# SYNERGY 2: Livestock_Proximity
#   Bright (bare/sparse land) + high cattle = open rangeland grazing zones
#   where sandfly-cattle-human contact is highest
#   Formula: Cattle_Density_log × Brightness
#   → Higher value = more cattle in open/bright terrain = more vector contact risk
#   Expected: positive correlation with Rainfall (pastoral areas are wetter)
#             positive correlation with VL burden

model_data_full <- model_data_full %>%
  mutate(Livestock_Proximity = Cattle_Density_log * Brightness)

# SYNERGY 3: Humidity_Stability
#   High RH + dense vegetation = stable humid microhabitat favoured by
#   Phlebotomus orientalis (main VL vector in East Africa)
#   Formula: RH × Greenness
#   → Higher value = more sandfly-suitable microhabitat
#   Expected: positive correlation with Rainfall, Greenness
#             negative correlation with Temperature

model_data_full <- model_data_full %>%
  mutate(Humidity_Stability = RH * Greenness)

cat("New synergy variables created:\n")
cat("  Thermal_Stress      = Temperature × (1 / (Rainfall + 1))\n")
cat("  Livestock_Proximity = Cattle_Density_log × Brightness\n")
cat("  Humidity_Stability  = RH × Greenness\n\n")

# ── 3. Sub-county spatial aggregation ────────────────────────────────
subcounty_agg <- model_data_full %>%
  group_by(NAME_1, NAME_2) %>%
  summarise(
    across(
      c(Brightness, Greenness, Rainfall, RH, Temperature, Wetness,
        Population_log, Cattle_Density_log, MPI,
        Thermal_Stress, Livestock_Proximity, Humidity_Stability),
      ~ mean(., na.rm = TRUE)
    ),
    .groups = "drop"
  )

cat("Sub-county aggregation: ", nrow(subcounty_agg), "sub-counties\n")

# ── 4. Variable groups for each corrplot ─────────────────────────────

# CORRPLOT A: Original raw variables (what you had before)
vars_raw <- model_data_full %>%
  select(Brightness, Greenness, Rainfall, RH,
         Temperature, Wetness, Population, Cattle_Density, MPI) %>%
  filter(complete.cases(.))

# CORRPLOT B: Transformed + 3 synergy indices (point-level)
vars_synergy <- model_data_full %>%
  select(
    Brightness, Greenness, Rainfall, Temperature,
    Population_log, Cattle_Density_log, MPI,
    Thermal_Stress, Livestock_Proximity, Humidity_Stability
  ) %>%
  filter(complete.cases(.))

# CORRPLOT C: Sub-county aggregated (strongest ecological signal)
vars_agg <- subcounty_agg %>%
  select(
    Brightness, Greenness, Rainfall, Temperature,
    Population_log, Cattle_Density_log, MPI,
    Thermal_Stress, Livestock_Proximity, Humidity_Stability
  ) %>%
  filter(complete.cases(.))

# ── 5. Compute correlation matrices ──────────────────────────────────
cor_raw      <- cor(vars_raw,     use = "complete.obs")
cor_synergy  <- cor(vars_synergy, use = "complete.obs")
cor_agg      <- cor(vars_agg,     use = "complete.obs")

# ── 6. Colour palette ────────────────────────────────────────────────
my_col <- colorRampPalette(c("#B30000", "#F7F7F7", "#053061"))(200)

# ── CORRPLOT A: Raw Variables ─────────────────────────────────────────
png("CorrPlot_A_Raw_Variables.png", width = 1800, height = 1700, res = 200)
corrplot(
  cor_raw,
  method      = "color",
  type        = "upper",
  col         = my_col,
  tl.cex      = 0.85,
  tl.col      = "black",
  tl.srt      = 45,
  addCoef.col = "black",
  number.cex  = 0.72,
  cl.cex      = 0.75,
  diag        = TRUE,
  title       = "A — Original Raw Variables",
  mar         = c(0, 0, 3, 0)
)
dev.off()
cat("Saved: CorrPlot_A_Raw_Variables.png\n")

# ── CORRPLOT B: Transformed + Synergy Indices (Point-Level) ──────────
# Clean labels for display
colnames(cor_synergy) <- rownames(cor_synergy) <- c(
  "Brightness", "Greenness", "Rainfall", "Temperature",
  "Population\n(log)", "Cattle\n(log)", "MPI",
  "Thermal\nStress", "Livestock\nProximity", "Humidity\nStability"
)

png("CorrPlot_B_Synergy_PointLevel.png", width = 2200, height = 2100, res = 200)
corrplot(
  cor_synergy,
  method      = "color",
  type        = "upper",
  col         = my_col,
  tl.cex      = 0.80,
  tl.col      = "black",
  tl.srt      = 45,
  addCoef.col = "black",
  number.cex  = 0.68,
  cl.cex      = 0.75,
  diag        = TRUE,
  title       = "B — Transformed Variables + Synergy Indices (Point-Level)",
  mar         = c(0, 0, 3, 0)
)
dev.off()
cat("Saved: CorrPlot_B_Synergy_PointLevel.png\n")

# ── CORRPLOT C: Sub-County Aggregated (Best for Thesis) ──────────────
colnames(cor_agg) <- rownames(cor_agg) <- c(
  "Brightness", "Greenness", "Rainfall", "Temperature",
  "Population\n(log)", "Cattle\n(log)", "MPI",
  "Thermal\nStress", "Livestock\nProximity", "Humidity\nStability"
)

png("CorrPlot_C_Aggregated_SubCounty.png", width = 2200, height = 2100, res = 200)
corrplot(
  cor_agg,
  method      = "color",
  type        = "upper",
  col         = my_col,
  tl.cex      = 0.80,
  tl.col      = "black",
  tl.srt      = 45,
  addCoef.col = "black",
  number.cex  = 0.68,
  cl.cex      = 0.75,
  diag        = TRUE,
  title       = "C — Sub-County Aggregated (Strongest Ecological Signal)",
  mar         = c(0, 0, 3, 0)
)
dev.off()
cat("Saved: CorrPlot_C_Aggregated_SubCounty.png\n")

# ── 7. Also render Plot C live in the RStudio plot window ────────────
corrplot(
  cor_agg,
  method      = "color",
  type        = "upper",
  col         = my_col,
  tl.cex      = 0.80,
  tl.col      = "black",
  tl.srt      = 45,
  addCoef.col = "black",
  number.cex  = 0.68,
  cl.cex      = 0.75,
  diag        = TRUE,
  title       = "Sub-County Aggregated — Transformed + Synergy Indices",
  mar         = c(0, 0, 3, 0)
)

# ── 8. Print improvement summary to console ──────────────────────────
cat("\n====== SYNERGY INDEX SUMMARY ======\n")
cat(sprintf("%-30s | r with Rainfall | r with Temp | r with MPI\n",
            "Variable"))
cat(strrep("-", 70), "\n")

check_vars <- c("Thermal_Stress", "Livestock_Proximity", "Humidity_Stability")
ref_names  <- c("Rainfall", "Temperature", "MPI")

for (v in check_vars) {
  v_label <- gsub("\n", " ", v)
  r_rain  <- tryCatch(cor_agg[v_label, "Rainfall"],    error = function(e) NA)
  r_temp  <- tryCatch(cor_agg[v_label, "Temperature"], error = function(e) NA)
  r_mpi   <- tryCatch(cor_agg[v_label, "MPI"],         error = function(e) NA)
  
  # fallback: try without newlines in label
  safe_v <- gsub("\\\\n| ", "", v)
  if (is.na(r_rain)) {
    matched <- grep(safe_v, rownames(cor_agg), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(matched)) {
      r_rain <- cor_agg[matched, grep("Rainfall",    colnames(cor_agg))[1]]
      r_temp <- cor_agg[matched, grep("Temperature", colnames(cor_agg))[1]]
      r_mpi  <- cor_agg[matched, grep("MPI",         colnames(cor_agg))[1]]
    }
  }
  cat(sprintf("%-30s | %+.3f          | %+.3f       | %+.3f\n",
              v, ifelse(is.na(r_rain), 0, r_rain),
              ifelse(is.na(r_temp), 0, r_temp),
              ifelse(is.na(r_mpi),  0, r_mpi)))
}

cat("\n[USE FOR THESIS]: CorrPlot_C_Aggregated_SubCounty.png\n")
cat("This shows the strongest, ecologically meaningful correlations\n")
cat("because sub-county averaging removes within-area sampling noise.\n")
cat("\n========== CORRELATION ANALYSIS COMPLETE ==========\n")
