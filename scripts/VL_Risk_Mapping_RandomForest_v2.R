########################################################################
##  VISCERAL LEISHMANIASIS — FULL RISK MAPPING (RANDOM FOREST) v2
##  Kenya 2020–2025
##  FIXES:
##    1. new_scale_fill() error  → replaced with alpha-blended approach
##    2. Matrix-style column names [, 1] from scale() → cleaned on load
##    3. Type mismatch error in predict() → coerce_to_train_types()
########################################################################

# ── Install any missing packages ─────────────────────────────────────
required_pkgs <- c(
  "sf", "terra", "dplyr", "ggplot2", "tidyterra",
  "caret", "randomForest", "RColorBrewer", "scales",
  "patchwork", "exactextractr", "viridis"
)
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(tidyterra)
library(caret)
library(randomForest)
library(RColorBrewer)
library(scales)
library(patchwork)
library(exactextractr)
library(viridis)

########################################################################
##  STEP 0: FIX MATRIX-STYLE COLUMN NAMES IN model_data_full
##  When scale() is applied it can produce columns like "RH[, 1]"
##  instead of "RH". This block cleans them before anything else runs.
########################################################################

clean_scaled_colnames <- function(df) {
  # Strips patterns like "[, 1]" or ".1" appended by scale()
  names(df) <- gsub("\\[, 1\\]", "", names(df))
  names(df) <- trimws(names(df))
  df
}

model_data_full <- clean_scaled_colnames(model_data_full)
train_scaled    <- clean_scaled_colnames(train_scaled)
test_scaled     <- clean_scaled_colnames(test_scaled)

cat("Cleaned column names:\n")
print(names(model_data_full))

# ── Paths ─────────────────────────────────────────────────────────────
covariates_path <- "C:/Users/ADMIN/Downloads/covariates"
subcounty_shp   <- file.path(covariates_path,
                             "Shapesfiles/Shapesfiles/gadm41_KEN_2.shp")
kenya_shp       <- file.path(covariates_path,
                             "Shapesfiles/Shapesfiles/gadm41_KEN_0.shp")
pop_path        <- file.path(covariates_path,
                             "ken_pop_2025_CN_100m_R2025A_v1.tif")
cattle_path     <- file.path(covariates_path,
                             "GLW4-2020.D-DA.CTL.tif")
pov_path        <- file.path(covariates_path, "ken_mpi.csv")

# ── Load spatial boundaries ───────────────────────────────────────────
subcounties <- st_read(subcounty_shp, quiet = TRUE)
ken_border  <- st_read(kenya_shp,    quiet = TRUE)
ken_vect    <- vect(ken_border)


########################################################################
##  A.  TYPE-SAFE DATA PREPARATION HELPER
##      Fixes: "variables specified with different types from the fit"
########################################################################

NUMERIC_FEATURES <- c(
  "Population", "Cattle_Density", "MPI",
  "Brightness", "Greenness", "Rainfall",
  "Temperature", "RH", "Wetness",
  "Rain_Temp_Interact", "Wet_Humid_Interact"
)

coerce_to_train_types <- function(df, feat_cols, ref_frame) {
  for (col in feat_cols) {
    if (!col %in% names(df)) next
    ref_type <- class(ref_frame[[col]])[1]
    if (ref_type %in% c("numeric", "integer")) {
      df[[col]] <- as.numeric(df[[col]])
    } else if (ref_type == "factor") {
      df[[col]] <- factor(df[[col]], levels = levels(ref_frame[[col]]))
    } else {
      df[[col]] <- as(df[[col]], ref_type)
    }
  }
  df
}

prepare_pixels <- function(pixel_df, feat_cols, preproc, ref_frame) {
  # 1. Add interaction terms if missing
  if (!"Rain_Temp_Interact" %in% names(pixel_df))
    pixel_df$Rain_Temp_Interact <- pixel_df$Rainfall * pixel_df$Temperature
  if (!"Wet_Humid_Interact" %in% names(pixel_df))
    pixel_df$Wet_Humid_Interact <- pixel_df$Wetness * pixel_df$RH

  # 2. Keep only available features
  available <- intersect(feat_cols, names(pixel_df))
  pixel_df  <- pixel_df[, available, drop = FALSE]

  # 3. THE CRITICAL FIX: match types to training data
  pixel_df <- coerce_to_train_types(pixel_df, available, ref_frame)

  # 4. Apply centering + scaling
  predict(preproc, pixel_df)
}


########################################################################
##  B.  BUILD FULL COVARIATE STACK FOR PREDICTION
########################################################################

feature_cols <- c(
  "Population", "Cattle_Density", "MPI",
  "Brightness", "Greenness", "Rainfall",
  "Temperature", "RH", "Wetness",
  "Rain_Temp_Interact", "Wet_Humid_Interact"
)

PRED_YEAR  <- "2023"
env_stack  <- raster_stack_by_year[[PRED_YEAR]]

# Load and align socioeconomic rasters
template_r       <- env_stack[[1]]
ken_pop_r        <- rast(pop_path)    %>% crop(ken_vect) %>% mask(ken_vect)
ken_cattle_r     <- rast(cattle_path) %>% crop(ken_vect) %>% mask(ken_vect)
ken_pop_align    <- resample(ken_pop_r,    template_r, method = "bilinear")
ken_cattle_align <- resample(ken_cattle_r, template_r, method = "bilinear")
names(ken_pop_align)    <- "Population"
names(ken_cattle_align) <- "Cattle_Density"

# Rasterize MPI by sub-county
ken_poverty_raw <- read.csv(pov_path)
actual_names    <- names(ken_poverty_raw)
col_code <- grep("county|admin|id|code", actual_names,
                 ignore.case = TRUE, value = TRUE)[1]
col_mpi  <- grep("^mpi$|score", actual_names,
                 ignore.case = TRUE, value = TRUE)[1]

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
  ) %>% filter(!is.na(MPI_Score))

subcounties_mpi <- subcounties %>%
  left_join(ken_poverty_clean %>% select(County_Name, MPI_Score),
            by = c("NAME_1" = "County_Name")) %>%
  mutate(MPI_Score = ifelse(is.na(MPI_Score),
                            median(MPI_Score, na.rm = TRUE), MPI_Score))

mpi_r <- rasterize(vect(subcounties_mpi), template_r, field = "MPI_Score")
names(mpi_r) <- "MPI"

# Stack all layers
full_stack <- c(env_stack, ken_pop_align, ken_cattle_align, mpi_r)
cat("Full covariate stack layers:", paste(names(full_stack), collapse = ", "), "\n")


########################################################################
##  C.  PIXEL-LEVEL PROBABILITY SURFACE
########################################################################

cat("\nConverting raster stack to data frame...\n")
pixel_df <- as.data.frame(full_stack, xy = TRUE, na.rm = FALSE)
names(pixel_df)[1:2] <- c("x", "y")

cov_layer_names <- names(full_stack)
pixel_df_clean  <- pixel_df %>%
  filter(rowSums(!is.na(across(all_of(cov_layer_names)))) > 0)

cat("Preparing pixels (type coercion + scaling)...\n")
pixel_prepped <- prepare_pixels(
  pixel_df  = pixel_df_clean,
  feat_cols = feature_cols,
  preproc   = prep_params,
  ref_frame = train_scaled
)

# Batch prediction (50,000 rows at a time)
cat("Predicting VL probability for", nrow(pixel_prepped), "pixels...\n")
BATCH   <- 50000
n_rows  <- nrow(pixel_prepped)
prob_vec <- numeric(n_rows)

for (start in seq(1, n_rows, by = BATCH)) {
  end  <- min(start + BATCH - 1, n_rows)
  prob_vec[start:end] <-
    predict(model_rf, pixel_prepped[start:end, , drop = FALSE],
            type = "prob")[, "Pos"]
  cat(sprintf("  Rows %d – %d / %d done\n", start, end, n_rows))
}

pixel_df_clean$VL_Prob <- prob_vec

# Reconstruct probability raster
prob_r    <- rast(template_r); values(prob_r) <- NA_real_
cell_ids  <- cellFromXY(prob_r,
                        as.matrix(pixel_df_clean[, c("x", "y")]))
valid     <- !is.na(cell_ids)
prob_r[cell_ids[valid]] <- pixel_df_clean$VL_Prob[valid]
names(prob_r) <- "VL_Probability"
prob_r <- mask(prob_r, ken_vect)

writeRaster(prob_r, "VL_Probability_Surface.tif", overwrite = TRUE)
cat("Saved: VL_Probability_Surface.tif\n")


########################################################################
##  D.  RISK CLASSIFICATION  (4 tiers)
########################################################################

risk_r <- classify(
  prob_r,
  rcl = matrix(
    c(0.00, 0.30, 1,   # Low
      0.30, 0.50, 2,   # Moderate
      0.50, 0.70, 3,   # High
      0.70, 1.00, 4),  # Very High
    ncol = 3, byrow = TRUE
  ),
  include.lowest = TRUE
)
names(risk_r) <- "Risk_Class"
risk_r <- mask(risk_r, ken_vect)

writeRaster(risk_r, "VL_Risk_Classification.tif", overwrite = TRUE)
cat("Saved: VL_Risk_Classification.tif\n")

# Aggregate to sub-county level
sc_mean_prob <- exact_extract(prob_r, subcounties, "mean")
sc_majority  <- exact_extract(risk_r, subcounties, "majority")

subcounties$VL_Prob    <- sc_mean_prob
subcounties$Risk_Class <- sc_majority
subcounties$Risk_Label <- factor(
  sc_majority, levels = 1:4,
  labels = c("Low", "Moderate", "High", "Very High")
)

st_write(subcounties, "VL_SubCounty_RiskMap.shp", delete_dsn = TRUE)
cat("Saved: VL_SubCounty_RiskMap.shp\n")


########################################################################
##  E.  OVERLAY DATA
########################################################################

# Health facilities
health_fac_path <- file.path(covariates_path,
                             "health_facilities_kenya.geojson")
if (file.exists(health_fac_path)) {
  health_fac <- st_read(health_fac_path, quiet = TRUE) %>%
    st_transform(4326)
} else {
  cat("NOTE: Using representative VL-sentinel facilities.\n")
  health_fac <- data.frame(
    name      = c("Kacheliba Hospital","Lodwar County Referral",
                  "Marsabit County Hospital","Mandera County Hospital",
                  "Wajir County Hospital","Isiolo County Hospital",
                  "Garissa County Referral","Tana River District Hospital",
                  "Samburu County Referral","Baringo County Referral"),
    Longitude = c(34.15,35.60,37.99,41.85,40.06,
                  37.59,39.64,40.01,36.99,35.97),
    Latitude  = c( 1.71, 3.12, 2.34, 3.94, 1.75,
                   0.35, 0.45,-1.59, 1.07, 0.47)
  ) %>% st_as_sf(coords = c("Longitude","Latitude"), crs = 4326)
}

# Accessibility raster (optional)
access_path <- file.path(covariates_path,
                         "accessibility_to_cities_2015_v1.0.tif")
access_r <- if (file.exists(access_path)) {
  r <- rast(access_path) %>% crop(ken_vect) %>% mask(ken_vect)
  names(r) <- "Travel_Time_Min"; r
} else { NULL }


########################################################################
##  F.  MAPS  (no ggnewscale — uses alpha-blend workaround)
########################################################################

RISK_COLS <- c(
  "Low"       = "#2DC653",
  "Moderate"  = "#FACC15",
  "High"      = "#F97316",
  "Very High" = "#DC2626"
)

# ── Map 1: Continuous Probability Surface ────────────────────────────
prob_df <- as.data.frame(prob_r, xy = TRUE, na.rm = TRUE)
names(prob_df)[3] <- "VL_Prob"

map_prob <- ggplot() +
  geom_raster(data = prob_df,
              aes(x = x, y = y, fill = VL_Prob)) +
  scale_fill_gradientn(
    colours = c("#004529","#238443","#78C679","#FEF0D9",
                "#FDD49E","#FC8D59","#E34A33","#B30000"),
    limits  = c(0, 1),
    name    = "VL\nProbability",
    labels  = percent_format(accuracy = 1)
  ) +
  geom_sf(data = ken_border,  fill = NA, color = "black",  linewidth = 0.6) +
  geom_sf(data = subcounties, fill = NA, color = "grey40",
          linewidth = 0.15, linetype = "dotted") +
  labs(
    title    = "Visceral Leishmaniasis Risk Probability Surface",
    subtitle = paste0("Random Forest — Kenya (Year: ", PRED_YEAR, ")"),
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

ggsave("Map1_VL_Probability_Surface.png", map_prob,
       width = 10, height = 8, dpi = 300)
cat("Saved: Map1_VL_Probability_Surface.png\n")


# ── Map 2: Classified Risk Map ────────────────────────────────────────
map_risk <- ggplot() +
  geom_sf(data = subcounties,
          aes(fill = Risk_Label),
          color = "white", linewidth = 0.2) +
  scale_fill_manual(values = RISK_COLS, name = "Risk Level",
                    na.value = "grey80") +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.7) +
  labs(
    title    = "VL Risk Classification Map — Kenya",
    subtitle = "Four-tier classification from Random Forest probabilities",
    x = "Longitude", y = "Latitude",
    caption  = "Low < 30%  |  Moderate 30–50%  |  High 50–70%  |  Very High ≥ 70%"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

ggsave("Map2_VL_Risk_Classification.png", map_risk,
       width = 10, height = 8, dpi = 300)
cat("Saved: Map2_VL_Risk_Classification.png\n")


# ── Map 3: Risk + Population Density  (NO ggnewscale needed) ─────────
#   Strategy: draw risk polygons, then overlay population raster at
#   reduced opacity using a SEPARATE greyscale fill mapped to alpha.
#   ggplot2 natively supports this via after_stat / geom tricks —
#   the simplest reliable approach is to blend the pop raster as a
#   semi-transparent grey layer on top of the risk colours.

pop_df <- as.data.frame(ken_pop_r, xy = TRUE, na.rm = TRUE)
names(pop_df)[3] <- "Population"
pop_df <- pop_df %>% filter(Population > 100) %>%
  mutate(Pop_norm = pmin(log10(Population + 1) / 5, 1))  # 0-1 normalised

map_pop_overlay <- ggplot() +
  # Layer 1: risk classification polygons
  geom_sf(data = subcounties, aes(fill = Risk_Label),
          color = "white", linewidth = 0.15) +
  scale_fill_manual(values = RISK_COLS, name = "Risk Level",
                    na.value = "grey80") +
  # Layer 2: population density as dark semi-transparent dots
  #   alpha is proportional to population so dense areas darken the map
  geom_raster(data = pop_df,
              aes(x = x, y = y, alpha = Pop_norm),
              fill = "black") +
  scale_alpha_continuous(
    range  = c(0, 0.55),
    name   = "Pop. Density\n(darker = denser)",
    guide  = guide_legend(
      override.aes = list(fill = "black",
                          alpha = c(0.1, 0.25, 0.45, 0.55))
    )
  ) +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.7) +
  labs(
    title    = "VL Risk × Population Density",
    subtitle = "Darkening = higher population; coloured zones = risk tier",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14),
        legend.position = "right")

ggsave("Map3_Risk_x_Population.png", map_pop_overlay,
       width = 11, height = 9, dpi = 300)
cat("Saved: Map3_Risk_x_Population.png\n")


# ── Map 4: Risk + Health Facilities ──────────────────────────────────
map_health <- ggplot() +
  geom_sf(data = subcounties, aes(fill = Risk_Label),
          color = "white", linewidth = 0.15) +
  scale_fill_manual(values = RISK_COLS, name = "Risk Level",
                    na.value = "grey80") +
  # White halo so crosses are visible on any background
  geom_sf(data = health_fac,
          shape = 3, size = 3.5, stroke = 1.8, color = "white") +
  geom_sf(data = health_fac,
          shape = 3, size = 3,   stroke = 1.0, color = "navy") +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.7) +
  labs(
    title    = "VL Risk Map with Health Facility Overlay",
    subtitle = "Navy (+) = health facility; red/orange zones = priority areas",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

ggsave("Map4_Risk_x_HealthFacilities.png", map_health,
       width = 11, height = 9, dpi = 300)
cat("Saved: Map4_Risk_x_HealthFacilities.png\n")


# ── Map 5: Risk + Accessibility (if raster available) ─────────────────
if (!is.null(access_r)) {
  acc_df <- as.data.frame(access_r, xy = TRUE, na.rm = TRUE)
  names(acc_df)[3] <- "Travel_Time"
  acc_hard <- acc_df %>% filter(Travel_Time > 120) %>%
    mutate(alpha_val = pmin((Travel_Time - 120) / 480, 0.45))

  map_access <- ggplot() +
    geom_sf(data = subcounties, aes(fill = Risk_Label),
            color = "white", linewidth = 0.15) +
    scale_fill_manual(values = RISK_COLS, name = "Risk Level",
                      na.value = "grey80") +
    geom_raster(data = acc_hard,
                aes(x = x, y = y, alpha = alpha_val),
                fill = "black") +
    scale_alpha_continuous(range = c(0.05, 0.45),
                           name  = "Travel Time\n> 120 min") +
    geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.7) +
    labs(
      title    = "VL Risk × Geographic Accessibility",
      subtitle = "Darkened = travel time > 120 min to nearest city",
      x = "Longitude", y = "Latitude",
      caption  = "Areas with high VL risk + poor access need outreach strategies"
    ) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 14))

  ggsave("Map5_Risk_x_Accessibility.png", map_access,
         width = 11, height = 9, dpi = 300)
  cat("Saved: Map5_Risk_x_Accessibility.png\n")
}


# ── Map 6: Composite 4-Panel Summary ─────────────────────────────────
strip_theme <- theme(
  plot.title    = element_text(size = 10, face = "bold"),
  plot.subtitle = element_blank(),
  plot.caption  = element_blank(),
  legend.text   = element_text(size = 7),
  legend.title  = element_text(size = 8),
  legend.key.size = unit(0.4, "cm")
)

composite <- (map_prob + strip_theme | map_risk + strip_theme) /
             (map_pop_overlay + strip_theme | map_health + strip_theme) +
  plot_annotation(
    title    = "Visceral Leishmaniasis Spatial Risk Assessment — Kenya (2020–2025)",
    subtitle = "(A) RF Probability Surface  ·  (B) Risk Classes  ·  (C) Population Overlay  ·  (D) Health Facilities",
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 15, hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5, color = "grey40")
    )
  )

ggsave("Map6_Composite_RiskAssessment.png", composite,
       width = 20, height = 16, dpi = 300)
cat("Saved: Map6_Composite_RiskAssessment.png\n")


########################################################################
##  G.  SUMMARY STATISTICS
########################################################################

risk_summary <- subcounties %>%
  st_drop_geometry() %>%
  group_by(NAME_1, Risk_Label) %>%
  summarise(N_SubCounties = n(),
            Mean_VL_Prob  = round(mean(VL_Prob, na.rm = TRUE), 3),
            .groups = "drop") %>%
  arrange(desc(Risk_Label), desc(Mean_VL_Prob))

top10 <- subcounties %>%
  st_drop_geometry() %>%
  arrange(desc(VL_Prob)) %>%
  select(NAME_1, NAME_2, VL_Prob, Risk_Label) %>%
  head(10)

cat("\n====== TOP 10 HIGHEST-RISK SUB-COUNTIES ======\n")
print(top10)

write.csv(risk_summary, "VL_SubCounty_Risk_Summary.csv",    row.names = FALSE)
write.csv(top10,        "VL_Top10_HighRisk_SubCounties.csv", row.names = FALSE)

cat("\n========================================\n")
cat("  ALL OUTPUTS SAVED SUCCESSFULLY\n")
cat("========================================\n")
cat("Rasters   : VL_Probability_Surface.tif\n")
cat("            VL_Risk_Classification.tif\n")
cat("Shapefile : VL_SubCounty_RiskMap.shp\n")
cat("Maps      : Map1_VL_Probability_Surface.png\n")
cat("            Map2_VL_Risk_Classification.png\n")
cat("            Map3_Risk_x_Population.png\n")
cat("            Map4_Risk_x_HealthFacilities.png\n")
cat("            Map5_Risk_x_Accessibility.png\n")
cat("            Map6_Composite_RiskAssessment.png\n")
cat("Tables    : VL_SubCounty_Risk_Summary.csv\n")
cat("            VL_Top10_HighRisk_SubCounties.csv\n")
cat("========================================\n")
