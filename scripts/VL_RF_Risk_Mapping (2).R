##############################################################################
#  VISCERAL LEISHMANIASIS — RANDOM FOREST RISK MAPPING (KENYA)
#  Prerequisites: Run the main modelling script first so that the following
#  objects exist in your R session:
#    model_rf             — trained caret Random Forest model
#    prep_params          — caret preProcess object (z-score scaler)
#    train_scaled         — scaled training data frame (used to get feature names)
#    raster_stack_by_year — named list of SpatRaster stacks (2020–2025)
#    ken_pop_align        — population raster aligned to env template
#    ken_cattle_align     — cattle density raster aligned to env template
#    ken_poverty_clean    — poverty (MPI) data frame
#    ken_border           — Kenya national boundary (sf)
#    subcounties          — sub-county boundaries (sf)
##############################################################################

# ── Pin dplyr verbs so MASS/rpart don't mask them ────────────────────────────
library(dplyr)
select <- dplyr::select
filter <- dplyr::filter

library(terra)
library(sf)
library(ggplot2)
library(tidyterra)
library(RColorBrewer)
library(viridis)
library(patchwork)
library(scales)
library(exactextractr)
library(tidyr)

cat("========================================================\n")
cat("  RANDOM FOREST — SPATIALLY CONTINUOUS RISK MAPPING\n")
cat("========================================================\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# HELPER : flatten_df()
# Converts every column in a data frame to a plain atomic numeric vector.
# This resolves the "matrix-column" problem that occurs when terra's
# as.data.frame() or caret's predict(preProcess) embeds matrix objects
# inside a data frame, causing randomForest to throw a type-mismatch error.
# ─────────────────────────────────────────────────────────────────────────────
flatten_df <- function(df) {
  as.data.frame(lapply(df, function(x) as.vector(as.numeric(x))),
                stringsAsFactors = FALSE)
}


# ─────────────────────────────────────────────────────────────────────────────
# STEP 1 : CONFIGURATION
# ─────────────────────────────────────────────────────────────────────────────

# Edit MAP_YEAR to whichever single year you want to map.
MAP_YEAR <- 2023

# Feature columns — must exactly match names used during ML training
feature_cols <- names(train_scaled)[names(train_scaled) != "Presence"]

cat("Mapping year   :", MAP_YEAR, "\n")
cat("Feature columns:", paste(feature_cols, collapse = ", "), "\n\n")

kenya_vect <- vect(ken_border)


# ─────────────────────────────────────────────────────────────────────────────
# STEP 2 : BUILD PIXEL-LEVEL PREDICTOR RASTER STACK
# ─────────────────────────────────────────────────────────────────────────────

cat("Building predictor raster stack for", MAP_YEAR, "...\n")

env_stack  <- raster_stack_by_year[[as.character(MAP_YEAR)]]
template_r <- env_stack[[1]]

# Socioeconomic layers — resample to env grid
pop_r    <- resample(ken_pop_align,    template_r, method = "bilinear")
cattle_r <- resample(ken_cattle_align, template_r, method = "bilinear")

# MPI raster — rasterise sub-county polygon values
subcounties_mpi <- subcounties %>%
  left_join(ken_poverty_clean %>% dplyr::select(County_Name, MPI_Score),
            by = c("NAME_1" = "County_Name")) %>%
  mutate(MPI_Score = ifelse(is.na(MPI_Score), 0, MPI_Score))

mpi_r <- rasterize(vect(subcounties_mpi), template_r,
                   field = "MPI_Score", fun = "mean")
names(mpi_r) <- "MPI"

# Environmental layers + interaction terms
rain_r <- env_stack[["Rainfall"]]
temp_r <- env_stack[["Temperature"]]
wet_r  <- env_stack[["Wetness"]]
rh_r   <- env_stack[["RH"]]

rain_temp_r <- rain_r * temp_r;  names(rain_temp_r) <- "Rain_Temp_Interact"
wet_humid_r <- wet_r  * rh_r;   names(wet_humid_r)  <- "Wet_Humid_Interact"

# Stack in the exact order used during training
prediction_stack <- c(
  pop_r, cattle_r, mpi_r,
  env_stack[["Brightness"]], env_stack[["Greenness"]],
  rain_r, temp_r, rh_r, wet_r,
  rain_temp_r, wet_humid_r
)
names(prediction_stack) <- c(
  "Population", "Cattle_Density", "MPI",
  "Brightness", "Greenness",
  "Rainfall", "Temperature", "RH", "Wetness",
  "Rain_Temp_Interact", "Wet_Humid_Interact"
)

cat("Stack layers:", paste(names(prediction_stack), collapse = ", "), "\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 3 : RASTER -> DATA FRAME
# ─────────────────────────────────────────────────────────────────────────────

cat("Converting raster to data frame...\n")

pred_df_raw   <- as.data.frame(prediction_stack, xy = TRUE, na.rm = FALSE)
valid_mask    <- complete.cases(pred_df_raw[, feature_cols])
pred_df_valid <- flatten_df(pred_df_raw[valid_mask, feature_cols])

cat("Total pixels:", nrow(pred_df_raw),
    "| Valid pixels:", nrow(pred_df_valid), "\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 4 : Z-SCORE SCALING  (same scaler fitted on training data)
# ─────────────────────────────────────────────────────────────────────────────

cat("Applying z-score scaling...\n")

pred_df_scaled <- flatten_df(as.data.frame(predict(prep_params, pred_df_valid)))

# Safety check — confirm types now match training data
train_types <- sapply(train_scaled[, feature_cols], function(x) class(x)[1])
pred_types  <- sapply(pred_df_scaled,               function(x) class(x)[1])
bad_cols    <- feature_cols[train_types != pred_types]

if (length(bad_cols) > 0) {
  cat("WARNING — still-mismatched columns after flatten:",
      paste(bad_cols, collapse = ", "), "\n")
  cat("Applying deep coercion...\n")
  for (col in bad_cols) {
    pred_df_scaled[[col]] <- as.vector(as.numeric(pred_df_scaled[[col]]))
  }
} else {
  cat("All column types match training data.\n\n")
}


# ─────────────────────────────────────────────────────────────────────────────
# STEP 5 : RANDOM FOREST PROBABILITY PREDICTION
# ─────────────────────────────────────────────────────────────────────────────

cat("Running Random Forest predictions (this may take a minute)...\n")

rf_probs <- predict(model_rf, pred_df_scaled[, feature_cols], type = "prob")[, "Pos"]

cat("Prediction complete.\n")
cat("Risk range: [", round(min(rf_probs), 4), ",", round(max(rf_probs), 4), "]\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 6 : WRITE PROBABILITIES BACK TO RASTER
# ─────────────────────────────────────────────────────────────────────────────

cat("Building risk raster...\n")

risk_raster         <- rast(template_r)
names(risk_raster)  <- "VL_Risk"
values(risk_raster) <- NA_real_

risk_vec             <- rep(NA_real_, nrow(pred_df_raw))
risk_vec[valid_mask] <- rf_probs
values(risk_raster)  <- risk_vec

risk_raster_masked <- mask(risk_raster, kenya_vect)

cat("Risk raster:", nrow(risk_raster_masked), "rows x",
    ncol(risk_raster_masked), "cols\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 7 : SAVE CONTINUOUS RISK GeoTIFF
# ─────────────────────────────────────────────────────────────────────────────

out_tif <- paste0("VL_RF_Risk_Map_", MAP_YEAR, ".tif")
writeRaster(risk_raster_masked, out_tif, overwrite = TRUE)
cat("Saved:", out_tif, "\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 8 : RISK CLASSIFICATION (5 CLASSES)
# ─────────────────────────────────────────────────────────────────────────────

risk_breaks  <- c(0, 0.20, 0.40, 0.60, 0.80, 1.00)
risk_labels  <- c("Very Low", "Low", "Moderate", "High", "Very High")
risk_colours <- c("#2166AC", "#74ADD1", "#FEE08B", "#F46D43", "#A50026")

risk_classified <- classify(
  risk_raster_masked,
  rcl = matrix(
    c(risk_breaks[-length(risk_breaks)],
      risk_breaks[-1],
      seq_along(risk_labels)),
    ncol = 3
  )
)
names(risk_classified) <- "Risk_Class"

out_class_tif <- paste0("VL_RF_Risk_Classified_", MAP_YEAR, ".tif")
writeRaster(risk_classified, out_class_tif, overwrite = TRUE)
cat("Saved:", out_class_tif, "\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 9 : VISUALISATIONS
# ─────────────────────────────────────────────────────────────────────────────

cat("Generating maps...\n")

# 9a. Continuous probability map -----------------------------------------------

risk_df <- as.data.frame(risk_raster_masked, xy = TRUE, na.rm = TRUE)
names(risk_df)[3] <- "VL_Risk"

map_continuous <- ggplot() +
  geom_raster(data = risk_df, aes(x = x, y = y, fill = VL_Risk)) +
  geom_sf(data = ken_border,  fill = NA, color = "black", linewidth = 0.7) +
  geom_sf(data = subcounties, fill = NA, color = "white", linewidth = 0.15,
          alpha = 0.4) +
  scale_fill_gradientn(
    colours = c("#313695", "#4575B4", "#74ADD1", "#FEE090",
                "#F46D43", "#D73027", "#A50026"),
    values  = rescale(c(0, 0.15, 0.30, 0.50, 0.65, 0.80, 1.0)),
    limits  = c(0, 1),
    name    = "P(VL Presence)",
    guide   = guide_colorbar(barwidth = 12, barheight = 0.8,
                             title.position = "top", title.hjust = 0.5)
  ) +
  coord_sf() +
  labs(
    title    = paste("Random Forest VL Risk Map - Kenya", MAP_YEAR),
    subtitle = "Probability of Visceral Leishmaniasis occurrence per pixel",
    caption  = "Model: Random Forest (caret) | Predictors: 11 environmental & socioeconomic covariates"
  ) +
  theme_void(base_size = 13) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.title      = element_text(face = "bold", size = 16, hjust = 0.5,
                                   margin = margin(t = 10, b = 4)),
    plot.subtitle   = element_text(size = 11, hjust = 0.5, color = "gray35",
                                   margin = margin(b = 6)),
    plot.caption    = element_text(size = 8, color = "gray50", hjust = 0.5,
                                   margin = margin(t = 8, b = 8)),
    legend.position = "bottom",
    legend.title    = element_text(size = 10, face = "bold"),
    legend.text     = element_text(size = 9)
  )

out_cont_png <- paste0("VL_RF_Risk_Map_Continuous_", MAP_YEAR, ".png")
ggsave(out_cont_png, map_continuous, width = 10, height = 11, dpi = 300)
cat("Saved:", out_cont_png, "\n")


# 9b. Classified risk map ------------------------------------------------------

class_df <- as.data.frame(risk_classified, xy = TRUE, na.rm = TRUE)
names(class_df)[3] <- "Risk_Class"
class_df$Risk_Label <- factor(risk_labels[class_df$Risk_Class], levels = risk_labels)

map_classified <- ggplot() +
  geom_raster(data = class_df, aes(x = x, y = y, fill = Risk_Label)) +
  geom_sf(data = ken_border,  fill = NA, color = "black",  linewidth = 0.7) +
  geom_sf(data = subcounties, fill = NA, color = "gray60", linewidth = 0.15) +
  scale_fill_manual(
    values = setNames(risk_colours, risk_labels),
    name   = "Risk Level",
    guide  = guide_legend(title.position = "top", title.hjust = 0.5,
                          override.aes = list(size = 5))
  ) +
  coord_sf() +
  labs(
    title    = paste("VL Risk Classification Map - Kenya", MAP_YEAR),
    subtitle = "5-class categorisation of Random Forest predicted risk",
    caption  = "Classes: Very Low (0-0.20), Low (0.20-0.40), Moderate (0.40-0.60),\nHigh (0.60-0.80), Very High (0.80-1.00)"
  ) +
  theme_void(base_size = 13) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.title      = element_text(face = "bold", size = 16, hjust = 0.5,
                                   margin = margin(t = 10, b = 4)),
    plot.subtitle   = element_text(size = 11, hjust = 0.5, color = "gray35",
                                   margin = margin(b = 6)),
    plot.caption    = element_text(size = 8.5, color = "gray50", hjust = 0.5,
                                   margin = margin(t = 8, b = 8)),
    legend.position = "bottom",
    legend.title    = element_text(size = 11, face = "bold"),
    legend.text     = element_text(size = 10)
  )

out_class_png <- paste0("VL_RF_Risk_Map_Classified_", MAP_YEAR, ".png")
ggsave(out_class_png, map_classified, width = 10, height = 11, dpi = 300)
cat("Saved:", out_class_png, "\n")


# 9c. Risk area summary bar chart ----------------------------------------------

area_summary <- class_df %>%
  count(Risk_Label) %>%
  mutate(
    Pct        = n / sum(n) * 100,
    Km2        = n * (res(risk_raster_masked)[1] * 111)^2,
    Risk_Label = factor(Risk_Label, levels = risk_labels)
  )

cat("\n--- Risk Area Summary ---\n")
print(area_summary %>% mutate(across(c(Pct, Km2), round, 2)))

bar_chart <- ggplot(area_summary,
                    aes(x = Risk_Label, y = Pct, fill = Risk_Label)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(label = paste0(round(Pct, 1), "%")),
            vjust = -0.5, fontface = "bold", size = 4) +
  scale_fill_manual(values = setNames(risk_colours, risk_labels), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = paste("Proportion of Kenya Land Area by VL Risk Class -", MAP_YEAR),
    subtitle = "Based on Random Forest predicted risk probability",
    x        = "Risk Class",
    y        = "% of Kenya Land Area"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title         = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle      = element_text(size = 11, color = "gray40", hjust = 0.5),
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_text(face = "bold", size = 11)
  )

out_bar_png <- paste0("VL_RF_Risk_AreaSummary_", MAP_YEAR, ".png")
ggsave(out_bar_png, bar_chart, width = 9, height = 6, dpi = 300)
cat("Saved:", out_bar_png, "\n")


# 9d. Side-by-side composite ---------------------------------------------------

composite <- map_continuous + map_classified +
  plot_annotation(
    title   = paste("VL Random Forest Risk Mapping - Kenya", MAP_YEAR),
    caption = "Left: continuous probability  |  Right: 5-class categorical risk",
    theme   = theme(
      plot.title   = element_text(face = "bold", size = 18, hjust = 0.5),
      plot.caption = element_text(size = 10, color = "gray50", hjust = 0.5)
    )
  )

out_comp_png <- paste0("VL_RF_Risk_Composite_", MAP_YEAR, ".png")
ggsave(out_comp_png, composite, width = 20, height = 12, dpi = 300)
cat("Saved:", out_comp_png, "\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 10 : COUNTY-LEVEL RISK AGGREGATION
# ─────────────────────────────────────────────────────────────────────────────

cat("Aggregating risk by county...\n")

ken_counties <- subcounties %>%
  group_by(NAME_1) %>%
  summarise(geometry = st_union(geometry), .groups = "drop")

county_risk <- ken_counties %>%
  mutate(
    Mean_Risk = exact_extract(risk_raster_masked, ., "mean"),
    Max_Risk  = exact_extract(risk_raster_masked, ., "max"),
    Pct_High  = exact_extract(risk_raster_masked, .,
                              function(val, cov) mean(val >= 0.60, na.rm = TRUE) * 100)
  ) %>%
  arrange(desc(Mean_Risk))

cat("\n--- Top 15 Highest-Risk Counties ---\n")
print(county_risk %>%
        st_drop_geometry() %>%
        mutate(across(where(is.numeric), round, 4)) %>%
        head(15))

write.csv(
  st_drop_geometry(county_risk) %>% mutate(across(where(is.numeric), round, 4)),
  paste0("VL_RF_County_Risk_Summary_", MAP_YEAR, ".csv"),
  row.names = FALSE
)
cat("Saved: VL_RF_County_Risk_Summary_", MAP_YEAR, ".csv\n\n", sep = "")

# County choropleth
county_risk_map <- ggplot(county_risk) +
  geom_sf(aes(fill = Mean_Risk), color = "white", linewidth = 0.3) +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.7) +
  scale_fill_gradientn(
    colours = c("#2166AC", "#74ADD1", "#FEE090", "#F46D43", "#A50026"),
    limits  = c(0, 1),
    name    = "Mean P(VL)",
    guide   = guide_colorbar(barwidth = 10, barheight = 0.8,
                             title.position = "top", title.hjust = 0.5)
  ) +
  coord_sf() +
  labs(
    title    = paste("County-Level Mean VL Risk -", MAP_YEAR),
    subtitle = "Aggregated from pixel-level Random Forest probabilities",
    caption  = "Source: RF model trained on presence/pseudo-absence data (2020-2025)"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.title      = element_text(face = "bold", size = 15, hjust = 0.5,
                                   margin = margin(t = 10, b = 4)),
    plot.subtitle   = element_text(hjust = 0.5, color = "gray35", size = 10,
                                   margin = margin(b = 6)),
    plot.caption    = element_text(size = 8, color = "gray50", hjust = 0.5),
    legend.position = "bottom"
  )

out_county_png <- paste0("VL_RF_County_Risk_Map_", MAP_YEAR, ".png")
ggsave(out_county_png, county_risk_map, width = 10, height = 11, dpi = 300)
cat("Saved:", out_county_png, "\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 11 : MULTI-YEAR RISK TREND (2020-2025)
# ─────────────────────────────────────────────────────────────────────────────

cat("Building multi-year risk stack (2020-2025)...\n")

yearly_risk_list <- list()

for (yr in 2020:2025) {
  cat("  Processing year:", yr, "...\n")

  env_yr  <- raster_stack_by_year[[as.character(yr)]]
  rain_yr <- env_yr[["Rainfall"]];  temp_yr <- env_yr[["Temperature"]]
  wet_yr  <- env_yr[["Wetness"]];   rh_yr   <- env_yr[["RH"]]

  rt_yr <- rain_yr * temp_yr;  names(rt_yr) <- "Rain_Temp_Interact"
  wh_yr <- wet_yr  * rh_yr;   names(wh_yr)  <- "Wet_Humid_Interact"

  stack_yr <- c(
    resample(ken_pop_align,    env_yr[[1]], method = "bilinear"),
    resample(ken_cattle_align, env_yr[[1]], method = "bilinear"),
    rasterize(vect(subcounties_mpi), env_yr[[1]],
              field = "MPI_Score", fun = "mean"),
    env_yr[["Brightness"]], env_yr[["Greenness"]],
    rain_yr, temp_yr, rh_yr, wet_yr, rt_yr, wh_yr
  )
  names(stack_yr) <- c(
    "Population", "Cattle_Density", "MPI",
    "Brightness", "Greenness",
    "Rainfall", "Temperature", "RH", "Wetness",
    "Rain_Temp_Interact", "Wet_Humid_Interact"
  )

  df_raw      <- as.data.frame(stack_yr, xy = TRUE, na.rm = FALSE)
  valid_px    <- complete.cases(df_raw[, feature_cols])

  # flatten_df removes matrix-columns and coerces to plain numeric vectors
  df_valid_yr <- flatten_df(df_raw[valid_px, feature_cols])
  df_sc       <- flatten_df(as.data.frame(predict(prep_params, df_valid_yr)))

  probs <- predict(model_rf, df_sc[, feature_cols], type = "prob")[, "Pos"]

  r_yr         <- rast(env_yr[[1]]);  names(r_yr) <- as.character(yr)
  values(r_yr) <- NA_real_
  v            <- rep(NA_real_, nrow(df_raw))
  v[valid_px]  <- probs
  values(r_yr) <- v

  yearly_risk_list[[as.character(yr)]] <- mask(r_yr, kenya_vect)
}

multi_year_stack <- rast(yearly_risk_list)
names(multi_year_stack) <- as.character(2020:2025)

writeRaster(multi_year_stack, "VL_RF_Risk_MultiYear_2020_2025.tif", overwrite = TRUE)
cat("Saved: VL_RF_Risk_MultiYear_2020_2025.tif\n\n")

# Faceted multi-year plot
multi_df <- as.data.frame(multi_year_stack, xy = TRUE, na.rm = TRUE) %>%
  pivot_longer(cols      = as.character(2020:2025),
               names_to  = "Year",
               values_to = "Risk")

multi_map <- ggplot() +
  geom_raster(data = multi_df, aes(x = x, y = y, fill = Risk)) +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.5,
          inherit.aes = FALSE) +
  facet_wrap(~ Year, ncol = 3) +
  scale_fill_gradientn(
    colours = c("#2166AC", "#74ADD1", "#FEE090", "#F46D43", "#A50026"),
    limits  = c(0, 1),
    name    = "P(VL)",
    guide   = guide_colorbar(barwidth = 8, barheight = 0.6,
                             title.position = "top", title.hjust = 0.5)
  ) +
  labs(
    title    = "Temporal Evolution of VL Risk in Kenya (2020-2025)",
    subtitle = "Annual Random Forest risk probability surfaces",
    caption  = "Colour: probability of VL occurrence [0 = lowest, 1 = highest]"
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.title      = element_text(face = "bold", size = 16, hjust = 0.5,
                                   margin = margin(t = 10, b = 4)),
    plot.subtitle   = element_text(size = 11, hjust = 0.5, color = "gray35"),
    plot.caption    = element_text(size = 8.5, color = "gray50", hjust = 0.5),
    strip.text      = element_text(face = "bold", size = 11,
                                   margin = margin(b = 4)),
    legend.position = "bottom"
  )

ggsave("VL_RF_MultiYear_Risk_Facets.png",
       multi_map, width = 15, height = 11, dpi = 300)
cat("Saved: VL_RF_MultiYear_Risk_Facets.png\n\n")


# ─────────────────────────────────────────────────────────────────────────────
# DONE
# ─────────────────────────────────────────────────────────────────────────────

cat("========================================================\n")
cat("  ALL OUTPUTS SAVED\n")
cat("========================================================\n")
cat(" GeoTIFFs\n")
cat("   VL_RF_Risk_Map_",            MAP_YEAR, ".tif\n",  sep = "")
cat("   VL_RF_Risk_Classified_",     MAP_YEAR, ".tif\n",  sep = "")
cat("   VL_RF_Risk_MultiYear_2020_2025.tif\n\n")
cat(" PNG Maps\n")
cat("   VL_RF_Risk_Map_Continuous_", MAP_YEAR, ".png\n",  sep = "")
cat("   VL_RF_Risk_Map_Classified_", MAP_YEAR, ".png\n",  sep = "")
cat("   VL_RF_Risk_Composite_",      MAP_YEAR, ".png\n",  sep = "")
cat("   VL_RF_Risk_AreaSummary_",    MAP_YEAR, ".png\n",  sep = "")
cat("   VL_RF_County_Risk_Map_",     MAP_YEAR, ".png\n",  sep = "")
cat("   VL_RF_MultiYear_Risk_Facets.png\n\n")
cat(" CSV Report\n")
cat("   VL_RF_County_Risk_Summary_", MAP_YEAR, ".csv\n\n", sep = "")
cat("Done.\n")
# ============================================================
# CREATE model_data_full1 — model_data_full + INTERACTION TERMS
# ============================================================

model_data_full1 <- model_data_full %>%
  mutate(
    # 1. Aridity Index: Temperature / (Rainfall + 1)
    #    (+1 avoids division by zero when Rainfall = 0)
    Aridity_Index = Temperature / (Rainfall + 1),
    
    # 2. Host Exposure: Cattle Density × Greenness
    Host_Exposure = Cattle_Density * Greenness,
    
    # 3. Poverty Vulnerability: MPI × log(Population + 1)
    Poverty_Vulnerability = MPI * log1p(Population),
    
    # 4. Wet Humid Interaction: Wetness × RH
    Wet_Humid_Interact = Wetness * RH
  )

# ── VERIFY ───────────────────────────────────────────────────
cat("=== model_data_full1 CREATED ===\n")
cat("Rows    :", nrow(model_data_full1), "\n")
cat("Columns :", ncol(model_data_full1), "\n")

cat("\nNew interaction columns — value ranges:\n")
new_cols <- c("Aridity_Index", "Host_Exposure",
              "Poverty_Vulnerability", "Wet_Humid_Interact")

for (col in new_cols) {
  x <- model_data_full1[[col]]
  cat(sprintf("  %-25s  min=%12.4f  max=%12.4f  NA=%d  Inf=%d\n",
              col,
              min(x,  na.rm = TRUE),
              max(x,  na.rm = TRUE),
              sum(is.na(x)),
              sum(is.infinite(x))))
}

cat("\nClass balance check:\n")
print(table(model_data_full1$Presence))
# ============================================================
# COMBINED PRE-MAPPING VALIDATION + VIF + CORRPLOT
# ============================================================

library(corrplot)
library(car)
library(ggplot2)
library(dplyr)

# ── STEP 1: DEFINE FINAL VARIABLES ───────────────────────────
final_vars <- c(
  "Aridity_Index", "Host_Exposure", "Poverty_Vulnerability",
  "Wet_Humid_Interact", "MPI", "Greenness",
  "Population", "Temperature", "Cattle_Density"
)

# ── STEP 2: PRE-MAPPING VALIDATION ───────────────────────────
cat("============================================================\n")
cat("PRE-MAPPING VALIDATION\n")
cat("============================================================\n")

# CHECK 1: Variable presence
cat("\n=== VARIABLE CHECK ===\n")
missing <- final_vars[!final_vars %in% names(model_data_full1)]
if(length(missing) == 0){
  cat("✓ All 9 covariates present\n")
} else {
  cat("✗ Missing:", paste(missing, collapse = ", "), "\n")
  final_vars <- final_vars[final_vars %in% names(model_data_full1)]
  cat("Proceeding with available vars:", paste(final_vars, collapse=", "), "\n")
}

# CHECK 2: NA count
cat("\n=== NA CHECK ===\n")
na_counts <- colSums(is.na(model_data_full1[, final_vars]))
print(na_counts)
if(any(na_counts > 0)){
  cat("⚠ NAs detected — will use complete cases for correlation\n")
} else {
  cat("✓ Zero NAs across all covariates\n")
}

# CHECK 3: Class balance
cat("\n=== CLASS BALANCE ===\n")
print(table(model_data_full1$Presence))
ratio <- table(model_data_full1$Presence)
cat("Ratio (absence:presence):",
    round(ratio[1]/ratio[2], 2), ": 1\n")

# CHECK 4: Coordinate validity
cat("\n=== COORDINATE CHECK ===\n")
cat("Longitude range:", range(model_data_full1$Longitude, na.rm=TRUE), "\n")
cat("Latitude range :", range(model_data_full1$Latitude,  na.rm=TRUE), "\n")

lon_ok <- all(range(model_data_full1$Longitude, na.rm=TRUE) >= 33 &
                range(model_data_full1$Longitude, na.rm=TRUE) <= 42)
lat_ok <- all(range(model_data_full1$Latitude,  na.rm=TRUE) >= -5 &
                range(model_data_full1$Latitude,  na.rm=TRUE) <= 6)

cat("Coordinates within Kenya bounds:",
    if(lon_ok & lat_ok) "✓ YES" else "✗ CHECK NEEDED", "\n")


# ── STEP 3: CORRELATION MATRIX ───────────────────────────────
cat("\n============================================================\n")
cat("CORRELATION ANALYSIS\n")
cat("============================================================\n")

cor_data <- model_data_full1 %>%
  dplyr::select(all_of(final_vars)) %>%
  filter(complete.cases(.))

cat("Rows used for correlation:", nrow(cor_data), "\n")

cor_matrix <- cor(cor_data, use = "complete.obs", method = "pearson")

# ── STEP 4: CORRPLOT ─────────────────────────────────────────
corrplot(
  cor_matrix,
  method      = "color",
  type        = "upper",
  tl.cex      = 0.85,
  tl.col      = "black",
  addCoef.col = "black",
  number.cex  = 0.70,
  col         = colorRampPalette(c("#B2182B","white","#01665E"))(200),
  title       = "Correlation Matrix — Final Clean Covariates (VL Kenya)",
  mar         = c(0, 0, 2, 0)
)

# ── STEP 5: FLAG HIGH COLLINEARITY ───────────────────────────
cat("\n=== COLLINEARITY SCREEN (|r| > 0.7) ===\n")
high_cor <- which(
  abs(cor_matrix) > 0.7 & cor_matrix != 1,
  arr.ind = TRUE
)

if(nrow(high_cor) > 0){
  seen <- c()
  for(i in 1:nrow(high_cor)){
    r    <- rownames(cor_matrix)[high_cor[i,1]]
    co   <- colnames(cor_matrix)[high_cor[i,2]]
    pair <- paste(sort(c(r, co)), collapse = " <-> ")
    if(!pair %in% seen){
      val <- round(cor_matrix[high_cor[i,1], high_cor[i,2]], 3)
      cat(sprintf("  ⚠  %s  :  r = %.3f\n", pair, val))
      seen <- c(seen, pair)
    }
  }
} else {
  cat("  ✓ All pairs |r| < 0.7 — No collinearity issues\n")
}


# ── STEP 6: VIF TEST ─────────────────────────────────────────
cat("\n============================================================\n")
cat("VIF ANALYSIS\n")
cat("============================================================\n")

vif_formula <- as.formula(
  paste("Presence ~", paste(final_vars, collapse = " + "))
)

vif_model <- lm(vif_formula, data = model_data_full1)
vif_vals  <- vif(vif_model)

# ── STEP 7: VIF DATAFRAME ────────────────────────────────────
vif_df <- data.frame(
  Variable = names(vif_vals),
  VIF      = as.numeric(vif_vals)
) %>%
  arrange(desc(VIF)) %>%
  mutate(
    Risk = case_when(
      VIF >= 10 ~ "High (Drop)",
      VIF >= 5  ~ "Moderate (Review)",
      TRUE      ~ "Acceptable"
    ),
    Risk = factor(Risk, levels = c(
      "High (Drop)", "Moderate (Review)", "Acceptable"
    ))
  )

cat("\n=== VIF RESULTS ===\n")
print(vif_df)

n_high     <- sum(vif_df$Risk == "High (Drop)")
n_moderate <- sum(vif_df$Risk == "Moderate (Review)")
n_ok       <- sum(vif_df$Risk == "Acceptable")

cat(sprintf(
  "\nSummary: %d Acceptable | %d Moderate | %d High\n",
  n_ok, n_moderate, n_high
))

if(n_high > 0){
  cat("⚠ DROP these variables before modelling:\n")
  print(vif_df %>% filter(Risk == "High (Drop)") %>%
          dplyr::select(Variable, VIF))
} else if(n_moderate > 0){
  cat("⚠ REVIEW these variables (VIF 5-10):\n")
  print(vif_df %>% filter(Risk == "Moderate (Review)") %>%
          dplyr::select(Variable, VIF))
} else {
  cat("✓ All VIF values acceptable — proceed to modelling\n")
}


# ── STEP 8: VIF VISUALIZATION ────────────────────────────────
p_vif <- ggplot(vif_df,
                aes(x = reorder(Variable, VIF),
                    y = VIF, fill = Risk)) +
  
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  
  geom_hline(yintercept = 5,  linetype = "dashed",
             color = "orange", linewidth = 0.9) +
  geom_hline(yintercept = 10, linetype = "dashed",
             color = "red",    linewidth = 0.9) +
  
  geom_text(
    aes(label = round(VIF, 2)),
    hjust    = -0.2,
    size     = 3.8,
    fontface = "bold",
    color    = "black"
  ) +
  
  annotate("text", x = 0.7, y = 5.4,
           label    = "VIF = 5 (Moderate threshold)",
           color    = "darkorange",
           size     = 3.2, hjust = 0,
           fontface = "italic") +
  annotate("text", x = 0.7, y = 10.5,
           label    = "VIF = 10 (High threshold)",
           color    = "red",
           size     = 3.2, hjust = 0,
           fontface = "italic") +
  
  scale_fill_manual(
    values = c(
      "High (Drop)"       = "#B2182B",
      "Moderate (Review)" = "#F4A582",
      "Acceptable"        = "#01665E"
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.20))
  ) +
  
  coord_flip(clip = "off") +
  
  labs(
    title    = "Variance Inflation Factor (VIF) — VL Kenya Final Covariates",
    subtitle = paste0(
      "9 covariates | Interaction terms replace raw components | ",
      sprintf("%d Acceptable | %d Moderate | %d High",
              n_ok, n_moderate, n_high)
    ),
    x       = "Covariate",
    y       = "VIF Score",
    fill    = "Collinearity Risk",
    caption = paste0(
      "Dropped from raw: RH, Rainfall, Wetness, Brightness ",
      "(absorbed into interaction terms)\n",
      "Threshold: VIF > 5 = Moderate concern | VIF > 10 = High collinearity"
    )
  ) +
  
  theme_minimal(base_size = 13) +
  theme(
    plot.title         = element_text(face="bold", size=14, hjust=0.5),
    plot.subtitle      = element_text(size=10, color="gray30", hjust=0.5),
    plot.caption       = element_text(size=8,  color="gray50", hjust=0),
    axis.text.y        = element_text(size=11, face="bold"),
    axis.text.x        = element_text(size=10),
    legend.position    = "bottom",
    legend.title       = element_text(face="bold"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank()
  )

print(p_vif)


# ── STEP 9: SAVE BOTH OUTPUTS ─────────────────────────────────
ggsave(
  "VL_Kenya_VIF_Plot.png",
  p_vif,
  width  = 12,
  height = 7,
  dpi    = 300,
  bg     = "white"
)
cat("\n✓ Saved: VL_Kenya_VIF_Plot.png\n")

# ── STEP 10: FINAL READINESS SUMMARY ────────────────────────
cat("\n============================================================\n")
cat("MODELLING READINESS SUMMARY\n")
cat("============================================================\n")
cat(sprintf("✓ Variables     : %d / 9 present\n", length(final_vars)))
cat(sprintf("✓ Complete rows : %d\n",
            sum(complete.cases(model_data_full1[, final_vars]))))
cat(sprintf("✓ Presence pts  : %d\n",
            sum(model_data_full1$Presence %in% c(1,"Present"))))
cat(sprintf("✓ Absence pts   : %d\n",
            sum(model_data_full1$Presence %in% c(0,"Absent"))))
cat(sprintf("✓ High VIF vars : %d\n", n_high))
cat(sprintf("✓ |r| > 0.7 pairs: %d\n",
            if(exists("seen")) length(seen) else 0))
cat("\nStatus:",
    if(n_high == 0) "✓ CLEARED FOR MODELLING" else
      "✗ RESOLVE HIGH VIF BEFORE MODELLING", "\n")
cat("============================================================\n")

