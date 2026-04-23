# ============================================================
# VL KENYA — CORRECTED RISK MAPPING
# Anchors GBM predictions to actual case distribution
# Run this AFTER your existing script has built:
#   model_data_full1, raster_stack_by_year, ken_pop_align,
#   ken_cattle_align, ken_poverty_clean, subcounties,
#   ken_border, prep_params, model_gbm, r_mpi
# ============================================================

library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(exactextractr)
library(classInt)
library(scales)
library(patchwork)
library(viridis)
library(tidyterra)


# ============================================================
# FIX 1: BIAS-CORRECTED PSEUDO-ABSENCE RESAMPLING
# Sample absences proportional to case DENSITY per county,
# not just uniform random — so model learns FROM case geography
# ============================================================

set.seed(42)

# Count real cases per county
cases_per_county <- model_data_full1 %>%
  filter(Presence == 1) %>%
  count(NAME_1, name = "n_cases")

# Total presences
n_pres <- sum(model_data_full1$Presence == 1)

# ---- Generate bias-informed pseudo-absences ----
# Weight: counties with ZERO cases get highest absence weight
# Counties with many cases already represented by presences
county_sf <- subcounties %>%
  st_make_valid() %>%
  st_transform(4326) %>%
  left_join(cases_per_county, by = "NAME_1") %>%
  mutate(
    n_cases     = replace_na(n_cases, 0),
    # Inverse-weight: more absences where fewer cases
    abs_weight  = 1 / (n_cases + 1),
    # How many absences to place in each county (2:1 ratio total)
    n_abs       = round(abs_weight / sum(abs_weight) * n_pres * 2)
  )

# Sample county by county
absence_list <- list()
for (i in seq_len(nrow(county_sf))) {
  n <- county_sf$n_abs[i]
  if (n < 1) next
  pts <- tryCatch(
    st_sample(county_sf[i, ], size = n, type = "random"),
    error = function(e) NULL
  )
  if (is.null(pts) || length(pts) == 0) next
  df <- data.frame(
    geometry  = pts,
    NAME_1    = county_sf$NAME_1[i],
    NAME_2    = county_sf$NAME_2[i],
    Presence  = 0L,
    ID        = paste0("BC_PA_", i, "_", seq_along(pts))
  )
  absence_list[[i]] <- st_sf(df, crs = 4326)
}

bc_absences_sf <- do.call(rbind, absence_list)
coords_bc      <- st_coordinates(bc_absences_sf)
bc_absences_sf$Longitude <- coords_bc[, 1]
bc_absences_sf$Latitude  <- coords_bc[, 2]

# Random year/month for extraction loop
bc_absences_sf$`Diagnosis Year`  <- sample(2020:2025,
                                           nrow(bc_absences_sf), TRUE)
bc_absences_sf$`Diagnosis Month` <- sample(1:12,
                                           nrow(bc_absences_sf), TRUE)

cat("Bias-corrected pseudo-absences generated:", nrow(bc_absences_sf), "\n")
cat("County distribution:\n")
print(table(bc_absences_sf$NAME_1))


# ---- Extract covariates for new absences ----
bc_vect   <- vect(bc_absences_sf)
bc_list   <- list()

for (yr in 2020:2025) {
  pts <- bc_vect[bc_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts) == 0) next

  env_v   <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts)[, -1]
  pop_v   <- terra::extract(ken_pop_align,    pts)[, -1]
  cat_v   <- terra::extract(ken_cattle_align, pts)[, -1]

  df <- cbind(as.data.frame(pts), env_v)
  df$Population    <- pop_v
  df$Cattle_Density <- cat_v
  bc_list[[as.character(yr)]] <- df
}

bc_cov <- bind_rows(bc_list)

# MPI join
bc_cov <- bc_cov %>%
  left_join(
    ken_poverty_clean %>% dplyr::select(County_Name, MPI_Score),
    by = c("NAME_1" = "County_Name")
  ) %>%
  dplyr::rename(MPI = MPI_Score)

# Impute remaining NAs
numeric_cols <- c("Population","Cattle_Density","MPI",
                  "Brightness","Greenness","Rainfall",
                  "RH","Temperature","Wetness")
for (col in numeric_cols) {
  if (col %in% names(bc_cov)) {
    bc_cov[[col]][is.na(bc_cov[[col]])] <-
      median(bc_cov[[col]], na.rm = TRUE)
  }
}

bc_cov$COUNTRY <- "Kenya"

cat("Covariates extracted for bias-corrected absences.\n")
cat("NAs remaining:\n")
print(colSums(is.na(bc_cov[, intersect(numeric_cols, names(bc_cov))])))


# ============================================================
# FIX 2: REBUILD model_data_full1 WITH CORRECTED ABSENCES
# ============================================================

presence_only <- model_data_full1 %>% filter(Presence == 1)

# Add interaction terms to new absences
bc_cov_interactions <- st_drop_geometry(bc_cov) %>%
  mutate(
    Aridity_Index         = Temperature / (Rainfall + 1),
    Host_Exposure         = Cattle_Density * Greenness,
    Poverty_Vulnerability = MPI * log1p(Population),
    Wet_Humid_Interact    = Wetness * RH,
    Presence              = 0L
  )

# Align columns
# Align columns
common_cols <- intersect(names(presence_only), names(bc_cov_interactions))
presence_sub <- presence_only %>% dplyr::select(dplyr::all_of(common_cols))
absence_sub  <- bc_cov_interactions %>% dplyr::select(dplyr::all_of(common_cols))
model_data_corrected <- bind_rows(presence_sub, absence_sub) %>%
  filter(!is.na(Longitude), !is.na(Latitude),
         !is.na(Presence))

cat("\nCorrected dataset class balance:\n")
print(table(model_data_corrected$Presence))


# ============================================================
# FIX 3: RETRAIN GBM ON CORRECTED DATA
# ============================================================

library(caret)
library(gbm)

ml_features <- c("Presence","Aridity_Index","Host_Exposure",
                 "Poverty_Vulnerability","Wet_Humid_Interact",
                 "MPI","Greenness","Population",
                 "Temperature","Cattle_Density")

ml_data_cor <- model_data_corrected %>%
  select(all_of(ml_features)) %>%
  filter(complete.cases(.)) %>%
  mutate(Presence = factor(
    ifelse(Presence == 1, "Pos", "Neg"),
    levels = c("Pos","Neg")
  ))

set.seed(42)
train_idx   <- createDataPartition(ml_data_cor$Presence,
                                   p = 0.70, list = FALSE)
train_cor   <- ml_data_cor[ train_idx, ]
test_cor    <- ml_data_cor[-train_idx, ]

prep_cor    <- preProcess(train_cor %>% select(-Presence),
                          method = c("center","scale"))
train_sc    <- predict(prep_cor, train_cor)
test_sc     <- predict(prep_cor, test_cor)

ctrl_cor <- trainControl(
  method          = "cv",
  number          = 5,
  classProbs      = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  sampling        = "smote"        # SMOTE better than down for spatial
)

# SMOTE requires DMwR2 — fall back to "down" if not installed
if (!requireNamespace("themis", quietly = TRUE)) {
  cat("themis not found — using downsampling instead of SMOTE\n")
  ctrl_cor$sampling <- "down"
}

gbm_grid_cor <- expand.grid(
  n.trees           = c(200, 300, 400),
  interaction.depth = c(3, 4, 5),
  shrinkage         = c(0.01, 0.05),
  n.minobsinnode    = c(10, 20)
)

set.seed(42)
model_gbm_corrected <- train(
  Presence ~ .,
  data      = train_sc,
  method    = "gbm",
  metric    = "ROC",
  tuneGrid  = gbm_grid_cor,
  trControl = ctrl_cor,
  verbose   = FALSE
)

cat("\nCorrected GBM best tune:\n")
print(model_gbm_corrected$bestTune)

# Quick AUC check
library(pROC)
pred_prob_cor <- predict(model_gbm_corrected,
                         test_sc, type = "prob")[, "Pos"]
roc_cor       <- roc(test_sc$Presence, pred_prob_cor,
                     levels = c("Neg","Pos"), direction = "<")
cat("Corrected GBM AUC on test set:", round(auc(roc_cor), 4), "\n")


# ============================================================
# FIX 4: ANCHORED RISK MAP — BLEND GBM PROBABILITY WITH
#         OBSERVED CASE DENSITY (EMPIRICAL BAYESIAN APPROACH)
# ============================================================

# Step 4a: Build GBM probability raster (same method as before,
#          but now using the corrected model and scaler)

pred_stack_env  <- raster_stack_by_year[["2025"]]
pred_pop        <- resample(ken_pop,    pred_stack_env, method = "bilinear")
pred_cattle     <- resample(ken_cattle, pred_stack_env, method = "bilinear")
names(pred_pop)    <- "Population"
names(pred_cattle) <- "Cattle_Density"

pred_stack_raw <- c(pred_stack_env, pred_pop, pred_cattle)

r_temp  <- pred_stack_raw[["Temperature"]]
r_rain  <- pred_stack_raw[["Rainfall"]]
r_cat   <- pred_stack_raw[["Cattle_Density"]]
r_green <- pred_stack_raw[["Greenness"]]
r_wet   <- pred_stack_raw[["Wetness"]]
r_rh    <- pred_stack_raw[["RH"]]
r_pop   <- pred_stack_raw[["Population"]]

r_aridity <- r_temp / (r_rain + 1);      names(r_aridity) <- "Aridity_Index"
r_host    <- r_cat  * r_green;            names(r_host)    <- "Host_Exposure"
r_poverty <- r_mpi  * log1p(r_pop);      names(r_poverty) <- "Poverty_Vulnerability"
r_wet_rh  <- r_wet  * r_rh;              names(r_wet_rh)  <- "Wet_Humid_Interact"

pred_stack_final <- c(r_aridity, r_host, r_poverty, r_wet_rh,
                      r_mpi, pred_stack_raw[["Greenness"]],
                      r_pop, r_temp, r_cat)
names(pred_stack_final) <- c(
  "Aridity_Index","Host_Exposure","Poverty_Vulnerability",
  "Wet_Humid_Interact","MPI","Greenness",
  "Population","Temperature","Cattle_Density"
)

pred_df_raw   <- as.data.frame(pred_stack_final, xy = TRUE, na.rm = FALSE)
coord_cols    <- pred_df_raw[, c("x","y")]
feat_cols     <- pred_df_raw[, names(pred_stack_final)]

# Use corrected scaler
feat_scaled_cor   <- predict(prep_cor, feat_cols)
complete_mask_cor <- complete.cases(feat_scaled_cor)

prob_vec_cor <- rep(NA_real_, nrow(feat_scaled_cor))
prob_vec_cor[complete_mask_cor] <- predict(
  model_gbm_corrected,
  newdata = feat_scaled_cor[complete_mask_cor, ],
  type    = "prob"
)[, "Pos"]

# Build raster
prob_rast_cor          <- rast(pred_stack_final, nlyrs = 1)
values(prob_rast_cor)  <- NA
cell_ids_cor           <- cellFromXY(prob_rast_cor, as.matrix(coord_cols))
prob_rast_cor[cell_ids_cor] <- prob_vec_cor
names(prob_rast_cor)   <- "VL_Prob_GBM"

prob_rast_cor <- crop(prob_rast_cor, vect(ken_border)) %>%
  mask(vect(ken_border))

cat("GBM probability raster (corrected model) built.\n")


# Step 4b: Build OBSERVED INCIDENCE raster from actual cases
# This ensures the map reflects true burden, not just env suitability

cases_county <- model_data_full1 %>%
  filter(Presence == 1) %>%
  count(NAME_1, name = "total_cases")

# Get population per county from exact_extract
county_sf_4326 <- subcounties %>%
  st_make_valid() %>%
  st_transform(4326) %>%
  group_by(NAME_1) %>%
  summarise(geometry = st_union(geometry), .groups = "drop")

pop_reproj <- resample(ken_pop, prob_rast_cor, method = "bilinear")
county_pop <- exact_extract(pop_reproj, county_sf_4326, fun = "sum")

county_sf_4326$total_pop   <- county_pop
county_sf_4326$total_cases <- cases_county$total_cases[
  match(county_sf_4326$NAME_1, cases_county$NAME_1)
]
county_sf_4326$total_cases <- replace_na(county_sf_4326$total_cases, 0)

county_sf_4326$incidence_per_100k <-
  (county_sf_4326$total_cases / (county_sf_4326$total_pop + 1)) * 100000

# Rasterise incidence to same grid as GBM raster
r_incidence <- rasterize(
  vect(county_sf_4326),
  prob_rast_cor,
  field = "incidence_per_100k"
)
names(r_incidence) <- "Incidence_per_100k"


# Step 4c: ANCHORED COMPOSITE SCORE
# Normalise both layers 0–1 then blend: 60% GBM + 40% incidence
# This anchors prediction to real burden while retaining spatial detail

normalize_rast <- function(r) {
  mn <- global(r, "min",  na.rm = TRUE)[[1]]
  mx <- global(r, "max",  na.rm = TRUE)[[1]]
  (r - mn) / (mx - mn + 1e-9)
}

prob_norm      <- normalize_rast(prob_rast_cor)
incidence_norm <- normalize_rast(r_incidence)

# Align incidence to GBM raster (in case of tiny extent difference)
incidence_norm_align <- resample(incidence_norm, prob_norm,
                                 method = "bilinear")

# Composite: weight GBM prediction (spatial detail) +
#            incidence (ground truth anchor)
composite_rast <- 0.60 * prob_norm + 0.40 * incidence_norm_align
names(composite_rast) <- "VL_Composite_Risk"

composite_rast <- crop(composite_rast, vect(ken_border)) %>%
  mask(vect(ken_border))

cat("Composite anchored risk raster built.\n")
print(composite_rast)


# ============================================================
# FIX 5: JENKS CLASSIFICATION ON COMPOSITE SCORE
# ============================================================

comp_vals   <- values(composite_rast, na.rm = TRUE)
jenks_comp  <- classIntervals(comp_vals, n = 4, style = "jenks")$brks
jenks_comp  <- unique(round(jenks_comp, 6))

risk_rast_comp <- classify(
  composite_rast,
  rcl = matrix(
    c(jenks_comp[1], jenks_comp[2], 1,
      jenks_comp[2], jenks_comp[3], 2,
      jenks_comp[3], jenks_comp[4], 3,
      jenks_comp[4], jenks_comp[5], 4),
    ncol = 3, byrow = TRUE
  ),
  include.lowest = TRUE
)
names(risk_rast_comp) <- "Risk_Class"

levels(risk_rast_comp) <- data.frame(
  value = 1:4,
  label = c("Low Risk","Moderate Risk","High Risk","Very High Risk")
)

cat("Jenks breaks (composite):", round(jenks_comp, 4), "\n")
cat("Pixel counts per class:\n")
print(freq(risk_rast_comp))


# ============================================================
# FIX 6: SUB-COUNTY AGGREGATION ON COMPOSITE SCORE
# ============================================================

subcounty_comp <- subcounties %>%
  st_make_valid() %>%
  st_transform(st_crs(composite_rast))

subcounty_comp$Mean_Composite   <- exact_extract(
  composite_rast, subcounty_comp, fun = "mean")
subcounty_comp$Mean_GBM_Prob    <- exact_extract(
  prob_rast_cor, subcounty_comp, fun = "mean")
subcounty_comp$Total_Population <- exact_extract(
  pop_reproj, subcounty_comp, fun = "sum")
subcounty_comp$Mean_MPI         <- exact_extract(
  r_mpi, subcounty_comp, fun = "mean")

subcounty_comp$Risk_Category <- cut(
  subcounty_comp$Mean_Composite,
  breaks         = jenks_comp,
  labels         = c("Low Risk","Moderate Risk",
                     "High Risk","Very High Risk"),
  include.lowest = TRUE
)

cat("Sub-county risk distribution:\n")
print(table(subcounty_comp$Risk_Category))


# ============================================================
# FIX 7: FINAL VISUALIZATIONS
# ============================================================

risk_colors <- c(
  "Low Risk"       = "#1A9850",
  "Moderate Risk"  = "#FEE08B",
  "High Risk"      = "#F46D43",
  "Very High Risk" = "#A50026"
)

map_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "gray30", hjust = 0.5),
    plot.caption  = element_text(size = 8,  color = "gray50"),
    axis.text     = element_blank(),
    axis.title    = element_blank(),
    panel.grid    = element_blank(),
    legend.position = "right",
    legend.title  = element_text(face = "bold", size = 10),
    legend.text   = element_text(size = 9)
  )


# ---- PLOT A: GBM-only probability (corrected model) ----
prob_df_plot <- as.data.frame(prob_rast_cor, xy = TRUE, na.rm = TRUE)
names(prob_df_plot)[3] <- "probability"

pA <- ggplot() +
  geom_raster(data = prob_df_plot,
              aes(x = x, y = y, fill = probability)) +
  geom_sf(data = ken_border,  fill = NA, color = "black",  linewidth = 0.6) +
  geom_sf(data = subcounties, fill = NA, color = "grey60", linewidth = 0.15) +
  scale_fill_gradientn(
    colours = c("#1A9850","#FEE08B","#F46D43","#A50026"),
    limits  = c(0, 1),
    name    = "GBM Probability",
    labels  = percent_format(accuracy = 1)
  ) +
  coord_sf() +
  labs(
    title    = "GBM Predicted Probability (Corrected)",
    subtitle = "Bias-corrected pseudo-absences, SMOTE resampling"
  ) +
  map_theme


# ---- PLOT B: Observed incidence surface ----
inc_df <- as.data.frame(r_incidence, xy = TRUE, na.rm = TRUE)
names(inc_df)[3] <- "incidence"

pB <- ggplot() +
  geom_raster(data = inc_df,
              aes(x = x, y = y, fill = incidence)) +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.6) +
  scale_fill_gradientn(
    colours = c("#FEF0D9","#FC8D59","#D7301F","#7F0000"),
    name    = "Cases per\n100,000",
    na.value = "grey90",
    trans   = "sqrt"
  ) +
  coord_sf() +
  labs(
    title    = "Observed VL Incidence Surface",
    subtitle = "Actual case burden (cases per 100,000 population)"
  ) +
  map_theme


# ---- PLOT C: Anchored composite risk map (pixel level) ----
comp_df <- as.data.frame(composite_rast, xy = TRUE, na.rm = TRUE)
names(comp_df)[3] <- "composite"

pC <- ggplot() +
  geom_raster(data = comp_df,
              aes(x = x, y = y, fill = composite)) +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.6) +
  geom_sf(data = subcounties, fill = NA, color = "grey60", linewidth = 0.15) +
  scale_fill_gradientn(
    colours = c("#1A9850","#FFFFBE","#F46D43","#A50026"),
    name    = "Composite\nRisk Score",
    labels  = percent_format(accuracy = 1)
  ) +
  coord_sf() +
  labs(
    title    = "Anchored Composite VL Risk",
    subtitle = "60% GBM spatial detail + 40% observed incidence"
  ) +
  map_theme


# ---- PLOT D: Sub-county choropleth (composite, classified) ----
pD <- ggplot() +
  geom_sf(data = subcounty_comp,
          aes(fill = Risk_Category),
          color = "white", linewidth = 0.2) +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.7) +
  scale_fill_manual(
    values       = risk_colors,
    name         = "Risk Category",
    na.value     = "grey80",
    na.translate = TRUE,
    drop         = FALSE
  ) +
  coord_sf() +
  labs(
    title    = "VL Risk by Sub-County — Anchored Map",
    subtitle = "Composite score (GBM + incidence) | Jenks 4-tier",
    caption  = paste0(
      "Breaks: ",
      paste(round(jenks_comp, 3), collapse = " / ")
    )
  ) +
  map_theme


# ---- PLOT E: Validation scatter — GBM prob vs actual incidence ----
sc_data <- subcounty_comp %>%
  st_drop_geometry() %>%
  left_join(
    county_sf_4326 %>%
      st_drop_geometry() %>%
      select(NAME_1, incidence_per_100k),
    by = "NAME_1"
  ) %>%
  filter(!is.na(incidence_per_100k), !is.na(Mean_GBM_Prob))

pE <- ggplot(sc_data,
             aes(x = Mean_GBM_Prob, y = incidence_per_100k,
                 color = Risk_Category)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE,
              color = "black", linewidth = 0.8, linetype = "dashed") +
  scale_color_manual(values = risk_colors, name = "Risk tier") +
  scale_y_sqrt() +
  labs(
    title    = "Validation: GBM Probability vs Observed Incidence",
    subtitle = "Each point = one sub-county | Ideal: positive correlation",
    x        = "Mean GBM-Predicted Probability",
    y        = "Observed Incidence (per 100,000, sqrt scale)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "gray30", hjust = 0.5),
    legend.position = "right"
  )


# ---- PLOT F: Annotated sub-county map (label top hotspots) ----
top_hotspots <- subcounty_comp %>%
  st_drop_geometry() %>%
  filter(!is.na(Risk_Category)) %>%
  top_n(10, Mean_Composite) %>%
  left_join(
    subcounties %>%
      st_centroid() %>%
      mutate(lon = st_coordinates(.)[,1],
             lat = st_coordinates(.)[,2]) %>%
      st_drop_geometry() %>%
      select(NAME_2, lon, lat),
    by = "NAME_2"
  )

pF <- pD +
  geom_point(
    data  = top_hotspots,
    aes(x = lon, y = lat),
    color = "white", size = 3.5, inherit.aes = FALSE
  ) +
  geom_point(
    data  = top_hotspots,
    aes(x = lon, y = lat),
    color = "#A50026", size = 2.5, inherit.aes = FALSE
  ) +
  ggrepel::geom_label_repel(
    data         = top_hotspots,
    aes(x = lon, y = lat, label = NAME_2),
    size         = 2.8,
    fontface     = "bold",
    fill         = "white",
    color        = "#A50026",
    box.padding  = 0.4,
    label.size   = 0.3,
    max.overlaps = 15,
    inherit.aes  = FALSE
  ) +
  labs(
    title    = "Top 10 Highest-Risk Sub-Counties — Kenya VL",
    subtitle = "Anchored composite score | Red dots = top hotspots"
  ) +
  map_theme

# Install ggrepel if needed
if (!requireNamespace("ggrepel", quietly = TRUE)) {
  install.packages("ggrepel")
  library(ggrepel)
  pF <- pF  # re-evaluate now ggrepel is loaded
}


# ============================================================
# COMBINED 4-PANEL FIGURE
# ============================================================

panel_4 <- (pA | pB) / (pC | pD) +
  plot_annotation(
    title    = "Visceral Leishmaniasis Risk Mapping — Kenya (Corrected)",
    subtitle = paste0(
      "Top-left: GBM probability (corrected model) | ",
      "Top-right: Observed incidence burden\n",
      "Bottom-left: Composite anchored risk | ",
      "Bottom-right: Sub-county classification"
    ),
    caption  = paste0(
      "Composite = 0.60 × GBM_prob + 0.40 × Incidence (both normalised 0–1)\n",
      "Pseudo-absences: bias-corrected inverse-density sampling (1:2 ratio)"
    ),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle = element_text(size = 10, color = "grey30", hjust = 0.5),
      plot.caption  = element_text(size = 8,  color = "grey50", hjust = 0.5),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )


# ============================================================
# SAVE ALL OUTPUTS
# ============================================================

ggsave("VL_Kenya_CORRECTED_4Panel.png",
       panel_4, width = 18, height = 14, dpi = 300, bg = "white")

ggsave("VL_Kenya_CORRECTED_SubCounty_Choropleth.png",
       pD, width = 10, height = 9, dpi = 300, bg = "white")

ggsave("VL_Kenya_CORRECTED_TopHotspots_Labelled.png",
       pF, width = 10, height = 9, dpi = 300, bg = "white")

ggsave("VL_Kenya_CORRECTED_Validation_Scatter.png",
       pE, width = 9, height = 7, dpi = 300, bg = "white")

writeRaster(composite_rast,
            "VL_Kenya_Composite_Risk_Surface.tif", overwrite = TRUE)
writeRaster(risk_rast_comp,
            "VL_Kenya_Composite_Risk_Classified.tif", overwrite = TRUE)
writeRaster(prob_rast_cor,
            "VL_Kenya_GBM_Corrected_Probability.tif", overwrite = TRUE)

# Export sub-county table
risk_export <- subcounty_comp %>%
  st_drop_geometry() %>%
  select(
    Sub_County       = NAME_2,
    County           = NAME_1,
    Mean_GBM_Prob,
    Mean_Composite,
    Risk_Category,
    Total_Population,
    Mean_MPI
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  arrange(desc(Mean_Composite))

write.csv(risk_export,
          "VL_Kenya_Corrected_SubCounty_RiskTable.csv",
          row.names = FALSE)

cat("\n=== ALL OUTPUTS SAVED ===\n")
cat("Maps:\n")
cat("  VL_Kenya_CORRECTED_4Panel.png\n")
cat("  VL_Kenya_CORRECTED_SubCounty_Choropleth.png\n")
cat("  VL_Kenya_CORRECTED_TopHotspots_Labelled.png\n")
cat("  VL_Kenya_CORRECTED_Validation_Scatter.png\n")
cat("Rasters:\n")
cat("  VL_Kenya_Composite_Risk_Surface.tif\n")
cat("  VL_Kenya_Composite_Risk_Classified.tif\n")
cat("  VL_Kenya_GBM_Corrected_Probability.tif\n")
cat("Table:\n")
cat("  VL_Kenya_Corrected_SubCounty_RiskTable.csv\n")

cat("\nTop 15 highest-risk sub-counties:\n")
print(head(risk_export, 15), row.names = FALSE)

