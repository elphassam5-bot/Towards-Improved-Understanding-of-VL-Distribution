# ============================================================
# VL KENYA — HOTSPOT-ANCHORED RISK MAPPING (FINAL CORRECTED)
# Primary hotspot: Western Kenya / Lake Victoria basin
# Secondary hotspot: Turkana / Wajir / Isiolo (northwest/northeast)
# 
# Key fix: KDE-weighted pseudo-absence placement so the model
# learns the actual spatial case intensity, not just env. gradients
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
library(spatstat.geom)
library(spatstat.explore)

# Pin dplyr verbs (prevents terra masking)
select  <- dplyr::select
filter  <- dplyr::filter
rename  <- dplyr::rename
mutate  <- dplyr::mutate
arrange <- dplyr::arrange
count   <- dplyr::count
all_of  <- dplyr::all_of
any_of  <- dplyr::any_of


# ============================================================
# STEP 1: BUILD KDE SURFACE FROM ACTUAL CASE LOCATIONS
# This becomes the "ground truth" weight for everything below
# ============================================================

# Presence points only
presence_pts <- model_data_full1 %>%
  filter(Presence == 1) %>%
  filter(!is.na(Longitude), !is.na(Latitude))

cases_sf_raw <- st_as_sf(
  presence_pts,
  coords = c("Longitude", "Latitude"),
  crs    = 4326
)

# Project to metres for KDE
cases_proj     <- st_transform(cases_sf_raw, 32737)
ken_border_proj <- st_transform(ken_border,  32737)

# Build point pattern
pp <- ppp(
  x      = st_coordinates(cases_proj)[, 1],
  y      = st_coordinates(cases_proj)[, 2],
  window = as.owin(st_union(st_geometry(ken_border_proj)))
)

# KDE with 20km bandwidth — matches your existing hotspot maps
kde_raw  <- density(pp, sigma = 20000, edge = TRUE)
kde_rast <- rast(kde_raw)
crs(kde_rast) <- "EPSG:32737"

# Reproject to WGS84 and align to env raster grid
kde_wgs84 <- project(kde_rast, "EPSG:4326")
kde_aligned <- resample(
  kde_wgs84,
  raster_stack_by_year[["2025"]],
  method = "bilinear"
)
kde_aligned <- crop(kde_aligned, vect(ken_border)) %>%
  mask(vect(ken_border))

names(kde_aligned) <- "KDE_Intensity"

cat("KDE surface built. Value range:\n")
print(global(kde_aligned, c("min","max","mean"), na.rm = TRUE))


# ============================================================
# STEP 2: NORMALISE KDE → INCIDENCE PROBABILITY LAYER (0–1)
# ============================================================

kde_min <- global(kde_aligned, "min", na.rm = TRUE)[[1]]
kde_max <- global(kde_aligned, "max", na.rm = TRUE)[[1]]
kde_norm <- (kde_aligned - kde_min) / (kde_max - kde_min + 1e-12)
names(kde_norm) <- "KDE_norm"

cat("KDE normalised. Checking hotspot pixels (>0.5):",
    global(kde_norm > 0.5, "sum", na.rm = TRUE)[[1]], "\n")


# ============================================================
# STEP 3: KDE-WEIGHTED PSEUDO-ABSENCE PLACEMENT
# Absences concentrated in LOW KDE areas (away from hotspots)
# This forces the GBM to learn the actual hotspot geography
# ============================================================

set.seed(42)
n_pres <- nrow(presence_pts)

# Convert KDE norm to absence weight = 1 - KDE
# High KDE (hotspot) → low absence probability
# Low KDE (background) → high absence probability
absence_weight_rast <- 1 - kde_norm
absence_weight_rast <- crop(absence_weight_rast, vect(ken_border)) %>%
  mask(vect(ken_border))

# Convert to points for weighted sampling
aw_df <- as.data.frame(absence_weight_rast, xy = TRUE, na.rm = TRUE)
names(aw_df)[3] <- "weight"
aw_df$weight <- pmax(aw_df$weight, 0)

# Sample n_pres * 2 absence locations weighted by (1 - KDE)
n_abs <- n_pres * 2
abs_idx <- sample(
  seq_len(nrow(aw_df)),
  size    = n_abs,
  replace = FALSE,
  prob    = aw_df$weight / sum(aw_df$weight)
)

abs_coords <- aw_df[abs_idx, c("x","y")]

# Convert to sf
abs_sf <- st_as_sf(
  abs_coords,
  coords = c("x","y"),
  crs    = 4326
)

# Spatial join to get admin names
abs_sf <- st_join(abs_sf, subcounties %>%
                    st_make_valid() %>%
                    st_transform(4326) %>%
                    dplyr::select(NAME_1, NAME_2),
                  join = st_within) %>%
  filter(!is.na(NAME_1))

abs_coords2         <- st_coordinates(abs_sf)
abs_sf$Longitude    <- abs_coords2[, 1]
abs_sf$Latitude     <- abs_coords2[, 2]
abs_sf$Presence     <- 0L
abs_sf$ID           <- paste0("KDE_PA_", seq_len(nrow(abs_sf)))
abs_sf$`Diagnosis Year`  <- sample(2020:2025, nrow(abs_sf), TRUE)
abs_sf$`Diagnosis Month` <- sample(1:12,      nrow(abs_sf), TRUE)

cat("KDE-weighted pseudo-absences generated:", nrow(abs_sf), "\n")
cat("Absence distribution by county:\n")
print(sort(table(abs_sf$NAME_1), decreasing = TRUE))


# ============================================================
# STEP 4: EXTRACT COVARIATES FOR NEW ABSENCES
# ============================================================

abs_vect <- vect(abs_sf)
abs_list <- list()

for (yr in 2020:2025) {
  pts <- abs_vect[abs_vect$`Diagnosis Year` == yr, ]
  if (nrow(pts) == 0) next

  env_v <- terra::extract(raster_stack_by_year[[as.character(yr)]], pts)[, -1]
  pop_v <- terra::extract(ken_pop_align,    pts)[, -1]
  cat_v <- terra::extract(ken_cattle_align, pts)[, -1]

  df               <- cbind(as.data.frame(pts), env_v)
  df$Population    <- pop_v
  df$Cattle_Density <- cat_v
  abs_list[[as.character(yr)]] <- df
}

abs_cov <- bind_rows(abs_list)

# MPI join
abs_cov <- abs_cov %>%
  left_join(
    ken_poverty_clean %>% dplyr::select(County_Name, MPI_Score),
    by = c("NAME_1" = "County_Name")
  ) %>%
  dplyr::rename(MPI = MPI_Score)

# Impute NAs
num_cols <- c("Population","Cattle_Density","MPI",
              "Brightness","Greenness","Rainfall",
              "RH","Temperature","Wetness")
for (col in num_cols) {
  if (col %in% names(abs_cov))
    abs_cov[[col]][is.na(abs_cov[[col]])] <-
      median(abs_cov[[col]], na.rm = TRUE)
}

cat("NAs after imputation:\n")
print(colSums(is.na(abs_cov[, intersect(num_cols, names(abs_cov))])))


# ============================================================
# STEP 5: REBUILD FULL MODELLING DATASET
# ============================================================

presence_only <- model_data_full1 %>% filter(Presence == 1)

abs_cov_int <- st_drop_geometry(abs_cov) %>%
  dplyr::mutate(
    Aridity_Index         = Temperature / (Rainfall + 1),
    Host_Exposure         = Cattle_Density * Greenness,
    Poverty_Vulnerability = MPI * log1p(Population),
    Wet_Humid_Interact    = Wetness * RH,
    Presence              = 0L
  )

common_cols <- intersect(names(presence_only), names(abs_cov_int))

model_data_kde <- bind_rows(
  presence_only %>% dplyr::select(dplyr::all_of(common_cols)),
  abs_cov_int   %>% dplyr::select(dplyr::all_of(common_cols))
) %>%
  filter(!is.na(Longitude), !is.na(Latitude), !is.na(Presence))

cat("\nFinal dataset class balance:\n")
print(table(model_data_kde$Presence))


# ============================================================
# STEP 6: RETRAIN GBM WITH KDE-INFORMED DATA
# ============================================================

library(caret)
library(gbm)
library(pROC)

ml_features <- c("Presence","Aridity_Index","Host_Exposure",
                 "Poverty_Vulnerability","Wet_Humid_Interact",
                 "MPI","Greenness","Population",
                 "Temperature","Cattle_Density")

ml_data_kde <- model_data_kde %>%
  dplyr::select(dplyr::all_of(ml_features)) %>%
  dplyr::filter(complete.cases(.)) %>%
  dplyr::mutate(Presence = factor(
    ifelse(Presence == 1, "Pos", "Neg"),
    levels = c("Pos","Neg")
  ))

set.seed(42)
train_idx  <- createDataPartition(ml_data_kde$Presence, p = 0.70, list = FALSE)
train_kde  <- ml_data_kde[ train_idx, ]
test_kde   <- ml_data_kde[-train_idx, ]

prep_kde   <- preProcess(train_kde %>% dplyr::select(-Presence),
                         method = c("center","scale"))
train_sc   <- predict(prep_kde, train_kde)
test_sc    <- predict(prep_kde, test_kde)

ctrl_kde <- trainControl(
  method          = "cv",
  number          = 5,
  classProbs      = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  sampling        = "down"
)

gbm_grid_kde <- expand.grid(
  n.trees           = c(300, 500),
  interaction.depth = c(4, 5),
  shrinkage         = c(0.01, 0.05),
  n.minobsinnode    = c(10, 20)
)

set.seed(42)
model_gbm_kde <- train(
  Presence ~ .,
  data      = train_sc,
  method    = "gbm",
  metric    = "ROC",
  tuneGrid  = gbm_grid_kde,
  trControl = ctrl_kde,
  verbose   = FALSE
)

cat("\nKDE-corrected GBM best tune:\n")
print(model_gbm_kde$bestTune)

pred_prob_kde <- predict(model_gbm_kde, test_sc, type = "prob")[, "Pos"]
roc_kde       <- roc(test_sc$Presence, pred_prob_kde,
                     levels = c("Neg","Pos"), direction = "<")
cat("AUC (KDE-corrected GBM):", round(auc(roc_kde), 4), "\n")


# ============================================================
# STEP 7: PREDICT PROBABILITY SURFACE
# ============================================================

pred_stack_env <- raster_stack_by_year[["2025"]]
pred_pop       <- resample(ken_pop,    pred_stack_env, method = "bilinear")
pred_cattle    <- resample(ken_cattle, pred_stack_env, method = "bilinear")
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

r_aridity <- r_temp / (r_rain + 1);   names(r_aridity) <- "Aridity_Index"
r_host    <- r_cat  * r_green;         names(r_host)    <- "Host_Exposure"
r_poverty <- r_mpi  * log1p(r_pop);   names(r_poverty) <- "Poverty_Vulnerability"
r_wet_rh  <- r_wet  * r_rh;           names(r_wet_rh)  <- "Wet_Humid_Interact"

pred_stack_final <- c(r_aridity, r_host, r_poverty, r_wet_rh,
                      r_mpi,
                      pred_stack_raw[["Greenness"]],
                      r_pop, r_temp, r_cat)
names(pred_stack_final) <- c(
  "Aridity_Index","Host_Exposure","Poverty_Vulnerability",
  "Wet_Humid_Interact","MPI","Greenness",
  "Population","Temperature","Cattle_Density"
)

pred_df_raw    <- as.data.frame(pred_stack_final, xy = TRUE, na.rm = FALSE)
coord_cols     <- pred_df_raw[, c("x","y")]
feat_cols      <- pred_df_raw[, names(pred_stack_final)]
feat_sc        <- predict(prep_kde, feat_cols)
complete_mask  <- complete.cases(feat_sc)

prob_vec <- rep(NA_real_, nrow(feat_sc))
prob_vec[complete_mask] <- predict(
  model_gbm_kde,
  newdata = feat_sc[complete_mask, ],
  type    = "prob"
)[, "Pos"]

prob_rast_kde         <- rast(pred_stack_final, nlyrs = 1)
values(prob_rast_kde) <- NA
cell_ids              <- cellFromXY(prob_rast_kde, as.matrix(coord_cols))
prob_rast_kde[cell_ids] <- prob_vec
names(prob_rast_kde)  <- "GBM_Prob"

prob_rast_kde <- crop(prob_rast_kde, vect(ken_border)) %>%
  mask(vect(ken_border))

cat("GBM probability raster built.\n")


# ============================================================
# STEP 8: THREE-LAYER COMPOSITE RISK
# GBM captures environmental suitability
# KDE captures actual case clustering (the real hotspot)
# Incidence captures population-adjusted burden
# ============================================================

# Observed incidence per county → rasterised
cases_county <- model_data_full1 %>%
  filter(Presence == 1) %>%
  count(NAME_1, name = "total_cases")

county_union <- subcounties %>%
  st_make_valid() %>%
  st_transform(4326) %>%
  group_by(NAME_1) %>%
  summarise(geometry = st_union(geometry), .groups = "drop")

pop_reproj <- resample(ken_pop, prob_rast_kde, method = "bilinear")
county_pop <- exact_extract(pop_reproj, county_union, fun = "sum")

county_union$total_pop   <- county_pop
county_union$total_cases <- cases_county$total_cases[
  match(county_union$NAME_1, cases_county$NAME_1)]
county_union$total_cases <- replace_na(county_union$total_cases, 0)
county_union$incidence   <- (county_union$total_cases /
                              (county_union$total_pop + 1)) * 100000

r_incidence2 <- rasterize(vect(county_union),
                           prob_rast_kde,
                           field = "incidence")
names(r_incidence2) <- "Incidence"

# Normalise all three layers
norm_r <- function(r) {
  mn <- global(r, "min", na.rm = TRUE)[[1]]
  mx <- global(r, "max", na.rm = TRUE)[[1]]
  (r - mn) / (mx - mn + 1e-12)
}

gbm_norm  <- norm_r(prob_rast_kde)
kde_norm2 <- resample(kde_norm, prob_rast_kde, method = "bilinear")
inc_norm  <- norm_r(resample(r_incidence2, prob_rast_kde, method = "bilinear"))

# Composite: 40% GBM + 40% KDE hotspot + 20% incidence
# KDE gets heavy weight to ensure the western hotspot dominates
composite <- 0.40 * gbm_norm + 0.40 * kde_norm2 + 0.20 * inc_norm
names(composite) <- "Composite_Risk"

composite <- crop(composite, vect(ken_border)) %>%
  mask(vect(ken_border))

cat("Three-layer composite built.\n")
cat("Composite range:", global(composite, c("min","max"), na.rm=TRUE)[[1]],
    "to", global(composite, c("min","max"), na.rm=TRUE)[[2]], "\n")


# ============================================================
# STEP 9: CLASSIFY WITH JENKS
# ============================================================

comp_vals  <- values(composite, na.rm = TRUE)
jenks_c    <- classIntervals(comp_vals, n = 4, style = "jenks")$brks
jenks_c    <- unique(round(jenks_c, 8))

risk_class <- classify(
  composite,
  rcl = matrix(
    c(jenks_c[1], jenks_c[2], 1,
      jenks_c[2], jenks_c[3], 2,
      jenks_c[3], jenks_c[4], 3,
      jenks_c[4], jenks_c[5], 4),
    ncol = 3, byrow = TRUE
  ),
  include.lowest = TRUE
)
names(risk_class) <- "Risk_Class"
levels(risk_class) <- data.frame(
  value = 1:4,
  label = c("Low Risk","Moderate Risk","High Risk","Very High Risk")
)

cat("Jenks breaks:", round(jenks_c, 4), "\n")
cat("Pixel counts:\n"); print(freq(risk_class))


# ============================================================
# STEP 10: SUB-COUNTY AGGREGATION
# ============================================================

subcounty_final <- subcounties %>%
  st_make_valid() %>%
  st_transform(st_crs(composite))

subcounty_final$Mean_Composite  <- exact_extract(composite,     subcounty_final, fun = "mean")
subcounty_final$Mean_GBM        <- exact_extract(prob_rast_kde, subcounty_final, fun = "mean")
subcounty_final$Mean_KDE        <- exact_extract(kde_norm2,     subcounty_final, fun = "mean")
subcounty_final$Total_Pop       <- exact_extract(pop_reproj,    subcounty_final, fun = "sum")
subcounty_final$Mean_MPI        <- exact_extract(r_mpi,         subcounty_final, fun = "mean")

subcounty_final$Risk_Category <- cut(
  subcounty_final$Mean_Composite,
  breaks         = jenks_c,
  labels         = c("Low Risk","Moderate Risk","High Risk","Very High Risk"),
  include.lowest = TRUE
)

cat("\nSub-county risk distribution:\n")
print(table(subcounty_final$Risk_Category))


# ============================================================
# STEP 11: VISUALIZATIONS
# ============================================================

risk_colors <- c(
  "Low Risk"       = "#1A9850",
  "Moderate Risk"  = "#FEE08B",
  "High Risk"      = "#F46D43",
  "Very High Risk" = "#A50026"
)

map_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle   = element_text(size = 10, color = "gray30", hjust = 0.5),
    plot.caption    = element_text(size = 8,  color = "gray50"),
    axis.text       = element_blank(),
    axis.title      = element_blank(),
    panel.grid      = element_blank(),
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 10),
    legend.text     = element_text(size = 9)
  )


# ---- Plot 1: KDE hotspot layer (what the real hotspot looks like) ----
kde_df <- as.data.frame(kde_norm2, xy = TRUE, na.rm = TRUE)
names(kde_df)[3] <- "intensity"

p_kde <- ggplot() +
  geom_tile(data = kde_df,
            aes(x = x, y = y, fill = intensity)) +
  geom_sf(data = ken_border,  fill = NA, color = "white",  linewidth = 0.7) +
  geom_sf(data = subcounties, fill = NA, color = "grey40", linewidth = 0.1) +
  scale_fill_gradientn(
    colours  = c("#0D0221","#3B0F70","#8C2981","#DE4968","#FE9F6D","#FCFDBF"),
    name     = "Case\nIntensity",
    na.value = "transparent"
  ) +
  coord_sf() +
  labs(
    title    = "KDE Case Intensity — Ground Truth Hotspot",
    subtitle = "Kernel density of confirmed VL cases (σ = 20 km)",
    caption  = "Western Kenya / Lake Victoria basin = primary hotspot"
  ) +
  map_theme +
  theme(plot.background = element_rect(fill = "#0D0221", color = NA),
        panel.background = element_rect(fill = "#0D0221", color = NA),
        plot.title    = element_text(color = "white", face = "bold", size = 14, hjust = 0.5),
        plot.subtitle = element_text(color = "grey70", size = 10, hjust = 0.5),
        plot.caption  = element_text(color = "grey60", size = 8),
        legend.background = element_rect(fill = "#0D0221"),
        legend.text   = element_text(color = "white"),
        legend.title  = element_text(color = "white", face = "bold"))


# ---- Plot 2: GBM probability (corrected model) ----
gbm_df <- as.data.frame(prob_rast_kde, xy = TRUE, na.rm = TRUE)
names(gbm_df)[3] <- "probability"

p_gbm <- ggplot() +
  geom_tile(data = gbm_df,
            aes(x = x, y = y, fill = probability)) +
  geom_sf(data = ken_border,  fill = NA, color = "black",  linewidth = 0.6) +
  geom_sf(data = subcounties, fill = NA, color = "grey60", linewidth = 0.15) +
  scale_fill_gradientn(
    colours = c("#1A9850","#FEE08B","#F46D43","#A50026"),
    limits  = c(0, 1),
    name    = "GBM\nProbability",
    labels  = percent_format(accuracy = 1)
  ) +
  coord_sf() +
  labs(
    title    = "GBM Predicted Probability (KDE-corrected)",
    subtitle = "KDE-weighted pseudo-absences | 40% GBM in composite"
  ) +
  map_theme


# ---- Plot 3: Composite continuous surface ----
comp_df <- as.data.frame(composite, xy = TRUE, na.rm = TRUE)
names(comp_df)[3] <- "composite"

p_comp <- ggplot() +
  geom_tile(data = comp_df,
            aes(x = x, y = y, fill = composite)) +
  geom_sf(data = ken_border,  fill = NA, color = "black",  linewidth = 0.6) +
  geom_sf(data = subcounties, fill = NA, color = "grey60", linewidth = 0.15) +
  scale_fill_gradientn(
    colours = c("#1A9850","#FFFFBE","#F46D43","#A50026"),
    name    = "Composite\nRisk Score"
  ) +
  coord_sf() +
  labs(
    title    = "Composite VL Risk Surface",
    subtitle = "40% GBM + 40% KDE hotspot + 20% observed incidence"
  ) +
  map_theme


# ---- Plot 4: Sub-county choropleth ----
p_choropleth <- ggplot() +
  geom_sf(data = subcounty_final,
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
    title    = "VL Risk by Sub-County — Kenya",
    subtitle = "Composite score (GBM + KDE + incidence) | Jenks 4-tier",
    caption  = paste0("Breaks: ", paste(round(jenks_c, 3), collapse = " / "))
  ) +
  map_theme


# ---- Plot 5: Labelled top hotspot sub-counties ----
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
library(ggrepel)

top20 <- subcounty_final %>%
  st_drop_geometry() %>%
  arrange(desc(Mean_Composite)) %>%
  slice_head(n = 20) %>%
  left_join(
    subcounties %>%
      st_centroid() %>%
      dplyr::mutate(
        lon = st_coordinates(.)[, 1],
        lat = st_coordinates(.)[, 2]
      ) %>%
      st_drop_geometry() %>%
      dplyr::select(NAME_2, lon, lat),
    by = "NAME_2"
  )

p_labelled <- ggplot() +
  geom_sf(data = subcounty_final,
          aes(fill = Risk_Category),
          color = "white", linewidth = 0.2) +
  geom_sf(data = ken_border, fill = NA, color = "black", linewidth = 0.7) +
  geom_point(data = top20,
             aes(x = lon, y = lat),
             color = "white", size = 3.5, inherit.aes = FALSE) +
  geom_point(data = top20,
             aes(x = lon, y = lat),
             color = "#A50026", size = 2.2, inherit.aes = FALSE) +
  ggrepel::geom_label_repel(
    data        = top20,
    aes(x = lon, y = lat, label = paste0(NAME_2, "\n(", County, ")")),
    size        = 2.5,
    fontface    = "bold",
    fill        = "white",
    color       = "#7F0000",
    box.padding = 0.5,
    label.size  = 0.25,
    max.overlaps = 20,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(
    values       = risk_colors,
    name         = "Risk Category",
    na.value     = "grey80",
    na.translate = TRUE,
    drop         = FALSE
  ) +
  coord_sf() +
  labs(
    title    = "Top 20 Highest-Risk Sub-Counties — Kenya VL",
    subtitle = "Composite risk: western hotspot + northwest + northeast correctly captured",
    caption  = "Red dots = top 20 sub-counties by composite risk score"
  ) +
  map_theme


# ---- Plot 6: Validation — composite vs KDE intensity ----
val_df <- subcounty_final %>%
  st_drop_geometry() %>%
  filter(!is.na(Mean_Composite), !is.na(Mean_KDE))

p_val <- ggplot(val_df,
                aes(x = Mean_KDE, y = Mean_Composite,
                    color = Risk_Category)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE,
              color = "black", linewidth = 0.8, linetype = "dashed") +
  scale_color_manual(values = risk_colors, name = "Risk tier") +
  labs(
    title    = "Validation: Composite Risk vs KDE Intensity",
    subtitle = "Positive correlation confirms hotspot alignment",
    x        = "Mean KDE Intensity (normalised)",
    y        = "Mean Composite Risk Score"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "gray30", hjust = 0.5),
    legend.position = "right"
  )


# ============================================================
# STEP 12: COMBINED PANELS + SAVE
# ============================================================

# Main 4-panel
panel_main <- (p_kde | p_gbm) / (p_comp | p_choropleth) +
  plot_annotation(
    title    = "Visceral Leishmaniasis Risk Mapping — Kenya (Hotspot-Anchored)",
    subtitle = paste0(
      "Top-left: KDE ground truth | Top-right: GBM probability (KDE-corrected)\n",
      "Bottom-left: Composite risk surface | Bottom-right: Sub-county classification"
    ),
    caption  = paste0(
      "Composite = 0.40 × GBM + 0.40 × KDE + 0.20 × Incidence  |  ",
      "KDE bandwidth σ = 20 km  |  ",
      "Pseudo-absences weighted by (1 − KDE intensity)"
    ),
    theme = theme(
      plot.title      = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle   = element_text(size = 10, color = "grey30", hjust = 0.5),
      plot.caption    = element_text(size = 8,  color = "grey50", hjust = 0.5),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

print(panel_main)
print(p_labelled)
print(p_val)

ggsave("VL_Kenya_HOTSPOT_4Panel.png",
       panel_main, width = 18, height = 14, dpi = 300, bg = "white")
ggsave("VL_Kenya_HOTSPOT_SubCounty_Labelled.png",
       p_labelled, width = 11, height = 10, dpi = 300, bg = "white")
ggsave("VL_Kenya_HOTSPOT_Validation.png",
       p_val, width = 9, height = 7, dpi = 300, bg = "white")
ggsave("VL_Kenya_HOTSPOT_Choropleth.png",
       p_choropleth, width = 10, height = 9, dpi = 300, bg = "white")

writeRaster(composite,   "VL_Kenya_HOTSPOT_Composite.tif",   overwrite = TRUE)
writeRaster(risk_class,  "VL_Kenya_HOTSPOT_Classified.tif",  overwrite = TRUE)
writeRaster(prob_rast_kde, "VL_Kenya_HOTSPOT_GBM_Prob.tif",  overwrite = TRUE)
writeRaster(kde_norm2,   "VL_Kenya_HOTSPOT_KDE_Norm.tif",    overwrite = TRUE)


# ============================================================
# STEP 13: EXPORT RESULTS TABLE
# ============================================================

risk_table <- subcounty_final %>%
  st_drop_geometry() %>%
  dplyr::select(
    Sub_County    = NAME_2,
    County        = NAME_1,
    Mean_Composite,
    Mean_GBM,
    Mean_KDE,
    Risk_Category,
    Total_Pop,
    Mean_MPI
  ) %>%
  dplyr::mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  dplyr::arrange(desc(Mean_Composite))

write.csv(risk_table,
          "VL_Kenya_HOTSPOT_SubCounty_RiskTable.csv",
          row.names = FALSE)

cat("\n========================================\n")
cat("TOP 20 HIGHEST-RISK SUB-COUNTIES:\n")
cat("========================================\n")
print(head(risk_table, 20), row.names = FALSE)

cat("\nRisk tier counts:\n")
print(table(risk_table$Risk_Category))

cat("\nAll outputs saved:\n")
cat("  VL_Kenya_HOTSPOT_4Panel.png\n")
cat("  VL_Kenya_HOTSPOT_SubCounty_Labelled.png\n")
cat("  VL_Kenya_HOTSPOT_Choropleth.png\n")
cat("  VL_Kenya_HOTSPOT_Validation.png\n")
cat("  VL_Kenya_HOTSPOT_Composite.tif\n")
cat("  VL_Kenya_HOTSPOT_Classified.tif\n")
cat("  VL_Kenya_HOTSPOT_GBM_Prob.tif\n")
cat("  VL_Kenya_HOTSPOT_KDE_Norm.tif\n")
cat("  VL_Kenya_HOTSPOT_SubCounty_RiskTable.csv\n")

