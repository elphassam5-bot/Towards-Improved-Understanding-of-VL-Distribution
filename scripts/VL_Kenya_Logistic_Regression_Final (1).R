# ============================================================
# LOGISTIC REGRESSION: STANDARD vs. SPATIAL (CORRECTED)
# VL Kenya (2020–2025) | Sub-county level
# ============================================================

library(sf)
library(dplyr)
library(spdep)
library(ggplot2)
library(patchwork)
library(viridis)
library(pROC)
library(tibble)


# ============================================================
# STEP 1: SCALE PREDICTORS FOR MODEL STABILITY
# ============================================================

model_data_scaled <- model_data_full %>%
  mutate(across(
    c(MPI, Rainfall, Temperature, RH, Population, Cattle_Density),
    ~ as.numeric(scale(.))
  )) %>%
  filter(
    !is.na(Longitude),
    !is.na(Latitude),
    !is.na(Presence)
  )

cat("Rows used in models:", nrow(model_data_scaled), "\n")
cat("Presence balance:\n")
print(table(model_data_scaled$Presence))


# ============================================================
# STEP 2: STANDARD LOGISTIC REGRESSION
# ============================================================

model_logit <- glm(
  Presence ~ MPI + Rainfall + Temperature + RH + Population + Cattle_Density,
  family = binomial(link = "logit"),
  data   = model_data_scaled
)

cat("\n--- STANDARD LOGISTIC REGRESSION SUMMARY ---\n")
print(summary(model_logit))

null_dev    <- model_logit$null.deviance
resid_dev   <- model_logit$deviance
mcfadden_r2 <- 1 - (resid_dev / null_dev)

cat(sprintf("\nAIC         : %.2f\n", AIC(model_logit)))
cat(sprintf("McFadden R2 : %.4f\n",  mcfadden_r2))


# ============================================================
# STEP 3: BUILD SPATIAL WEIGHTS (KNN, k = 5)
# ============================================================

coords <- as.matrix(model_data_scaled[, c("Longitude", "Latitude")])

knn <- knearneigh(coords, k = 5)
nb  <- knn2nb(knn)
lw  <- nb2listw(nb, style = "W", zero.policy = TRUE)

cat("\nMean neighbours (KNN k=5):", round(mean(card(nb)), 2), "\n")

model_data_scaled$lag_presence <- lag.listw(lw, model_data_scaled$Presence,
                                             zero.policy = TRUE)


# ============================================================
# STEP 4: SPATIAL LOGISTIC REGRESSION (LAG-AUGMENTED GLM)
# ============================================================

model_spatial_logit <- glm(
  Presence ~ lag_presence + MPI + Rainfall + Temperature +
             RH + Population + Cattle_Density,
  family = binomial(link = "logit"),
  data   = model_data_scaled
)

cat("\n--- SPATIAL LOGISTIC REGRESSION SUMMARY ---\n")
print(summary(model_spatial_logit))

spatial_null_dev    <- model_spatial_logit$null.deviance
spatial_resid_dev   <- model_spatial_logit$deviance
spatial_mcfadden_r2 <- 1 - (spatial_resid_dev / spatial_null_dev)

cat(sprintf("\nAIC (Spatial) : %.2f\n", AIC(model_spatial_logit)))
cat(sprintf("McFadden R2   : %.4f\n",  spatial_mcfadden_r2))


# ============================================================
# STEP 5: PREDICTIONS
# ============================================================

model_data_scaled$prob_std     <- predict(model_logit,         type = "response")
model_data_scaled$prob_spatial <- predict(model_spatial_logit, type = "response")
model_data_scaled$prob_diff    <- model_data_scaled$prob_spatial -
                                  model_data_scaled$prob_std

cat("\nPrediction ranges:\n")
cat(sprintf("  Standard Logistic : %.4f - %.4f\n",
            min(model_data_scaled$prob_std),
            max(model_data_scaled$prob_std)))
cat(sprintf("  Spatial Logistic  : %.4f - %.4f\n",
            min(model_data_scaled$prob_spatial),
            max(model_data_scaled$prob_spatial)))


# ============================================================
# STEP 6: ROC / AUC
# ============================================================

roc_std     <- roc(model_data_scaled$Presence, model_data_scaled$prob_std,     quiet = TRUE)
roc_spatial <- roc(model_data_scaled$Presence, model_data_scaled$prob_spatial, quiet = TRUE)

auc_std     <- as.numeric(auc(roc_std))
auc_spatial <- as.numeric(auc(roc_spatial))

cat(sprintf("\nAUC - Standard Logistic : %.4f\n", auc_std))
cat(sprintf("AUC - Spatial Logistic  : %.4f\n", auc_spatial))


# ============================================================
# STEP 7: MORAN'S I ON RESIDUALS
# ============================================================

resid_std     <- residuals(model_logit,         type = "deviance")
resid_spatial <- residuals(model_spatial_logit, type = "deviance")

moran_std     <- moran.test(resid_std,     lw, zero.policy = TRUE, alternative = "two.sided")
moran_spatial <- moran.test(resid_spatial, lw, zero.policy = TRUE, alternative = "two.sided")

cat(sprintf("\nMoran's I (Standard residuals) : I = %.4f | p = %.4e\n",
            moran_std$estimate[1], moran_std$p.value))
cat(sprintf("Moran's I (Spatial residuals)  : I = %.4f | p = %.4e\n",
            moran_spatial$estimate[1], moran_spatial$p.value))


# ============================================================
# STEP 8: VISUALIZATIONS
# ============================================================

# Shared map theme
map_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title        = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle     = element_text(size = 9.5, color = "gray35", hjust = 0.5),
    axis.title        = element_text(size = 10),
    axis.text         = element_text(color = "black", size = 9),
    legend.position   = "bottom",
    legend.title      = element_text(face = "bold", size = 9),
    legend.text       = element_text(size = 8),
    legend.key.width  = unit(2, "cm"),
    legend.key.height = unit(0.4, "cm"),
    panel.grid.major  = element_line(color = "grey88", linewidth = 0.3),
    panel.grid.minor  = element_blank(),
    panel.background  = element_rect(fill = "white", color = NA),
    plot.background   = element_rect(fill = "white", color = NA)
  )


# ── MAP 1: Standard Logistic Regression ──────────────────────
p1 <- ggplot() +
  geom_sf(data = subcounties,
          fill = "grey93", color = "grey60", linewidth = 0.2) +
  geom_sf(data = ken_border,
          fill = NA, color = "black", linewidth = 0.6) +
  geom_point(
    data  = model_data_scaled,
    aes(x = Longitude, y = Latitude, color = prob_std),
    alpha = 0.65, size = 0.9, shape = 16
  ) +
  scale_color_viridis_c(
    option = "magma",
    name   = "P(VL Presence)",
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = c("0%", "25%", "50%", "75%", "100%")
  ) +
  coord_sf(xlim = c(33.9, 41.9), ylim = c(-4.7, 5.0), expand = FALSE) +
  labs(
    title    = "Standard Logistic Regression",
    subtitle = sprintf(
      "Risk based on Environmental & Socioeconomic Covariates\nAUC = %.4f  |  McFadden R2 = %.4f  |  AIC = %.1f",
      auc_std, mcfadden_r2, AIC(model_logit)
    ),
    x = "Longitude", y = "Latitude"
  ) +
  map_theme


# ── MAP 2: Spatial Logistic Regression ───────────────────────
p2 <- ggplot() +
  geom_sf(data = subcounties,
          fill = "grey93", color = "grey60", linewidth = 0.2) +
  geom_sf(data = ken_border,
          fill = NA, color = "black", linewidth = 0.6) +
  geom_point(
    data  = model_data_scaled,
    aes(x = Longitude, y = Latitude, color = prob_spatial),
    alpha = 0.65, size = 0.9, shape = 16
  ) +
  scale_color_viridis_c(
    option = "magma",
    name   = "P(VL Presence)",
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = c("0%", "25%", "50%", "75%", "100%")
  ) +
  coord_sf(xlim = c(33.9, 41.9), ylim = c(-4.7, 5.0), expand = FALSE) +
  labs(
    title    = "Spatial Logistic Regression (Lag-Augmented)",
    subtitle = sprintf(
      "Risk accounting for Neighbourhood Clustering\nAUC = %.4f  |  McFadden R2 = %.4f  |  AIC = %.1f",
      auc_spatial, spatial_mcfadden_r2, AIC(model_spatial_logit)
    ),
    x = "Longitude", y = "Latitude"
  ) +
  map_theme


# ── MAP 3: Difference Map ────────────────────────────────────
p3 <- ggplot() +
  geom_sf(data = subcounties,
          fill = "grey93", color = "grey60", linewidth = 0.2) +
  geom_sf(data = ken_border,
          fill = NA, color = "black", linewidth = 0.6) +
  geom_point(
    data  = model_data_scaled,
    aes(x = Longitude, y = Latitude, color = prob_diff),
    alpha = 0.65, size = 0.9, shape = 16
  ) +
  scale_color_gradient2(
    low      = "#2166AC",
    mid      = "white",
    high     = "#B2182B",
    midpoint = 0,
    name     = "Spatial - Standard\nProbability"
  ) +
  coord_sf(xlim = c(33.9, 41.9), ylim = c(-4.7, 5.0), expand = FALSE) +
  labs(
    title    = "Spatial Adjustment Map",
    subtitle = "Difference: Spatial minus Standard predicted probability\nRed = spatial raises risk  |  Blue = spatial lowers risk",
    x = "Longitude", y = "Latitude"
  ) +
  map_theme


# ── PLOT 4: ROC Comparison ───────────────────────────────────
# FIX: build label strings as plain variables FIRST,
#      then name the colour vector — never use sprintf() inside c() as a name

label_std     <- paste0("Standard Logistic (AUC = ", round(auc_std,     4), ")")
label_spatial <- paste0("Spatial Logistic  (AUC = ", round(auc_spatial, 4), ")")

roc_df <- bind_rows(
  data.frame(
    FPR   = 1 - roc_std$specificities,
    TPR   = roc_std$sensitivities,
    Model = label_std
  ),
  data.frame(
    FPR   = 1 - roc_spatial$specificities,
    TPR   = roc_spatial$sensitivities,
    Model = label_spatial
  )
)

roc_colors        <- c("#2166AC", "#B2182B")
names(roc_colors) <- c(label_std, label_spatial)

p4 <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Model)) +
  geom_line(linewidth = 1.2, alpha = 0.9) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey55", linewidth = 0.8) +
  scale_color_manual(values = roc_colors) +
  labs(
    title    = "ROC Curve Comparison",
    subtitle = "Standard vs. Spatial Logistic Regression",
    x        = "1 - Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)",
    color    = "Model"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle   = element_text(hjust = 0.5, color = "gray35"),
    legend.position = "bottom",
    legend.title    = element_blank(),
    legend.text     = element_text(size = 9),
    plot.background = element_rect(fill = "white", color = NA)
  )


# ── PLOT 5: Coefficient Comparison ───────────────────────────
coef_std <- as.data.frame(summary(model_logit)$coefficients) %>%
  rownames_to_column("Variable") %>%
  filter(Variable != "(Intercept)") %>%
  mutate(
    CI_Low = Estimate - 1.96 * `Std. Error`,
    CI_Hi  = Estimate + 1.96 * `Std. Error`,
    Model  = "Standard Logistic"
  )

coef_sp <- as.data.frame(summary(model_spatial_logit)$coefficients) %>%
  rownames_to_column("Variable") %>%
  filter(!Variable %in% c("(Intercept)", "lag_presence")) %>%
  mutate(
    CI_Low = Estimate - 1.96 * `Std. Error`,
    CI_Hi  = Estimate + 1.96 * `Std. Error`,
    Model  = "Spatial Logistic"
  )

coef_all <- bind_rows(coef_std, coef_sp) %>%
  rename(P_Value = `Pr(>|z|)`) %>%
  mutate(
    Sig = case_when(
      P_Value < 0.001 ~ "***",
      P_Value < 0.01  ~ "**",
      P_Value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  )

p5 <- ggplot(coef_all,
  aes(x     = reorder(Variable, Estimate),
      y     = Estimate,
      ymin  = CI_Low,
      ymax  = CI_Hi,
      color = Model,
      shape = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.8) +
  geom_pointrange(
    position  = position_dodge(width = 0.55),
    linewidth = 0.85,
    size      = 0.55
  ) +
  geom_text(
    aes(label = Sig, y = CI_Hi),
    position = position_dodge(width = 0.55),
    vjust = -0.5, size = 3.2, color = "black"
  ) +
  scale_color_manual(
    values = c("Standard Logistic" = "#2166AC",
               "Spatial Logistic"  = "#B2182B")
  ) +
  coord_flip() +
  labs(
    title    = "Coefficient Comparison",
    subtitle = "Standard vs. Spatial Logistic  |  95% CI shown",
    x        = "Covariate (Scaled)",
    y        = "Log-Odds Coefficient",
    color    = "Model", shape = "Model",
    caption  = "*** p<0.001  ** p<0.01  * p<0.05  ns = not significant"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle   = element_text(hjust = 0.5, color = "gray35"),
    legend.position = "bottom",
    plot.background = element_rect(fill = "white", color = NA)
  )


# ============================================================
# STEP 9: COMBINED FIGURES
# ============================================================

# Primary 2-panel — exact replica of teacher's layout, corrected
main_plot <- p1 + p2 +
  plot_annotation(
    title    = "Visceral Leishmaniasis Risk in Kenya (2020-2025)",
    subtitle = "Standard vs. Spatial Logistic Regression  |  K-Nearest Neighbours (k = 5) spatial weights",
    caption  = paste0(
      "Standard: AUC = ", round(auc_std, 4),
      "  |  Spatial: AUC = ", round(auc_spatial, 4),
      "  |  Spatial lag of Presence added as predictor in spatial model"
    ),
    theme = theme(
      plot.title      = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle   = element_text(size = 11, color = "grey30", hjust = 0.5),
      plot.caption    = element_text(size = 9,  color = "grey50", hjust = 0.5),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

print(main_plot)

# Full 5-panel dashboard
full_dashboard <- (p1 | p2 | p3) / (p4 | p5) +
  plot_annotation(
    title    = "Visceral Leishmaniasis - Logistic & Spatial Logistic Regression (Kenya 2020-2025)",
    subtitle = "Top row: predicted probability maps  |  Bottom row: model diagnostics",
    caption  = paste0(
      "Standard AUC = ", round(auc_std, 4),
      "  |  Spatial AUC = ", round(auc_spatial, 4),
      "  |  Moran's I (Standard residuals) p = ", format(moran_std$p.value,     digits = 3),
      "  |  Moran's I (Spatial residuals)  p = ", format(moran_spatial$p.value, digits = 3)
    ),
    theme = theme(
      plot.title      = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle   = element_text(size = 11, color = "grey35", hjust = 0.5),
      plot.caption    = element_text(size = 9,  color = "grey55", hjust = 0.5),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

print(full_dashboard)


# ============================================================
# STEP 10: SAVE OUTPUTS
# ============================================================

ggsave("VL_Kenya_LogisticVsSpatial_2Panel.png",
       main_plot,
       width = 16, height = 8, dpi = 300, bg = "white")

ggsave("VL_Kenya_LogisticVsSpatial_Dashboard.png",
       full_dashboard,
       width = 20, height = 14, dpi = 300, bg = "white")

cat("\n============================================================\n")
cat("Saved: VL_Kenya_LogisticVsSpatial_2Panel.png\n")
cat("Saved: VL_Kenya_LogisticVsSpatial_Dashboard.png\n")
cat("============================================================\n")
