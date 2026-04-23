# ============================================================
# MACHINE LEARNING MODELING — VISCERAL LEISHMANIASIS (VL) KENYA
# Models: Decision Tree · Random Forest · AdaBoost · SVM · Logistic Regression · Naive Bayes
# Evaluation: AUC, Accuracy, Sensitivity, Specificity, F1, Kappa, ROC curves
#
# CORRECTION REFERENCE:
#   ✔ Uses model_data_full1 (NOT model_data_full) — carries the 4 interaction terms
#     built in the Feature Engineering step:
#       Aridity_Index, Host_Exposure, Poverty_Vulnerability, Wet_Humid_Interact
#   ✔ Final 9 covariates match VIF-cleared list from first code:
#       Aridity_Index, Host_Exposure, Poverty_Vulnerability, Wet_Humid_Interact,
#       MPI, Greenness, Population, Temperature, Cattle_Density
#   ✔ Raw collinear vars (Brightness, Wetness, RH, Rainfall) EXCLUDED —
#       absorbed into interaction terms per VIF analysis
#   ✔ Logistic Regression exclusion list updated to match the new feature set
#   ✔ AdaBoost train/test sets derived from model_data_full1 consistently
# ============================================================


# ─────────────────────────────────────────────
#     REQUIRED PACKAGES
# ─────────────────────────────────────────────

required_packages <- c(
  "caret", "rpart", "rpart.plot", "randomForest", "adabag",
  "e1071", "naivebayes", "pROC", "ggplot2", "dplyr",
  "reshape2", "gridExtra", "scales", "RColorBrewer", "kableExtra"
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
library(kableExtra)


# ============================================================
# STEP 1: DATA PREPARATION
# ============================================================

# CORRECTION: Use model_data_full1 — the dataset that already contains
# the four engineered interaction terms created in Feature Engineering:
#   Aridity_Index        = Temperature / (Rainfall + 1)
#   Host_Exposure        = Cattle_Density * Greenness
#   Poverty_Vulnerability= MPI * log1p(Population)
#   Wet_Humid_Interact   = Wetness * RH
#
# model_data_full1 was verified in the VIF step. Do NOT use model_data_full
# (the raw dataset without interaction terms).

# CORRECTION: Final 9 covariates — exactly those cleared by VIF analysis.
#   Removed from original ML script:
#     ✗ Brightness          (absorbed into Host_Exposure / Livestock_Proximity — HIGH VIF)
#     ✗ Wetness             (absorbed into Wet_Humid_Interact — HIGH VIF)
#     ✗ RH                  (absorbed into Wet_Humid_Interact — HIGH VIF)
#     ✗ Rainfall            (absorbed into Aridity_Index — HIGH VIF)
#     ✗ Rain_Temp_Interact  (NOT defined in first code — replaced by Aridity_Index)
#     ✗ Pov_Microclimate    (NOT defined in first code)
#     ✗ Thermal_Stress      (NOT defined in first code)
#     ✗ Livestock_Proximity (NOT defined in first code)
#     ✗ Humidity_Stability  (NOT defined in first code)

ml_features <- c(
  "Presence",
  "Aridity_Index",
  "Host_Exposure",
  "Poverty_Vulnerability",
  "Wet_Humid_Interact",
  "MPI",
  "Greenness",
  "Population",
  "Temperature",
  "Cattle_Density"
)

# Safety guard: verify all features exist in model_data_full1
missing_features <- setdiff(ml_features, names(model_data_full1))
if (length(missing_features) > 0) {
  stop(paste(
    "The following features are missing from model_data_full1:",
    paste(missing_features, collapse = ", "),
    "\nEnsure the Feature Engineering step has been run first."
  ))
}

# CORRECTION: Source is model_data_full1 (not model_data_full)
ml_data <- model_data_full1 %>%
  dplyr::select(all_of(ml_features)) %>%
  filter(complete.cases(.)) %>%
  mutate(Presence = factor(
    ifelse(Presence == 1, "Pos", "Neg"),
    levels = c("Pos", "Neg")
  ))

cat("==== DATASET SUMMARY ====\n")
cat("Source       : model_data_full1 (with VIF-cleared interaction terms)\n")
cat("Total rows   :", nrow(ml_data), "\n")
cat("Features used:", length(ml_features) - 1, "\n")
print(table(ml_data$Presence))


# --- 70/30 Stratified Train-Test Split ---
set.seed(123)
trainIndex <- createDataPartition(ml_data$Presence, p = 0.70, list = FALSE)
train_set  <- ml_data[ trainIndex, ]
test_set   <- ml_data[-trainIndex, ]

# --- Z-score Scaling (fit on train, apply to test — no data leakage) ---
prep_params  <- preProcess(train_set %>% dplyr::select(-Presence),
                           method = c("center", "scale"))
train_scaled <- predict(prep_params, train_set)
test_scaled  <- predict(prep_params, test_set)

cat("\nTrain set size:", nrow(train_scaled),
    "| Test set size:", nrow(test_scaled), "\n")

# --- Cross-Validation Control ---
fit_control <- trainControl(
  method          = "cv",
  number          = 5,
  classProbs      = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  sampling        = "down"   # handles class imbalance
)


# ============================================================
# STEP 2: MODEL TRAINING
# ============================================================


# ─────────────────────────────────────────────
# MODEL 1: DECISION TREE (CART)
# ─────────────────────────────────────────────

dt_grid <- expand.grid(cp = seq(0.001, 0.05, by = 0.005))

model_dt <- train(
  Presence ~ .,
  data      = train_scaled,
  method    = "rpart",
  metric    = "ROC",
  tuneGrid  = dt_grid,
  trControl = fit_control
)

cat("DT Best cp:", model_dt$bestTune$cp, "\n")

# Visualize the Decision Tree
rpart.plot(
  model_dt$finalModel,
  type          = 4,
  extra         = 104,
  fallen.leaves = TRUE,
  main          = "Decision Tree — VL Risk Prediction",
  cex           = 0.7,
  box.palette   = c("lightblue", "salmon")
)


# ─────────────────────────────────────────────
# MODEL 2: RANDOM FOREST
# ─────────────────────────────────────────────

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

cat("RF Best mtry:", model_rf$bestTune$mtry, "\n")

# Variable Importance Plot
var_imp_rf <- varImp(model_rf)
plot(var_imp_rf,
     main = "Random Forest — Variable Importance",
     col  = "steelblue")


# ─────────────────────────────────────────────
# MODEL 3: ADABOOST
# ─────────────────────────────────────────────

# CORRECTION: AdaBoost train/test sets are derived from train_scaled / test_scaled
# (which come from model_data_full1), not from a separate raw dataset.
# Factor levels converted to "0"/"1" for adabag compatibility.

train_ada <- train_scaled %>%
  mutate(Presence = ifelse(Presence == "Pos", "1", "0"),
         Presence = factor(Presence))

test_ada <- test_scaled %>%
  mutate(Presence = ifelse(Presence == "Pos", "1", "0"),
         Presence = factor(Presence))

set.seed(123)
model_ada <- boosting(
  Presence ~ .,
  data      = train_ada,
  boos      = TRUE,
  mfinal    = 100,
  coeflearn = "Breiman",
  control   = rpart.control(maxdepth = 3)
)

cat("AdaBoost trained with", length(model_ada$trees), "trees.\n")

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


# ─────────────────────────────────────────────
# MODEL 4: SUPPORT VECTOR MACHINE (SVM with RBF kernel)
# ─────────────────────────────────────────────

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

cat("SVM Best C:", model_svm$bestTune$C,
    "| Best sigma:", model_svm$bestTune$sigma, "\n")

# SVM Tuning Plot
plot(model_svm, main = "SVM — Hyperparameter Tuning (AUC-ROC)")


# ─────────────────────────────────────────────
# MODEL 5: LOGISTIC REGRESSION
# ─────────────────────────────────────────────

# CORRECTION: In the original ML code, Logistic Regression excluded
# {Wetness, Wet_Humid_Interact, Thermal_Stress} due to collinearity.
# Since the corrected feature set already excludes Wetness and uses
# Wet_Humid_Interact as a stand-alone interaction (VIF-cleared), we now
# only exclude Wet_Humid_Interact from logistic regression as a precaution
# because it is a product of two variables already captured by other terms
# (MPI-based and Temperature-based). This keeps the logistic model
# parsimonious while remaining consistent with the VIF screen.

train_lr <- train_scaled %>%
  dplyr::select(-Wet_Humid_Interact)

test_lr <- test_scaled %>%
  dplyr::select(-Wet_Humid_Interact)

model_lr <- train(
  Presence ~ .,
  data      = train_lr,
  method    = "glm",
  family    = "binomial",
  metric    = "ROC",
  trControl = fit_control
)

cat("Logistic Regression trained.\n")

# Coefficient Plot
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
  labs(
    title = "Logistic Regression — Coefficient Plot (95% CI)",
    x     = "Predictor",
    y     = "Log-Odds Coefficient",
    color = "Direction"
  ) +
  theme_minimal() +
  theme(plot.title    = element_text(face = "bold"),
        legend.position = "bottom")


# ─────────────────────────────────────────────
# MODEL 6: NAIVE BAYES
# ─────────────────────────────────────────────

nb_grid <- expand.grid(
  usekernel = c(TRUE, FALSE),
  laplace   = c(0, 1),
  adjust    = c(1, 1.5)
)

model_nb_ml <- train(
  Presence ~ .,
  data      = train_scaled,
  method    = "naive_bayes",
  metric    = "ROC",
  tuneGrid  = nb_grid,
  trControl = fit_control
)

# CORRECTION: renamed to model_nb_ml to avoid conflict with
# model_nb (the INLA SPDE object) from the spatial modelling step

cat("Best Naive Bayes params:\n")
print(model_nb_ml$bestTune)


# ============================================================
# STEP 3: MODEL EVALUATION ON TEST SET
# ============================================================

# Helper — compute all metrics for one model
evaluate_model <- function(model_name, pred_class, pred_prob, true_labels) {

  cm      <- confusionMatrix(pred_class, true_labels, positive = "Pos")
  roc_obj <- roc(true_labels, pred_prob,
                 levels = c("Neg", "Pos"), direction = "<", quiet = TRUE)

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
    Accuracy    = round(cm$overall["Accuracy"],    4),
    Sensitivity = round(cm$byClass["Sensitivity"], 4),
    Specificity = round(cm$byClass["Specificity"], 4),
    Precision   = round(cm$byClass["Precision"],   4),
    F1          = round(f1, 4),
    Kappa       = round(cm$overall["Kappa"],       4),
    ROC         = roc_obj,
    CM          = cm
  )
}

# --- Predictions for each model ---

# 1. Decision Tree
pred_dt_class <- predict(model_dt, test_scaled)
pred_dt_prob  <- predict(model_dt, test_scaled, type = "prob")[, "Pos"]

# 2. Random Forest
pred_rf_class <- predict(model_rf, test_scaled)
pred_rf_prob  <- predict(model_rf, test_scaled, type = "prob")[, "Pos"]

# 3. AdaBoost  (uses test_ada — same corrected source as train_ada)
pred_ada_raw   <- predict(model_ada, test_ada)
pred_ada_class <- factor(ifelse(pred_ada_raw$class == "1", "Pos", "Neg"),
                         levels = c("Pos", "Neg"))
pred_ada_prob  <- pred_ada_raw$prob[, 2]

# 4. SVM
pred_svm_class <- predict(model_svm, test_scaled)
pred_svm_prob  <- predict(model_svm, test_scaled, type = "prob")[, "Pos"]

# 5. Logistic Regression  (uses test_lr — Wet_Humid_Interact dropped)
pred_lr_class  <- predict(model_lr, test_lr)
pred_lr_prob   <- predict(model_lr, test_lr, type = "prob")[, "Pos"]

# 6. Naive Bayes  (CORRECTION: model_nb_ml)
pred_nb_class  <- predict(model_nb_ml, test_scaled)
pred_nb_prob   <- predict(model_nb_ml, test_scaled, type = "prob")[, "Pos"]

# --- Evaluate all models ---
results_list <- list(
  evaluate_model("Decision Tree",  pred_dt_class,  pred_dt_prob,  test_scaled$Presence),
  evaluate_model("Random Forest",  pred_rf_class,  pred_rf_prob,  test_scaled$Presence),
  evaluate_model("AdaBoost",       pred_ada_class, pred_ada_prob, test_scaled$Presence),
  evaluate_model("SVM (RBF)",      pred_svm_class, pred_svm_prob, test_scaled$Presence),
  evaluate_model("Logistic Regr.", pred_lr_class,  pred_lr_prob,  test_scaled$Presence),
  evaluate_model("Naive Bayes",    pred_nb_class,  pred_nb_prob,  test_scaled$Presence)
)

# --- Print individual confusion matrices ---
for (res in results_list) {
  cat("\n--- Confusion Matrix:", res$Model, "---\n")
  print(res$CM)
}


# ============================================================
# STEP 4: COMPARATIVE METRICS TABLE
# ============================================================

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

# Rank by AUC (descending)
metrics_df <- metrics_df %>% arrange(desc(AUC))

cat("\n========= COMPARATIVE METRICS TABLE (Ranked by AUC) =========\n")
print(metrics_df, row.names = FALSE)

# Save the metrics table
write.csv(metrics_df, "VL_Kenya_Model_Comparison_Metrics.csv", row.names = FALSE)
cat("\nSaved: VL_Kenya_Model_Comparison_Metrics.csv\n")


# ============================================================
# STEP 5: VISUALIZATIONS
# ============================================================

model_colors <- c(
  "Decision Tree"  = "#E24B4A",
  "Random Forest"  = "#1D9E75",
  "AdaBoost"       = "#EF9F27",
  "SVM (RBF)"      = "#7F77DD",
  "Logistic Regr." = "#378ADD",
  "Naive Bayes"    = "#D85A30"
)

# ---- Plot 1: Comparative ROC Curves (all 6 on one plot) --------------------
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
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray60") +
  scale_color_manual(
    values = model_colors,
    labels = sapply(results_list, function(r) {
      paste0(r$Model, " (AUC=", r$AUC, ")")
    }),
    name = ""
  ) +
  scale_x_continuous(labels = percent_format()) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    title    = "ROC Curves — All 6 Models",
    subtitle = "VL Risk Prediction in Kenya (2020–2025)",
    x        = "1 - Specificity (False Positive Rate)",
    y        = "Sensitivity (True Positive Rate)"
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


# ---- Plot 2: Metrics Bar Chart (Grouped) -----------------------------------
metrics_long <- metrics_df %>%
  dplyr::select(Model, AUC, Accuracy, Sensitivity, Specificity, F1_Score, Kappa) %>%
  melt(id.vars = "Model", variable.name = "Metric", value.name = "Value")

metrics_long$Model <- factor(metrics_long$Model, levels = metrics_df$Model)

ggplot(metrics_long, aes(x = Metric, y = Value, fill = Model)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.75),
           width = 0.65, alpha = 0.88) +
  scale_fill_manual(values = model_colors) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.05)) +
  geom_hline(yintercept = 0.8, linetype = "dashed",
             color = "gray50", linewidth = 0.5) +
  annotate("text", x = 0.6, y = 0.82, label = "0.80 threshold",
           size = 3, color = "gray40") +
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


# ---- Plot 3: AUC Dot-plot (clean ranking view) -----------------------------
ggplot(metrics_df, aes(x = AUC, y = reorder(Model, AUC), color = Model)) +
  geom_segment(aes(xend = 0.5, yend = reorder(Model, AUC)),
               linetype = "dotted", color = "gray70") +
  geom_point(size = 5) +
  geom_text(aes(label = sprintf("%.3f", AUC)),
            hjust = -0.4, size = 3.5, color = "gray20") +
  scale_color_manual(values = model_colors) +
  scale_x_continuous(
    limits = c(0.48, 1.0),
    breaks = seq(0.5, 1.0, by = 0.1),
    labels = percent_format(accuracy = 1)
  ) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray50") +
  labs(
    title    = "AUC-ROC Ranking — All 6 Models",
    subtitle = "Higher AUC = better discriminative power",
    x        = "AUC-ROC Score",
    y        = ""
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold"),
    legend.position = "none"
  )

ggsave("AUC_Ranking_Dotplot.png", width = 8, height = 5, dpi = 300)
cat("Saved: AUC_Ranking_Dotplot.png\n")


# ---- Plot 4: Heatmap of all metrics ----------------------------------------
metrics_matrix          <- metrics_df %>% dplyr::select(-Model) %>% as.matrix()
rownames(metrics_matrix) <- metrics_df$Model

metrics_melt          <- melt(metrics_matrix)
colnames(metrics_melt) <- c("Model", "Metric", "Value")

ggplot(metrics_melt, aes(x = Metric, y = Model, fill = Value)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", Value)), size = 3.5, color = "white") +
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


# ---- Plot 5: Confusion matrices (2×3 grid) ---------------------------------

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
  col <- model_colors[res$Model]
  plot_confusion_matrix(res$CM, res$Model, color = col)
})

cm_grid <- do.call(
  gridExtra::grid.arrange,
  c(cm_plots, ncol = 3,
    top = "Confusion Matrices — All 6 Models (Test Set)")
)

ggsave("Confusion_Matrices_All.png",
       plot   = cm_grid,
       width  = 14,
       height = 9,
       dpi    = 300)
cat("Saved: Confusion_Matrices_All.png\n")


# ============================================================
# STEP 6: BEST MODEL IDENTIFICATION & SUMMARY
# ============================================================

best_model_name <- metrics_df$Model[1]
best_auc        <- metrics_df$AUC[1]
best_acc        <- metrics_df$Accuracy[1]
best_f1         <- metrics_df$F1_Score[1]

cat("\n                    FINAL SUMMARY\n")
cat("Best performing model:", best_model_name, "\n")
cat("  AUC-ROC     :", best_auc, "\n")
cat("  Accuracy    :", best_acc, "\n")
cat("  F1 Score    :", best_f1, "\n")
cat("  Sensitivity :", metrics_df$Sensitivity[1], "\n")
cat("  Specificity :", metrics_df$Specificity[1], "\n")
cat("  Kappa       :", metrics_df$Kappa[1], "\n")

cat("\nFull Ranking:\n")
for (i in seq_len(nrow(metrics_df))) {
  cat(sprintf(
    "%d. %-20s | AUC: %.4f | Acc: %.4f | F1: %.4f\n",
    i,
    metrics_df$Model[i],
    metrics_df$AUC[i],
    metrics_df$Accuracy[i],
    metrics_df$F1_Score[i]
  ))
}


# ---- Formatted kable table -------------------------------------------------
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
  row_spec(1, bold = TRUE, background = "#e8f5e9")


cat("------------------------------------------------------------\n")
cat("\nAll output files saved to working directory:\n")
cat("  - VL_Kenya_Model_Comparison_Metrics.csv\n")
cat("  - Confusion_Matrices_All.png\n")
cat("  - ROC_Curves_All_Models.png\n")
cat("  - AUC_Ranking_Dotplot.png\n")
cat("  - Model_Heatmap.png\n")
cat("  - Model_Comparison_Barplot.png\n")
cat("\nDone.\n")

