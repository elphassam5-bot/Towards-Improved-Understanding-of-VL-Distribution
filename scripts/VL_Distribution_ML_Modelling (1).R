################################################################################
##  VISCERAL LEISHMANIASIS (VL) — DISTRIBUTION MODELLING
##  Kenya | 2020–2025 | All Six ML Models | Full Evaluation Suite
##  Author: Built on your existing pipeline
##  Requirements: model_data_full must already exist in your R environment
##                (output of Phase 2 pseudo-absence preparation)
################################################################################


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 0: LOAD ALL REQUIRED PACKAGES
# ─────────────────────────────────────────────────────────────────────────────

required_packages <- c(
  "caret", "rpart", "rpart.plot", "randomForest", "adabag",
  "e1071", "naivebayes", "pROC", "ggplot2", "dplyr",
  "reshape2", "gridExtra", "scales", "RColorBrewer",
  "viridis", "ggthemes", "cowplot", "knitr"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  library(pkg, character.only = TRUE)
}

cat("\n✅ All packages loaded successfully.\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 1: DATA PREPARATION
# ─────────────────────────────────────────────────────────────────────────────

## 1.1 Define modelling features
ml_features <- c(
  "Presence", "Population", "Cattle_Density", "MPI",
  "Total_Displaced", "Brightness", "Greenness",
  "Rainfall", "Temperature", "RH", "Wetness",
  "Rain_Temp_Interact", "Wet_Humid_Interact"
)

## 1.2 Add interaction terms if not already present
if (!"Rain_Temp_Interact" %in% names(model_data_full)) {
  model_data_full <- model_data_full %>%
    mutate(
      Rain_Temp_Interact = Rainfall * Temperature,
      Wet_Humid_Interact = Wetness * RH
    )
}

## 1.3 Build clean ML dataset
available_features <- intersect(ml_features, names(model_data_full))

ml_data <- model_data_full %>%
  dplyr::select(all_of(available_features)) %>%
  filter(complete.cases(.)) %>%
  mutate(Presence = factor(
    ifelse(Presence == 1, "Pos", "Neg"),
    levels = c("Pos", "Neg")
  ))

cat("\n==== DATASET SUMMARY ====\n")
cat("Total rows:", nrow(ml_data), "\n")
print(table(ml_data$Presence))


## 1.4 Stratified 70/30 train-test split
set.seed(123)
trainIndex  <- createDataPartition(ml_data$Presence, p = 0.70, list = FALSE)
train_set   <- ml_data[trainIndex, ]
test_set    <- ml_data[-trainIndex, ]

## 1.5 Z-score scaling (fit on train only — prevents data leakage)
prep_params  <- preProcess(train_set %>% dplyr::select(-Presence),
                           method = c("center", "scale"))
train_scaled <- predict(prep_params, train_set)
test_scaled  <- predict(prep_params, test_set)

cat("\nTrain set:", nrow(train_scaled), "rows  |  Test set:", nrow(test_scaled), "rows\n")
cat("Class balance (train):\n"); print(table(train_scaled$Presence))

## 1.6 Cross-validation control (5-fold, downsampling for imbalance)
fit_control <- trainControl(
  method          = "cv",
  number          = 5,
  classProbs      = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final",
  sampling        = "down"
)


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 2: TRAIN ALL SIX MODELS
# ─────────────────────────────────────────────────────────────────────────────

predictor_formula <- as.formula(
  paste("Presence ~", paste(setdiff(available_features, "Presence"), collapse = " + "))
)

## ── Model 1: DECISION TREE ──────────────────────────────────────────────────
cat("\n[1/6] Training Decision Tree...\n")
set.seed(123)
model_dt <- train(
  predictor_formula,
  data      = train_scaled,
  method    = "rpart",
  trControl = fit_control,
  metric    = "ROC",
  tuneLength = 10
)
cat("  ✅ Decision Tree trained | Best CP:", model_dt$bestTune$cp, "\n")


## ── Model 2: RANDOM FOREST ──────────────────────────────────────────────────
cat("\n[2/6] Training Random Forest...\n")
set.seed(123)
model_rf <- train(
  predictor_formula,
  data      = train_scaled,
  method    = "rf",
  trControl = fit_control,
  metric    = "ROC",
  importance = TRUE,
  tuneGrid  = expand.grid(mtry = c(2, 4, 6, 8))
)
cat("  ✅ Random Forest trained | Best mtry:", model_rf$bestTune$mtry, "\n")


## ── Model 3: ADABOOST ───────────────────────────────────────────────────────
cat("\n[3/6] Training AdaBoost...\n")
set.seed(123)
model_ada <- train(
  predictor_formula,
  data      = train_scaled,
  method    = "AdaBoost.M1",
  trControl = fit_control,
  metric    = "ROC",
  tuneGrid  = expand.grid(
    mfinal = c(50, 100, 150),
    maxdepth = c(1, 2, 3),
    coeflearn = "Breiman"
  )
)
cat("  ✅ AdaBoost trained\n")


## ── Model 4: SUPPORT VECTOR MACHINE ─────────────────────────────────────────
cat("\n[4/6] Training Support Vector Machine (RBF kernel)...\n")
set.seed(123)
model_svm <- train(
  predictor_formula,
  data      = train_scaled,
  method    = "svmRadial",
  trControl = fit_control,
  metric    = "ROC",
  tuneLength = 5,
  preProcess = NULL   # already scaled
)
cat("  ✅ SVM trained | Best C:", model_svm$bestTune$C, "| Sigma:", model_svm$bestTune$sigma, "\n")


## ── Model 5: LOGISTIC REGRESSION ─────────────────────────────────────────────
cat("\n[5/6] Training Logistic Regression...\n")
set.seed(123)
model_lr <- train(
  predictor_formula,
  data      = train_scaled,
  method    = "glm",
  family    = "binomial",
  trControl = fit_control,
  metric    = "ROC"
)
cat("  ✅ Logistic Regression trained\n")


## ── Model 6: NAÏVE BAYES ──────────────────────────────────────────────────
cat("\n[6/6] Training Naïve Bayes...\n")
set.seed(123)
model_nb <- train(
  predictor_formula,
  data      = train_scaled,
  method    = "naive_bayes",
  trControl = fit_control,
  metric    = "ROC",
  tuneGrid  = expand.grid(
    laplace    = c(0, 0.5, 1),
    usekernel  = c(FALSE, TRUE),
    adjust     = 1
  )
)
cat("  ✅ Naïve Bayes trained\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 3: PREDICTIONS & PROBABILITY SCORES ON TEST SET
# ─────────────────────────────────────────────────────────────────────────────

model_list  <- list(
  "Decision Tree"   = model_dt,
  "Random Forest"   = model_rf,
  "AdaBoost"        = model_ada,
  "SVM"             = model_svm,
  "Logistic Reg."   = model_lr,
  "Naïve Bayes"     = model_nb
)

# Storage lists
pred_class <- list()
pred_prob  <- list()

for (nm in names(model_list)) {
  pred_class[[nm]] <- predict(model_list[[nm]], newdata = test_scaled)
  pred_prob[[nm]]  <- predict(model_list[[nm]], newdata = test_scaled, type = "prob")[, "Pos"]
}

cat("\n✅ All predictions generated.\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 4: COMPUTE FULL EVALUATION METRICS
# ─────────────────────────────────────────────────────────────────────────────

compute_metrics <- function(actual, predicted_class, predicted_prob, model_name) {
  cm      <- confusionMatrix(predicted_class, actual, positive = "Pos")
  roc_obj <- roc(as.numeric(actual == "Pos"), predicted_prob, quiet = TRUE)

  data.frame(
    Model       = model_name,
    Accuracy    = round(cm$overall["Accuracy"],    4),
    Sensitivity = round(cm$byClass["Sensitivity"], 4),
    Specificity = round(cm$byClass["Specificity"], 4),
    Precision   = round(cm$byClass["Precision"],   4),
    F1_Score    = round(cm$byClass["F1"],          4),
    Kappa       = round(cm$overall["Kappa"],       4),
    AUC         = round(auc(roc_obj),              4),
    stringsAsFactors = FALSE
  )
}

metrics_list <- lapply(names(model_list), function(nm) {
  compute_metrics(
    actual           = test_scaled$Presence,
    predicted_class  = pred_class[[nm]],
    predicted_prob   = pred_prob[[nm]],
    model_name       = nm
  )
})

metrics_df <- bind_rows(metrics_list)
metrics_df <- metrics_df %>% arrange(desc(AUC))

cat("\n\n══════════════════════════════════════════════════════\n")
cat("  VL DISTRIBUTION MODEL — FULL EVALUATION METRICS\n")
cat("══════════════════════════════════════════════════════\n")
print(metrics_df, row.names = FALSE)

write.csv(metrics_df, "VL_Model_Performance_Metrics.csv", row.names = FALSE)
cat("\n📁 Metrics saved: VL_Model_Performance_Metrics.csv\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 5: CONFUSION MATRICES — ALL SIX MODELS
# ─────────────────────────────────────────────────────────────────────────────

plot_confusion_matrix <- function(actual, predicted, model_name) {
  cm_table <- as.data.frame(table(Predicted = predicted, Actual = actual))

  ggplot(cm_table, aes(x = Actual, y = Predicted, fill = Freq)) +
    geom_tile(color = "white", linewidth = 1.2) +
    geom_text(aes(label = Freq), size = 7, fontface = "bold", color = "white") +
    scale_fill_gradient(low = "#1a1a2e", high = "#e63946", name = "Count") +
    labs(
      title    = model_name,
      subtitle = "Confusion Matrix",
      x        = "Actual Class",
      y        = "Predicted Class"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title       = element_text(face = "bold", size = 14, hjust = 0.5),
      plot.subtitle    = element_text(size = 11, hjust = 0.5, color = "grey50"),
      panel.grid       = element_blank(),
      axis.text        = element_text(size = 12, face = "bold"),
      legend.position  = "right"
    )
}

cm_plots <- lapply(names(model_list), function(nm) {
  plot_confusion_matrix(test_scaled$Presence, pred_class[[nm]], nm)
})

png("VL_Confusion_Matrices_All_Models.png", width = 1800, height = 1200, res = 150)
grid.arrange(grobs = cm_plots, ncol = 3,
             top = grid::textGrob(
               "VL Distribution Models — Confusion Matrices",
               gp = grid::gpar(fontsize = 18, fontface = "bold")
             ))
dev.off()
cat("📁 Saved: VL_Confusion_Matrices_All_Models.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 6: ROC CURVES — ALL SIX MODELS OVERLAID
# ─────────────────────────────────────────────────────────────────────────────

model_colors <- c(
  "Decision Tree" = "#e63946",
  "Random Forest" = "#2a9d8f",
  "AdaBoost"      = "#f4a261",
  "SVM"           = "#457b9d",
  "Logistic Reg." = "#a8dadc",
  "Naïve Bayes"   = "#e9c46a"
)

## Build ROC objects
roc_list <- lapply(names(model_list), function(nm) {
  roc(as.numeric(test_scaled$Presence == "Pos"), pred_prob[[nm]], quiet = TRUE)
})
names(roc_list) <- names(model_list)

## Convert to long ggplot data
roc_df <- bind_rows(lapply(names(roc_list), function(nm) {
  r <- roc_list[[nm]]
  data.frame(
    Model       = nm,
    FPR         = 1 - r$specificities,
    TPR         = r$sensitivities,
    AUC_label   = paste0(nm, " (AUC = ", round(auc(r), 3), ")")
  )
}))

## Merge AUC label
roc_df <- roc_df %>%
  left_join(
    metrics_df %>% dplyr::select(Model, AUC),
    by = "Model"
  ) %>%
  mutate(Label = paste0(Model, "  (AUC = ", AUC, ")"))

png("VL_ROC_Curves_All_Models.png", width = 1400, height = 1100, res = 150)
ggplot(roc_df, aes(x = FPR, y = TPR, color = Model)) +
  geom_line(linewidth = 1.4, alpha = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "grey60", linewidth = 0.8) +
  scale_color_manual(
    values = model_colors,
    labels = setNames(
      paste0(metrics_df$Model, "  (AUC = ", metrics_df$AUC, ")"),
      metrics_df$Model
    )
  ) +
  scale_x_continuous(labels = percent_format(), limits = c(0, 1)) +
  scale_y_continuous(labels = percent_format(), limits = c(0, 1)) +
  labs(
    title    = "ROC Curves — VL Distribution Models",
    subtitle = "Receiver Operating Characteristic | Kenya 2020–2025",
    x        = "False Positive Rate (1 – Specificity)",
    y        = "True Positive Rate (Sensitivity)",
    color    = "Model (AUC)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title      = element_text(face = "bold", size = 18, hjust = 0),
    plot.subtitle   = element_text(size = 13, color = "grey40", hjust = 0),
    legend.position = "bottom",
    legend.text     = element_text(size = 11),
    legend.title    = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.border    = element_rect(color = "grey80", fill = NA, linewidth = 0.5)
  ) +
  guides(color = guide_legend(nrow = 2))
dev.off()
cat("📁 Saved: VL_ROC_Curves_All_Models.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 7: AUC-ROC RANKING BAR CHART
# ─────────────────────────────────────────────────────────────────────────────

png("VL_AUC_Ranking.png", width = 1200, height = 800, res = 150)
ggplot(metrics_df %>% arrange(AUC),
       aes(x = reorder(Model, AUC), y = AUC, fill = Model)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.4f", AUC)), hjust = -0.15,
            fontface = "bold", size = 4.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate("text", x = 0.6, y = 0.515, label = "Random Classifier (AUC = 0.50)",
           color = "red", size = 3.5, hjust = 0) +
  scale_fill_manual(values = unname(model_colors)) +
  scale_y_continuous(limits = c(0, 1.05), labels = percent_format()) +
  coord_flip() +
  labs(
    title    = "AUC-ROC Model Ranking",
    subtitle = "VL Distribution Models | Kenya 2020–2025",
    x        = NULL,
    y        = "Area Under the ROC Curve (AUC)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title      = element_text(face = "bold", size = 17),
    plot.subtitle   = element_text(size = 12, color = "grey40"),
    legend.position = "none",
    panel.grid.major.y = element_blank()
  )
dev.off()
cat("📁 Saved: VL_AUC_Ranking.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 8: PERFORMANCE HEATMAP
# ─────────────────────────────────────────────────────────────────────────────

metrics_long <- metrics_df %>%
  dplyr::select(Model, Accuracy, Sensitivity, Specificity,
                Precision, F1_Score, Kappa, AUC) %>%
  reshape2::melt(id.vars = "Model",
                 variable.name = "Metric",
                 value.name    = "Value")

png("VL_Performance_Heatmap.png", width = 1400, height = 900, res = 150)
ggplot(metrics_long, aes(x = Metric, y = reorder(Model, Value), fill = Value)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.3f", Value)),
            size = 4.2, fontface = "bold",
            color = ifelse(metrics_long$Value > 0.65, "white", "black")) +
  scale_fill_gradientn(
    colors  = c("#fff3e0", "#ffb347", "#e63946", "#6d1a36"),
    limits  = c(0, 1),
    name    = "Score",
    labels  = percent_format()
  ) +
  scale_x_discrete(labels = c(
    Accuracy    = "Accuracy",
    Sensitivity = "Sensitivity\n(Recall)",
    Specificity = "Specificity",
    Precision   = "Precision",
    F1_Score    = "F1 Score",
    Kappa       = "Kappa",
    AUC         = "AUC-ROC"
  )) +
  labs(
    title    = "Model Performance Heatmap — VL Distribution (Kenya)",
    subtitle = "All six ML models ranked by AUC | Darker = Higher Performance",
    x        = NULL,
    y        = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", size = 17, hjust = 0.5),
    plot.subtitle   = element_text(size = 11, color = "grey40", hjust = 0.5),
    axis.text.x     = element_text(size = 11, face = "bold"),
    axis.text.y     = element_text(size = 12, face = "bold"),
    panel.grid      = element_blank(),
    legend.position = "right"
  )
dev.off()
cat("📁 Saved: VL_Performance_Heatmap.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 9: COMPARATIVE MODEL PERFORMANCE — GROUPED BAR CHART
# ─────────────────────────────────────────────────────────────────────────────

## All metrics side-by-side per model
png("VL_Comparative_Performance_BarChart.png", width = 1600, height = 1000, res = 150)
ggplot(metrics_long, aes(x = Model, y = Value, fill = Metric)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7,
           color = "white", linewidth = 0.3) +
  scale_fill_brewer(palette = "Set2", name = "Metric") +
  scale_y_continuous(labels = percent_format(), limits = c(0, 1.05)) +
  geom_hline(yintercept = 0.8, linetype = "dashed",
             color = "grey30", linewidth = 0.6) +
  annotate("text", x = 6.5, y = 0.815, label = "80% threshold",
           size = 3.2, color = "grey30") +
  labs(
    title    = "Comparative Model Performance — All Metrics",
    subtitle = "VL Distribution Modelling | Kenya 2020–2025",
    x        = NULL,
    y        = "Score"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", size = 17),
    plot.subtitle   = element_text(size = 12, color = "grey40"),
    axis.text.x     = element_text(angle = 30, hjust = 1, size = 12, face = "bold"),
    legend.position = "top",
    panel.grid.major.x = element_blank()
  )
dev.off()
cat("📁 Saved: VL_Comparative_Performance_BarChart.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 10: RADAR / SPIDER CHART — TOP 3 MODELS
# ─────────────────────────────────────────────────────────────────────────────

top3_models <- metrics_df$Model[1:3]
radar_metrics <- c("Accuracy", "Sensitivity", "Specificity", "Precision", "F1_Score", "AUC")

radar_data <- metrics_df %>%
  filter(Model %in% top3_models) %>%
  dplyr::select(Model, all_of(radar_metrics))

## Manual radar using ggplot polar coordinates
radar_long <- radar_data %>%
  reshape2::melt(id.vars = "Model", variable.name = "Metric", value.name = "Value")

radar_long$Metric <- factor(radar_long$Metric, levels = radar_metrics)

png("VL_Radar_Chart_Top3_Models.png", width = 1200, height = 1000, res = 150)
ggplot(radar_long, aes(x = Metric, y = Value, color = Model, group = Model)) +
  geom_polygon(aes(fill = Model), alpha = 0.12, linewidth = 1.2) +
  geom_line(linewidth = 1.3) +
  geom_point(size = 3) +
  scale_y_continuous(limits = c(0, 1), labels = percent_format()) +
  scale_color_manual(values = c("#e63946", "#2a9d8f", "#f4a261")) +
  scale_fill_manual(values  = c("#e63946", "#2a9d8f", "#f4a261")) +
  coord_polar() +
  labs(
    title    = "Top 3 Model Comparison — Radar Chart",
    subtitle = "VL Distribution Modelling | Kenya",
    color    = "Model",
    fill     = "Model",
    x        = NULL,
    y        = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle    = element_text(size = 11, color = "grey40", hjust = 0.5),
    axis.text.x      = element_text(size = 12, face = "bold"),
    legend.position  = "bottom",
    panel.grid       = element_line(color = "grey80")
  )
dev.off()
cat("📁 Saved: VL_Radar_Chart_Top3_Models.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 11: RANDOM FOREST — VARIABLE IMPORTANCE
# ─────────────────────────────────────────────────────────────────────────────

if (!is.null(model_rf$finalModel$importance)) {
  imp_df <- as.data.frame(importance(model_rf$finalModel)) %>%
    tibble::rownames_to_column("Feature") %>%
    rename(MeanDecreaseGini = MeanDecreaseGini) %>%
    arrange(desc(MeanDecreaseGini))

  png("VL_RF_Variable_Importance.png", width = 1200, height = 900, res = 150)
  print(
    ggplot(imp_df, aes(x = reorder(Feature, MeanDecreaseGini),
                       y = MeanDecreaseGini, fill = MeanDecreaseGini)) +
      geom_col(color = "white", linewidth = 0.5) +
      scale_fill_viridis_c(option = "plasma", name = "Importance") +
      coord_flip() +
      labs(
        title    = "Random Forest — Variable Importance",
        subtitle = "VL Distribution: Mean Decrease in Gini",
        x        = NULL,
        y        = "Mean Decrease Gini"
      ) +
      theme_minimal(base_size = 13) +
      theme(
        plot.title   = element_text(face = "bold", size = 16),
        plot.subtitle = element_text(size = 12, color = "grey40"),
        legend.position = "right",
        panel.grid.major.y = element_blank()
      )
  )
  dev.off()
  cat("📁 Saved: VL_RF_Variable_Importance.png\n")
}


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 12: DECISION TREE PLOT
# ─────────────────────────────────────────────────────────────────────────────

png("VL_Decision_Tree_Plot.png", width = 1600, height = 1100, res = 150)
rpart.plot(
  model_dt$finalModel,
  type    = 4,
  extra   = 104,
  under   = TRUE,
  fallen.leaves = TRUE,
  main    = "Decision Tree — VL Distribution (Kenya)",
  col     = "white",
  border.col = "black",
  box.col = c("#e63946", "#2a9d8f")[model_dt$finalModel$frame$yval],
  split.col = "black",
  nn.col  = "grey60",
  cex     = 0.85
)
dev.off()
cat("📁 Saved: VL_Decision_Tree_Plot.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 13: CROSS-VALIDATION RESULTS PER MODEL
# ─────────────────────────────────────────────────────────────────────────────

cv_results <- resamples(model_list)

png("VL_CV_Dotplot_ROC.png", width = 1200, height = 800, res = 150)
dotplot(cv_results, metric = "ROC",
        main = "5-Fold CV — AUC-ROC per Model (VL Distribution)")
dev.off()

png("VL_CV_Bwplot_AllMetrics.png", width = 1400, height = 1000, res = 150)
bwplot(cv_results, metric = c("ROC", "Sens", "Spec"),
       main = "5-Fold CV — ROC, Sensitivity, Specificity")
dev.off()

cat("📁 Saved: VL_CV_Dotplot_ROC.png\n")
cat("📁 Saved: VL_CV_Bwplot_AllMetrics.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 14: SPATIAL DISTRIBUTION MAP — BEST MODEL PREDICTIONS
# ─────────────────────────────────────────────────────────────────────────────

best_model_name <- metrics_df$Model[1]
cat("\n🏆 Best model by AUC:", best_model_name, "\n")

# Predict on full dataset (for distribution mapping)
# Reconstruct scaled full data
full_scaled <- predict(prep_params, ml_data %>% dplyr::select(-Presence))
full_scaled$Presence <- ml_data$Presence

full_prob <- predict(model_list[[best_model_name]], newdata = full_scaled, type = "prob")[, "Pos"]

# Recover coordinates from model_data_full (aligned rows)
spatial_pred <- model_data_full %>%
  dplyr::select(Longitude, Latitude) %>%
  filter(complete.cases(model_data_full %>% dplyr::select(all_of(available_features)))) %>%
  mutate(
    VL_Probability = full_prob,
    Presence_Actual = ml_data$Presence
  )

png("VL_Spatial_Distribution_BestModel.png", width = 1400, height = 1100, res = 150)
ggplot() +
  geom_tile(data = spatial_pred, aes(x = Longitude, y = Latitude, fill = VL_Probability),
            width = 0.12, height = 0.12, alpha = 0.8) +
  scale_fill_gradientn(
    colors  = c("#edf2fb", "#a8dadc", "#457b9d", "#1d3557", "#e63946"),
    limits  = c(0, 1),
    name    = "VL Probability",
    labels  = percent_format()
  ) +
  geom_point(
    data = spatial_pred %>% filter(Presence_Actual == "Pos"),
    aes(x = Longitude, y = Latitude),
    color = "red", size = 0.8, alpha = 0.5
  ) +
  coord_sf() +
  labs(
    title    = paste("VL Distribution Map —", best_model_name),
    subtitle = "Predicted probability of VL presence | Kenya 2020–2025\n● Red dots = confirmed VL cases",
    x        = "Longitude",
    y        = "Latitude"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title    = element_text(face = "bold", size = 17),
    plot.subtitle = element_text(size = 11, color = "grey40"),
    legend.position = "right"
  )
dev.off()
cat("📁 Saved: VL_Spatial_Distribution_BestModel.png\n")


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 15: FINAL SUMMARY TABLE
# ─────────────────────────────────────────────────────────────────────────────

cat("\n\n")
cat("╔══════════════════════════════════════════════════════════════════════╗\n")
cat("║         FINAL VL DISTRIBUTION MODEL EVALUATION SUMMARY              ║\n")
cat("╠══════════════════════════════════════════════════════════════════════╣\n")
cat(sprintf("║ %-18s %8s %10s %10s %9s %7s %7s %7s ║\n",
            "Model", "Accuracy", "Sensitiv.", "Specific.", "F1", "Kappa", "AUC", "Rank"))
cat("╠══════════════════════════════════════════════════════════════════════╣\n")

for (i in 1:nrow(metrics_df)) {
  r <- metrics_df[i, ]
  cat(sprintf("║ %-18s %8.4f %10.4f %10.4f %9.4f %7.4f %7.4f %5d  ║\n",
              r$Model, r$Accuracy, r$Sensitivity, r$Specificity,
              r$F1_Score, r$Kappa, r$AUC, i))
}

cat("╚══════════════════════════════════════════════════════════════════════╝\n")

cat("\n\n📁 ALL OUTPUTS SAVED:\n")
cat("  • VL_Model_Performance_Metrics.csv\n")
cat("  • VL_Confusion_Matrices_All_Models.png\n")
cat("  • VL_ROC_Curves_All_Models.png\n")
cat("  • VL_AUC_Ranking.png\n")
cat("  • VL_Performance_Heatmap.png\n")
cat("  • VL_Comparative_Performance_BarChart.png\n")
cat("  • VL_Radar_Chart_Top3_Models.png\n")
cat("  • VL_RF_Variable_Importance.png\n")
cat("  • VL_Decision_Tree_Plot.png\n")
cat("  • VL_CV_Dotplot_ROC.png\n")
cat("  • VL_CV_Bwplot_AllMetrics.png\n")
cat("  • VL_Spatial_Distribution_BestModel.png\n")
cat("\n✅ VL DISTRIBUTION MODELLING COMPLETE.\n")
