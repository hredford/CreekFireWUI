

# ============================================================================
# CREEK FIRE WUI ANALYSIS - OVERALL SCRIPT
# ============================================================================
# Reorganized and consolidated script for Creek Fire housing loss modeling.
# 
# SECTIONS:
#   1. Data Preparation
#   2. Housing Density Calculation
#   3. Descriptive Statistics (Kruskal-Wallis, CV, Boxplots)
#   4. Variable Selection (Marra & Wood Double Penalty)
#   5. 6-Model Comparison (10-Fold CV)
#   6. Coefficient Extraction & AUC Plots
#   7. Full Extent Model Comparison (Deviance Explained, ROC)
#   8. RBR Comparison
#   9. Moran's I
#  10. SHAP Analysis (Spatial + Fuel + Density model)
# ============================================================================


# ============================================================================
# SECTION 1: DATA PREPARATION
# ============================================================================

library(terra)
library(dplyr)
library(ggplot2)
library(tidyr)
library(mgcv)
library(rsample)
library(pROC)
library(caret)
library(stringr)
library(sf)
library(tidyterra)
library(ggspatial)
library(patchwork)
library(spdep)
library(fastshap)
library(ggbeeswarm)

# --- 1A: Load data ---
all_metrics <- read.csv("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\NOBUILD_0.25_3-25-26\\buildheight_zoneMeters_naomit.csv")
gofer <- rast("G:\\CreekFireWUI\\Datasets\\GOFER\\GOFER_Hourly_375.tif")
aoi <- vect("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\AOI\\CreekFireAOI_1028.shp")

summary(all_metrics)

# --- 1B: Get hour from GOFER ---
points_vect <- vect(all_metrics, geom = c("x", "y"), crs = crs(gofer))
vals <- terra::extract(gofer, points_vect)
all_metrics$hour <- as.numeric(as.POSIXct(vals[, 2]))

cat("=== Data Loaded ===\n")
cat("Total structures:", nrow(all_metrics), "\n")

# --- 1C: Create damage binary ---
all_metrics$damage_binary <- ifelse(all_metrics$DAMAGE == "No Damage", 0, 1)

# --- 1D: Load fire progression raster and extract fire day ---
day <- rast("E:\\CreekFire\\Datasets\\FireProgression\\FireSpread_JulianDay\\FireSpread_Interp_JulianDay.tif")
all_metrics$fire_day <- terra::extract(day, vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340"))[, 2]

# --- 1E: Assign stage boundaries ---
all_metrics$stage <- case_when(
  all_metrics$fire_day %in% 249:250 ~ "1-Blowup",
  all_metrics$fire_day %in% 251:252 ~ "2-Rapid Expansion",
  all_metrics$fire_day %in% 253:265 ~ "3-Flanking/Containment",
  TRUE ~ NA_character_
)

# --- 1F: Create raster-based stage map data ---
day_df <- as.data.frame(day, xy = TRUE)
names(day_df)[3] <- "fire_day"

day_df$stage <- case_when(
  day_df$fire_day %in% 249:251 ~ "1-Blowup",
  day_df$fire_day %in% 252:253 ~ "2-Rapid Expansion",
  day_df$fire_day %in% 254:359 ~ "3-Flanking/ Containment",
  TRUE ~ NA_character_
)

# --- 1G: Fire stage map ---
fire_day_map <-
  ggplot() +
  geom_raster(data = day_df, aes(x = x, y = y, fill = stage)) +
  geom_point(data = all_metrics, aes(x = x, y = y, color = "Houses"),
             shape = 16, size = 0.2) +
  scale_fill_manual(
    values = c(
      "1-Blowup" = "#E6C141",
      "2-Rapid Expansion" = "#7CAEDB",
      "3-Flanking/ Containment" = "#CCCCCC"
    ),
    name = "Fire Stage"
  ) +
  scale_color_manual(
    values = c("Houses" = "black"),
    name = "Feature"
  ) +
  guides(
    fill = guide_legend(order = 1),
    color = guide_legend(order = 2)
  ) +
  coord_equal(xlim = c(275000, 330000), expand = FALSE) +
  theme_minimal() +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 20),
    legend.position = c(1.02, 0.3),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.key.size = unit(0.3, "cm"),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    panel.background = element_blank(),
    panel.grid = element_line(color = "gray80")
  ) +
  labs(title = "Creek Fire Stages") +
  annotation_scale(
    location = "br",
    width_hint = 0.2,
    text_cex = 0.6
  )

print(fire_day_map)

# --- 1H: Split by stage ---
stages <- split(all_metrics %>% filter(!is.na(stage)), all_metrics$stage[!is.na(all_metrics$stage)])


# ============================================================================
# SECTION 2: HOUSING DENSITY CALCULATION
# ============================================================================

points_vect <- vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340")

calc_density <- function(points, radius_m) {
  coords <- crds(points)
  n <- nrow(coords)
  counts <- numeric(n)
  
  for (i in 1:n) {
    dists <- sqrt((coords[, 1] - coords[i, 1])^2 + (coords[, 2] - coords[i, 2])^2)
    counts[i] <- sum(dists <= radius_m)
  }
  
  area_acres <- (pi * radius_m^2) / 4047
  density_per_acre <- counts / area_acres
  
  return(density_per_acre)
}

cat("\nCalculating housing density (this may take a moment)...\n")
all_metrics$density_200m <- calc_density(points_vect, 200)

# Update stages list with density
stages <- split(all_metrics %>% filter(!is.na(stage)), all_metrics$stage[!is.na(all_metrics$stage)])


# ============================================================================
# SECTION 3: DESCRIPTIVE STATISTICS
# ============================================================================

# --- 3A: Sample size by stage ---
cat("\n=== Sample Size by Stage ===\n")
print(table(all_metrics$stage, useNA = "ifany"))

cat("\n=== Destruction Rate by Stage ===\n")
all_metrics %>%
  filter(!is.na(stage)) %>%
  group_by(stage) %>%
  summarise(
    n = n(),
    n_destroyed = sum(damage_binary),
    pct_destroyed = round(mean(damage_binary) * 100, 1)
  ) %>%
  print()

cat("\n=== Housing Density by Stage ===\n")
all_metrics %>%
  filter(!is.na(stage)) %>%
  group_by(stage) %>%
  summarise(
    n = n(),
    mean_density = round(mean(density_200m), 3),
    median_density = round(median(density_200m), 3),
    sd_density = round(sd(density_200m), 3)
  ) %>%
  print()

# --- 3B: Kruskal-Wallis test for density across stages ---
cat("\n=== Kruskal-Wallis: Density Across Stages ===\n")
kw_density <- kruskal.test(density_200m ~ stage, data = all_metrics %>% filter(!is.na(stage)))
cat("Chi-squared:", round(kw_density$statistic, 2), "\n")
cat("p-value:", format(kw_density$p.value, scientific = TRUE, digits = 3), "\n")

# --- 3C: Define fuel variables for KW testing ---
fuel_vars_kw <- c(
  "zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
  "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
  "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
  "VegOverHome", "density_200m"
)

stage_data <- all_metrics %>% filter(!is.na(stage))

kw_results <- data.frame(
  variable = fuel_vars_kw,
  chi_sq = NA,
  p_value = NA,
  significance = NA
)

for (i in seq_along(fuel_vars_kw)) {
  var <- fuel_vars_kw[i]
  test <- kruskal.test(as.formula(paste(var, "~ stage")), data = stage_data)
  kw_results$chi_sq[i] <- round(test$statistic, 2)
  kw_results$p_value[i] <- test$p.value
  kw_results$significance[i] <- case_when(
    test$p.value < 0.001 ~ "***",
    test$p.value < 0.01 ~ "**",
    test$p.value < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

cat("\n=== Kruskal-Wallis: Fuels Across Stages ===\n")
print(kw_results)

cat("\n=== Summary ===\n")
cat("Significant (p < 0.05):", sum(kw_results$p_value < 0.05), "of", length(fuel_vars_kw), "\n")
cat("Non-significant:", sum(kw_results$p_value >= 0.05), "of", length(fuel_vars_kw), "\n")

# --- 3D: Coefficient of Variation for fuels across stages ---
fuel_profiles_stage <- stage_data %>%
  group_by(stage) %>%
  summarise(across(all_of(fuel_vars_kw), mean, na.rm = TRUE))

cv_by_stage <- fuel_profiles_stage %>%
  pivot_longer(cols = -stage, names_to = "fuel_var", values_to = "mean_value") %>%
  group_by(fuel_var) %>%
  summarise(
    mean_val = mean(mean_value),
    sd_val = sd(mean_value),
    cv = round(sd_val / mean_val * 100, 1)
  ) %>%
  arrange(desc(cv))

cat("\n=== Coefficient of Variation (%) for Fuels Across Stages ===\n")
print(cv_by_stage)


kw_cv_table <- merge(
  kw_results[, c("variable", "chi_sq", "p_value", "significance")],
  cv_by_stage[, c("fuel_var", "mean_val", "sd_val", "cv")],
  by.x = "variable", by.y = "fuel_var",
  all = TRUE
)

kw_cv_export <- kw_cv_table[, c("variable", "p_value", "significance", "cv")]
kw_cv_export$p_value <- format(kw_cv_export$p_value, scientific = FALSE)

nice_names <- c(
  "zone0_1to2"    = "Zone 0: 1-2 m",
  "zone0_2to4"    = "Zone 0: 2-4 m",
  "zone0_4to8"    = "Zone 0: 4-8 m",
  "zone0_8to16"   = "Zone 0: 8-16 m",
  "zone0_16to100" = "Zone 0: >16 m",
  "zone1_1to2"    = "Zone 1: 1-2 m",
  "zone1_2to4"    = "Zone 1: 2-4 m",
  "zone1_4to8"    = "Zone 1: 4-8 m",
  "zone1_8to16"   = "Zone 1: 8-16 m",
  "zone1_16to100" = "Zone 1: >16 m",
  "zone2_1to2"    = "Zone 2: 1-2 m",
  "zone2_2to4"    = "Zone 2: 2-4 m",
  "zone2_4to8"    = "Zone 2: 4-8 m",
  "zone2_8to16"   = "Zone 2: 8-16 m",
  "zone2_16to100" = "Zone 2: >16 m",
  "VegOverHome"   = "Vegetation Over Home",
  "density_200m"  = "Housing Density (200 m)"
)

kw_cv_export$variable <- nice_names[kw_cv_export$variable]

write.csv(kw_cv_export, "kw_cv_fuel_summary.csv", row.names = FALSE)


# --- 3E: Fuel boxplots ---
stage_colors <- c(
  "1-Blowup" = "#E6C141",
  "2-Rapid Expansion" = "#7CAEDB",
  "3-Flanking/Containment" = "#999999"
)

fuel_long <- stage_data %>%
  select(stage, all_of(fuel_vars_kw)) %>%
  select(-density_200m, -VegOverHome) %>%
  pivot_longer(cols = -stage, names_to = "fuel_var", values_to = "value") %>%
  mutate(
    zone = case_when(
      grepl("zone0", fuel_var) ~ "Zone 0 (0-2m)",
      grepl("zone1", fuel_var) ~ "Zone 1 (2-10m)",
      grepl("zone2", fuel_var) ~ "Zone 2 (10-30m)"
    ),
    height = case_when(
      grepl("1to2", fuel_var) ~ "1-2m",
      grepl("2to4", fuel_var) ~ "2-4m",
      grepl("4to8", fuel_var) ~ "4-8m",
      grepl("8to16", fuel_var) ~ "8-16m",
      grepl("16to100", fuel_var) ~ "16-100m"
    ),
    height = factor(height, levels = c("1-2m", "2-4m", "4-8m", "8-16m", "16-100m")),
    zone = factor(zone, levels = c("Zone 0 (0-2m)", "Zone 1 (2-10m)", "Zone 2 (10-30m)"))
  )

# --- Combined fuel + VegOverHome + density plot ---
veg_plot_data <- stage_data %>% mutate(panel = "Veg Over Home")

p_veg <- ggplot(veg_plot_data, aes(x = stage, y = VegOverHome, fill = stage)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  facet_wrap(~ panel) +
  scale_fill_manual(values = stage_colors) +
  labs(x = NULL, y = "Cover (%)", fill = "Fire Stage") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 16)
  )

p_fuel <- ggplot(fuel_long, aes(x = height, y = value, fill = stage)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  facet_wrap(~ zone, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = stage_colors) +
  labs(
    title = "Fuel Distribution by Fire Behavior Stage",
    x = "Height Class",
    y = "Vegetation Cover (%)",
    fill = "Fire Stage"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    strip.text = element_text(size = 18, face = "bold"),
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_text(size = 16, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 16)
  )

density_plot_data <- stage_data %>% mutate(panel = "Housing Density")

p_density <- ggplot(density_plot_data, aes(x = stage, y = density_200m, fill = stage)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  facet_wrap(~ panel) +
  scale_fill_manual(values = stage_colors) +
  labs(x = NULL, y = "Housing Density (units/acre)", fill = "Fire Stage") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 16)
  )

final_boxplots <- (p_fuel | p_veg | p_density) +
  plot_layout(widths = c(3, 1, 1), guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 20)
  )

print(final_boxplots)
# ggsave("fuel_density_combined.png", final_boxplots, width = 14, height = 12, dpi = 300)


# ============================================================================
# SECTION 4: VARIABLE SELECTION (Marra & Wood Double Penalty)
# ============================================================================

# --- 4A: Define fuel variables for modeling ---
fuel_vars <- c(
  "zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
  "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
  "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
  "VegOverHome", "density_200m"
)

density_var <- "density_200m"

# --- 4B: Variable selection function ---
# Uses smooth fuel terms with double penalty (select=TRUE) per Marra & Wood (2011)
# to shrink unimportant variables toward zero EDF. Selected variables are then
# used as LINEAR terms in the 6-model comparison (Section 5).
select_vars_for_stage <- function(stage_data, fuel_vars) {
  
  smooth_terms <- paste0("s(", fuel_vars, ", bs='ts')", collapse = " + ")
  formula_str <- paste("damage_binary ~", smooth_terms, "+ s(x, y, bs='ds')")
  
  cat("Fitting model with", nrow(stage_data), "observations...\n")
  cat("Formula:", formula_str, "\n")
  start_time <- Sys.time()
  
  gam_model <- gam(as.formula(formula_str),
                   data = stage_data,
                   family = binomial(),
                   method = "REML",
                   select = TRUE)
  
  elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 2)
  cat("Model fit completed in", elapsed, "minutes\n")
  
  summary_model <- summary(gam_model)
  
  # Extract EDF for each fuel variable smooth (exclude spatial term)
  edf_results <- data.frame(
    variable = fuel_vars,
    edf = summary_model$s.table[1:length(fuel_vars), "edf"],
    p_value = summary_model$s.table[1:length(fuel_vars), "p-value"]
  )
  
  # Variables with EDF > 0.5 are retained
  selected_vars <- edf_results$variable[edf_results$edf > 0.5]
  
  return(list(
    model = gam_model,
    edf_results = edf_results,
    selected_vars = selected_vars
  ))
}

# --- 4C: Full extent variable selection ---
cat("\n========================================\n")
cat("VARIABLE SELECTION: FULL EXTENT\n")
cat("========================================\n")

results_all_stages <- select_vars_for_stage(all_metrics, fuel_vars)
saveRDS(results_all_stages, "results_all_stages.rds")

cat("\nSelected variables (EDF > 0.5) for All Stages:\n")
print(results_all_stages$selected_vars)

# --- 4D: Stage-specific variable selection ---
results_by_stage <- list()

for (stage_name in names(stages)) {
  cat("\n========================================\n")
  cat("VARIABLE SELECTION:", stage_name, "\n")
  cat("========================================\n")
  
  results_by_stage[[stage_name]] <- select_vars_for_stage(
    stages[[stage_name]], fuel_vars
  )
  
  saveRDS(results_by_stage[[stage_name]],
          file = paste0("stage_results_", gsub("[^A-Za-z0-9]", "_", stage_name), ".rds"))
  
  cat("\nSelected variables (EDF > 0.5):\n")
  print(results_by_stage[[stage_name]]$selected_vars)
}

# --- 4E: Summary of variable selection ---
cat("\n========================================\n")
cat("SUMMARY: SELECTED VARIABLES BY STAGE\n")
cat("========================================\n")

cat("\nAll Stages:\n")
cat("  N:", nrow(all_metrics), "\n")
cat("  Deviance explained:", round(summary(results_all_stages$model)$dev.expl * 100, 1), "%\n")
cat("  Selected fuels (EDF > 0.5):\n")
print(results_all_stages$selected_vars)

for (stage_name in names(results_by_stage)) {
  cat("\n", stage_name, ":\n", sep = "")
  
  model_summary <- summary(results_by_stage[[stage_name]]$model)
  s_table <- model_summary$s.table
  spatial_row <- grep("x,y", rownames(s_table))
  spatial_edf <- s_table[spatial_row, "edf"]
  
  cat("  N:", nrow(results_by_stage[[stage_name]]$model$model), "\n")
  cat("  Deviance explained:", round(model_summary$dev.expl * 100, 1), "%\n")
  cat("  Spatial EDF:", round(spatial_edf, 2), "\n")
  cat("  Selected fuels (EDF > 0.5):\n")
  print(results_by_stage[[stage_name]]$selected_vars)
}

# --- 4F: EDF tables sorted ---
cat("\n\n========================================\n")
cat("EDF TABLES BY STAGE (sorted by EDF)\n")
cat("========================================\n")

cat("\nAll Stages:\n")
print(results_all_stages$edf_results %>% arrange(desc(edf)))

for (stage_name in names(results_by_stage)) {
  cat("\n", stage_name, ":\n", sep = "")
  print(results_by_stage[[stage_name]]$edf_results %>% arrange(desc(edf)))
}


# ============================================================================
# SECTION 5: 6-MODEL COMPARISON (10-Fold CV)
# ============================================================================

# --- 5A: Helper function ---
evaluate_model <- function(df, formula_str, stage_label, model_label, n_folds = 5, seed = 123) {
  set.seed(seed)
  folds <- vfold_cv(df, v = n_folds, strata = damage_binary)
  
  cat("  [", model_label, "]", formula_str, "\n")
  
  fold_aucs <- numeric(n_folds)
  
  for (i in 1:n_folds) {
    train_data <- analysis(folds$splits[[i]])
    test_data  <- assessment(folds$splits[[i]])
    
    model <- tryCatch({
      suppressWarnings(
        bam(as.formula(formula_str), data = train_data,
            family = binomial(link = "logit"), method = "fREML")
      )
    }, error = function(e) {
      cat("    Fold", i, "failed:", e$message, "\n")
      return(NULL)
    })
    
    if (is.null(model)) {
      fold_aucs[i] <- NA
      next
    }
    
    test_data$pred_prob <- predict(model, newdata = test_data, type = "response")
    fold_aucs[i] <- as.numeric(auc(test_data$damage_binary, test_data$pred_prob, quiet = TRUE))
  }
  
  fold_aucs <- fold_aucs[!is.na(fold_aucs)]
  
  mean_auc <- mean(fold_aucs)
  se_auc   <- sd(fold_aucs) / sqrt(length(fold_aucs))
  lower    <- max(0, mean_auc - 1.96 * se_auc)
  upper    <- min(1, mean_auc + 1.96 * se_auc)
  
  cat("    Mean AUC:", round(mean_auc, 3),
      " SE:", round(se_auc, 3),
      " (", paste(round(fold_aucs, 3), collapse = ", "), ")\n")
  
  # Fit final model on full data for coefficient extraction
  full_model <- suppressWarnings(
    bam(as.formula(formula_str), data = df,
        family = binomial(link = "logit"), method = "fREML")
  )
  
  list(stage = stage_label, model_label = model_label,
       mean_auc = mean_auc, se_auc = se_auc,
       lower = lower, upper = upper,
       fold_aucs = fold_aucs, model = full_model)
}

# --- 5B: Build formulas using selected variables ---
build_formulas <- function(selected_fuel_vars, density_var = "density_200m") {
  
  # Separate fuel vars from density
  fuel_only_vars <- setdiff(selected_fuel_vars, density_var)
  has_fuel <- length(fuel_only_vars) > 0
  has_density <- density_var %in% selected_fuel_vars
  
  fuel_terms <- if (has_fuel) paste(fuel_only_vars, collapse = " + ") else NULL
  
  formulas <- list()
  
  # Fuel Only: only if fuel vars were selected
  if (has_fuel) {
    formulas[["Fuel Only"]] <- paste("damage_binary ~", fuel_terms)
  } else {
    formulas[["Fuel Only"]] <- NULL
  }
  
  # Density Only
  formulas[["Density Only"]] <- paste("damage_binary ~", density_var)
  
  # Spatial Only
  formulas[["Spatial Only"]] <- "damage_binary ~ s(x, y, bs = 'ds')"
  
  # Spatial + Density
  formulas[["Spatial + Density"]] <- paste("damage_binary ~ s(x, y, bs = 'ds') +", density_var)
  
  # Spatial + Fuel: only if fuel vars were selected
  if (has_fuel) {
    formulas[["Spatial + Fuel"]] <- paste("damage_binary ~ s(x, y, bs = 'ds') +", fuel_terms)
  } else {
    formulas[["Spatial + Fuel"]] <- NULL
  }
  
  # Spatial + Fuel + Density
  if (has_fuel) {
    formulas[["Spatial + Fuel + Density"]] <- paste("damage_binary ~ s(x, y, bs = 'ds') +",
                                                    fuel_terms, "+", density_var)
  } else {
    formulas[["Spatial + Fuel + Density"]] <- paste("damage_binary ~ s(x, y, bs = 'ds') +", density_var)
  }
  
  # Remove NULLs
  formulas <- formulas[!sapply(formulas, is.null)]
  return(formulas)
}

# --- 5C: Run 6-model comparison for each stage and full extent ---
model_order <- c("Fuel Only", "Density Only", "Spatial Only",
                 "Spatial + Density", "Spatial + Fuel", "Spatial + Fuel + Density")

all_results <- list()

# Full extent
cat("\n========================================\n")
cat("ALL STAGES COMBINED\n")
cat("========================================\n")
cat("Sample size:", nrow(all_metrics), "\n")
cat("Damaged:", sum(all_metrics$damage_binary),
    "(", round(100 * mean(all_metrics$damage_binary), 1), "%)\n\n")

formulas_all <- build_formulas(results_all_stages$selected_vars)
all_results[["All_Stages"]] <- list()
for (model_name in names(formulas_all)) {
  all_results[["All_Stages"]][[model_name]] <- evaluate_model(
    all_metrics, formulas_all[[model_name]], "All Stages", model_name
  )
}

# Each stage
for (stage_name in names(stages)) {
  cat("\n========================================\n")
  cat("STAGE:", stage_name, "\n")
  cat("========================================\n")
  
  df <- stages[[stage_name]]
  cat("Sample size:", nrow(df), "\n")
  cat("Damaged:", sum(df$damage_binary),
      "(", round(100 * mean(df$damage_binary), 1), "%)\n\n")
  
  formulas_stage <- build_formulas(results_by_stage[[stage_name]]$selected_vars)
  all_results[[stage_name]] <- list()
  for (model_name in names(formulas_stage)) {
    all_results[[stage_name]][[model_name]] <- evaluate_model(
      df, formulas_stage[[model_name]], stage_name, model_name
    )
  }
  cat("\n")
}


# ============================================================================
# SECTION 6: COEFFICIENT EXTRACTION & AUC PLOTS
# ============================================================================

# --- 6A: Extract coefficients ---
coef_results <- data.frame()

for (stage_name in names(all_results)) {
  stage_label <- ifelse(stage_name == "All_Stages", "All Stages Combined", stage_name)
  
  for (model_name in names(all_results[[stage_name]])) {
    mod <- all_results[[stage_name]][[model_name]]$model
    mod_summary <- summary(mod)
    
    # Parametric coefficients
    p_table <- as.data.frame(mod_summary$p.table)
    p_table$Variable <- rownames(p_table)
    p_table$Stage <- stage_label
    p_table$Model <- model_name
    p_table <- p_table[p_table$Variable != "(Intercept)", ]
    
    if (nrow(p_table) > 0) {
      coef_results <- rbind(coef_results, data.frame(
        Stage    = p_table$Stage,
        Model    = p_table$Model,
        Variable = p_table$Variable,
        Estimate = p_table$Estimate,
        SE       = p_table$`Std. Error`,
        z_value  = p_table$`z value`,
        p_value  = p_table$`Pr(>|z|)`,
        sig      = ifelse(p_table$`Pr(>|z|)` < 0.001, "***",
                          ifelse(p_table$`Pr(>|z|)` < 0.01, "**",
                                 ifelse(p_table$`Pr(>|z|)` < 0.05, "*",
                                        ifelse(p_table$`Pr(>|z|)` < 0.1, ".", "")))),
        row.names = NULL
      ))
    }
    
    # Smooth terms
    if (!is.null(mod_summary$s.table) && nrow(mod_summary$s.table) > 0) {
      s_table <- as.data.frame(mod_summary$s.table)
      s_table$Variable <- rownames(s_table)
      
      for (i in 1:nrow(s_table)) {
        coef_results <- rbind(coef_results, data.frame(
          Stage    = stage_label,
          Model    = model_name,
          Variable = s_table$Variable[i],
          Estimate = NA,
          SE       = NA,
          z_value  = s_table$Chi.sq[i],
          p_value  = s_table$`p-value`[i],
          sig      = ifelse(s_table$`p-value`[i] < 0.001, "***",
                            ifelse(s_table$`p-value`[i] < 0.01, "**",
                                   ifelse(s_table$`p-value`[i] < 0.05, "*",
                                          ifelse(s_table$`p-value`[i] < 0.1, ".", "")))),
          row.names = NULL
        ))
      }
    }
  }
}

# --- 6B: Print results by stage ---
for (stage_label in unique(coef_results$Stage)) {
  cat("\n========================================\n")
  cat("STAGE:", stage_label, "\n")
  cat("========================================\n")
  
  for (model_name in model_order) {
    subset <- coef_results %>%
      filter(Stage == stage_label, Model == model_name) %>%
      arrange(p_value)
    
    if (nrow(subset) > 0) {
      cat("\n  Model:", model_name, "\n")
      cat("  ", paste(rep("-", 50), collapse = ""), "\n")
      
      for (i in 1:nrow(subset)) {
        if (!is.na(subset$Estimate[i])) {
          cat(sprintf("  %-20s  Est: %7.3f  SE: %6.3f  z: %6.2f  p: %.4f %s\n",
                      subset$Variable[i], subset$Estimate[i], subset$SE[i],
                      subset$z_value[i], subset$p_value[i], subset$sig[i]))
        } else {
          cat(sprintf("  %-20s  Chi.sq: %7.2f  p: %.4f %s\n",
                      subset$Variable[i], subset$z_value[i],
                      subset$p_value[i], subset$sig[i]))
        }
      }
    }
  }
}

# --- 6C: Significant fuel variables summary ---
cat("\n\n========================================\n")
cat("SIGNIFICANT FUEL VARIABLES (p < 0.05)\n")
cat("========================================\n")

# Get all fuel + density var names across all stages
all_fuel_density_vars <- unique(c(fuel_vars, density_var))

sig_fuels <- coef_results %>%
  filter(p_value < 0.05, Variable %in% all_fuel_density_vars) %>%
  arrange(Stage, Model, p_value)

for (stage_label in unique(sig_fuels$Stage)) {
  cat("\n", stage_label, ":\n", sep = "")
  stage_subset <- sig_fuels %>% filter(Stage == stage_label)
  
  for (model_name in unique(stage_subset$Model)) {
    model_subset <- stage_subset %>% filter(Model == model_name)
    direction <- ifelse(model_subset$Estimate > 0, "(+)", "(-)")
    cat("  ", model_name, ": ",
        paste0(model_subset$Variable, direction, collapse = ", "), "\n")
  }
}

# --- 6D: Extract AUC results ---
auc_results <- data.frame()

for (stage_name in names(all_results)) {
  stage_label <- ifelse(stage_name == "All_Stages", "All Stages Combined", stage_name)
  
  for (model_name in names(all_results[[stage_name]])) {
    res <- all_results[[stage_name]][[model_name]]
    auc_results <- rbind(auc_results, data.frame(
      Stage = stage_label,
      Model = model_name,
      AUC   = res$mean_auc,
      Lower = res$lower,
      Upper = res$upper,
      row.names = NULL
    ))
  }
}

auc_results$Model <- factor(auc_results$Model, levels = model_order)
print(auc_results)

# --- 6E: Build fold-level AUC data ---
fold_results <- data.frame()

for (stage_name in names(all_results)) {
  stage_label <- ifelse(stage_name == "All_Stages", "All Stages Combined", stage_name)
  
  for (model_name in names(all_results[[stage_name]])) {
    res <- all_results[[stage_name]][[model_name]]
    fold_results <- rbind(fold_results, data.frame(
      Stage = stage_label,
      Model = model_name,
      AUC   = res$fold_aucs
    ))
  }
}

keep_models <- c("Fuel Only", "Density Only", "Spatial Only", "Spatial + Fuel + Density")

auc_results_4 <- auc_results[auc_results$Model %in% keep_models, ]
fold_results_4 <- fold_results[fold_results$Model %in% keep_models, ]

auc_results_4$Model <- factor(auc_results_4$Model, levels = keep_models)
fold_results_4$Model <- factor(fold_results_4$Model, levels = keep_models)

model_colors_4 <- c(
  "Fuel Only"                = "#1B9E77",
  "Density Only"             = "#D95F02",
  "Spatial Only"             = "#666666",
  "Spatial + Fuel + Density" = "#7570B3"
)

model_shapes_4 <- c(
  "Fuel Only"                = 16,
  "Density Only"             = 16,
  "Spatial Only"             = 16,
  "Spatial + Fuel + Density" = 8
)

auc_compare_plot <- ggplot(auc_results_4, aes(x = Stage, y = AUC, color = Model, shape = Model)) +
  # Dashed lines at AUC interpretation thresholds (behind points)
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50", alpha = 0.6) +
  geom_hline(yintercept = 0.7, linetype = "dashed", color = "gray50", alpha = 0.6) +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "gray50", alpha = 0.6) +
  geom_hline(yintercept = 0.9, linetype = "dashed", color = "gray50", alpha = 0.6) +
  geom_pointrange(aes(ymin = Lower, ymax = Upper),
                  position = position_dodge(width = 0.6),
                  linewidth = 0.9, size = 1.2, stroke = 1.5) +
  geom_vline(xintercept = 3.5, linetype = "solid", color = "black", linewidth = 0.7) +
  scale_color_manual(values = model_colors_4) +
  scale_shape_manual(values = model_shapes_4) +
  labs(title = "Model Performance by Fire Stage",
       x = "") +
  # Replace "/" with "/\n" to force line break, then wrap the rest
  scale_x_discrete(labels = function(x) {
    x <- gsub("/", "/\n", x)         # break after slash
    x <- gsub(" ", "\n", x)          # break at spaces
    x
  }) +
  scale_y_continuous(
    name = "Mean AUC (95% CI)",
    limits = c(0.3, 1.1),
    breaks = seq(0.3, 1.0, 0.1),
    sec.axis = sec_axis(
      ~ .,
      name = NULL,
      breaks = c(0.40, 0.60, 0.75, 0.85, 0.95),
      labels = c("No discrimination", "Poor", "Acceptable", "Excellent", "Outstanding")
    )
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 18) +
  theme(
    plot.title   = element_text(hjust = 0.5, size = 24),
    axis.title.y = element_text(size = 20),
    axis.text.x  = element_text(size = 16, lineheight = 0.9),
    axis.text.y  = element_text(size = 16),
    axis.text.y.right = element_text(size = 16, hjust = 0),
    legend.text  = element_text(size = 16),
    legend.title = element_text(size = 18),
    plot.caption = element_text(size = 14),
    legend.position = "right",
    plot.margin = margin(t = 35, r = 10, b = 10, l = 10)
  ) +
  guides(
    color = guide_legend(override.aes = list(linetype = 0, linewidth = 0, size = 1.5)),
    shape = guide_legend(override.aes = list(linetype = 0, linewidth = 0, size = 1.5))
  ) +
  # "Discrimination" header above the right axis
  annotate("text", x = 4.6, y = 1.15, label = "Discrimination",
           fontface = "bold", size = 6, hjust = 0.5)

print(auc_compare_plot)

# Save with enough width/height so nothing clips at your chosen resolution
ggsave("auc_compare_plot.png", auc_compare_plot, width = 12, height = 7, dpi = 300)
# ggsave("auc_comparison_6models.png", auc_compare_plot, width = 14, height = 8, dpi = 300)


# ============================================================================
# SECTION 7: FULL EXTENT MODEL COMPARISON (Deviance Explained, ROC)
# ============================================================================

# --- 7A: 5-Fold CV for Full-Extent Model Comparison ---
library(mgcv)
library(pROC)
library(ggplot2)

set.seed(42)
k <- 5
all_metrics$fold <- sample(rep(1:k, length.out = nrow(all_metrics)))

selected_fuels <- results_all_stages$selected_vars[results_all_stages$selected_vars != "density_200m"]
all_vars <- results_all_stages$selected_vars

# Storage for out-of-fold predictions
oof_preds <- data.frame(
  actual = all_metrics$damage_binary,
  spatial_only = NA_real_,
  spatial_fuel = NA_real_,
  spatial_density = NA_real_,
  spatial_fuel_density = NA_real_
)

for (i in 1:k) {
  cat("Fold", i, "of", k, "\n")
  train <- all_metrics[all_metrics$fold != i, ]
  test  <- all_metrics[all_metrics$fold == i, ]
  
  # Spatial Only
  m1 <- gam(
    damage_binary ~ s(x, y, bs = "ds"),
    data = train, family = binomial(), method = "REML"
  )
  oof_preds$spatial_only[all_metrics$fold == i] <- predict(m1, newdata = test, type = "response")
  
  # Spatial + Fuel
  f2 <- as.formula(paste(
    "damage_binary ~",
    paste(selected_fuels, collapse = " + "),
    "+ s(x, y, bs = 'ds')"
  ))
  m2 <- gam(f2, data = train, family = binomial(), method = "REML")
  oof_preds$spatial_fuel[all_metrics$fold == i] <- predict(m2, newdata = test, type = "response")
  
  # Spatial + Density
  m3 <- gam(
    damage_binary ~ density_200m + s(x, y, bs = "ds"),
    data = train, family = binomial(), method = "REML"
  )
  oof_preds$spatial_density[all_metrics$fold == i] <- predict(m3, newdata = test, type = "response")
  
  # Spatial + Fuel + Density
  f4 <- as.formula(paste(
    "damage_binary ~",
    paste(all_vars, collapse = " + "),
    "+ s(x, y, bs = 'ds')"
  ))
  m4 <- gam(f4, data = train, family = binomial(), method = "REML")
  oof_preds$spatial_fuel_density[all_metrics$fold == i] <- predict(m4, newdata = test, type = "response")
}

# --- 7B: CV AUCs and Comparison Table ---
roc_cv_spatial_only       <- roc(oof_preds$actual, oof_preds$spatial_only, quiet = TRUE)
roc_cv_spatial_fuel       <- roc(oof_preds$actual, oof_preds$spatial_fuel, quiet = TRUE)
roc_cv_spatial_density    <- roc(oof_preds$actual, oof_preds$spatial_density, quiet = TRUE)
roc_cv_spatial_fuel_density <- roc(oof_preds$actual, oof_preds$spatial_fuel_density, quiet = TRUE)

# Refit full-data models for deviance explained and EDF
m_spatial_only <- gam(damage_binary ~ s(x, y, bs = "ds"),
                      data = all_metrics, family = binomial(), method = "REML")
m_spatial_fuel <- gam(as.formula(paste("damage_binary ~", paste(selected_fuels, collapse = " + "), "+ s(x, y, bs = 'ds')")),
                      data = all_metrics, family = binomial(), method = "REML")
m_spatial_density <- gam(damage_binary ~ density_200m + s(x, y, bs = "ds"),
                         data = all_metrics, family = binomial(), method = "REML")
m_spatial_fuel_density <- gam(as.formula(paste("damage_binary ~", paste(all_vars, collapse = " + "), "+ s(x, y, bs = 'ds')")),
                              data = all_metrics, family = binomial(), method = "REML")

model_comparison <- data.frame(
  Model = c("Spatial Only", "Spatial + Fuel", "Spatial + Density", "Spatial + Fuel + Density"),
  Dev_Explained = c(
    round(summary(m_spatial_only)$dev.expl * 100, 1),
    round(summary(m_spatial_fuel)$dev.expl * 100, 1),
    round(summary(m_spatial_density)$dev.expl * 100, 1),
    round(summary(m_spatial_fuel_density)$dev.expl * 100, 1)
  ),
  CV_AUC = c(
    round(auc(roc_cv_spatial_only), 3),
    round(auc(roc_cv_spatial_fuel), 3),
    round(auc(roc_cv_spatial_density), 3),
    round(auc(roc_cv_spatial_fuel_density), 3)
  ),
  Spatial_EDF = c(
    round(summary(m_spatial_only)$s.table[grep("x,y", rownames(summary(m_spatial_only)$s.table)), "edf"], 2),
    round(summary(m_spatial_fuel)$s.table[grep("x,y", rownames(summary(m_spatial_fuel)$s.table)), "edf"], 2),
    round(summary(m_spatial_density)$s.table[grep("x,y", rownames(summary(m_spatial_density)$s.table)), "edf"], 2),
    round(summary(m_spatial_fuel_density)$s.table[grep("x,y", rownames(summary(m_spatial_fuel_density)$s.table)), "edf"], 2)
  )
)

print(model_comparison)

# --- 7C: CV ROC Curves ---
roc_df <- rbind(
  data.frame(
    sensitivity = roc_cv_spatial_only$sensitivities,
    specificity = 1 - roc_cv_spatial_only$specificities,
    model = paste0("Spatial Only (CV AUC = ", round(auc(roc_cv_spatial_only), 3), ")")
  ),
  data.frame(
    sensitivity = roc_cv_spatial_fuel$sensitivities,
    specificity = 1 - roc_cv_spatial_fuel$specificities,
    model = paste0("Spatial + Fuel (CV AUC = ", round(auc(roc_cv_spatial_fuel), 3), ")")
  ),
  data.frame(
    sensitivity = roc_cv_spatial_density$sensitivities,
    specificity = 1 - roc_cv_spatial_density$specificities,
    model = paste0("Spatial + Density (CV AUC = ", round(auc(roc_cv_spatial_density), 3), ")")
  ),
  data.frame(
    sensitivity = roc_cv_spatial_fuel_density$sensitivities,
    specificity = 1 - roc_cv_spatial_fuel_density$specificities,
    model = paste0("Spatial + Fuel + Density (CV AUC = ", round(auc(roc_cv_spatial_fuel_density), 3), ")")
  )
)

p_roc <- ggplot(roc_df, aes(x = specificity, y = sensitivity, color = model)) +
  geom_line(linewidth = 1) +
  geom_abline(linetype = "dashed", color = "gray50") +
  scale_color_manual(values = c(
    "#E6C141",   # Spatial Only
    "#D6604D",   # Spatial + Fuel
    "#4393C3",   # Spatial + Density
    "#2D2D2D"    # Spatial + Fuel + Density
  )) +
  labs(
    title = "ROC Curves: Full Extent Models (5-Fold CV)",
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)",
    color = "Model"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.position = c(0.65, 0.25),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA)
  ) +
  coord_equal()

print(p_roc)

# ============================================================================
# SECTION 8: RBR COMPARISON
# ============================================================================

# --- 8A: Load and extract RBR ---
rbr <- rast("G:/GDrive_Backup_NOYOSE_08042025/CreekFire/Datasets/AOI/2020_CREEK_II_rbr_w_offset.tif")

aoi_sf <- st_as_sf(project(aoi, crs(day)))
rbr_utm <- project(rbr, crs(aoi_sf))

house_pts <- vect(all_metrics, geom = c("x", "y"), crs = crs(vect(aoi_sf)))
all_metrics$rbr <- terra::extract(rbr_utm, house_pts)[, 2]

# --- 8B: Extract spatial effect from full spatial model ---
# Use the Spatial + Fuel + Density full model from Section 7
pred_terms <- predict(m_spatial_fuel_density, newdata = all_metrics, type = "terms")
spatial_col <- grep("s\\(x,y\\)", colnames(pred_terms), value = TRUE)
all_metrics$spatial_effect <- pred_terms[, spatial_col]

# Correlation
cor_spearman <- cor(all_metrics$spatial_effect, all_metrics$rbr,
                    use = "complete.obs", method = "spearman")
cat("Spearman correlation:", round(cor_spearman, 2), "\n")

# --- 8C: Scatter plot ---
p_rbr <- ggplot(all_metrics %>% filter(!is.na(rbr)),
                aes(x = rbr, y = spatial_effect, color = factor(damage_binary))) +
  geom_point(alpha = 0.75) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", se = TRUE) +
  scale_color_manual(
    values = c("0" = "#4393C3", "1" = "#D6604D"),
    labels = c("Survived", "Destroyed"),
    name = "Outcome"
  ) +
  labs(
    x = "RBR (Relativized Burn Ratio)",
    y = "Spatial Effect from GAM",
    title = "Spatial Effect vs. Fire Severity",
    subtitle = paste0("Spearman's Correlation (\u03C1) = ", round(cor_spearman, 2))
  ) +
  ylim(-5, 5) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 16),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 14)
  )

print(p_rbr)


# ============================================================================
# SECTION 9: MORAN'S I
# ============================================================================

# --- 9A: Moran's I on the response variable ---
coords <- cbind(all_metrics$x, all_metrics$y)
nb <- dnearneigh(coords, 0, 200)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

moran_response <- moran.test(all_metrics$damage_binary, lw, zero.policy = TRUE)
cat("\n=== Moran's I: Response Variable ===\n")
print(moran_response)

# --- 9B: Moran's I on residuals from Spatial + Fuel + Density model ---
# Use the full-data model from Section 7
resids <- residuals(m_spatial_fuel_density, type = "deviance")

# Match coordinates to model data (in case of NA rows)
model_data <- model.frame(m_spatial_fuel_density)
coords_used <- cbind(model_data$x, model_data$y)
nb_resid <- dnearneigh(coords_used, 0, 200)
lw_resid <- nb2listw(nb_resid, style = "W", zero.policy = TRUE)

moran_resid <- moran.test(resids, lw_resid, zero.policy = TRUE)
cat("\n=== Moran's I: Model Residuals (Spatial + Fuel + Density) ===\n")
print(moran_resid)

library(gstat)
library(sp)

# --- Semivariogram on response variable ---
coords_df <- data.frame(x = all_metrics$x, y = all_metrics$y, 
                        damage = all_metrics$damage_binary)
sp::coordinates(coords_df) <- ~x + y

vario_response <- variogram(damage ~ 1, data = coords_df)

# --- Semivariogram on model residuals ---
resids_df <- data.frame(x = model_data$x, y = model_data$y, 
                        resid = resids)
sp::coordinates(resids_df) <- ~x + y

vario_resid <- variogram(resid ~ 1, data = resids_df)

# --- Plot both ---
par(mfrow = c(1, 1))
vario_response <- variogram(damage ~ 1, data = coords_df, 
                            width = 100, cutoff = 3000)

plot(vario_response$dist, vario_response$gamma,
     type = "b", pch = 16,
     xlab = "Distance (m)", ylab = "Semivariance",
     main = "Semivariogram: Response Variable",
     cex.lab = 1.4, cex.axis = 1.2, cex.main = 1.6)

plot(vario_resid$dist, vario_resid$gamma,
     type = "b", pch = 16,
     xlab = "Distance (m)", ylab = "Semivariance",
     main = "Semivariogram: Model Residuals",
     cex.lab = 1.4, cex.axis = 1.2, cex.main = 1.6)

par(mfrow = c(1, 1))




stages_list <- list(
  "1-Blowup"               = stages[["1-Blowup"]],
  "2-Rapid Expansion"      = stages[["2-Rapid Expansion"]],
  "3-Flanking/Containment" = stages[["3-Flanking/Containment"]]
)

for (stage_name in names(stages_list)) {
  
  cat("\n===", stage_name, "===\n")
  dat <- stages_list[[stage_name]]
  
  coords <- cbind(dat$x, dat$y)
  nb <- dnearneigh(coords, 0, 200)
  lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
  moran_raw <- moran.test(dat$damage_binary, lw, zero.policy = TRUE)
  cat("  Response:       I =", round(moran_raw$estimate[1], 4),
      "| z =", round(moran_raw$statistic, 2),
      "| p =", format.pval(moran_raw$p.value, digits = 3), "\n")
  
  model_sp <- all_results[[stage_name]]$`Spatial Only`$model
  resids_sp <- residuals(model_sp, type = "deviance")
  model_data_sp <- model.frame(model_sp)
  coords_sp <- cbind(model_data_sp$x, model_data_sp$y)
  nb_sp <- dnearneigh(coords_sp, 0, 200)
  lw_sp <- nb2listw(nb_sp, style = "W", zero.policy = TRUE)
  moran_sp <- moran.test(resids_sp, lw_sp, zero.policy = TRUE)
  cat("  Spatial resid:  I =", round(moran_sp$estimate[1], 4),
      "| z =", round(moran_sp$statistic, 2),
      "| p =", format.pval(moran_sp$p.value, digits = 3), "\n")
  print(moran_sp)
}

all_results[["1-Blowup"]]$`Spatial Only`$model











model_sp <- all_results[["2-Rapid Expansion"]]$`Spatial Only`$model
model_data_sp <- model.frame(model_sp)
coords_sp <- cbind(model_data_sp$x, model_data_sp$y)

nb_200 <- dnearneigh(coords_sp, 0, 200)
nb_700 <- dnearneigh(coords_sp, 0, 700)

mean(card(nb_200))
mean(card(nb_700))







# ============================================================================
# SECTION 10: SHAP ANALYSIS (Spatial + Fuel + Density Model Only)
# ============================================================================

# --- 10A: Variable labels ---
var_labels <- c(
  "zone0_1to2"    = "Zone 0: 1-2m",
  "zone0_2to4"    = "Zone 0: 2-4m",
  "zone0_4to8"    = "Zone 0: 4-8m",
  "zone0_8to16"   = "Zone 0: 8-16m",
  "zone0_16to100" = "Zone 0: >16m",
  "zone1_1to2"    = "Zone 1: 1-2m",
  "zone1_2to4"    = "Zone 1: 2-4m",
  "zone1_4to8"    = "Zone 1: 4-8m",
  "zone1_8to16"   = "Zone 1: 8-16m",
  "zone1_16to100" = "Zone 1: >16m",
  "zone2_1to2"    = "Zone 2: 1-2m",
  "zone2_2to4"    = "Zone 2: 2-4m",
  "zone2_4to8"    = "Zone 2: 4-8m",
  "zone2_8to16"   = "Zone 2: 8-16m",
  "zone2_16to100" = "Zone 2: >16m",
  "VegOverHome"   = "Veg Over Home",
  "density_200m"  = "Housing Density"
)

# --- 10B: SHAP computation function ---
compute_shap_for_stage <- function(model, data, shap_vars, stage_name) {
  
  cat("\nComputing SHAP for", stage_name, "...\n")
  
  # Fix spatial coordinates to median so s(x,y) contributes a constant offset
  pred_wrapper <- function(object, newdata) {
    newdata$x <- median(data$x)
    newdata$y <- median(data$y)
    predict(object, newdata = newdata, type = "response")
  }
  
  X <- data[, shap_vars]
  
  set.seed(42)
  shap_values <- explain(
    model,
    X = X,
    pred_wrapper = pred_wrapper,
    nsim = 50,
    adjust = TRUE
  )
  
  shap_df <- as.data.frame(shap_values)
  
  importance <- sapply(shap_df, function(x) mean(abs(x)))
  cat("  Variable importance:\n")
  print(round(sort(importance, decreasing = TRUE), 4))
  
  nonzero_vars <- names(importance[importance > 0.001])
  
  if (length(nonzero_vars) == 0) {
    cat("  No variables with mean |SHAP| > 0.001 for", stage_name, "\n")
    return(NULL)
  }
  
  shap_subset <- shap_df[, nonzero_vars, drop = FALSE]
  X_subset    <- X[, nonzero_vars, drop = FALSE]
  
  shap_long <- shap_subset %>%
    mutate(id = row_number()) %>%
    pivot_longer(-id, names_to = "variable", values_to = "shap")
  
  feature_long <- X_subset %>%
    mutate(id = row_number()) %>%
    pivot_longer(-id, names_to = "variable", values_to = "feature_value")
  
  plot_data <- left_join(shap_long, feature_long, by = c("id", "variable")) %>%
    group_by(variable) %>%
    mutate(
      feature_scaled = (feature_value - min(feature_value)) /
        (max(feature_value) - min(feature_value) + 0.001)
    ) %>%
    ungroup() %>%
    mutate(stage = stage_name)
  
  return(plot_data)
}

# --- 10C: Compute SHAP for Spatial + Fuel + Density models ---
# Use the full-data models fit in the 10-fold CV step (from all_results)
shap_data_list <- list()

# All Stages
shap_vars_all <- results_all_stages$selected_vars
shap_data_list[["All Stages"]] <- compute_shap_for_stage(
  model      = all_results[["All_Stages"]][["Spatial + Fuel + Density"]]$model,
  data       = all_metrics,
  shap_vars  = shap_vars_all,
  stage_name = "All Stages"
)

# Each stage
for (stage_name in names(stages)) {
  shap_vars_stage <- results_by_stage[[stage_name]]$selected_vars
  
  # Check if Spatial + Fuel + Density model exists for this stage
  if ("Spatial + Fuel + Density" %in% names(all_results[[stage_name]])) {
    shap_data_list[[stage_name]] <- compute_shap_for_stage(
      model      = all_results[[stage_name]][["Spatial + Fuel + Density"]]$model,
      data       = stages[[stage_name]],
      shap_vars  = shap_vars_stage,
      stage_name = stage_name
    )
  } else {
    cat("No Spatial + Fuel + Density model for", stage_name, "- skipping SHAP\n")
    shap_data_list[[stage_name]] <- NULL
  }
}

# --- 10D: Variable ordering ---
all_shap_vars <- unique(unlist(lapply(shap_data_list, function(x) {
  if (!is.null(x)) unique(x$variable) else NULL
})))

var_order <- fuel_vars[fuel_vars %in% all_shap_vars]

library(patchwork)
library(grid)

# Helper: make an arrow grob with left/right labels
make_arrow_grob <- function() {
  grobTree(
    linesGrob(x = unit(c(0.05, 0.95), "npc"),
              y = unit(0.85, "npc"),
              arrow = arrow(ends = "both", length = unit(0.3, "cm"), type = "closed"),
              gp = gpar(col = "black", lwd = 1.8)),
    textGrob("Predicts\nsurvival (0)",
             x = unit(0.05, "npc"), y = unit(0.4, "npc"),
             hjust = 0, vjust = 0.5,
             gp = gpar(fontsize = 15, lineheight = 0.9)),
    textGrob("Predicts\ndestruction (1)",
             x = unit(0.95, "npc"), y = unit(0.4, "npc"),
             hjust = 1, vjust = 0.5,
             gp = gpar(fontsize = 15, lineheight = 0.9))
  )
}

# --- 10E: SHAP beeswarm plot function ---
# --- 10E: SHAP beeswarm plot function ---
create_shap_plot <- function(plot_data, stage_name, var_order,
                             show_legend = FALSE, show_y_axis = TRUE,
                             jitter_width = 0.3) {
  
  if (is.null(plot_data)) {
    empty_df <- data.frame(
      variable = factor(var_order, levels = rev(var_order)),
      shap = 0,
      feature_scaled = 0.5
    )
    p <- ggplot(empty_df, aes(x = shap, y = variable)) +
      geom_blank() +
      scale_y_discrete(labels = var_labels, drop = FALSE) +
      labs(x = "SHAP value", title = stage_name) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
        axis.text.y  = if (show_y_axis) element_text(size = 18) else element_blank(),
        axis.text.x  = element_text(size = 17),
        axis.title.x = element_text(size = 19),
        axis.title.y = element_blank()
      )
    return(p)
  }
  
  plot_data$variable <- factor(plot_data$variable, levels = rev(var_order))
  grid_df <- data.frame(variable = factor(var_order, levels = rev(var_order)))
  
  p <- ggplot(plot_data, aes(x = shap, y = variable)) +
    geom_hline(aes(yintercept = variable), color = "gray85", linewidth = 0.3,
               data = grid_df) +
    geom_vline(xintercept = 0, color = "gray30", linewidth = 0.4) +
    geom_quasirandom(
      aes(color = feature_scaled),
      alpha = 0.6,
      size = 0.8,
      width = jitter_width,
      dodge.width = 0.7,
      orientation = "y"
    ) +
    scale_color_gradient(
      low = "blue", high = "red",
      name = "Feature\nValue",
      breaks = c(0, 1),
      labels = c("Low", "High"),
      limits = c(0, 1)
    ) +
    scale_y_discrete(labels = var_labels, drop = FALSE) +
    labs(x = "SHAP value", title = stage_name) +
    theme_minimal() +
    theme(
      plot.title       = element_text(hjust = 0.5, size = 20, face = "bold"),
      axis.text.y      = if (show_y_axis) element_text(size = 19) else element_blank(),
      axis.text.x      = element_text(size = 18),
      axis.title.x     = element_text(size = 20),
      axis.title.y     = element_blank(),
      legend.position  = if (show_legend) "right" else "none",
      legend.title     = element_text(size = 19),
      legend.text      = element_text(size = 18),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank()
    )
  
  return(p)
}

# --- 10F: Combined SHAP plot ---
p1 <- create_shap_plot(shap_data_list[["1-Blowup"]], "1-Blowup",
                       var_order, show_legend = FALSE, show_y_axis = TRUE,
                       jitter_width = 0.15)
p2 <- create_shap_plot(shap_data_list[["2-Rapid Expansion"]], "2-Rapid Expansion",
                       var_order, show_legend = FALSE, show_y_axis = FALSE)
p3 <- create_shap_plot(shap_data_list[["3-Flanking/Containment"]], "3-Flanking/Containment",
                       var_order, show_legend = FALSE, show_y_axis = FALSE)
p4 <- create_shap_plot(shap_data_list[["All Stages"]], "All Stages Combined",
                       var_order, show_legend = TRUE, show_y_axis = FALSE)

# Top row: the four plots
top_row <- p1 + p2 + p3 + p4 + plot_layout(widths = c(1.3, 1, 1, 1.3), nrow = 1)

# Bottom row: four arrow grobs matching the widths above
arrow_row <- wrap_elements(make_arrow_grob()) + 
  wrap_elements(make_arrow_grob()) + 
  wrap_elements(make_arrow_grob()) + 
  wrap_elements(make_arrow_grob()) +
  plot_layout(widths = c(1.3, 1, 1, 1.3), nrow = 1)

# Stack them
combined_shap <- top_row / arrow_row +
  plot_layout(heights = c(10, 2)) +   # was c(10, 1) or c(10, 1.5)
  plot_annotation(
    title = "SHAP Values: Fuel Variable Importance",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 22, face = "bold")
    )
  )

print(combined_shap)

# --- 10F: Combined SHAP plot ---
p1 <- create_shap_plot(shap_data_list[["1-Blowup"]], "1-Blowup",
                       var_order, show_legend = FALSE, show_y_axis = TRUE,
                       jitter_width = 0.15)

p2 <- create_shap_plot(shap_data_list[["2-Rapid Expansion"]], "2-Rapid Expansion",
                       var_order, show_legend = FALSE, show_y_axis = FALSE)

p3 <- create_shap_plot(shap_data_list[["3-Flanking/Containment"]], "3-Flanking/Containment",
                       var_order, show_legend = FALSE, show_y_axis = FALSE)

p4 <- create_shap_plot(shap_data_list[["All Stages"]], "All Stages Combined",
                       var_order, show_legend = TRUE, show_y_axis = FALSE)

combined_shap <- p1 + p2 + p3 + p4 +
  plot_layout(widths = c(1.3, 1, 1, 1.3)) +
  plot_annotation(
    title = "SHAP Values: Fuel Variable Importance",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 22, face = "bold")
    )
  )

print(combined_shap)
ggsave("shap_spatial_fuel_density_Proposal.png", combined_shap, width = 18, height = 5, dpi = 300)


# Mean absolute SHAP by variable and stage
lapply(names(shap_data_list), function(stage) {
  d <- shap_data_list[[stage]]
  if (!is.null(d)) {
    agg <- aggregate(abs(shap) ~ variable, data = d, FUN = mean)
    agg <- agg[order(-agg$`abs(shap)`), ]
    cat("\n===", stage, "===\n")
    print(agg)
  }
})





















compute_shap_for_stage <- function(model, data, fuel_vars, stage_name) {
  
  cat("\nComputing SHAP for", stage_name, "...\n")
  
  pred_wrapper <- function(object, newdata) {
    predict(object, newdata = newdata, type = "response")
  }
  
  X <- data[, fuel_vars]
  
  set.seed(42)
  shap_values <- explain(
    model,
    X = X,
    pred_wrapper = pred_wrapper,
    nsim = 50,
    adjust = TRUE
  )
  
  shap_df <- as.data.frame(shap_values)
  
  importance <- sapply(shap_df, function(x) mean(abs(x)))
  cat("  Variable importance:\n")
  print(round(sort(importance, decreasing = TRUE), 4))
  
  nonzero_vars <- names(importance[importance > 0.001])
  
  if (length(nonzero_vars) == 0) {
    cat("  No variables with mean |SHAP| > 0.001 for", stage_name, "\n")
    return(NULL)
  }
  
  shap_subset <- shap_df[, nonzero_vars, drop = FALSE]
  X_subset    <- X[, nonzero_vars, drop = FALSE]
  
  shap_long <- shap_subset %>%
    mutate(id = row_number()) %>%
    pivot_longer(-id, names_to = "variable", values_to = "shap")
  
  feature_long <- X_subset %>%
    mutate(id = row_number()) %>%
    pivot_longer(-id, names_to = "variable", values_to = "feature_value")
  
  plot_data <- left_join(shap_long, feature_long, by = c("id", "variable")) %>%
    group_by(variable) %>%
    mutate(
      feature_scaled = (feature_value - min(feature_value)) / 
        (max(feature_value) - min(feature_value) + 0.001)
    ) %>%
    ungroup() %>%
    mutate(stage = stage_name)
  
  return(plot_data)
}







shap_models <- list()

for (stage_name in names(stages)) {
  vars <- results_by_stage[[stage_name]]$selected_vars
  if (!"density_200m" %in% vars) vars <- c(vars, "density_200m")
  
  formula_str <- paste("damage_binary ~", paste(vars, collapse = " + "))
  
  shap_models[[stage_name]] <- bam(as.formula(formula_str),
                                   data = stages[[stage_name]],
                                   family = binomial(link = "logit"),
                                   method = "fREML")
}

vars_all <- results_all_stages$selected_vars
if (!"density_200m" %in% vars_all) vars_all <- c(vars_all, "density_200m")

shap_models[["All Stages"]] <- bam(as.formula(paste("damage_binary ~", 
                                                    paste(vars_all, collapse = " + "))),
                                   data = all_metrics,
                                   family = binomial(link = "logit"),
                                   method = "fREML")



shap_data_list <- list()

shap_data_list[["1-Blowup"]] <- compute_shap_for_stage(
  model      = shap_models[["1-Blowup"]],
  data       = stages[["1-Blowup"]],
  fuel_vars  = fuel_vars,
  stage_name = "1-Blowup"
)

shap_data_list[["2-Rapid Expansion"]] <- compute_shap_for_stage(
  model      = shap_models[["2-Rapid Expansion"]],
  data       = stages[["2-Rapid Expansion"]],
  fuel_vars  = fuel_vars,
  stage_name = "2-Rapid Expansion"
)

shap_data_list[["3-Flanking/Containment"]] <- compute_shap_for_stage(
  model      = shap_models[["3-Flanking/Containment"]],
  data       = stages[["3-Flanking/Containment"]],
  fuel_vars  = fuel_vars,
  stage_name = "3-Flanking/Containment"
)

shap_data_list[["All Stages"]] <- compute_shap_for_stage(
  model      = shap_models[["All Stages"]],
  data       = all_metrics,
  fuel_vars  = fuel_vars,
  stage_name = "All Stages"
)





