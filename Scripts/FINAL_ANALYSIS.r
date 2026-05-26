
################################################################################
#
#               FULL ANALYSIS SCRIPT for the Creek Fire WUI Analysis
#                                   --------
#                              By Hannah Redford
#
################################################################################


#-------------------------------------------------------------------------------
#                             1. LOAD DATA     
#-------------------------------------------------------------------------------

library(mgcv)
library(dplyr)

all_metrics = read.csv("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\NoBuild_0.25mBuff_2m\\buildheight_zoneMeters_naomit3.csv")

day = rast("E:\\CreekFire\\Datasets\\FireProgression\\FireSpread_JulianDay\\FireSpread_Interp_JulianDay.tif")
gofer = rast("G:\\CreekFireWUI\\Datasets\\GOFER\\GOFER_Hourly_375.tif")

#_______________________________________________________________________________

#-------------------------------------------------------------------------------
#          2. CLEAN DATA (get stages, julian day, building densisities)
#-------------------------------------------------------------------------------

all_metrics <- all_metrics %>%
  mutate(damage_binary = ifelse(DAMAGE == "No Damage", 0, 1))


# GET FIRE DAY, JULIAN DAY, DATE
all_metrics$fire_day   <- terra::extract(day, vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340"))[,2]
all_metrics$julian_day <- all_metrics$fire_day
all_metrics$date       <- as.Date(all_metrics$fire_day - 1, origin = "2020-01-01")

# GET STAGE
all_metrics$stage <- case_when(
  all_metrics$fire_day %in% 249:252 ~ "1-Blowup",
  all_metrics$fire_day %in% 253:254 ~ "2-Rapid Expansion",
  all_metrics$fire_day %in% 255:365 ~ "3-Flanking/ Containment",
  TRUE ~ NA_character_
)

table(all_metrics$stage, all_metrics$damage_binary)

# GET HOUR FROM GOFER
points_vect      <- vect(all_metrics, geom = c("x", "y"), crs = crs(gofer))
vals             <- terra::extract(gofer, points_vect)
all_metrics$hour <- as.numeric(as.POSIXct(vals[,2]))

# GET HOMES WITHIN 30FT AND 100FT
ft30_m  <- 30  * 0.3048
ft100_m <- 100 * 0.3048

homes_vect   <- vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340")
homes_buf30  <- buffer(homes_vect, width = ft30_m)
homes_buf100 <- buffer(homes_vect, width = ft100_m)

pairs30  <- relate(homes_buf30,  homes_vect, relation = "contains", pairs = TRUE)
pairs100 <- relate(homes_buf100, homes_vect, relation = "contains", pairs = TRUE)

all_metrics$homes_within_30ft  <- lengths(split(pairs30[,2],  pairs30[,1])) - 1
all_metrics$homes_within_100ft <- lengths(split(pairs100[,2], pairs100[,1])) - 1

stages <- list(
  "1-Blowup"                = all_metrics %>% filter(stage == "1-Blowup"),
  "2-Rapid Expansion"       = all_metrics %>% filter(stage == "2-Rapid Expansion"),
  "3-Flanking/ Containment" = all_metrics %>% filter(stage == "3-Flanking/ Containment")
)


#_______________________________________________________________________________

#-------------------------------------------------------------------------------
#                       3. BUILDING DENSITY RANGES
#-------------------------------------------------------------------------------

library(ggplot2)
library(dplyr)

# ============================================================================
# Calculate Nearest Neighbor Distances
# ============================================================================

cat("=== Calculating nearest neighbor distances ===\n\n")

# Function to calculate nearest neighbor distance for each home
calc_nearest_neighbor <- function(data) {
  
  coords <- as.matrix(data[, c("x", "y")])
  n <- nrow(coords)
  
  nearest_dist <- numeric(n)
  
  for (i in 1:n) {
    # Calculate distances to all other homes
    dists <- sqrt((coords[i, 1] - coords[-i, 1])^2 + 
                    (coords[i, 2] - coords[-i, 2])^2)
    # Find minimum distance
    nearest_dist[i] <- min(dists)
  }
  
  return(nearest_dist)
}

# Calculate for each stage
distance_data <- data.frame()

for (stage_name in names(stages)) {
  
  cat("Processing:", stage_name, "\n")
  
  stage_data <- stages[[stage_name]]
  nearest_dists <- calc_nearest_neighbor(stage_data)
  
  distance_data <- rbind(distance_data, data.frame(
    Stage = stage_name,
    Nearest_Distance_m = nearest_dists
  ))
}

# Calculate for all stages combined
cat("Processing: All Stages Combined\n")
all_nearest_dists <- calc_nearest_neighbor(all_metrics)

distance_data <- rbind(distance_data, data.frame(
  Stage = "All Stages Combined",
  Nearest_Distance_m = all_nearest_dists
))

# Order stages
distance_data$Stage <- factor(distance_data$Stage,
                              levels = c("1-Blowup", 
                                         "2-Rapid Expansion", 
                                         "3-Flanking/ Containment",
                                         "All Stages Combined"))

# Summary statistics
cat("\n=== Summary Statistics ===\n")
summary_stats <- distance_data %>%
  group_by(Stage) %>%
  summarise(
    N = n(),
    Mean = round(mean(Nearest_Distance_m), 1),
    Median = round(median(Nearest_Distance_m), 1),
    SD = round(sd(Nearest_Distance_m), 1),
    Min = round(min(Nearest_Distance_m), 1),
    Max = round(max(Nearest_Distance_m), 1)
  )

print(summary_stats)

# ============================================================================
# Create Boxplot
# ============================================================================

# Calculate means for each stage
mean_values <- distance_data %>%
  group_by(Stage) %>%
  summarise(Mean = mean(Nearest_Distance_m))

# Create boxplot with mean values
p_boxplot_with_means <- ggplot(distance_data, aes(x = Stage, y = Nearest_Distance_m, fill = Stage)) +
  geom_boxplot(alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 3, fill = "white", color = "black") +
  stat_summary(fun = mean, geom = "text", aes(label = round(after_stat(y), 1)), 
               vjust = -1, size = 4, fontface = "bold") +
  scale_fill_manual(values = c("1-Blowup" = "#D4A056",
                               "2-Rapid Expansion" = "#5AB4AC", 
                               "3-Flanking/ Containment" = "#999999",
                               "All Stages Combined" = "#7570b3")) +
  labs(title = "Distribution of Distance to Nearest Home",
       x = "Fire Stage",
       y = "Nearest Neighbor Distance (m)") +
  coord_cartesian(ylim = c(0, 200)) +  # Add this line
  theme_minimal(base_size = 14) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5))

print(p_boxplot_with_means)


#_______________________________________________________________________________
#-------------------------------------------------------------------------------
#             3. LARGE SCALE EFFECTS GAM VARIABLE SELECTION
#-------------------------------------------------------------------------------

library(mgcv)
library(dplyr)

# ============================================================================
# VARIABLE SELECTION: Marra & Wood (2011) Double Penalty Approach
# ============================================================================

# Define fuel variables
fuel_vars <- c("zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
               "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
               "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
               "VegOverHome")

# Convert DAMAGE to binary if not already done
all_metrics <- all_metrics %>%
  mutate(damage_binary = ifelse(DAMAGE == "No Damage", 0, 1))

# Split by fire stage
stages <- split(all_metrics, all_metrics$stage)

# ============================================================================
# Variable Selection Function
# ============================================================================

select_vars_for_stage <- function(stage_data, fuel_vars, linear_vars = NULL) {
  
  # Build smooth terms for continuous vars, linear for low-variance vars
  smooth_terms <- paste0("s(", setdiff(fuel_vars, linear_vars), ", bs='ts')", collapse = " + ")
  
  if (!is.null(linear_vars) && length(linear_vars) > 0) {
    linear_terms <- paste(linear_vars, collapse = " + ")
    formula_str <- paste("damage_binary ~", smooth_terms, "+", linear_terms, "+ s(x, y, bs='ds')")
  } else {
    formula_str <- paste("damage_binary ~", smooth_terms, "+ s(x, y, bs='ds')")
  }
  
  cat("Fitting model with", nrow(stage_data), "observations...\n")
  start_time <- Sys.time()
  
  # Fit GAM with double penalty (select=TRUE)
  gam_model <- gam(as.formula(formula_str),
                   data = stage_data,
                   family = binomial(),
                   method = "REML",      # REML recommended over GCV
                   select = TRUE)        # enables double penalty for shrinkage
  
  elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 2)
  cat("Model fit completed in", elapsed, "minutes\n")
  
  # Extract effective degrees of freedom (EDF) for each term
  summary_model <- summary(gam_model)
  
  # Variables with EDF close to 0 are unimportant
  # Extract EDFs for each fuel variable smooth
  edf_results <- data.frame(
    variable = fuel_vars,
    edf = summary_model$s.table[1:length(fuel_vars), "edf"],
    p_value = summary_model$s.table[1:length(fuel_vars), "p-value"]
  )
  
  # Select variables with EDF > threshold (0.5)
  selected_vars <- edf_results$variable[edf_results$edf > 0.5]
  
  return(list(
    model = gam_model,
    edf_results = edf_results,
    selected_vars = selected_vars
  ))
}

# ============================================================================
# Run Variable Selection for Each Stage
# ============================================================================

results_by_stage <- list()

for (stage_name in names(stages)) {
  cat("\n========================================\n")
  cat("Processing stage:", stage_name, "\n")
  cat("========================================\n")
  
  results_by_stage[[stage_name]] <- select_vars_for_stage(
    stages[[stage_name]], 
    fuel_vars, 
    linear_vars = "homes_within_100ft"
  )
  
  # Save intermediate results
  saveRDS(results_by_stage[[stage_name]], 
          file = paste0("stage_results_", gsub("[^A-Za-z0-9]", "_", stage_name), ".rds"))
  
  cat("\nSelected variables (EDF > 0.5):\n")
  print(results_by_stage[[stage_name]]$selected_vars)
  cat("\n")
}

# ============================================================================
# View EDF Results for All Stages
# ============================================================================

for (stage_name in names(results_by_stage)) {
  cat("\n=== Stage:", stage_name, "===\n")
  
  edf_df <- results_by_stage[[stage_name]]$edf_results
  edf_df <- edf_df[order(-edf_df$edf), ]
  
  # Show top variables
  cat("\nTop 10 variables by EDF:\n")
  print(head(edf_df, 10))
  
  # Show selected variables (EDF > 0.5)
  selected <- edf_df[edf_df$edf > 0.5, ]
  cat("\nSelected variables (EDF > 0.5):\n")
  if (nrow(selected) > 0) {
    print(selected)
  } else {
    cat("None\n")
  }
}

# ============================================================================
# Create Summary Table
# ============================================================================

# Table 1: Which variables selected by which stage
selection_table <- data.frame(
  Variable = fuel_vars,
  stringsAsFactors = FALSE
)

for (stage_name in names(results_by_stage)) {
  selected <- results_by_stage[[stage_name]]$selected_vars
  selection_table[[stage_name]] <- ifelse(selection_table$Variable %in% selected, "✓", "")
}

print(selection_table)
write.csv(selection_table, "variable_selection_summary.csv", row.names = FALSE)

# Table 2: Model performance summary
performance_table <- data.frame(
  Stage = names(results_by_stage),
  N = sapply(stages, nrow),
  Prop_Damaged = round(sapply(stages, function(x) mean(x$damage_binary)), 3),
  N_Vars_Selected = sapply(results_by_stage, function(x) length(x$selected_vars)),
  Dev_Explained = sapply(results_by_stage, function(x) {
    round(summary(x$model)$dev.expl * 100, 1)
  }),
  AIC = sapply(results_by_stage, function(x) round(AIC(x$model), 1))
)

print(performance_table)

# ============================================================================
# Extract Selected Variables for AUC Analysis
# ============================================================================

selected_vars_by_stage <- list()

for (stage_name in names(results_by_stage)) {
  selected_vars_by_stage[[stage_name]] <- results_by_stage[[stage_name]]$selected_vars
  
  cat("\n", stage_name, ":\n", sep="")
  cat("  Variables:", paste(selected_vars_by_stage[[stage_name]], collapse = ", "), "\n")
}

# For "All Stages Combined" - union of all selected variables
all_selected_vars <- unique(unlist(selected_vars_by_stage))
cat("\nAll Stages Combined:\n")
cat("  Variables:", paste(all_selected_vars, collapse = ", "), "\n")


#-------------------------------------------------------------------------------
#      4. GAM MODEL COMPARISON (spatial, nonstpaial, temporal, spatiotemporal)
#-------------------------------------------------------------------------------

library(mgcv)
library(rsample)
library(pROC)
library(caret)
library(dplyr)
library(ggplot2)
library(stringr)

# ============================================================================
# STEP 1: Variable Selection (Already Done - Use Marra & Wood Results)
# ============================================================================

# Extract selected variables from your Marra & Wood spatial GAM analysis
selected_vars_by_stage <- list()

for (stage_name in names(results_by_stage)) {
  
  # Variables with EDF > 0.5 from spatial smooth models
  selected_vars_by_stage[[stage_name]] <- results_by_stage[[stage_name]]$edf_results$variable[
    results_by_stage[[stage_name]]$edf_results$edf > 0.5
  ]
  
  cat(stage_name, ":\n")
  cat("  Selected variables:", paste(selected_vars_by_stage[[stage_name]], collapse = ", "), "\n")
}

# For "All Stages Combined" - use union of all selected variables
all_selected_vars <- unique(unlist(selected_vars_by_stage))
cat("\nAll stages combined:\n")
cat("  Selected variables:", paste(all_selected_vars, collapse = ", "), "\n\n")

# ============================================================================
# STEP 2: Helper Functions
# ============================================================================

# Extract AUC + 95% CI
extract_auc_ci <- function(auc_obj) {
  ci_vals <- ci.auc(auc_obj)
  c(auc = as.numeric(ci_vals[2]),
    lower = as.numeric(ci_vals[1]),
    upper = as.numeric(ci_vals[3]))
}

# ============================================================================
# STEP 3: Evaluation Functions for All Model Types
# ============================================================================

# 1. Fuel-Only (Non-Spatial, Non-Temporal)
evaluate_fuel_only <- function(df, fuel_vars, stage_label, seed = 123) {
  
  if (length(fuel_vars) == 0) {
    cat("  No variables selected for fuel-only model\n")
    return(NULL)
  }
  
  formula_str <- paste("damage_binary ~", paste(fuel_vars, collapse = " + "))
  
  set.seed(seed)
  split <- initial_split(df, prop = 0.7, strata = damage_binary)
  train_data <- training(split)
  test_data  <- testing(split)
  
  cat("  Fuel-only formula:", formula_str, "\n")
  
  model <- bam(as.formula(formula_str), 
               data = train_data,
               family = binomial(link = "logit"),
               method = "fREML")
  
  test_data$pred_prob <- predict(model, newdata = test_data, type = "response")
  test_data$pred_class <- ifelse(test_data$pred_prob > 0.5, 1, 0)
  
  auc_val <- auc(test_data$damage_binary, test_data$pred_prob)
  cm <- confusionMatrix(factor(test_data$pred_class), 
                        factor(test_data$damage_binary), 
                        positive = "1")
  
  list(stage = stage_label, 
       auc = auc_val, 
       accuracy = cm$overall["Accuracy"],
       model = model)
}

# 2. Spatial (Fuel + Spatial Smooth)
evaluate_spatial <- function(df, fuel_vars, stage_label, seed = 999) {
  
  if (length(fuel_vars) == 0) {
    formula_str <- "damage_binary ~ s(x, y, bs = 'ds')"
  } else {
    formula_str <- paste("damage_binary ~ s(x, y, bs = 'ds') +", 
                         paste(fuel_vars, collapse = " + "))
  }
  
  set.seed(seed)
  split <- initial_split(df, prop = 0.7, strata = damage_binary)
  train_data <- training(split)
  test_data  <- testing(split)
  
  cat("  Spatial formula:", formula_str, "\n")
  
  model <- bam(as.formula(formula_str), 
               data = train_data,
               family = binomial(link = "logit"),
               method = "fREML")
  
  test_data$pred_prob <- predict(model, newdata = test_data, type = "response")
  test_data$pred_class <- ifelse(test_data$pred_prob > 0.5, 1, 0)
  
  auc_val <- auc(test_data$damage_binary, test_data$pred_prob)
  cm <- confusionMatrix(factor(test_data$pred_class), 
                        factor(test_data$damage_binary), 
                        positive = "1")
  
  list(stage = stage_label, 
       auc = auc_val, 
       accuracy = cm$overall["Accuracy"],
       model = model)
}

# 3. Temporal (Fuel + Hour)
evaluate_temporal <- function(df, fuel_vars, stage_label, seed = 456) {
  
  if (length(fuel_vars) == 0) {
    formula_str <- "damage_binary ~ s(hour, bs = 'cs', k = 5)"
  } else {
    formula_str <- paste("damage_binary ~ s(hour, bs = 'cs', k = 5) +", 
                         paste(fuel_vars, collapse = " + "))
  }
  
  set.seed(seed)
  split <- initial_split(df, prop = 0.7, strata = damage_binary)
  train_data <- training(split)
  test_data  <- testing(split)
  
  cat("  Temporal formula:", formula_str, "\n")
  
  model <- bam(as.formula(formula_str), 
               data = train_data,
               family = binomial(link = "logit"),
               method = "fREML")
  
  test_data$pred_prob <- predict(model, newdata = test_data, type = "response")
  test_data$pred_class <- ifelse(test_data$pred_prob > 0.5, 1, 0)
  
  auc_val <- auc(test_data$damage_binary, test_data$pred_prob)
  cm <- confusionMatrix(factor(test_data$pred_class), 
                        factor(test_data$damage_binary), 
                        positive = "1")
  
  list(stage = stage_label, 
       auc = auc_val, 
       accuracy = cm$overall["Accuracy"],
       model = model)
}

# 4. Spatio-Temporal (Fuel + Spatial + Hour)
evaluate_spatiotemporal <- function(df, fuel_vars, stage_label, seed = 789) {
  
  if (length(fuel_vars) == 0) {
    formula_str <- "damage_binary ~ s(hour, bs = 'cs', k = 5) + s(x, y, bs = 'ds')"
  } else {
    formula_str <- paste("damage_binary ~ s(hour, bs = 'cs', k = 5) + s(x, y, bs = 'ds') +", 
                         paste(fuel_vars, collapse = " + "))
  }
  
  set.seed(seed)
  split <- initial_split(df, prop = 0.7, strata = damage_binary)
  train_data <- training(split)
  test_data  <- testing(split)
  
  cat("  Spatio-temporal formula:", formula_str, "\n")
  
  model <- bam(as.formula(formula_str), 
               data = train_data,
               family = binomial(link = "logit"),
               method = "fREML")
  
  test_data$pred_prob <- predict(model, newdata = test_data, type = "response")
  test_data$pred_class <- ifelse(test_data$pred_prob > 0.5, 1, 0)
  
  auc_val <- auc(test_data$damage_binary, test_data$pred_prob)
  cm <- confusionMatrix(factor(test_data$pred_class), 
                        factor(test_data$damage_binary), 
                        positive = "1")
  
  list(stage = stage_label, 
       auc = auc_val, 
       accuracy = cm$overall["Accuracy"],
       model = model)
}

# ============================================================================
# STEP 4: Run All 4 Model Types for Each Stage
# ============================================================================

all_results <- list()

for (stage_name in names(stages)) {
  
  cat("\n========================================\n")
  cat("STAGE:", stage_name, "\n")
  cat("========================================\n")
  
  df <- stages[[stage_name]]
  vars <- selected_vars_by_stage[[stage_name]]
  
  cat("Sample size:", nrow(df), "\n")
  cat("Damaged:", sum(df$damage_binary), 
      "(", round(100*mean(df$damage_binary), 1), "%)\n")
  cat("Selected fuel variables:", paste(vars, collapse = ", "), "\n\n")
  
  cat("Fitting models...\n")
  
  all_results[[stage_name]] <- list(
    fuel_only = evaluate_fuel_only(df, vars, stage_name),
    spatial = evaluate_spatial(df, vars, stage_name),
    temporal = evaluate_temporal(df, vars, stage_name),
    spatiotemporal = evaluate_spatiotemporal(df, vars, stage_name)
  )
  
  cat("\n")
}


all_results[["All_Stages"]] <- list(
  fuel_only = evaluate_fuel_only(all_metrics, all_selected_vars, "All Stages"),
  spatial = evaluate_spatial(all_metrics, all_selected_vars, "All Stages"),
  temporal = evaluate_temporal(all_metrics, all_selected_vars, "All Stages"),
  spatiotemporal = evaluate_spatiotemporal(all_metrics, all_selected_vars, "All Stages")
)


# ============================================================================
# STEP 5: Extract AUCs and Create Comparison DataFrame
# ============================================================================

auc_results <- data.frame()

for (stage_name in names(all_results)) {
  
  stage_label <- ifelse(stage_name == "All_Stages", "All Stages Combined", stage_name)
  
  # Fuel-only
  if (!is.null(all_results[[stage_name]]$fuel_only)) {
    auc_fo <- extract_auc_ci(all_results[[stage_name]]$fuel_only$auc)
    auc_results <- rbind(auc_results, data.frame(
      Stage = stage_label,
      Model = "Non-Spatial",
      AUC = auc_fo["auc"],
      Lower = auc_fo["lower"],
      Upper = auc_fo["upper"]
    ))
  }
  
  # Spatial
  auc_sp <- extract_auc_ci(all_results[[stage_name]]$spatial$auc)
  auc_results <- rbind(auc_results, data.frame(
    Stage = stage_label,
    Model = "Spatial",
    AUC = auc_sp["auc"],
    Lower = auc_sp["lower"],
    Upper = auc_sp["upper"]
  ))
  
  # Temporal
  auc_tm <- extract_auc_ci(all_results[[stage_name]]$temporal$auc)
  auc_results <- rbind(auc_results, data.frame(
    Stage = stage_label,
    Model = "Temporal",
    AUC = auc_tm["auc"],
    Lower = auc_tm["lower"],
    Upper = auc_tm["upper"]
  ))
  
  # Spatio-Temporal
  auc_st <- extract_auc_ci(all_results[[stage_name]]$spatiotemporal$auc)
  auc_results <- rbind(auc_results, data.frame(
    Stage = stage_label,
    Model = "Spatio-Temporal",
    AUC = auc_st["auc"],
    Lower = auc_st["lower"],
    Upper = auc_st["upper"]
  ))
}

print(auc_results)

# ============================================================================
# STEP 6: Create Comparison Plot
# ============================================================================

auc_compare_plot <- ggplot(auc_results, aes(x = Stage, y = AUC, color = Model, shape = Model)) +
  geom_pointrange(aes(ymin = Lower, ymax = Upper),
                  position = position_dodge(width = 0.5), 
                  size = 1.2, linewidth = 0.9) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50", alpha = 0.5) +
  geom_vline(xintercept = 3.5, linetype = "solid", color = "black", linewidth = 0.7) +
  labs(title = "AUC Comparison: Model Performance by Fire Stage",
       y = "AUC (95% CI)", 
       x = "",
       caption = "Dashed line at 0.5 represents random guessing") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 12)) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "right") +
  ylim(0.3, 1.0)

print(auc_compare_plot)

#ggsave("auc_comparison_plot.png", auc_compare_plot, width = 14, height = 8, dpi = 300)

# ============================================================================
# STEP 7: Summary Statistics
# ============================================================================

cat("\n========================================\n")
cat("SUMMARY STATISTICS\n")
cat("========================================\n")

summary_stats <- auc_results %>%
  group_by(Model) %>%
  summarise(
    Mean_AUC = mean(AUC),
    Min_AUC = min(AUC),
    Max_AUC = max(AUC),
    SD_AUC = sd(AUC)
  ) %>%
  arrange(desc(Mean_AUC))

print(summary_stats)


#_______________________________________________________________________________
#-------------------------------------------------------------------------------
#          4.1. LARGE SCALE EFFECTS VARIABLE IMPORTANCE (FULL MODEL - vars split by Spatial Risk)
#-------------------------------------------------------------------------------

library(ggplot2)
library(dplyr)

# ============================================================================
# COEFFICIENT PLOT - Stage-Specific + Full Model
# ============================================================================

coef_data <- data.frame()

# Extract from stage-specific models
for (stage_name in names(results_by_stage)) {
  
  stage_vars <- results_by_stage[[stage_name]]$edf_results$variable[
    results_by_stage[[stage_name]]$edf_results$edf > 0.5
  ]
  
  if (length(stage_vars) > 0) {
    
    stage_data <- stages[[stage_name]]
    model <- results_by_stage[[stage_name]]$model
    
    for (var in stage_vars) {
      
      var_range <- seq(min(stage_data[[var]], na.rm = TRUE),
                       max(stage_data[[var]], na.rm = TRUE),
                       length.out = 100)
      
      pred_data <- data.frame(
        x = rep(median(stage_data$x), 100),
        y = rep(median(stage_data$y), 100)
      )
      
      for (v in fuel_vars) {
        if (v == var) {
          pred_data[[v]] <- var_range
        } else {
          pred_data[[v]] <- rep(median(stage_data[[v]]), 100)
        }
      }
      
      preds <- predict(model, newdata = pred_data, type = "response")
      
      # Convert to log-odds
      log_odds_min <- log(preds[1] / (1 - preds[1] + 1e-10))
      log_odds_max <- log(preds[100] / (1 - preds[100] + 1e-10))
      effect <- log_odds_max - log_odds_min
      
      coef_data <- rbind(coef_data, data.frame(
        Variable = var,
        Stage = stage_name,
        Estimate = effect
      ))
    }
  }
}

# ============================================================================
# FULL MODEL VARIABLE SELECTION (Run this first!)
# ============================================================================

cat("=== FITTING FULL MODEL ===\n")

# Separate smooth vs linear vars
linear_vars <- "homes_within_100ft"
smooth_vars <- setdiff(fuel_vars, linear_vars)

smooth_terms <- paste0("s(", smooth_vars, ", bs='ts')", collapse = " + ")
linear_terms <- paste(linear_vars, collapse = " + ")
formula_str  <- paste("damage_binary ~", smooth_terms, "+", linear_terms, "+ s(x, y, bs='ds')")

cat("Fitting GAM with variable selection on all data...\n")
start_time <- Sys.time()

full_model <- gam(as.formula(formula_str),
                  data    = all_metrics,
                  family  = binomial(),
                  method  = "REML",
                  select  = TRUE)

elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 2)
cat("Model fit completed in", elapsed, "minutes\n")

# Extract EDFs
model_summary <- summary(full_model)

edf_results <- data.frame(
  variable = fuel_vars,
  edf = model_summary$s.table[1:length(fuel_vars), "edf"],
  p_value = model_summary$s.table[1:length(fuel_vars), "p-value"]
)

edf_results <- edf_results[order(-edf_results$edf), ]

# Select variables
selected_vars <- edf_results$variable[edf_results$edf > 0.5]

cat("=== Selected Variables (EDF > 0.5) ===\n")
print(edf_results[edf_results$edf > 0.5, ])
cat("\n")

# Add full model results
full_model_vars <- selected_vars  # From the full model variable selection


if (length(full_model_vars) > 0) {
  
  for (var in full_model_vars) {
    
    var_range <- seq(min(all_metrics[[var]], na.rm = TRUE),  # Changed all_data to all_metrics
                     max(all_metrics[[var]], na.rm = TRUE),  # Changed all_data to all_metrics
                     length.out = 100)
    
    pred_data <- data.frame(
      x = rep(median(all_metrics$x), 100),  # Changed all_data to all_metrics
      y = rep(median(all_metrics$y), 100)   # Changed all_data to all_metrics
    )
    
    for (v in fuel_vars) {
      if (v == var) {
        pred_data[[v]] <- var_range
      } else {
        pred_data[[v]] <- rep(median(all_metrics[[v]]), 100)  # Changed all_data to all_metrics
      }
    }
    
    preds <- predict(full_model, newdata = pred_data, type = "response")
    
    # Convert to log-odds
    log_odds_min <- log(preds[1] / (1 - preds[1] + 1e-10))
    log_odds_max <- log(preds[100] / (1 - preds[100] + 1e-10))
    effect <- log_odds_max - log_odds_min
    
    coef_data <- rbind(coef_data, data.frame(
      Variable = var,
      Stage = "All Stages Combined",
      Estimate = effect
    ))
  }
}

# Get all unique variables across all models
all_variables <- unique(coef_data$Variable)

# Make Variable a factor with all levels
coef_data$Variable <- factor(coef_data$Variable, levels = all_variables)

# Create complete data frame with all variable/stage combinations
# This ensures missing combinations show as empty (height 0)
complete_data <- expand.grid(
  Variable = all_variables,
  Stage = unique(coef_data$Stage),
  stringsAsFactors = FALSE
)

# Join with actual data
coef_data_complete <- complete_data %>%
  left_join(coef_data, by = c("Variable", "Stage")) %>%
  mutate(Estimate = ifelse(is.na(Estimate), 0, Estimate))

# Reorder stages
coef_data_complete$Stage <- factor(coef_data_complete$Stage,
                                   levels = c("1-Blowup", 
                                              "2-Rapid Expansion", 
                                              "3-Flanking/ Containment",
                                              "All Stages Combined"))

# Create plot with fixed scales
p <- ggplot(coef_data_complete, aes(x = Estimate, y = Variable, fill = Stage)) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "solid", color = "black") +
  facet_wrap(~ Stage, ncol = 4, scales = "fixed") +
  scale_fill_manual(values = c("1-Blowup" = "#D4A056",
                               "2-Rapid Expansion" = "#5AB4AC", 
                               "3-Flanking/ Containment" = "#999999",
                               "All Stages Combined" = "#7570b3")) +
  labs(title = "Variable Importance Across Fire Stages",
       x = "Estimate (Effect on Log-Odds of Destruction)",
       y = "Variable") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right",
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(size = 11))

print(p)

### PLOT COLORED BY ZONE
# Add zone grouping to coef_data_complete
get_fuel_zone <- function(var) {
  case_when(
    grepl("^zone0", var)       ~ "Zone 0 (0-2m)",
    grepl("^zone1", var)       ~ "Zone 1 (2-10m)",
    grepl("^zone2", var)       ~ "Zone 2 (10-30m)",
    grepl("homes_within", var) ~ "House Density",
    TRUE                       ~ "Other"
  )
}

coef_data_complete$fuel_zone <- get_fuel_zone(coef_data_complete$Variable)

zone_colors <- c(
  "Zone 0 (0-2m)"   = "#2C7BB6",
  "Zone 1 (2-10m)"  = "#74ADD1",
  "Zone 2 (10-30m)" = "#ABD9E9",
  "House Density"   = "#D9D9D9"
)

zone_order <- coef_data_complete %>%
  mutate(zone_rank = case_when(
    grepl("^zone0", Variable)       ~ 1,
    grepl("^zone1", Variable)       ~ 2,
    grepl("^zone2", Variable)       ~ 3,
    grepl("homes_within", Variable) ~ 4,
    TRUE                            ~ 5
  )) %>%
  arrange(desc(zone_rank), desc(Variable)) %>%
  pull(Variable) %>%
  unique()

coef_data_complete$Variable <- factor(coef_data_complete$Variable, levels = zone_order)

p <- ggplot(coef_data_complete, aes(x = Estimate, y = Variable, fill = fuel_zone)) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "solid", color = "black") +
  facet_wrap(~ Stage, ncol = 4, scales = "fixed") +
  scale_fill_manual(values = zone_colors) +
  labs(title = "Variable Importance Across Fire Stages",
       x     = "Estimate (Effect on Log-Odds of Destruction)",
       y     = "Variable",
       fill  = "Fuel Zone") +
  theme_minimal(base_size = 14) +
  theme(legend.position    = "right",
        panel.grid.minor   = element_blank(),
        strip.background   = element_rect(fill = "gray90"),
        strip.text         = element_text(size = 11))
print(p)

#_______________________________________________________________________________
#-------------------------------------------------------------------------------
#          5. FINE SCALE EFFECTS VARIABLE IMPORTANCE (FULL MODEL - vars split by Spatial Risk)
#-------------------------------------------------------------------------------

library(mgcv)
library(ggplot2)
library(dplyr)
library(gridExtra)
library(pROC)
library(rsample)
library(caret)

# ============================================================================
# SINGLE MODEL APPROACH - All Homes, Stratified by Spatial Risk
# ============================================================================

cat("========================================\n")
cat("SINGLE MODEL WITH SPATIAL RISK ZONES\n")
cat("========================================\n\n")

# Use ALL data (not split by stage)
all_data <- all_metrics

cat("Total homes:", nrow(all_data), "\n")
cat("Damaged:", sum(all_data$damage_binary), 
    "(", round(100*mean(all_data$damage_binary), 1), "%)\n\n")

# ============================================================================
# STEP 1: Variable Selection on Full Dataset
# ============================================================================

cat("=== STEP 1: Variable Selection ===\n\n")

# Extract EDFs
model_summary <- summary(full_model)

edf_results <- data.frame(
  variable = fuel_vars,
  edf = model_summary$s.table[1:length(fuel_vars), "edf"],
  p_value = model_summary$s.table[1:length(fuel_vars), "p-value"]
)

edf_results <- edf_results[order(-edf_results$edf), ]

# Select variables
selected_vars <- edf_results$variable[edf_results$edf > 0.5]

cat("=== Selected Variables (EDF > 0.5) ===\n")
print(edf_results[edf_results$edf > 0.5, ])
cat("\n")

cat("Model deviance explained:", 
    round(model_summary$dev.expl * 100, 1), "%\n")
cat("AIC:", round(AIC(full_model), 1), "\n\n")

# Save
saveRDS(list(
  model = full_model,
  selected_vars = selected_vars,
  edf_results = edf_results
), "full_model_results.rds")

# ============================================================================
# STEP 2: Define Optimal Risk Zones
# ============================================================================
cat("=== STEP 2: Define Risk Zones ===\n\n")

# Get predicted probabilities for all homes
all_preds <- predict(full_model, type = "response")

# Use quantiles to define risk zones (10th, 50th, 90th percentile)
risk_quantiles <- quantile(all_preds, c(0.1, 0.5, 0.9))

cat("Risk zone thresholds:\n")
cat("  Low Risk:    P(damage) <", round(risk_quantiles[1], 3), "(10th percentile)\n")
cat("  Medium Risk: P(damage) ≈", round(risk_quantiles[2], 3), "(50th percentile)\n")
cat("  High Risk:   P(damage) >", round(risk_quantiles[3], 3), "(90th percentile)\n\n")

# Assign risk zones
all_data$risk_zone <- cut(
  all_preds,
  breaks = c(-Inf, risk_quantiles[1], risk_quantiles[3], Inf),
  labels = c("Low Risk", "Medium Risk", "High Risk")
)

# Summary
cat("=== Risk Zone Distribution ===\n")
risk_summary <- all_data %>%
  group_by(risk_zone) %>%
  summarise(
    N = n(),
    Actual_Damage_Rate = round(mean(damage_binary), 3),
    Mean_Pred_Prob = round(mean(all_preds[all_data$risk_zone == risk_zone[1]]), 3)
  )
print(risk_summary)
cat("\n")

# Save risk zones
all_data$pred_prob <- all_preds

# ============================================================================
# STEP 3: Evaluate Model Performance (Train/Test Split)
# ============================================================================

cat("=== STEP 3: Model Performance ===\n\n")

set.seed(999)
split <- initial_split(all_data, prop = 0.7, strata = damage_binary)
train_data <- training(split)
test_data <- testing(split)

# Build formula with selected variables
if (length(selected_vars) > 0) {
  smooth_terms_selected <- paste0("s(", selected_vars, ", bs='ts')", collapse = " + ")
  final_formula <- paste("damage_binary ~", smooth_terms_selected, "+ s(x, y, bs='ds')")
} else {
  final_formula <- "damage_binary ~ s(x, y, bs='ds')"
}

# Fix formula - force homes_within_100ft to linear
final_formula_fixed <- gsub("s(homes_within_100ft, bs='ts')", 
                            "homes_within_100ft", 
                            final_formula, fixed = TRUE)

cat("Final formula (fixed):", final_formula_fixed, "\n\n")

cat("Fitting final model on training data...\n")
train_model <- bam(as.formula(final_formula_fixed),
                   data   = train_data,
                   family = binomial(),
                   method = "fREML")
# Predict on test data
test_data$pred_prob_test <- predict(train_model, newdata = test_data, type = "response")

# Calculate AUC
auc_val <- auc(test_data$damage_binary, test_data$pred_prob_test)
auc_ci <- ci.auc(auc_val)

cat("Test AUC:", round(auc_val, 3), 
    "(95% CI:", round(auc_ci[1], 3), "-", round(auc_ci[3], 3), ")\n\n")

# ============================================================================
# STEP 4: Partial Effects by Risk Zone (FIXED)
# ============================================================================

cat("=== STEP 4: Partial Effects by Risk Zone ===\n\n")

# Find representative homes for each zone (closest to 10th, 50th, 90th percentile)
target_probs <- risk_quantiles

zone_representatives <- sapply(target_probs, function(target) {
  which.min(abs(all_preds - target))
})

x_locs <- all_data$x[zone_representatives]
y_locs <- all_data$y[zone_representatives]
baseline_probs <- all_preds[zone_representatives]

cat("Representative homes:\n")
cat("Low Risk:    P(damage) =", round(baseline_probs[1], 3), 
    "(x =", round(x_locs[1]), ", y =", round(y_locs[1]), ")\n")
cat("Medium Risk: P(damage) =", round(baseline_probs[2], 3), 
    "(x =", round(x_locs[2]), ", y =", round(y_locs[2]), ")\n")
cat("High Risk:   P(damage) =", round(baseline_probs[3], 3), 
    "(x =", round(x_locs[3]), ", y =", round(y_locs[3]), ")\n\n")

# Create partial effect plots
partial_plots <- list()
partial_plots_by_zone <- list()

for (var in selected_vars) {
  
  cat("Creating partial effect plot for:", var, "\n")
  
  var_range <- seq(min(all_data[[var]], na.rm = TRUE),
                   max(all_data[[var]], na.rm = TRUE),
                   length.out = 100)
  
  all_zone_preds <- data.frame()
  
  # Get predictions at each risk zone location
  for (i in 1:3) {
    
    pred_data <- data.frame(
      x = rep(x_locs[i], 100),
      y = rep(y_locs[i], 100)
    )
    
    # Add ALL fuel variables (not just selected ones)
    # This is critical - the model was fit with all variables
    for (v in fuel_vars) {  # Use fuel_vars, not selected_vars
      if (v == var) {
        pred_data[[v]] <- var_range  # Vary this one
      } else {
        pred_data[[v]] <- rep(median(all_data[[v]]), 100)  # Hold constant
      }
    }
    
    pred_data$pred_prob <- predict(full_model, newdata = pred_data, type = "response")
    pred_data$risk_zone <- c("Low Risk", "Medium Risk", "High Risk")[i]
    pred_data$fuel_value <- var_range
    
    all_zone_preds <- rbind(all_zone_preds, pred_data)
  }
  
  all_zone_preds$risk_zone <- factor(all_zone_preds$risk_zone, 
                                     levels = c("Low Risk", "Medium Risk", "High Risk"))
  
  # Average across zones
  avg_preds <- all_zone_preds %>%
    group_by(fuel_value) %>%
    summarise(
      pred_prob_mean = mean(pred_prob),
      pred_prob_min = min(pred_prob),
      pred_prob_max = max(pred_prob)
    )
  
  effect_size <- max(avg_preds$pred_prob_mean) - min(avg_preds$pred_prob_mean)
  
  # Averaged plot with ribbon
  p_avg <- ggplot(avg_preds, aes(x = fuel_value, y = pred_prob_mean)) +
    geom_ribbon(aes(ymin = pred_prob_min, ymax = pred_prob_max), 
                fill = "steelblue", alpha = 0.3) +
    geom_line(size = 1.5, color = "steelblue") +
    geom_hline(yintercept = 0.5, linetype = "dashed", alpha = 0.3) +
    labs(title = var,
         subtitle = paste0("Effect size Δ = ", round(effect_size, 2)),
         x = gsub("_", " ", var),
         y = "P(Damage)") +
    theme_minimal(base_size = 12) +
    ylim(0, 1)
  
  partial_plots[[var]] <- p_avg
  
  # By-zone plot
  p_zone <- ggplot(all_zone_preds, aes(x = fuel_value, y = pred_prob, color = risk_zone)) +
    geom_line(size = 1.2) +
    geom_hline(yintercept = 0.5, linetype = "dashed", alpha = 0.3) +
    scale_color_manual(values = c("Low Risk" = "blue", 
                                  "Medium Risk" = "orange", 
                                  "High Risk" = "red")) +
    labs(title = var,
         x = gsub("_", " ", var),
         y = "P(Damage)",
         color = "Risk Zone") +
    theme_minimal(base_size = 12) +
    ylim(0, 1)
  
  partial_plots_by_zone[[var]] <- p_zone
}

# Save plots
if (length(partial_plots) > 0) {
  combined_avg <- do.call(grid.arrange, c(partial_plots, ncol = 3))
  ggsave("partial_effects_single_model_averaged.png",
         combined_avg, width = 13, 
         height = ceiling(length(partial_plots)/3) * 3.5, dpi = 300)
  
  combined_zone <- do.call(grid.arrange, c(partial_plots_by_zone, ncol = 3))
  ggsave("partial_effects_single_model_by_zone.png",
         combined_zone, width = 13, 
         height = ceiling(length(partial_plots_by_zone)/3) * 3.5, dpi = 300)
}

# ============================================================================
# STEP 5: Create Summary Tables (ALSO FIXED)
# ============================================================================

cat("\n=== STEP 5: Summary Tables ===\n\n")

# Effect size table
effect_summary <- data.frame()

for (var in selected_vars) {
  
  var_range <- seq(min(all_data[[var]], na.rm = TRUE),
                   max(all_data[[var]], na.rm = TRUE),
                   length.out = 100)
  
  for (i in 1:3) {
    
    pred_data <- data.frame(
      x = rep(x_locs[i], 100),
      y = rep(y_locs[i], 100)
    )
    
    # Add ALL fuel variables
    for (v in fuel_vars) {  # Changed from selected_vars to fuel_vars
      if (v == var) {
        pred_data[[v]] <- var_range
      } else {
        pred_data[[v]] <- rep(median(all_data[[v]]), 100)
      }
    }
    
    preds <- predict(full_model, newdata = pred_data, type = "response")
    
    effect_summary <- rbind(effect_summary, data.frame(
      Variable = var,
      Risk_Zone = c("Low Risk", "Medium Risk", "High Risk")[i],
      Min_Prob = round(min(preds), 3),
      Max_Prob = round(max(preds), 3),
      Effect_Size = round(max(preds) - min(preds), 3)
    ))
  }
}

print(effect_summary)
write.csv(effect_summary, "effect_sizes_by_risk_zone.csv", row.names = FALSE)


#_______________________________________________________________________________
#_______________________________________________________________________________

#-------------------------------------------------------------------------------
#           6. Cross Validation for Predictions
#-------------------------------------------------------------------------------

library(mgcv)
library(ggplot2)
library(dplyr)

# ============================================================================
# CROSS-VALIDATED PREDICTIONS FOR MAPPING
# ============================================================================

cat("=== GENERATING CROSS-VALIDATED PREDICTIONS ===\n\n")

# Set up 10-fold cross-validation
set.seed(42)
n_folds <- 10
all_data$fold <- sample(rep(1:n_folds, length.out = nrow(all_data)))

# Storage for CV predictions
cv_predictions <- numeric(nrow(all_data))

# Build formula with selected variables
if (length(selected_vars) > 0) {
  linear_vars    <- intersect(selected_vars, "homes_within_100ft")
  smooth_vars    <- setdiff(selected_vars, linear_vars)
  
  smooth_terms_selected <- if (length(smooth_vars) > 0) {
    paste0("s(", smooth_vars, ", bs='ts')", collapse = " + ")
  } else NULL
  
  linear_terms_selected <- if (length(linear_vars) > 0) {
    paste(linear_vars, collapse = " + ")
  } else NULL
  
  all_terms  <- paste(c(smooth_terms_selected, linear_terms_selected), collapse = " + ")
  cv_formula <- paste("damage_binary ~", all_terms, "+ s(x, y, bs='ds')")
} else {
  cv_formula <- "damage_binary ~ s(x, y, bs='ds')"
}

cat("Using formula:", cv_formula, "\n\n")

# Cross-validation loop
for (fold in 1:n_folds) {
  
  cat("Fold", fold, "of", n_folds, "...\n")
  
  train_fold <- all_data[all_data$fold != fold, ]
  test_fold  <- all_data[all_data$fold == fold, ]
  
  fold_model <- bam(as.formula(cv_formula),
                    data   = train_fold,
                    family = binomial(),
                    method = "fREML")
  
  test_indices <- which(all_data$fold == fold)
  cv_predictions[test_indices] <- predict(fold_model,
                                          newdata = test_fold,
                                          type    = "response")
}

cat("\nCross-validation complete!\n\n")

# Add CV predictions to data
all_data$cv_pred_prob <- cv_predictions

# Calculate overall CV AUC
library(pROC)
cv_auc <- auc(all_data$damage_binary, all_data$cv_pred_prob)
cv_auc_ci <- ci.auc(cv_auc)

cat("Cross-validated AUC:", round(cv_auc, 3), "\n")
cat("95% CI: [", round(cv_auc_ci[1], 3), ",", round(cv_auc_ci[3], 3), "]\n\n")

# ============================================================================
# Define Risk Zones Using CV Predictions
# ============================================================================

cat("=== DEFINING RISK ZONES FROM CV PREDICTIONS ===\n\n")

# Use tertiles of CV predictions
risk_quantiles_cv <- quantile(cv_predictions, c(0.33, 0.67))

cat("Risk zone thresholds (CV predictions):\n")
cat("  Low/Medium boundary:", round(risk_quantiles_cv[1], 3), "\n")
cat("  Medium/High boundary:", round(risk_quantiles_cv[2], 3), "\n\n")

all_data$risk_zone_cv <- cut(
  cv_predictions,
  breaks = c(-Inf, risk_quantiles_cv[1], risk_quantiles_cv[2], Inf),
  labels = c("Low", "Medium", "High")
)

# Summary
cat("=== CV Risk Zone Distribution ===\n")
cv_zone_summary <- all_data %>%
  group_by(risk_zone_cv) %>%
  summarise(
    N = n(),
    Actual_Damage_Rate = round(mean(damage_binary), 3),
    Mean_CV_Pred_Prob = round(mean(cv_pred_prob), 3)
  )
print(cv_zone_summary)
cat("\n")

# Save
saveRDS(all_data, "all_data_with_cv_predictions.rds")

# ============================================================================
# CREATE MAPS WITH CV PREDICTIONS
# ============================================================================

cat("=== CREATING MAPS WITH CV PREDICTIONS ===\n\n")

map_data <- data.frame(
  x = all_data$x,
  y = all_data$y,
  risk_zone = all_data$risk_zone_cv,
  pred_prob = all_data$cv_pred_prob,
  actual_damage = all_data$damage_binary
)

# MAP 1: Risk Zones from CV predictions
p1 <- ggplot(map_data, aes(x = x, y = y, color = risk_zone)) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = c("Low" = "blue", 
                                "Medium" = "orange", 
                                "High" = "red")) +
  labs(title = "Destruction Probability Classes",
       subtitle = paste0("n = ", nrow(map_data), " homes | CV AUC = ", 
                         round(cv_auc, 3)),
       x = "Easting (m)",
       y = "Northing (m)",
       color = NULL) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "bottom") +
  coord_equal()

print(p1)
#ggsave("map_risk_zones_CV.png", p1, width = 10, height = 10, dpi = 300)

# MAP 2: Predicted probability (CV)
p2 <- ggplot(map_data, aes(x = x, y = y, color = pred_prob)) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_viridis_c(option = "plasma", 
                        limits = c(0, 1),
                        breaks = c(0, 0.25, 0.5, 0.75, 1),  # Specify breaks
                        labels = c("0", ".25", ".5", ".75", "1")) +  # Custom labels
  labs(title = "Predicted Damage Probability",
       subtitle = "Cross Validated predictions",
       x = "Easting (m)",
       y = "Northing (m)",
       color = "P(Damage)") +
  theme_minimal(base_size = 16) +
  theme(legend.position = "bottom") +
  coord_equal()

print(p2)
#ggsave("map_predicted_probability_CV.png", p2, width = 10, height = 10, dpi = 300)

# MAP 3: Actual damage
p3 <- ggplot(map_data, aes(x = x, y = y, color = factor(actual_damage))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = c("0" = "blue", "1" = "red"),
                     labels = c("Survived", "Damaged")) +
  labs(title = "Observed Damage",
       x = "Easting (m)",
       y = "Northing (m)",
       color = "Outcome") +
  theme_minimal(base_size = 16) +
  theme(legend.position = "bottom") +
  coord_equal()

print(p3)
#ggsave("map_actual_damage.png", p3, width = 10, height = 10, dpi = 300)

# MAP 4: Combined comparison
library(gridExtra)
combined_map <- grid.arrange(p3,p2,p1, ncol = 3)
#ggsave("map_comparison_CV.png", combined_map, width = 18, height = 6, dpi = 300)

# MAP 5: Risk zones with damage overlay
p4 <- ggplot(map_data, aes(x = x, y = y, color = risk_zone, 
                           shape = factor(actual_damage))) +
  geom_point(size = 2, alpha = 0.7) +
  scale_color_manual(values = c("Low Risk" = "blue", 
                                "Medium Risk" = "orange", 
                                "High Risk" = "red")) +
  scale_shape_manual(values = c("0" = 1, "1" = 19),
                     labels = c("Survived", "Damaged")) +
  labs(title = "Risk Zones with Actual Damage (Cross-Validated)",
       subtitle = "Shape = actual outcome, Color = CV predicted risk",
       x = "Easting (m)",
       y = "Northing (m)",
       color = "Risk Zone",
       shape = "Outcome") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "bottom") +
  coord_equal()

print(p4)
#ggsave("map_risk_zones_with_damage_CV.png", p4, width = 10, height = 10, dpi = 300)

# MAP 6: Faceted by risk zone
p5 <- ggplot(map_data, aes(x = x, y = y, color = factor(actual_damage))) +
  geom_point(size = 1.5, alpha = 0.6) +
  scale_color_manual(values = c("0" = "blue", "1" = "red"),
                     labels = c("Survived", "Damaged")) +
  facet_wrap(~ risk_zone, ncol = 3) +
  labs(title = "Actual Damage by Risk Zone (Cross-Validated)",
       x = "Easting (m)",
       y = "Northing (m)",
       color = "Outcome") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom") +
  coord_equal()

print(p5)

#_______________________________________________________________________________
#_______________________________________________________________________________

#-------------------------------------------------------------------------------
#           7. Partial Dependence by Risk Zone
#-------------------------------------------------------------------------------

library(mgcv)
library(ggplot2)
library(dplyr)
library(gridExtra)
library(cowplot)

# ============================================================================
# Define Risk Zones Using FULL MODEL Predictions
# ============================================================================

cat("=== DEFINING RISK ZONES FROM FULL MODEL ===\n\n")

# Get predictions from full model on all data
all_preds <- predict(full_model, type = "response")

# Use tertiles
risk_quantiles <- quantile(all_preds, c(0.33, 0.67))

cat("Risk zone thresholds:\n")
cat("  Low/Medium boundary:", round(risk_quantiles[1], 3), "\n")
cat("  Medium/High boundary:", round(risk_quantiles[2], 3), "\n\n")

all_data$risk_zone <- cut(
  all_preds,
  breaks = c(-Inf, risk_quantiles[1], risk_quantiles[2], Inf),
  labels = c("Low Risk", "Medium Risk", "High Risk")
)

all_data$pred_prob <- all_preds

# Summary
cat("=== Risk Zone Distribution ===\n")
zone_summary <- all_data %>%
  group_by(risk_zone) %>%
  summarise(
    N = n(),
    Actual_Damage_Rate = round(mean(damage_binary), 3),
    Mean_Pred_Prob = round(mean(pred_prob), 3)
  )
print(zone_summary)
cat("\n")

# ============================================================================
# Find Representative Homes for Each Risk Zone
# ============================================================================

representative_homes <- data.frame()

for (zone in c("Low Risk", "Medium Risk", "High Risk")) {
  
  zone_data <- all_data[all_data$risk_zone == zone, ]
  zone_preds <- zone_data$pred_prob
  
  # Find home closest to median of this zone
  median_pred <- median(zone_preds)
  closest_idx <- which.min(abs(zone_preds - median_pred))
  rep_home <- zone_data[closest_idx, ]
  
  representative_homes <- rbind(representative_homes, data.frame(
    risk_zone = zone,
    x = rep_home$x,
    y = rep_home$y,
    baseline_prob = rep_home$pred_prob
  ))
}

cat("Representative homes for partial effects:\n")
print(representative_homes)
cat("\n")

x_locs <- representative_homes$x
y_locs <- representative_homes$y
baseline_probs <- representative_homes$baseline_prob

# ============================================================================
# Create Partial Effect Plots by Risk Zone
# ============================================================================

cat("Creating partial effect plots by risk zone...\n\n")

partial_plots_by_zone <- list()

# High contrast colors
risk_colors <- c("Low Risk" = "#0571b0",    # Blue
                 "Medium Risk" = "#fdae61",  # Orange
                 "High Risk" = "#d7191c")    # Red

# Function to create nice variable labels
create_var_label <- function(var) {
  # Extract zone and height info
  if (grepl("zone0", var)) zone <- "Zone 0"
  else if (grepl("zone1", var)) zone <- "Zone 1"
  else if (grepl("zone2", var)) zone <- "Zone 2"
  else return("Vegetation Over Home")
  
  if (grepl("1to2", var)) height <- "1-2m"
  else if (grepl("2to4", var)) height <- "2-4m"
  else if (grepl("4to8", var)) height <- "4-8m"
  else if (grepl("8to16", var)) height <- "8-16m"
  else if (grepl("16plus", var)) height <- "16+ m"
  else height <- ""
  
  return(paste0(zone, ": ", height))
}

for (var in selected_vars) {
  
  cat("  Variable:", var, "\n")
  
  var_range <- seq(min(all_metrics[[var]], na.rm = TRUE),
                   max(all_metrics[[var]], na.rm = TRUE),
                   length.out = 100)
  
  all_zone_preds <- data.frame()
  
  # Get predictions at each risk zone location
  for (i in 1:3) {
    
    pred_data <- data.frame(
      x = rep(x_locs[i], 100),
      y = rep(y_locs[i], 100)
    )
    
    # Add ALL fuel variables
    for (v in fuel_vars) {
      if (v == var) {
        pred_data[[v]] <- var_range
      } else {
        pred_data[[v]] <- rep(median(all_metrics[[v]]), 100)
      }
    }
    
    pred_data$pred_prob <- predict(full_model, newdata = pred_data, type = "response")
    pred_data$risk_zone <- c("Low", "Medium", "High")[i]  # CHANGED
    pred_data$fuel_value <- var_range
    
    all_zone_preds <- rbind(all_zone_preds, pred_data)
  }
  
  all_zone_preds$risk_zone <- factor(all_zone_preds$risk_zone, 
                                     levels = c("Low", "Medium", "High"))  # CHANGED
  
  # Create nice title
  nice_title <- create_var_label(var)
  
  # By-zone plot
  p_zone <- ggplot(all_zone_preds, aes(x = fuel_value, y = pred_prob, color = risk_zone)) +
    geom_line(size = 1.5) +
    geom_hline(yintercept = 0.5, linetype = "dashed", alpha = 0.3) +
    scale_color_manual(values = risk_colors) +
    scale_x_continuous(labels = function(x) paste0(x, "%")) +
    labs(title = nice_title,
         x = "Percent Cover",
         y = "P(Damage)",
         color = "Destruction Probability") +  # Fixed typo too
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom",
          legend.text = element_text(size = 14),
          legend.title = element_text(size = 14),
          plot.title = element_text(hjust = 0.5)) +  # Center title
    ylim(0, 1)
  
  partial_plots_by_zone[[var]] <- p_zone
}

# ============================================================================
# Combine Plots with Shared Legend and Overall Title
# ============================================================================

library(grid)
library(gridExtra)

# Remove legends from all plots and center titles
plots_no_legend <- lapply(partial_plots_by_zone, function(p) {
  p + theme(legend.position = "none",
            plot.title = element_text(hjust = 0.5))
})

# Extract legend
legend_plot <- partial_plots_by_zone[[1]] + 
  theme(legend.position = "right",
        legend.direction = "vertical",
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 16),
        legend.key.size = unit(1.5, "lines"))

legend <- get_legend(legend_plot)

# Arrange: use standard grid with equal widths
combined_zone <- grid.arrange(
  plots_no_legend[[1]], plots_no_legend[[2]], plots_no_legend[[3]],
  plots_no_legend[[4]], plots_no_legend[[5]], legend,
  ncol = 3,
  top = textGrob("Marginal Effects of Full Model", 
                 gp = gpar(fontsize = 18, fontface = "bold"))
)

print(combined_zone)
# ============================================================================
# Create Effect Size Summary Table
# ============================================================================

cat("\n=== EFFECT SIZE SUMMARY ===\n\n")

effect_summary <- data.frame()

for (var in selected_vars) {
  
  var_range <- seq(min(all_data[[var]], na.rm = TRUE),
                   max(all_data[[var]], na.rm = TRUE),
                   length.out = 100)
  
  for (i in 1:3) {
    
    pred_data <- data.frame(
      x = rep(x_locs[i], 100),
      y = rep(y_locs[i], 100)
    )
    
    for (v in fuel_vars) {
      if (v == var) {
        pred_data[[v]] <- var_range
      } else {
        pred_data[[v]] <- rep(median(all_data[[v]]), 100)
      }
    }
    
    preds <- predict(full_model, newdata = pred_data, type = "response")
    
    effect_summary <- rbind(effect_summary, data.frame(
      Variable = var,
      Risk_Zone = c("Low Risk", "Medium Risk", "High Risk")[i],
      Min_Prob = round(min(preds), 3),
      Max_Prob = round(max(preds), 3),
      Effect_Size = round(max(preds) - min(preds), 3),
      Baseline_Prob = round(baseline_probs[i], 3)
    ))
  }
}

# Sort by effect size in Medium Risk zone
effect_summary <- effect_summary %>%
  arrange(Risk_Zone, desc(Effect_Size))

print(effect_summary)

# Top variables by zone
cat("\n=== TOP FUEL VARIABLES BY RISK ZONE ===\n\n")

for (zone in c("Low Risk", "Medium Risk", "High Risk")) {
  cat(zone, ":\n")
  zone_effects <- effect_summary %>%
    filter(Risk_Zone == zone) %>%
    arrange(desc(Effect_Size)) %>%
    select(Variable, Effect_Size, Min_Prob, Max_Prob)
  print(zone_effects)
  cat("\n")
}

cat("========================================\n")
cat("ANALYSIS COMPLETE!\n")
cat("========================================\n\n")

#_______________________________________________________________________________



#-------------------------------------------------------------------------------
#                             7. CART Analysis
#-------------------------------------------------------------------------------

library(rpart)
library(rpart.plot)

selected_vars <- c("zone1_8to16", "zone0_16plus", "zone2_1to2", "zone2_16plus", "zone1_1to2")

# Moderate weighting
n_no_damage <- sum(all_data$damage_binary == "No Damage")
n_destroyed <- sum(all_data$damage_binary == "Destroyed")
weights <- ifelse(all_data$damage_binary == "Destroyed", 2.5, 1)  # moderate, not 5

cart_model <- rpart(
  damage_binary ~ .,
  data = all_data[, c("damage_binary", selected_vars)],
  weights = weights,
  method = "class",
  control = rpart.control(
    minsplit = 30,      # require more obs for splits
    minbucket = 15,     # larger terminal nodes
    cp = 0.01,          # standard complexity
    maxdepth = 5        # limit tree depth
  )
)

# Plot
rpart.plot(cart_model, 
           type = 4,
           extra = 101,
           box.palette = "RdYlGn",
           main = "CART: Building Damage (Moderate Weighting)",
           cex = 1.0,
           tweak = 1.5,
           fallen.leaves = TRUE)

# Check performance
predictions <- predict(cart_model, type = "class")
confusion_matrix <- table(Predicted = predictions, Actual = all_data$damage_binary)
print(confusion_matrix)

printcp(cart_model)

sensitivity <- confusion_matrix[2,2] / sum(confusion_matrix[,2])
specificity <- confusion_matrix[1,1] / sum(confusion_matrix[,1])
cat("\nSensitivity (Destroyed):", round(sensitivity, 3))
cat("\nSpecificity (No Damage):", round(specificity, 3), "\n")
#_______________________________________________________________________________

#-------------------------------------------------------------------------------
#           7. CURRENT HOMES THAT MEET DEFENSIBLE SPACE REQUIRMENT
#-------------------------------------------------------------------------------



#_______________________________________________________________________________













