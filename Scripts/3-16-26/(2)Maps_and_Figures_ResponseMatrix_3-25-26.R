# ============================================================================
# BLOCK 1: Data Preparation with Correct Stage Boundaries
# ============================================================================

library(terra)
library(dplyr)
library(ggplot2)
library(tidyr)
library(mgcv)
library(rsample)
library(pROC)
library(caret)
library(dplyr)
library(ggplot2)
library(stringr)


# --- 1A: Load data ---
all_metrics <- read.csv("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\NOBUILD_0.25_3-25-26\\buildheight_zoneMeters_naomit.csv")
gofer = rast("G:\\CreekFireWUI\\Datasets\\GOFER\\GOFER_Hourly_375.tif")

aoi = vect("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\AOI\\CreekFireAOI_1028.shp")


summary(all_metrics)

#_______________________________________________________________________________
#                               LOAD DATA
#_______________________________________________________________________________


# GET HOUR FROM GOFER
points_vect      <- vect(all_metrics, geom = c("x", "y"), crs = crs(gofer))
vals             <- terra::extract(gofer, points_vect)
all_metrics$hour <- as.numeric(as.POSIXct(vals[,2]))

cat("=== Data Loaded ===\n")
cat("Total structures:", nrow(all_metrics), "\n")

# --- 1B: Create damage binary ---
all_metrics$damage_binary <- ifelse(all_metrics$DAMAGE == "No Damage", 0, 1)

# --- 1C: Load fire progression raster and extract fire day ---
day <- rast("E:\\CreekFire\\Datasets\\FireProgression\\FireSpread_JulianDay\\FireSpread_Interp_JulianDay.tif")
all_metrics$fire_day <- terra::extract(day, vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340"))[,2]

# --- 1D: Assign CORRECT stage boundaries ---
all_metrics$stage <- case_when(
  all_metrics$fire_day %in% 249:250 ~ "1-Blowup",
  all_metrics$fire_day %in% 251:252 ~ "2-Rapid Expansion",
  all_metrics$fire_day %in% 253:265 ~ "3-Flanking/Containment",
  TRUE ~ NA_character_
)

#_______________________________________________________________________________
#                               GET DENSITY
#_______________________________________________________________________________

# --- 1E: Calculate housing density (200m radius) ---
points_vect <- vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340")

calc_density <- function(points, radius_m) {
  coords <- crds(points)
  n <- nrow(coords)
  counts <- numeric(n)
  
  for (i in 1:n) {
    dists <- sqrt((coords[,1] - coords[i,1])^2 + (coords[,2] - coords[i,2])^2)
    counts[i] <- sum(dists <= radius_m)
  }
  
  area_acres <- (pi * radius_m^2) / 4047
  density_per_acre <- counts / area_acres
  
  return(density_per_acre)
}

cat("\nCalculating housing density (this may take a moment)...\n")
all_metrics$density_200m <- calc_density(points_vect, 200)

#_______________________________________________________________________________
#                               MORANS I
#_______________________________________________________________________________

library(spdep)

# Define a neighbor structure (distance-based, 200m threshold)
coords <- cbind(all_metrics$x, all_metrics$y)
nb <- dnearneigh(coords, 0, 200)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

# Moran's I on the response variable
moran_response <- moran.test(all_metrics$damage_binary, lw, zero.policy = TRUE)
print(moran_response)

model_data <- model.frame(all_results[["All_Stages"]]$spatial$model)
nrow(model_data)

coords_used <- cbind(model_data$x, model_data$y)
nb <- dnearneigh(coords_used, 0, 200)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

moran_resid <- moran.test(resids, lw, zero.policy = TRUE)
print(moran_resid)


#_______________________________________________________________________________
#                               KW AND CV STATS
#_______________________________________________________________________________

# --- 1F: Summary statistics by stage ---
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

# --- 1G: Kruskal-Wallis test for density across stages ---
cat("\n=== Kruskal-Wallis: Density Across Stages ===\n")
kw_density <- kruskal.test(density_200m ~ stage, data = all_metrics %>% filter(!is.na(stage)))
cat("Chi-squared:", round(kw_density$statistic, 2), "\n")
cat("p-value:", format(kw_density$p.value, scientific = TRUE, digits = 3), "\n")


# ============================================================================
# BLOCK 2: Fuel Differences Across Stages
# ============================================================================

# --- 2A: Define fuel variables ---
fuel_vars <- c(
  "zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
  "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
  "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
  "VegOverHome", "density_200m"
)

# --- 2B: Kruskal-Wallis tests for fuels across stages ---
stage_data <- all_metrics %>% filter(!is.na(stage))

kw_results <- data.frame(
  variable = fuel_vars,
  chi_sq = NA,
  p_value = NA,
  significance = NA
)

for (i in seq_along(fuel_vars)) {
  var <- fuel_vars[i]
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
cat("Significant (p < 0.05):", sum(kw_results$p_value < 0.05), "of", length(fuel_vars), "\n")
cat("Non-significant:", sum(kw_results$p_value >= 0.05), "of", length(fuel_vars), "\n")

# --- 2C: Coefficient of Variation for fuels across stages ---
fuel_profiles_stage <- stage_data %>%
  group_by(stage) %>%
  summarise(across(all_of(fuel_vars), mean, na.rm = TRUE))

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

# --- Reshape data to long format (exclude density and VegOverHome) ---
fuel_long <- stage_data %>%
  select(stage, all_of(fuel_vars)) %>%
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

# --- Updated color palette ---
stage_colors <- c("1-Blowup" = "#C4A574",
                  "2-Rapid Expansion" = "#E6C141", 
                  "3-Flanking/Containment" = "#7CAEDB")

# --- Create boxplot faceted by zone ---
p_boxplots <- ggplot(fuel_long, aes(x = height, y = value, fill = stage)) +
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
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 14),
    strip.text = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.justification = "bottom",
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 17),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12)
  )

print(p_boxplots)
#ggsave("fuel_boxplots_by_stage.png", p_boxplots, width = 10, height = 12, dpi = 300)


# --- Housing density boxplot by stage ---
p_density <- ggplot(stage_data, aes(x = stage, y = density_200m, fill = stage)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  scale_fill_manual(values = stage_colors) +
  labs(
    title = "Housing Density",
    x = NULL,
    y = "Housing Density (units/acre)"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    axis.title.y = element_text(size = 24),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 20),
    legend.position = "none"
  )


print(p_density)
#ggsave("density_boxplot_by_stage.png", p_density, width = 8, height = 6, dpi = 300)





library(patchwork)
library(ggplot2)

# --- Stage color palette ---
stage_colors <- c("1-Blowup" = "#E6C141",
                  "2-Rapid Expansion" = "#7CAEDB", 
                  "3-Flanking/Containment" = "#999999")

veg_plot_data <- stage_data %>%
  mutate(panel = "Veg Over Home")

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

# --- Fuel boxplots ---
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

# --- Housing density boxplot ---
density_plot_data <- stage_data %>%
  mutate(panel = "Housing Density")

p_density <- ggplot(density_plot_data, aes(x = stage, y = density_200m, fill = stage)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  facet_wrap(~ panel) +
  scale_fill_manual(values = stage_colors) +
  labs(
    x = NULL,
    y = "Housing Density (units/acre)",
    fill = "Fire Stage"
  ) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 18, face = "bold"),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 16)
  )

# --- Combine ---
final <- (p_fuel | p_veg | p_density) + 
  plot_layout(widths = c(3, 1, 1), guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 20)
  )
print(final)


#ggsave("fuel_density_combined.png", final, width = 14, height = 12, dpi = 300)


#_______________________________________________________________________________
#                           VAR SELECTION FUNCTION
#_______________________________________________________________________________

# Define fuel variables
fuel_vars <- c("zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
               "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
               "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
               "VegOverHome", "density_200m")
# Convert DAMAGE to binary
all_metrics <- all_metrics %>%
  mutate(damage_binary = ifelse(DAMAGE == "No Damage", 0, 1))
# Split by fire stage
stages <- split(all_metrics, all_metrics$stage)

########################
# FUNCTION
########################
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


#_______________________________________________________________________________
#                           FULL EXTENT ANALYSIS
#_______________________________________________________________________________

# Run var selection function for full extent
results_all_stages <- select_vars_for_stage(
  all_metrics,
  fuel_vars,
  linear_vars = NULL
)

saveRDS(results_all_stages, "results_all_stages_DENSITY.rds")

# Load the All Stages results
#results_all_stages <- readRDS("stage_results_All_Stages.rds")

# Verify it loaded
cat("All Stages selected variables:\n")
print(results_all_stages$selected_vars)
cat("\nNumber of vars:", length(results_all_stages$selected_vars), "\n")

cat("\nSelected variables (EDF > 0.5) for All Stages:\n")
print(results_all_stages$selected_vars)

# Save results
saveRDS(results_all_stages, file = "stage_results_All_Stages.rds")

#_______________________________________________________________________________
#                   FUELS VS DENSITY MODEL VARIANCE
#_______________________________________________________________________________

library(mgcv)
library(pROC)

# --- Get selected variables ---
selected_fuels <- results_all_stages$selected_vars[results_all_stages$selected_vars != "density_200m"]

# --- Model 1: Spatial + Fuel only ---
m_spatial_fuel <- gam(
  as.formula(paste(
    "damage_binary ~",
    paste0("s(", selected_fuels, ", bs='ts')", collapse = " + "),
    "+ s(x, y, bs = 'ds')"
  )),
  data = all_metrics, family = binomial(), method = "REML"
)

# --- Model 2: Spatial + Density only ---
m_spatial_density <- gam(
  damage_binary ~ s(density_200m, bs = "ts") + s(x, y, bs = "ds"),
  data = all_metrics, family = binomial(), method = "REML"
)

# --- Model 3: Spatial + Fuel + Density ---
m_spatial_fuel_density <- gam(
  as.formula(paste(
    "damage_binary ~",
    paste0("s(", results_all_stages$selected_vars, ", bs='ts')", collapse = " + "),
    "+ s(x, y, bs = 'ds')"
  )),
  data = all_metrics, family = binomial(), method = "REML"
)

# --- Compare ---
get_auc <- function(model, data) {
  preds <- predict(model, newdata = data, type = "response")
  as.numeric(auc(roc(data$damage_binary, preds, quiet = TRUE)))
}

model_comparison <- data.frame(
  Model = c("Spatial + Fuel", "Spatial + Density", "Spatial + Fuel + Density"),
  Dev_Explained = c(
    round(summary(m_spatial_fuel)$dev.expl * 100, 1),
    round(summary(m_spatial_density)$dev.expl * 100, 1),
    round(summary(m_spatial_fuel_density)$dev.expl * 100, 1)
  ),
  AUC = c(
    round(get_auc(m_spatial_fuel, all_metrics), 3),
    round(get_auc(m_spatial_density, all_metrics), 3),
    round(get_auc(m_spatial_fuel_density, all_metrics), 3)
  ),
  Spatial_EDF = c(
    round(summary(m_spatial_fuel)$s.table[grep("x,y", rownames(summary(m_spatial_fuel)$s.table)), "edf"], 2),
    round(summary(m_spatial_density)$s.table[grep("x,y", rownames(summary(m_spatial_density)$s.table)), "edf"], 2),
    round(summary(m_spatial_fuel_density)$s.table[grep("x,y", rownames(summary(m_spatial_fuel_density)$s.table)), "edf"], 2)
  )
)

print(model_comparison)

m_spatial_only <- gam(
  damage_binary ~ s(x, y, bs = "ds"),
  data = all_metrics, family = binomial(), method = "REML"
)

cat("Spatial Only - Dev Explained:", 
    round(summary(m_spatial_only)$dev.expl * 100, 1), "%\n")
cat("Spatial Only - AUC:", 
    round(get_auc(m_spatial_only, all_metrics), 3), "\n")



m_spatial_only <- gam(
  damage_binary ~ s(x, y, bs = "ds"),
  data = all_metrics, family = binomial(), method = "REML"
)

cat("Spatial Only - Dev Explained:", 
    round(summary(m_spatial_only)$dev.expl * 100, 1), "%\n")
cat("Spatial Only - AUC:", 
    round(get_auc(m_spatial_only, all_metrics), 3), "\n")

library(pROC)
library(ggplot2)

# --- Get predictions from each model ---
roc_spatial_fuel <- roc(all_metrics$damage_binary, 
                        predict(m_spatial_fuel, type = "response"), quiet = TRUE)
roc_spatial_density <- roc(all_metrics$damage_binary, 
                           predict(m_spatial_density, type = "response"), quiet = TRUE)
roc_spatial_fuel_density <- roc(all_metrics$damage_binary, 
                                predict(m_spatial_fuel_density, type = "response"), quiet = TRUE)
roc_spatial_only <- roc(all_metrics$damage_binary, 
                        predict(m_spatial_only, type = "response"), quiet = TRUE)

# --- Build plot data ---
roc_df <- rbind(
  data.frame(
    sensitivity = roc_spatial_only$sensitivities,
    specificity = 1 - roc_spatial_only$specificities,
    model = paste0("Spatial Only (AUC = ", round(auc(roc_spatial_only), 3), ")")
  ),
  data.frame(
    sensitivity = roc_spatial_fuel$sensitivities,
    specificity = 1 - roc_spatial_fuel$specificities,
    model = paste0("Spatial + Fuel (AUC = ", round(auc(roc_spatial_fuel), 3), ")")
  ),
  data.frame(
    sensitivity = roc_spatial_density$sensitivities,
    specificity = 1 - roc_spatial_density$specificities,
    model = paste0("Spatial + Density (AUC = ", round(auc(roc_spatial_density), 3), ")")
  ),
  data.frame(
    sensitivity = roc_spatial_fuel_density$sensitivities,
    specificity = 1 - roc_spatial_fuel_density$specificities,
    model = paste0("Spatial + Fuel + Density (AUC = ", round(auc(roc_spatial_fuel_density), 3), ")")
  )
)

# --- Plot ---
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
    title = "ROC Curves: Full Extent Models",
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

ggsave("roc_full_extent_models.png", p_roc, width = 8, height = 8, dpi = 300)


#_______________________________________________________________________________
#                   RBR COMPARISON
#_______________________________________________________________________________

library(sf)
# Load RBR raster
rbr <- rast("G:/GDrive_Backup_NOYOSE_08042025/CreekFire/Datasets/AOI/2020_CREEK_II_rbr_w_offset.tif")

house_pts <- vect(all_metrics, geom = c("x", "y"), crs = crs(vect(aoi_sf)))
all_metrics$rbr <- terra::extract(rbr_utm, house_pts)[, 2]


# Reproject AOI to match working CRS
aoi_sf <- st_as_sf(project(aoi, crs(day)))

# Project RBR to match AOI CRS
rbr_utm <- project(rbr, crs(aoi_sf))

# Define grid at ~30m resolution to match RBR
aoi_ext <- ext(vect(aoi_sf))
x_range <- aoi_ext[2] - aoi_ext[1]
y_range <- aoi_ext[4] - aoi_ext[3]
n_x <- ceiling(x_range / 30)
n_y <- ceiling(y_range / 30)

pred_grid <- expand.grid(
  x = seq(aoi_ext[1], aoi_ext[2], length.out = n_x),
  y = seq(aoi_ext[3], aoi_ext[4], length.out = n_y)
)

# Set fuel variables to median values (isolating spatial effect)
for (v in fuel_vars) {
  pred_grid[[v]] <- median(all_metrics[[v]], na.rm = TRUE)
}


# Extract spatial term from the full spatial model
pred_terms <- predict(m_spatial, newdata = all_metrics, type = "terms")
spatial_col <- grep("s\\(x,y\\)", colnames(pred_terms), value = TRUE)
all_metrics$spatial_effect <- pred_terms[, spatial_col]

# Correlation
cor_spearman <- cor(all_metrics$spatial_effect, all_metrics$rbr, 
                    use = "complete.obs", method = "spearman")
cat("Spearman correlation:", round(cor_spearman, 2), "\n")

ggplot(all_metrics %>% filter(!is.na(rbr)),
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











#_______________________________________________________________________________
#                   STAGE SPECIFIC ANALYSIS
#_______________________________________________________________________________


# ============================================================================
# VARIABLE SELECTION: Marra & Wood (2011) Double Penalty Approach
# ============================================================================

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
    linear_vars = NULL
  )

  # Save intermediate results
  saveRDS(results_by_stage[[stage_name]],
          file = paste0("stage_results_DENSITY_", gsub("[^A-Za-z0-9]", "_", stage_name), ".rds"))

  cat("\nSelected variables (EDF > 0.5):\n")
  print(results_by_stage[[stage_name]]$selected_vars)
  cat("\n")
}

# # Reload the original successful results
# results_by_stage <- list()
# results_by_stage[["1-Blowup"]] <- readRDS("stage_results_1_Blowup.rds")
# results_by_stage[["2-Rapid Expansion"]] <- readRDS("stage_results_2_Rapid_Expansion.rds")
# results_by_stage[["3-Flanking/Containment"]] <- readRDS("stage_results_3_Flanking_Containment.rds")

# Verify they loaded correctly
for (stage_name in names(results_by_stage)) {
  cat(stage_name, ":", length(results_by_stage[[stage_name]]$selected_vars), "vars\n")
}


# ============================================================================
# Summary of Results Across All Stages
# ============================================================================

cat("\n========================================\n")
cat("SUMMARY: SELECTED VARIABLES BY STAGE\n")
cat("========================================\n")

for (stage_name in names(results_by_stage)) {
  cat("\n", stage_name, ":\n", sep = "")
  
  model_summary <- summary(results_by_stage[[stage_name]]$model)
  
  cat("  N:", nrow(results_by_stage[[stage_name]]$model$model), "\n")
  cat("  Deviance explained:", round(model_summary$dev.expl * 100, 1), "%\n")
  
  # Get spatial EDF
  s_table <- model_summary$s.table
  spatial_row <- grep("x,y", rownames(s_table))
  spatial_edf <- s_table[spatial_row, "edf"]
  cat("  Spatial EDF:", round(spatial_edf, 2), "\n")
  
  cat("  Selected fuels (EDF > 0.5):\n")
  print(results_by_stage[[stage_name]]$selected_vars)
}

# Print EDF tables sorted
cat("\n\n========================================\n")
cat("EDF TABLES BY STAGE (sorted by EDF)\n")
cat("========================================\n")

for (stage_name in names(results_by_stage)) {
  cat("\n", stage_name, ":\n", sep = "")
  edf_sorted <- results_by_stage[[stage_name]]$edf_results %>%
    arrange(desc(edf))
  print(edf_sorted)
}


# ============================================================================
# Load required packages
# ============================================================================
library(mgcv)
library(rsample)
library(pROC)
library(caret)
library(dplyr)
library(ggplot2)
library(stringr)

# ============================================================================
# STEP 1: Run Variable Selection for "All Stages" (Marra & Wood)
# ============================================================================


# ============================================================================
# STEP 2: Helper Function to Extract AUC with CI
# ============================================================================

extract_auc_ci <- function(auc_obj) {
  c(auc = as.numeric(auc_obj), 
    lower = as.numeric(ci(auc_obj)[1]), 
    upper = as.numeric(ci(auc_obj)[3]))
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
  
  auc_val <- auc(test_data$damage_binary, test_data$pred_prob, ci = TRUE)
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
  
  auc_val <- auc(test_data$damage_binary, test_data$pred_prob, ci = TRUE)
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
  
  auc_val <- auc(test_data$damage_binary, test_data$pred_prob, ci = TRUE)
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
  
  auc_val <- auc(test_data$damage_binary, test_data$pred_prob, ci = TRUE)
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
  vars <- results_by_stage[[stage_name]]$selected_vars
  
  cat("Sample size:", nrow(df), "\n")
  cat("Damaged:", sum(df$damage_binary), 
      "(", round(100*mean(df$damage_binary), 1), "%)\n")
  cat("Selected fuel variables (EDF > 0.5):", length(vars), "vars\n")
  cat("  ", paste(vars, collapse = ", "), "\n\n")
  
  cat("Fitting models...\n")
  
  all_results[[stage_name]] <- list(
    fuel_only = evaluate_fuel_only(df, vars, stage_name),
    spatial = evaluate_spatial(df, vars, stage_name),
    temporal = evaluate_temporal(df, vars, stage_name),
    spatiotemporal = evaluate_spatiotemporal(df, vars, stage_name)
  )
  
  cat("\n")
}

# ============================================================================
# STEP 5: All Stages Combined
# ============================================================================

cat("\n========================================\n")
cat("ALL STAGES COMBINED\n")
cat("========================================\n")
cat("Sample size:", nrow(all_metrics), "\n")
cat("Damaged:", sum(all_metrics$damage_binary), 
    "(", round(100*mean(all_metrics$damage_binary), 1), "%)\n")
cat("Selected fuel variables (EDF > 0.5):", length(results_all_stages$selected_vars), "vars\n")
cat("  ", paste(results_all_stages$selected_vars, collapse = ", "), "\n\n")

all_results[["All_Stages"]] <- list(
  fuel_only = evaluate_fuel_only(all_metrics, results_all_stages$selected_vars, "All Stages"),
  spatial = evaluate_spatial(all_metrics, results_all_stages$selected_vars, "All Stages"),
  temporal = evaluate_temporal(all_metrics, results_all_stages$selected_vars, "All Stages"),
  spatiotemporal = evaluate_spatiotemporal(all_metrics, results_all_stages$selected_vars, "All Stages")
)

# ============================================================================
# STEP 6: Extract AUCs and Create Comparison DataFrame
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
      Upper = auc_fo["upper"],
      row.names = NULL
    ))
  }
  
  # Spatial
  auc_sp <- extract_auc_ci(all_results[[stage_name]]$spatial$auc)
  auc_results <- rbind(auc_results, data.frame(
    Stage = stage_label,
    Model = "Spatial",
    AUC = auc_sp["auc"],
    Lower = auc_sp["lower"],
    Upper = auc_sp["upper"],
    row.names = NULL
  ))
  
  # Temporal
  auc_tm <- extract_auc_ci(all_results[[stage_name]]$temporal$auc)
  auc_results <- rbind(auc_results, data.frame(
    Stage = stage_label,
    Model = "Temporal",
    AUC = auc_tm["auc"],
    Lower = auc_tm["lower"],
    Upper = auc_tm["upper"],
    row.names = NULL
  ))
  
  # Spatio-Temporal
  auc_st <- extract_auc_ci(all_results[[stage_name]]$spatiotemporal$auc)
  auc_results <- rbind(auc_results, data.frame(
    Stage = stage_label,
    Model = "Spatio-Temporal",
    AUC = auc_st["auc"],
    Lower = auc_st["lower"],
    Upper = auc_st["upper"],
    row.names = NULL
  ))
}

print(auc_results)

# ============================================================================
# STEP 7: Create Comparison Plot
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
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.position = "right"
  ) +
  ylim(0.3, 1.0)

print(auc_compare_plot)

#ggsave("auc_comparison_plot_edf05.png", auc_compare_plot, width = 14, height = 8, dpi = 300)


library(fastshap)
library(ggplot2)
library(tidyr)
library(dplyr)
library(ggbeeswarm)
library(patchwork)



# ============================================================================
# Define fuel variables
# ============================================================================

fuel_vars <- c(
  "zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
  "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
  "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
  "VegOverHome", "density_200m"
)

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

# ============================================================================
# SHAP computation function
# ============================================================================

compute_shap_for_stage <- function(model, data, fuel_vars, stage_name) {
  
  cat("\nComputing SHAP for", stage_name, "...\n")
  
  # Fix spatial coordinates to median so s(x,y) contributes a constant offset
  # This means SHAP only decomposes fuel variable contributions
  pred_wrapper <- function(object, newdata) {
    newdata$x <- median(data$x)
    newdata$y <- median(data$y)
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
  
  # Filter to variables with meaningful SHAP contributions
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
  
  # Reshape to long format for plotting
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

# ============================================================================
# Compute SHAP for all stages (using spatial model)
# ============================================================================

shap_data_list <- list()

shap_data_list[["1-Blowup"]] <- compute_shap_for_stage(
  model      = all_results[["1-Blowup"]]$spatial$model,
  data       = stages[["1-Blowup"]],
  fuel_vars  = fuel_vars,
  stage_name = "1-Blowup"
)

shap_data_list[["2-Rapid Expansion"]] <- compute_shap_for_stage(
  model      = all_results[["2-Rapid Expansion"]]$spatial$model,
  data       = stages[["2-Rapid Expansion"]],
  fuel_vars  = fuel_vars,
  stage_name = "2-Rapid Expansion"
)

shap_data_list[["3-Flanking/Containment"]] <- compute_shap_for_stage(
  model      = all_results[["3-Flanking/Containment"]]$spatial$model,
  data       = stages[["3-Flanking/Containment"]],
  fuel_vars  = fuel_vars,
  stage_name = "3-Flanking/Containment"
)

shap_data_list[["All Stages"]] <- compute_shap_for_stage(
  model      = all_results[["All_Stages"]]$spatial$model,
  data       = all_metrics,
  fuel_vars  = fuel_vars,
  stage_name = "All Stages"
)

# ============================================================================
# Variable ordering for plots
# ============================================================================

# Get variables that appear in at least one stage
all_vars <- unique(unlist(lapply(shap_data_list, function(x) {
  if (!is.null(x)) unique(x$variable) else NULL
})))

# Order: Zone 0 heights, Zone 1 heights, Zone 2 heights, then VegOverHome, density
var_order <- fuel_vars[fuel_vars %in% all_vars]

# ============================================================================
# Plot function
# ============================================================================

create_shap_plot <- function(plot_data, stage_name, var_order, 
                             show_legend = FALSE, show_y_axis = TRUE,
                             jitter_width = 0.3) {
  
  # Handle empty stages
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
        axis.text.y  = if (show_y_axis) element_text(size = 14) else element_blank(),
        axis.text.x  = element_text(size = 13),
        axis.title.x = element_text(size = 15),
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
      axis.text.y      = if (show_y_axis) element_text(size = 16) else element_blank(),
      axis.text.x      = element_text(size = 15),
      axis.title.x     = element_text(size = 17),
      axis.title.y     = element_blank(),
      legend.position  = if (show_legend) "right" else "none",
      legend.title     = element_text(size = 16),
      legend.text      = element_text(size = 15),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank()
    )
  
  return(p)
}

# ============================================================================
# Create combined plot
# ============================================================================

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
    title = "SHAP Values: Fuel Variable Importance (Spatial GAM)",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 22, face = "bold")
    )
  )

print(combined_shap)

ggsave("shap_fuel_importance_spatial_gam.png", combined_shap,
       width = 18, height = 10, dpi = 300)



















library(pROC)
library(mgcv)
library(tidyverse)

# ============================================================================
# 5-Fold CV AUC: Spatial vs Fuel-Only GAMs
# ============================================================================

spatial_formulas <- list(
  "1-Blowup" = damage_binary ~ s(x, y, bs = "ds") + zone0_1to2 + zone0_4to8 + 
    zone2_2to4 + density_200m,
  "2-Rapid Expansion" = damage_binary ~ s(x, y, bs = "ds") + zone0_1to2 + zone2_2to4 + 
    zone2_8to16 + VegOverHome + density_200m,
  "3-Flanking/Containment" = damage_binary ~ s(x, y, bs = "ds") + zone0_16to100 + zone1_1to2 + 
    zone1_4to8 + zone2_1to2 + density_200m,
  "All Stages" = damage_binary ~ s(x, y, bs = "ds") + zone0_16to100 + zone1_1to2 + 
    zone1_8to16 + zone2_1to2 + zone2_16to100 + density_200m
)

fuel_formulas <- list(
  "1-Blowup" = damage_binary ~ zone0_1to2 + zone0_4to8 + 
    zone2_2to4 + density_200m,
  "2-Rapid Expansion" = damage_binary ~ zone0_1to2 + zone2_2to4 + 
    zone2_8to16 + VegOverHome + density_200m,
  "3-Flanking/Containment" = damage_binary ~ zone0_16to100 + zone1_1to2 + 
    zone1_4to8 + zone2_1to2 + density_200m,
  "All Stages" = damage_binary ~ zone0_16to100 + zone1_1to2 + 
    zone1_8to16 + zone2_1to2 + zone2_16to100 + density_200m
)

stage_data <- list(
  "1-Blowup"              = stages[["1-Blowup"]],
  "2-Rapid Expansion"      = stages[["2-Rapid Expansion"]],
  "3-Flanking/Containment" = stages[["3-Flanking/Containment"]],
  "All Stages"             = all_metrics
)

set.seed(42)
k <- 5

cv_auc_results <- bind_rows(lapply(names(spatial_formulas), function(stage_name) {
  
  cat("\n===", stage_name, "===\n")
  dat <- stage_data[[stage_name]]
  folds <- sample(rep(1:k, length.out = nrow(dat)))
  
  oof_spatial <- numeric(nrow(dat))
  oof_fuel    <- numeric(nrow(dat))
  
  for (i in 1:k) {
    cat("  Fold", i, "...")
    train <- dat[folds != i, ]
    test  <- dat[folds == i, ]
    
    fit_spatial <- gam(spatial_formulas[[stage_name]], data = train, 
                       family = binomial, method = "REML")
    fit_fuel <- gam(fuel_formulas[[stage_name]], data = train, 
                    family = binomial, method = "REML")
    
    oof_spatial[folds == i] <- as.numeric(predict(fit_spatial, newdata = test, type = "response"))
    oof_fuel[folds == i]    <- as.numeric(predict(fit_fuel, newdata = test, type = "response"))
    cat(" done\n")
  }
  
  auc_spatial <- round(as.numeric(auc(roc(dat$damage_binary, oof_spatial, quiet = TRUE))), 3)
  auc_fuel    <- round(as.numeric(auc(roc(dat$damage_binary, oof_fuel, quiet = TRUE))), 3)
  
  cat("  Spatial CV AUC:", auc_spatial, "| Fuel-Only CV AUC:", auc_fuel, "\n")
  
  bind_rows(
    data.frame(stage = stage_name, model = "Spatial", cv_auc = auc_spatial),
    data.frame(stage = stage_name, model = "Fuel Only", cv_auc = auc_fuel)
  )
}))

# ============================================================================
# Lollipop plot
# ============================================================================

cv_auc_results$stage <- factor(cv_auc_results$stage, 
                               levels = rev(c("1-Blowup", "2-Rapid Expansion", 
                                              "3-Flanking/Containment", "All Stages")))

ggplot(cv_auc_results, aes(x = cv_auc, y = stage, color = model)) +
  geom_line(aes(group = stage), color = "gray70", linewidth = 1) +
  geom_point(size = 5) +
  scale_color_manual(values = c("Spatial" = "#98BF64", "Fuel Only" = "#B65FCF")) +
  scale_x_continuous(limits = c(0.4, 1), breaks = seq(0.4,  1, 0.05)) +
  labs(
    title = "5-Fold CV AUC: Spatial vs Fuel-Only GAM",
    x = "Cross-Validated AUC",
    y = NULL,
    color = "Model"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title.x  = element_text(size = 16),
    axis.text     = element_text(size = 14),
    legend.text   = element_text(size = 14),
    legend.title  = element_text(size = 16),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave("cv_auc_spatial_vs_fuel_lollipop.png", width = 10, height = 6, dpi = 300)





# Deviance explained for each model
cat("=== Spatial Models ===\n")
for (stage in c("1-Blowup", "2-Rapid Expansion", "3-Flanking/Containment", "All_Stages")) {
  dev <- summary(all_results[[stage]]$spatial$model)$dev.expl
  cat(stage, ":", round(dev * 100, 1), "%\n")
}

cat("\n=== Fuel-Only Models ===\n")
for (stage in c("1-Blowup", "2-Rapid Expansion", "3-Flanking/Containment", "All_Stages")) {
  dev <- summary(all_results[[stage]]$fuel_only$model)$dev.expl
  cat(stage, ":", round(dev * 100, 1), "%\n")
}


#_______________________________________________________________________________
#                           MORANS I BY STAGE
#_______________________________________________________________________________

library(spdep)

stages_list <- list(
  "1-Blowup"              = stages[["1-Blowup"]],
  "2-Rapid Expansion"      = stages[["2-Rapid Expansion"]],
  "3-Flanking/Containment" = stages[["3-Flanking/Containment"]]
)

for (stage_name in names(stages_list)) {
  
  cat("\n===", stage_name, "===\n")
  dat <- stages_list[[stage_name]]
  
  # --- Raw response ---
  coords <- cbind(dat$x, dat$y)
  nb <- dnearneigh(coords, 0, 200)
  lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
  
  moran_raw <- moran.test(dat$damage_binary, lw, zero.policy = TRUE)
  cat("  Raw response:    Moran I =", round(moran_raw$estimate[1], 4),
      " | p =", format.pval(moran_raw$p.value, digits = 3), "\n")
  
  # --- Spatial model residuals ---
  model_sp <- all_results[[stage_name]]$spatial$model
  resids_sp <- residuals(model_sp)
  model_data_sp <- model.frame(model_sp)
  coords_sp <- cbind(model_data_sp$x, model_data_sp$y)
  nb_sp <- dnearneigh(coords_sp, 0, 200)
  lw_sp <- nb2listw(nb_sp, style = "W", zero.policy = TRUE)
  
  moran_sp <- moran.test(resids_sp, lw_sp, zero.policy = TRUE)
  cat("  Spatial resid:   Moran I =", round(moran_sp$estimate[1], 4),
      " | p =", format.pval(moran_sp$p.value, digits = 3), "\n")
  
  # --- Fuel-only model residuals (same fitting data as spatial) ---
  model_fo <- all_results[[stage_name]]$fuel_only$model
  resids_fo <- residuals(model_fo)
  
  moran_fo <- moran.test(resids_fo, lw_sp, zero.policy = TRUE)
  cat("  Fuel-only resid: Moran I =", round(moran_fo$estimate[1], 4),
      " | p =", format.pval(moran_fo$p.value, digits = 3), "\n")
}




