# Property Metric Concatenation

library(lidR)
library(data.table)
library(fs)          # for file listing
library(stringr)     # for name parsing
library(future)      # for parallel processing
library(future.apply)
library(sf)
library(dplyr)
library(tidyr)


laz_files <- dir_ls("G:\\CreekFire\\Datasets\\LAZfiles\\PropertyClip", regexp = "\\.laz$")

height_strataV <- read.csv("G:\\CreekFire\\Datasets\\VoxelTables\\VoxelStrata\\StrataTable.csv")

home_locs <- data.table(file = laz_files)

# Extract X and Y from filenames
home_locs[, x_home := as.numeric(str_extract(file, "(?<=_x)\\d+(\\.\\d+)?"))]
home_locs[, y_home := as.numeric(str_extract(file, "(?<=_y)\\d+(\\.\\d+)?"))]



height_bins <- list(
  "0_1m" = c(0,1),
  "1_2m" = c(1,2),
  "2_4m" = c(2,4),
  "4_8m" = c(4,8),
  "8_16m" = c(8,16),
  "16_32m" = c(16,32),
  "32p" = c(32, Inf)
)

distance_bins <- list(
  "0_5m" = c(0,5),
  "5_10m" = c(5,10),
  "10_30m" = c(10, 30)
)

###############################################################################
#
#                         Strata Canopy Cover
#
###############################################################################


process_canopy_cover <- function(file) {
  las <- readLAS(file)
  las <- normalize_height(las, tin())
  las <- filter_poi(las, Z >= 0)
  if (lidR::is.empty(las)) return(NULL)
  
  # Calculate point cloud center from bounding box
  bbox_center_x <- (min(las@data$X) + max(las@data$X)) / 2
  bbox_center_y <- (min(las@data$Y) + max(las@data$Y)) / 2
  
  # Initialize placeholders
  centerX <- NA
  centerY <- NA
  
  # Estimate home center from classified buildings
  r <- grid_metrics(las, ~ sum(Classification == 6), res = 1)
  r[r == 0] <- NA
  r_poly <- raster::rasterToPolygons(r, na.rm = TRUE, dissolve = TRUE)
  
  if (length(r_poly) == 0) {
    # Fallback: use bounding box center
    centerX <- bbox_center_x
    centerY <- bbox_center_y
    
    sf_merged <- st_as_sf(
      data.frame(x = centerX, y = centerY),
      coords = c("x", "y"),
      crs = las@crs
    )
  } else {
    sf_poly_clean <- r_poly[!is.na(r_poly$V1) & r_poly$V1 != 0, ]
    sf_poly_clean <- st_as_sf(sf_poly_clean)
    sf_merged <- st_union(sf_poly_clean)
    
    # Get centroid of merged polygon
    centroid <- st_centroid(sf_merged)
    center_coords <- st_coordinates(centroid)
    centerX <- center_coords[1]
    centerY <- center_coords[2]
  }
  
  result <- list(
    file = basename(file),
    x = bbox_center_x,
    y = bbox_center_y
  )
  
  for (dname in names(distance_bins)) {
    dmin <- distance_bins[[dname]][1]
    dmax <- distance_bins[[dname]][2]
    
    buff_inner <- st_buffer(sf_merged, dist = dmin)
    buff_outer <- st_buffer(sf_merged, dist = dmax)
    ring <- st_difference(buff_outer, buff_inner)
    
    las_d <- clip_roi(las, ring)
    n_points_d <- nrow(las_d@data)
    
    if (n_points_d == 0) {
      for (hname in names(height_bins)) {
        result[[paste0("cov_", dname, "_", hname)]] <- 0
      }
    } else {
      for (hname in names(height_bins)) {
        hmin <- height_bins[[hname]][1]
        hmax <- height_bins[[hname]][2]
        
        threshold <- if (hmax <= 2) 0.2 else 2
        above_thresh <- filter_poi(las_d, Z > threshold)
        
        if (lidR::is.empty(above_thresh)) {
          canCov <- 0
        } else {
          hbin <- filter_poi(above_thresh, Z >= hmin & Z < hmax)
          canCov <- npoints(hbin) / npoints(above_thresh)
        }
        
        result[[paste0("cov_", dname, "_", hname)]] <- round(canCov, 3)
      }
    }
  }
  
  return(as.data.frame(result))
}

results_list <- list()
#laz_files <- laz_files[1:10]  # Adjust as needed

for (i in seq_along(laz_files)) {
  cat("Processing", i, "of", length(laz_files), ":", basename(laz_files[i]), "\n")
  result <- try(process_canopy_cover(laz_files[i]), silent = TRUE)
  if (inherits(result, "try-error") || is.null(result)) next
  results_list[[length(results_list) + 1]] <- result
}

canopy_df <- data.table::rbindlist(results_list, fill = TRUE)
write.csv(canopy_df, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.csv")

###############################################################################
#
#                         Voxel Table Summaries
#
###############################################################################


# List all voxel CSVs
voxel_dir <- "G:\\CreekFire\\Datasets\\VoxelTables\\VoxelColumns"
voxel_files <- dir_ls(voxel_dir, regexp = "_Columns2\\.csv$")

# Read all voxel summaries
voxel_summaries <- rbindlist(lapply(voxel_files, function(f) {
  dat <- fread(f)
  id <- str_extract(basename(f), "^[0-9]+")  # Extract plot ID
  dat[, plot_id := as.integer(id)]
  dat
}), fill = TRUE)

# Exclude the 'plot_id' column from metrics
metric_cols <- setdiff(names(voxel_summaries), "plot_id")

# Function to compute both means
summary_both_means <- voxel_summaries[, {
  incl <- lapply(.SD, function(x) mean(x, na.rm = TRUE))
  excl <- lapply(.SD, function(x) {
    x_nonzero <- x[x != 0]
    if (length(x_nonzero) == 0) return(NA_real_)  # use NA if all values are 0
    mean(x_nonzero, na.rm = TRUE)
  })
  
  # Rename columns
  names(incl) <- paste0(names(incl), "_mean_incl0")
  names(excl) <- paste0(names(excl), "_mean_excl0")
  
  c(incl, excl)
}, by = plot_id, .SDcols = metric_cols]


voxel_summary_by_plot <- voxel_summaries[, lapply(.SD, min, na.rm = TRUE), by = plot_id, .SDcols = setdiff(names(voxel_summaries), c("plot_id"))]


# Make sure canopy_df has the plot_id column
canopy_df[, plot_id := as.integer(str_extract(file, "^[0-9]+"))]

# Merge summaries into your main response matrix
canopy_with_voxels <- merge(canopy_df, summary_both_means, by = "plot_id", all.x = TRUE)


all_df = canopy_with_voxels[,c(1, 3:25, 33:36, 48:51)]


## MERGE THE HEIGHT VOXEL STRATA HERE


height_strataV

height_strata_wide <- height_strataV %>%
  pivot_wider(
    id_cols = plot,
    names_from = height_bin,
    values_from = percent_occupied
  )

height_strata_wide[is.na(height_strata_wide)] <- 0
names(height_strata_wide)[names(height_strata_wide) == "plot"] <- "plot_id"


all_df <- merge(all_df, height_strata_wide, by = "plot_id")

write.csv(all_df, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.csv")



#############################################################################################################
library(terra)

plot.loc = vect("G:\\CreekFire\\Datasets\\completeMatrix_coords_0315.shp")
plotDF = as.data.frame(plot.loc)
plot.loc$plot_id = c(1:length(plot.loc$DAMAGE))
plot.locDF = as.data.frame(plot.loc)

response.matrix = merge(plot.loc, all_df, by = "plot_id")
plotDF = as.data.frame(response.matrix)
response.matrix = response.matrix[,c(1,2, 98:177)]
plotDF = as.data.frame(response.matrix)

writeVector(response.matrix, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.shp", overwrite = TRUE)
write.csv(plotDF, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.csv")


#############################################################################################################
library(randomForest)
library(terra)
library(pdp)

#### LOAD Response Matrices #############
property_fuels = read.csv("G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.csv")
community_metrics = read.csv("G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\CommunityMetrics.csv")

#### LOAD Shapefiles #############
records = vect("G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.shp")
neighborhoods = vect("G:\\CreekFire\\Datasets\\CommunityAnalysis\\NeighborhoodUnits\\NeighborhoodPolygons_union.shp")




####### EDIT THE POLYGON SHP ##########
nDF = as.data.frame(neighborhoods)
neighborhoods = neighborhoods["sptl_cl"]

names(neighborhoods) = "ID"
neighborhoods = merge(neighborhoods, community_metrics, by = "ID")
nDF = as.data.frame(neighborhoods)
writeVector(neighborhoods, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\CommunityMetrics.shp", overwrite = TRUE)



###############################################################################
#
#                         Other Fuel Metrics
#
###############################################################################


ssarr_folder = "\\\\172.25.182.82\\pfc-frl\\01_LiDAR_data\\Processed_Lapis\\0p6m_csm\\SSARR_TAO_Fix\\"
local_metrics = "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\Metrics\\"

plot.shp = vect("G:\\CreekFire\\Datasets\\completeMatrix_coords_0315.shp")

#---------------- ROS -------------------#
ros = rast(paste0(local_metrics, "ROS\\ROS_DirSpeed_hourly375_05-07.tif"))
names(ros) = "ros_speed_dir_prop"

#---------------- TOPOGRAPHY -------------------#
slope = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_Slope_Degrees.tif")); names(slope) = "slope_prop"
aspect = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_Aspect_Degrees.tif")); names(aspect) = "aspect_prop"
sri = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_SolarRadiationIndex.tif")); names(sri) = "sri_prop"
tpi = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_TopoPositionIndex_100Meters_Meters.tif")); names(tpi) = "tpi_prop"
tri = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_TopoRuggednessIndex_Meters.tif")); names(tri) = "tri_prop"
elev = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_MeanElevation_Meters.tif")); names(elev) = "elevation_prop"

#--------------- FUELS ------------------#
p95 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\SSARR_NAIP_95thPercentile_CanopyHeight_Meters.tif")); names(p95) = "p95_prop"
p25 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\SSARR_NAIP_25thPercentile_CanopyHeight_Meters.tif")); names(p25) = "p25_prop"
iqr = p95 - p25; names(iqr) = "iqr_prop"
cancov = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\SSARR_NAIP_CanopyCover_Percent.tif")); names(cancov) = "canopy_cover_prop"
rumple = rast(paste0(ssarr_folder, "CanopyMetrics\\SSARR_NAIP_RumpleCSM.tif")); names(rumple) = "rumple_prop"
sc_0.5to1 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_0.5To1Meters_Percent.tif")); names(sc_0.5to1) = "stratum_0.5_1_prop"
sc_1to2 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_1To2Meters_Percent.tif")); names(sc_1to2) = "stratum_1_2_prop"
sc_2to4 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_2To4Meters_Percent.tif")); names(sc_2to4) = "stratum_2_4_prop"
sc_4to8 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_4To8Meters_Percent.tif")); names(sc_4to8) = "stratum_4_8_prop"
sc_8to16 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_8To16Meters_Percent.tif")); names(sc_8to16) = "stratum_8_16_prop"
sc_16to32 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_16To32Meters_Percent.tif")); names(sc_16to32) = "stratum_16_32_prop"
sc_32to48 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_32To48Meters_Percent.tif")); names(sc_32to48) = "stratum_32_48_prop"

lidar.stack = c(slope, aspect, elev, sri, tpi, tri,
                p95, p25, iqr, cancov, rumple,
                sc_0.5to1, sc_1to2, sc_2to4, sc_4to8,
                sc_8to16, sc_16to32, sc_32to48)

#--------------- CLIMATE -----------------#
aetAV = rast("G:\\CreekFire\\Datasets\\Climate\\aet1981_2010_ave_HST_1611030383.tif"); names(aetAV) = "aet_avg_prop"
aetSD = rast("G:\\CreekFire\\Datasets\\Climate\\aet1981_2010_std_HST_1645568914.tif"); names(aetSD) = "aet_sd_prop"
aprilsnoAV = rast("G:\\CreekFire\\Datasets\\Climate\\aprpck1981_2010_ave_HST_1645494286.tif"); names(aprilsnoAV) = "april_snow_avg_prop"
aprilsnoSD = rast("G:\\CreekFire\\Datasets\\Climate\\aprpck1981_2010_std_HST_1645495167.tif"); names(aprilsnoSD) = "april_snow_sd_prop"
climwaAV = rast("G:\\CreekFire\\Datasets\\Climate\\cwd1981_2010_ave_HST_1611022074.tif"); names(climwaAV) = "cwd_avg_prop"
climwaSD = rast("G:\\CreekFire\\Datasets\\Climate\\cwd1981_2010_std_HST_1645568838.tif"); names(climwaSD) = "cwd_sd_prop"
precipAV = rast("G:\\CreekFire\\Datasets\\Climate\\ppt1981_2010_ave_HST_1645495053.tif"); names(precipAV) = "ppt_avg_prop"
precipSD = rast("G:\\CreekFire\\Datasets\\Climate\\ppt1981_2010_std_HST_1645495108.tif"); names(precipSD) = "ppt_sd_prop"
tempMaxAV = rast("G:\\CreekFire\\Datasets\\Climate\\tempMax_1981_2010_ave_HST_1645494595.tif"); names(tempMaxAV) = "tmax_avg_prop"
tempMaxSD = rast("G:\\CreekFire\\Datasets\\Climate\\tempMax_1981_2010_std_HST_1645568655.tif"); names(tempMaxSD) = "tmax_sd_prop"
tempMinAV = rast("G:\\CreekFire\\Datasets\\Climate\\tempMin_1981_2010_ave_HST_1645571674.tif"); names(tempMinAV) = "tmin_avg_prop"
tempMinSD = rast("G:\\CreekFire\\Datasets\\Climate\\tempMin_1981_2010_std_HST_1645568942.tif"); names(tempMinSD) = "tmin_sd_prop"

climate.stack = c(aetAV, aetSD, aprilsnoAV, aprilsnoSD,
                  climwaAV, climwaSD, precipAV, precipSD,
                  tempMaxAV, tempMaxSD, tempMinAV, tempMinSD)

#--------------- OTHER FUELS ---------------------#
finefuels = rast("E:\\CreekFire\\Datasets\\Fuels_Climate\\CStocks_FWD_2019_UTM11_USETHISONE.tif"); names(finefuels) = "finefuels_prop"
cwd = rast("E:\\CreekFire\\Datasets\\Fuels_Climate\\CStocks_CWD_2019_UTM11_USETHISONE.tif"); names(cwd) = "cwd_prop"

fuel.stack = c(finefuels, cwd)

#---------------- HYDROGRAPHY --------------------#
distStreams = rast("G:\\CreekFire\\Datasets\\Hydrography\\CostDist_Streams.tif"); names(distStreams) = "dist_streams_prop"
distLakes = rast("G:\\CreekFire\\Datasets\\Hydrography\\CostDist_Lakes.tif"); names(distLakes) = "dist_lakes_prop"

hydro_stack = c(distStreams, distLakes)
hydrometrics = terra::extract(hydro_stack, plot.shp, fun = mean, na.rm = TRUE)
hydrometrics$waterDist_prop = apply(hydrometrics[, 2:3], 1, min)

#----------------- HOUSING DENSITY -----------------------#
housedens = rast("G:\\CreekFire\\Datasets\\HousingDensity\\density_perKM.tif"); names(housedens) = "housing_density_prop"


############ Extract data ###################################################

ros = terra::extract(ros, plot.shp, fun = mean, na.rm = TRUE)
#tod = terra::extract(tod, plot.shp, fun = mean, na.rm = TRUE)
#ros_day = terra::extract(ros_day, plot.shp, fun = mean, na.rm = TRUE)

lidarmetrics = terra::extract(lidar.stack, plot.shp, fun = mean, na.rm = TRUE)

climatemetrics = terra::extract(climate.stack, plot.shp, fun = mean, na.rm = TRUE)

fuelmetrics = terra::extract(fuel.stack, plot.shp, fun = mean, na.rm = TRUE)

hydrometrics = hydrometrics

housemetrics = terra::extract(housedens, plot.shp, fun = mean, na.rm = TRUE)

###################### Add it to DF #######################################

plot.shp = vect("G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.shp")
plotdf = as.data.frame(plot.shp)
names(plot.shp)[1:2] <- c("ID", "DAMAGE")


responseMatrix = merge(plot.shp, ros , by = "ID", all.x = TRUE, na.rm = TRUE)
names(responseMatrix)[names(responseMatrix) == "mean"] <- "ROS"
#responseMatrix = merge(responseMatrix, tod , by = "ID", all.x = TRUE)
#responseMatrix = merge(responseMatrix, ros_day , by = "ID", all.x = TRUE)
responseMatrix = merge(responseMatrix, lidarmetrics, by = "ID", all.x = TRUE)
responseMatrix = merge(responseMatrix, climatemetrics , by = "ID", all.x = TRUE)
responseMatrix = merge(responseMatrix, fuelmetrics , by = "ID", all.x = TRUE)
responseMatrix = merge(responseMatrix, hydrometrics , by = "ID", all.x = TRUE)
responseMatrix = merge(responseMatrix, housemetrics , by = "ID", all.x = TRUE)


responseMatrix_df = as.data.frame(responseMatrix)
responseMatrix_df = na.omit(responseMatrix_df)

writeVector(responseMatrix, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.shp", overwrite = TRUE)
write.csv(responseMatrix_df, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.csv", row.names = FALSE)

#################################################################################
#################################################################################
#################################################################################
#################################################################################




records = as.data.frame(records)
records$plot_id = c(1:length(records$DAMAGE))
records = records[,c(1, 97)]
records$DAMAGE = ifelse(records$DAMAGE == "No Damage", 1, 2)

head(property_fuels)
head(ladder_fuels)


#property_fuels$plot_id <- as.numeric(gsub("_.*", "", property_fuels$file))
#joined_df <- left_join(ladder_fuels, property_fuels, by = "plot_id")
joined_df <- left_join(property_fuels, records, by = "plot_id")

# colnames(joined_df)
# joined_df <- joined_df[, !(names(joined_df) %in% "X.y")]
# joined_df <- joined_df[, !(names(joined_df) %in% "X.x")]
# joined_df <- joined_df[, !(names(joined_df) %in% "file")]


######## Balance DF ###############

# Count each class
table(joined_df$DAMAGE)
joined_df = na.omit(joined_df)

# Split data by class
df_0 <- joined_df %>% filter(DAMAGE == 1)
df_1 <- joined_df %>% filter(DAMAGE == 2)

# Downsample the majority class to match the minority class size
set.seed(123)
if (nrow(df_0) > nrow(df_1)) {
  df_0_sampled <- df_0 %>% sample_n(nrow(df_1))
  balanced_df <- bind_rows(df_0_sampled, df_1)
} else {
  df_1_sampled <- df_1 %>% sample_n(nrow(df_0))
  balanced_df <- bind_rows(df_0, df_1_sampled)
}

# Shuffle rows
balanced_df <- balanced_df %>% sample_frac(1)

###### Random Forest ##########

# Remove rows with NA values in relevant columns
rf_data <- na.omit(balanced_df)
rf_data = rf_data[,c(2:22, 31:80)]
#rf_data = rf_data[,c(1:29, 31:79)]

names(rf_data) <- ifelse(grepl("^[0-9]", names(rf_data)), 
                         paste0("s", names(rf_data)), 
                         names(rf_data))
names(rf_data) <- gsub("-", "_", names(rf_data))
rf_data = na.omit(rf_data)

# Ensure your response is a factor if you're doing classification
rf_data$DAMAGE <- as.factor(rf_data$DAMAGE)

# Basic Random Forest model (adjust formula as needed)
rf_model <- randomForest(DAMAGE ~ ., data = rf_data, ntree = 500, importance = TRUE)

# If you want to use all variables except the response as predictors:
# rf_model <- randomForest(response ~ ., data = rf_data, ntree = 500, importance = TRUE)

print(rf_model)
randomForest::importance(rf_model)
varImpPlot(rf_model)

# ####################### Remove Correlation #####################################
# library(tidyr)
# 
# # Make a copy without DAMAGE
# rf_data_numeric <- rf_data[,1:78]
# typeof(rf_data_numeric)
# 
# # Correlation matrix
# cor_matrix <- cor(rf_data_numeric)
# 
# # Find correlation matrix upper triangle
# cor_matrix[lower.tri(cor_matrix, diag = TRUE)] <- NA
# 
# # Which pairs are highly correlated
# high_cor_pairs <- which(abs(cor_matrix) > 0.7, arr.ind = TRUE)
# 
# # Variables to remove
# remove_vars <- unique(rownames(high_cor_pairs))
# 
# # Remove them
# rf_data_clean <- rf_data[, !..remove_vars, with = FALSE]
# 
# rf_data = rf_data_clean
# 
# # Ensure your response is a factor if you're doing classification
# rf_data$DAMAGE <- as.factor(rf_data$DAMAGE)
# 
# # Basic Random Forest model (adjust formula as needed)
# rf_model <- randomForest(DAMAGE ~ ., data = rf_data, ntree = 400, importance = TRUE)
# 
# # If you want to use all variables except the response as predictors:
# # rf_model <- randomForest(response ~ ., data = rf_data, ntree = 500, importance = TRUE)
# 
# print(rf_model)
# randomForest::importance(rf_model)
# varImpPlot(rf_model)

######################## Partial Dependence Plots ##############################


plot(rf_data$s1_2, as.numeric(rf_data$DAMAGE))

# Set up a 2x2 plotting window
par(mfrow = c(2, 2))

# 0–1m
pdp_cov24 <- pdp::partial(rf_model, pred.var = "s0_1", train = rf_data, prob = TRUE)
plot(pdp_cov24, 
     main = "0–1m Percent Canopy Cover",
     ylab = "Predicted Probability of Survival",
     xlab = "Percent Cover (0–1m)",
     cex.main = 1.5,    # title size
     cex.lab = 1.5,     # axis labels size
     cex.axis = 1.3     # axis tick labels size
)

# 1–2m
pdp_rumple <- pdp::partial(rf_model, pred.var = "s1_2", train = rf_data, prob = TRUE)
plot(pdp_rumple, 
     main = "1–2m Percent Canopy Cover",
     ylab = "Predicted Probability of Survival",
     xlab = "Percent Cover (1–2m)",
     cex.main = 1.5,
     cex.lab = 1.5,
     cex.axis = 1.3
)

# 2–3m
pdp_gap <- pdp::partial(rf_model, pred.var = "s2_3", train = rf_data, prob = TRUE)
plot(pdp_gap, 
     main = "2–3m Percent Canopy Cover",
     ylab = "Predicted Probability of Survival",
     xlab = "Percent Cover (2–3m)",
     cex.main = 1.5,
     cex.lab = 1.5,
     cex.axis = 1.3
)

# 3–4m
pdp_cov12 <- pdp::partial(rf_model, pred.var = "s3_4", train = rf_data, prob = TRUE)
plot(pdp_cov12, 
     main = "3–4m Percent Canopy Cover",
     ylab = "Predicted Probability of Survival",
     xlab = "Percent Cover (3–4m)",
     cex.main = 1.5,
     cex.lab = 1.5,
     cex.axis = 1.3
)

# Reset layout
par(mfrow = c(1, 1))




















