
###########################
# COMMUNITY SCALE METRIC RESPONSE MATRIC CREATION
###########################

library(terra)
library(ggplot2)
library(dplyr)

ssarr_folder = "\\\\172.25.182.82\\pfc-frl\\01_LiDAR_data\\Processed_Lapis\\0p6m_csm\\SSARR_TAO_Fix\\"
local_metrics = "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\Metrics\\"

### Read in teh cell response Matrix ###
csv = read.csv("G:\\CreekFire\\Datasets\\ResponseMatrix_270mCells.csv")
stack = rast("G:\\CreekFire\\Datasets\\ResponseStack_270mCells.tif")

### Read in the house point shapefile
houses = vect("G:\\CreekFire\\Datasets\\completeMatrix_coords_0315.shp")
houses$DAMAGE = ifelse(houses$DAMAGE == "No Damage", 0, 1)
houses = houses["DAMAGE"]
housedf = as.data.frame(houses)

### Read in the community polygons 
plot.shp = vect("G:\\CreekFire\\Datasets\\CommunityAnalysis\\NeighborhoodUnits\\NeighborhoodPolygons_union.shp")
cols <- as.factor(plot.shp$sptl_cl)
cols <- rainbow(length(levels(cols)))[cols]
# Now plot with those colors
plot(plot.shp, col = cols)

#### Project the house shapefile
houses = terra::project(houses, plot.shp)
houses$sptl_cl <- terra::extract(plot.shp["sptl_cl"], houses)[,2]

# Format the polygon layer
plot.shp = plot.shp[,1]


damage_summary <- houses %>%
  as.data.frame() %>%
  group_by(sptl_cl) %>%
  summarize(DAMAGE = mean(DAMAGE, na.rm = TRUE))


plot.shp <- merge(plot.shp, damage_summary, by = "sptl_cl", all.x = TRUE)
plot.shp = na.omit(plot.shp) # The NAs are form polygons that were created around other structures that do not exist in the houses df
plotdf = as.data.frame(plot.shp)

#---------------- ROS -------------------#
ros = rast(paste0(local_metrics, "ROS\\ROS_DirSpeed_hourly375_05-07.tif"))
names(ros) = "ros_speed_dir_comm"

#---------------- TOPOGRAPHY -------------------#
slope = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_Slope_Degrees.tif")); names(slope) = "slope_comm"
aspect = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_Aspect_Degrees.tif")); names(aspect) = "aspect_comm"
sri = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_SolarRadiationIndex.tif")); names(sri) = "sri_comm"
tpi = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_TopoPositionIndex_100Meters_Meters.tif")); names(tpi) = "tpi_comm"
tri = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_TopoRuggednessIndex_Meters.tif")); names(tri) = "tri_comm"
elev = rast(paste0(ssarr_folder, "Topography\\SSARR_NAIP_MeanElevation_Meters.tif")); names(elev) = "elevation_comm"

#--------------- FUELS ------------------#
p95 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\SSARR_NAIP_95thPercentile_CanopyHeight_Meters.tif")); names(p95) = "p95_comm"
p25 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\SSARR_NAIP_25thPercentile_CanopyHeight_Meters.tif")); names(p25) = "p25_comm"
iqr = p95 - p25; names(iqr) = "iqr_comm"
cancov = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\SSARR_NAIP_CanopyCover_Percent.tif")); names(cancov) = "canopy_cover_comm"
rumple = rast(paste0(ssarr_folder, "CanopyMetrics\\SSARR_NAIP_RumpleCSM.tif")); names(rumple) = "rumple_comm"
sc_0.5to1 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_0.5To1Meters_Percent.tif")); names(sc_0.5to1) = "stratum_0.5_1_comm"
sc_1to2 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_1To2Meters_Percent.tif")); names(sc_1to2) = "stratum_1_2_comm"
sc_2to4 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_2To4Meters_Percent.tif")); names(sc_2to4) = "stratum_2_4_comm"
sc_4to8 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_4To8Meters_Percent.tif")); names(sc_4to8) = "stratum_4_8_comm"
sc_8to16 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_8To16Meters_Percent.tif")); names(sc_8to16) = "stratum_8_16_comm"
sc_16to32 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_16To32Meters_Percent.tif")); names(sc_16to32) = "stratum_16_32_comm"
sc_32to48 = rast(paste0(ssarr_folder, "PointMetrics\\AllReturns\\StratumMetrics\\SSARR_NAIP_StratumCover_32To48Meters_Percent.tif")); names(sc_32to48) = "stratum_32_48_comm"

lidar.stack = c(slope, aspect, elev, sri, tpi, tri,
                p95, p25, iqr, cancov, rumple,
                sc_0.5to1, sc_1to2, sc_2to4, sc_4to8,
                sc_8to16, sc_16to32, sc_32to48)

#--------------- CLIMATE -----------------#
aetAV = rast("G:\\CreekFire\\Datasets\\Climate\\aet1981_2010_ave_HST_1611030383.tif"); names(aetAV) = "aet_avg_comm"
aetSD = rast("G:\\CreekFire\\Datasets\\Climate\\aet1981_2010_std_HST_1645568914.tif"); names(aetSD) = "aet_sd_comm"
aprilsnoAV = rast("G:\\CreekFire\\Datasets\\Climate\\aprpck1981_2010_ave_HST_1645494286.tif"); names(aprilsnoAV) = "april_snow_avg_comm"
aprilsnoSD = rast("G:\\CreekFire\\Datasets\\Climate\\aprpck1981_2010_std_HST_1645495167.tif"); names(aprilsnoSD) = "april_snow_sd_comm"
climwaAV = rast("G:\\CreekFire\\Datasets\\Climate\\cwd1981_2010_ave_HST_1611022074.tif"); names(climwaAV) = "cwd_avg_comm"
climwaSD = rast("G:\\CreekFire\\Datasets\\Climate\\cwd1981_2010_std_HST_1645568838.tif"); names(climwaSD) = "cwd_sd_comm"
precipAV = rast("G:\\CreekFire\\Datasets\\Climate\\ppt1981_2010_ave_HST_1645495053.tif"); names(precipAV) = "ppt_avg_comm"
precipSD = rast("G:\\CreekFire\\Datasets\\Climate\\ppt1981_2010_std_HST_1645495108.tif"); names(precipSD) = "ppt_sd_comm"
tempMaxAV = rast("G:\\CreekFire\\Datasets\\Climate\\tempMax_1981_2010_ave_HST_1645494595.tif"); names(tempMaxAV) = "tmax_avg_comm"
tempMaxSD = rast("G:\\CreekFire\\Datasets\\Climate\\tempMax_1981_2010_std_HST_1645568655.tif"); names(tempMaxSD) = "tmax_sd_comm"
tempMinAV = rast("G:\\CreekFire\\Datasets\\Climate\\tempMin_1981_2010_ave_HST_1645571674.tif"); names(tempMinAV) = "tmin_avg_comm"
tempMinSD = rast("G:\\CreekFire\\Datasets\\Climate\\tempMin_1981_2010_std_HST_1645568942.tif"); names(tempMinSD) = "tmin_sd_comm"

climate.stack = c(aetAV, aetSD, aprilsnoAV, aprilsnoSD,
                  climwaAV, climwaSD, precipAV, precipSD,
                  tempMaxAV, tempMaxSD, tempMinAV, tempMinSD)

#--------------- OTHER FUELS ---------------------#
finefuels = rast("E:\\CreekFire\\Datasets\\Fuels_Climate\\CStocks_FWD_2019_UTM11_USETHISONE.tif"); names(finefuels) = "finefuels_comm"
cwd = rast("E:\\CreekFire\\Datasets\\Fuels_Climate\\CStocks_CWD_2019_UTM11_USETHISONE.tif"); names(cwd) = "cwd_comm"

fuel.stack = c(finefuels, cwd)

#---------------- HYDROGRAPHY --------------------#
distStreams = rast("G:\\CreekFire\\Datasets\\Hydrography\\CostDist_Streams.tif"); names(distStreams) = "dist_streams_comm"
distLakes = rast("G:\\CreekFire\\Datasets\\Hydrography\\CostDist_Lakes.tif"); names(distLakes) = "dist_lakes_comm"

hydro_stack = c(distStreams, distLakes)
hydrometrics = terra::extract(hydro_stack, plot.shp, fun = mean, na.rm = TRUE)
hydrometrics$waterDist_comm = apply(hydrometrics[, 2:3], 1, min)

#----------------- HOUSING DENSITY -----------------------#
housedens = rast("G:\\CreekFire\\Datasets\\HousingDensity\\density_perKM.tif"); names(housedens) = "housing_density_comm"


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
plotdf = na.omit(plotdf)
colnames(plotdf) = c("ID", "DAMAGE")

names(plot.shp)[names(plot.shp) == "sptl_cl"] <- "ID"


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

write.csv(responseMatrix_df, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\CommunityMetrics.csv")

#gc()

































