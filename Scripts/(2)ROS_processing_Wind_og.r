library(terra)
library(rgdal)
library(rgeos)
library(geosphere)
library(dplyr)
library(data.table)
library(RANN)
library(FNN)

input_folder = "G:\\CreekFire\\RUNS\\April25_CURRENT\\"

#------------------------------- LOAD LAYERS -----------------------------------#
startPoi = terra::vect(paste0(input_folder, "Datasets\\GOFER\\Inputs\\FireStartPoint.shp")) # Single point - starting poitn of the fire
fireRaster <- terra::rast(paste0(input_folder,"Datasets\\GOFER\\GOFER_Hourly_375.tif")) # GOFER Fire Raster at the desired temporal resolution
#fireshp = vect("G:\\CreekFire\\Datasets\\AOI\\CreekFireAOI_1028.shp") # Fire perimeter shapefile (one polygon)
wind_direction_raster <- rast(paste0(input_folder,"Datasets\\WindNinja\\windNinja_dir.tif")) # WindNinja Direction Raster (From windninja fire progresison script)
wind_magnitude_raster <- rast(paste0(input_folder,"Datasets\\WindNinja\\windNinja_speed.tif")) # WindNinja Speed Raster (From windninja fire progresison script)


plot(fireRaster)


#------------------------------- USER INPUTS -----------------------------------#

temporal_resolution <- "hourly" # "hourly" , "daily" , "diurnal"
spatial_resolution <- 375

outputpath = paste0(input_folder, "Datasets\\Metrics\\ROS")



#-------------------------------- CLEAN DATA -----------------------------------#
todays_date <- as.character(Sys.Date())
todays_date <- substr(todays_date, 6, 10)

################# Buffer the start point for the initial step ##################
startPoi_buff = buffer(startPoi, 50)

############### Project wind rasters to the fire perimeter raster ############## 
wind_direction_raster = terra::project(wind_direction_raster, fireRaster)
wind_magnitude_raster = terra::project(wind_magnitude_raster, fireRaster)

############## Resample Fire Raster to the correct resolution ##################
#fireRaster = mask(fireRaster, fireshp) # crop the raster to the fire perimeter
template_raster <- rast(ext(fireRaster), res = spatial_resolution) # create a template with the correct resolution
fireRaster <- resample(fireRaster, template_raster, method = "near") # resample the fire perimeter raster using KNN
values(fireRaster)[values(fireRaster) <= 0] <- NA # make sure there are no NA Values

##### Resample the wind raster to match the resolution of the fire raster ##### 
wind_direction_resampled <- resample(wind_direction_raster, fireRaster, method = "near") # Resample the wind raster to the fire raster
plot(wind_direction_resampled)
wind_magnitude_resampled <- resample(wind_magnitude_raster, fireRaster, method = "near") # Resample the wind raster to the fire raster
plot(wind_magnitude_resampled)

# get the amx wind speed to normalize the values in the following function
max_wind_speed <- global(wind_magnitude_resampled, max, na.rm = TRUE)$max

##################### Initialize temporal Resolution ###########################

if (temporal_resolution == "hourly") {
  t_res = 60
}

if (temporal_resolution == "daily") {
  t_res = 1440
}

if (temporal_resolution == "diurnal") {
  t_res = 720
}

################################################################################
##################################### Functions ################################
################################################################################

# Function to adjust distances based on both wind direction and wind speed influence
adjust_distance_for_wind <- function(x1, y1, x2, y2, wind_direction, wind_speed, max_wind_speed) {
  # Calculate the angle between the two points (spread direction, in Cartesian)
  angle <- atan2(y2 - y1, x2 - x1) * (180 / pi)  # Convert radians to degrees
  angle <- ifelse(angle < 0, angle + 360, angle)  # Ensure positive degrees
  
  # Convert to geographic system (clockwise from North)
  spread_direction <- (450 - angle) %% 360
  
  # Ensure wind_direction and wind_speed are numeric
  wind_direction <- as.numeric(wind_direction)
  wind_speed <- as.numeric(wind_speed)
  
  # Calculate the absolute angular difference between wind direction and fire spread direction
  angular_diff <- abs(wind_direction - spread_direction)
  angular_diff <- ifelse(angular_diff > 180, 360 - angular_diff, angular_diff)
  
  # Use cosine to calculate direction weight and scale it between 0.8 and 1.0
  direction_weight <- 0.9 + 0.1 * ((cos(angular_diff * pi / 180) + 1) / 2)
  
  # Wind speed normalization
  speed_weight <- wind_speed / max_wind_speed
  
  # Final weight is the product of direction weight and speed weight
  weight <- direction_weight * speed_weight
  
  return(weight)
}


# Function to adjust distances based only on wind direction (no wind speed)
adjust_distance_for_windDirOnly <- function(x1, y1, x2, y2, wind_direction) {
  # Calculate the angle between the two points (spread direction, in Cartesian)
  angle <- atan2(y2 - y1, x2 - x1) * (180 / pi)  # Convert radians to degrees
  angle <- ifelse(angle < 0, angle + 360, angle)  # Ensure positive degrees
  
  # Convert to geographic system (clockwise from North)
  spread_direction <- (450 - angle) %% 360
  
  # Ensure wind_direction is numeric
  wind_direction <- as.numeric(wind_direction)
  
  # Calculate the absolute angular difference between wind direction and fire spread direction
  angular_diff <- abs(wind_direction - spread_direction)
  angular_diff <- ifelse(angular_diff > 180, 360 - angular_diff, angular_diff)
  
  # Use cosine to calculate direction weight and scale it between 0.8 and 1.0
  direction_weight <- 0.9 + 0.1 * ((cos(angular_diff * pi / 180) + 1) / 2)
  
  return(direction_weight)
}


# Main function to calculate Euclidean distances, weighted distances, and create rasters
calculate_weighted_distances_nn <- function(current_df, previous_df, all_df, wind_direction_raster, wind_magnitude_raster, max_wind_speed) {
  # Convert data frames to data tables for efficiency
  setDT(current_df)
  setDT(previous_df)
  setDT(all_df)
  
  # Create empty columns for the weighted distances, direction, and Euclidean distance
  current_df[, `:=` (weighted_distance = NA_real_, 
                     weighted_distance_dirOnly = NA_real_, 
                     spread_direction = NA_real_,
                     euclidean_distance = NA_real_)]
  
  # Get unique values to loop through
  unique_values <- unique(current_df$current_value)
  
  for (value in unique_values) {
    if (!is.na(value)) {
      
      # Find the closest value from previous fireline
      list_pvals <- previous_df$previous_value
      closest_val <- which.min(abs(list_pvals - value))
      closest_val <- list_pvals[closest_val]
      
      # Find the closest value from ALL firelines
      list_pvals_all <- all_df$all_values
      closest_val_all <- which.min(abs(list_pvals_all - value))
      closest_val_all <- list_pvals_all[closest_val_all]
      
      # Filter data tables by the current value
      current_filtered <- current_df[current_value == value, ]
      previous_filtered <- previous_df[previous_value == closest_val]
      all_filtered <- all_df[all_values == closest_val_all]
      
      if (nrow(previous_filtered) > 0 && nrow(all_filtered) > 0) {
        # Perform nearest neighbor search using Euclidean distance
        nn_result_prev <- nn2(data = previous_filtered[, .(x, y)], query = current_filtered[, .(x, y)], k = 1)
        nn_result_all <- nn2(data = all_filtered[, .(x, y)], query = current_filtered[, .(x, y)], k = 1)
        
        for (p in 1:nrow(current_filtered)) {
          distances_prev <- nn_result_prev$nn.dists[p, 1]
          distances_all <- nn_result_all$nn.dists[p, 1]
          
          indices_prev <- nn_result_prev$nn.idx[p, 1]
          indices_all <- nn_result_all$nn.idx[p, 1]
          
          # Get the minimum distance from the last fireline or from ALL firelines
          # and use the corresponding points
          if (distances_prev <= distances_all) {
            distances <- distances_prev
            indices <- indices_prev
            x2 <- previous_filtered[indices, x]
            y2 <- previous_filtered[indices, y]
          } else {
            distances <- distances_all
            indices <- indices_all
            x2 <- all_filtered[indices, x]
            y2 <- all_filtered[indices, y]
          }
          
          x1 <- current_filtered[p, x]
          y1 <- current_filtered[p, y]
          
          # Calculate fire spread direction
          angle <- atan2(y2 - y1, x2 - x1) * (180 / pi)
          angle <- ifelse(angle < 0, angle + 360, angle)
          spread_direction <- (450 - angle) %% 360
          
          # Extract wind direction and magnitude
          wind_direction <- terra::extract(wind_direction_raster, matrix(c(x1, y1), ncol = 2))[1]
          wind_speed <- terra::extract(wind_magnitude_raster, matrix(c(x1, y1), ncol = 2))[1]
          
          if (!is.na(wind_direction) && !is.na(wind_speed)) {
            wind_direction <- as.numeric(wind_direction)
            wind_speed <- as.numeric(wind_speed)
            
            adjusted_distance <- distances * adjust_distance_for_wind(x1, y1, x2, y2, wind_direction[1], wind_speed[1], max_wind_speed)
            adjusted_distance_dirOnly <- distances * adjust_distance_for_windDirOnly(x1, y1, x2, y2, wind_direction[1])
            
            current_filtered[p, `:=` (
              weighted_distance = adjusted_distance,
              weighted_distance_dirOnly = adjusted_distance_dirOnly,
              spread_direction = spread_direction,
              euclidean_distance = distances
            )]
            
            current_filtered[p,]$spread_direction = spread_direction
            
          } else {
            current_filtered[p, `:=` (
              weighted_distance = distances,
              spread_direction = spread_direction,
              euclidean_distance = distances
            )]
          }
        }
        
        # Update the main data table with the computed values
        current_df[current_value == value, 
                   `:=` (weighted_distance = current_filtered$weighted_distance, 
                         weighted_distance_dirOnly = current_filtered$weighted_distance_dirOnly,
                         spread_direction = current_filtered$spread_direction,
                         euclidean_distance = current_filtered$euclidean_distance)]
      }
    }
  }
  
  # Return the final result
  return(current_df)
}




# ------------------------ INITIALIZE LAYERS -----------------------------------#

# Initialize the firstRec variable - this is where the positions of all fire lines
# will be concatenated and used as the "previous fire line"
firstRec = fireRaster
minval = minmax(firstRec)
firstRec[firstRec > minval[1] | firstRec < minval[1]] = NA
plot(firstRec)

# allfire = firstRec
# allfire[allfire > 1] = 1
# plot(allfire)

# Determine the number of time steps (fire lines) in the raster
listunq = sort(na.omit(unique(values(fireRaster))))
listunq
numLayers <- max(listunq)

###############################################################################
# Dist from start Point
###############################################################################

# Filter the fire front to the current front
fireFront2 = fireRaster
fireFront2[fireFront2 > listunq[1] | fireFront2 < listunq[1]] = NA
plot(fireFront2)

# Convert the raster to points
frontPoints = as.points(fireFront2)

# Convert the raster to a line
fireFront2_poly <- as.polygons(fireFront2, dissolve=TRUE) # first convert it to a polygon
plot(fireFront2_poly)
fireFront2_line = as.lines(fireFront2_poly) # then to a line (Cannot do this directly from a raster)

# Calculate the distances
frontPoints$ff1_dist = terra::distance(frontPoints, startPoi) # From the start point to each cell
frontPoints$ff2_dist = terra::distance(frontPoints, fireFront2_line) # From the cell to the current fire line
frontPoints$dist_og = frontPoints$ff1_dist + frontPoints$ff2_dist # add distances together to get the width of the fire line
frontPoints$spreadRate = frontPoints$ff1_dist/t_res # get the fire spread rate by dividing the total distance by minutes (t_res)
frontPoints$position = floor(frontPoints$ff1_dist/frontPoints$spreadRate)

df = as.data.frame(frontPoints)

rosRaster <- rasterize(frontPoints, fireFront2, field="position", fun=mean)
plot(rosRaster)



firstRec = rosRaster
plot(firstRec)


#complete_dist = rosRaster
complete_dist = rasterize(frontPoints, fireFront2, field="dist_og", fun=mean)
complete_dist_dir = complete_dist
previousROSraster = firstRec
spread_dir = firstRec
euc_dist = firstRec
plot(complete_dist)


for (i in c(1:(length(listunq)-1))) {
  
  # 1: re-Assign Raster
  
  progID = listunq[i]
  print(i)
  
  # Change all values of the template raster to be 1
  # This will allow the raster to polygon tool to use the entire polygon as the previous fire line
  # The fire lines are all over the place and using the previous one doesn't give good distant values
  allfire = firstRec
  allfire[allfire > 1] = 1
  
  # Extract trailing fire front
  fireFront1 = allfire
  #plot(fireFront1)
  
  # Extract leading fire front
  fireFront2 = fireRaster
  fireFront2[fireFront2 > listunq[i+1] | fireFront2 < listunq[i+1]] = NA
  # plot(fireFront2)
  
  # Convert the front to points (this will grid the points on a 10m grid)
  frontPoints = as.points(fireFront2)
  #plot(frontPoints)
  
  # Convert to Polygons for distance calculation
  fireFront1_poly <- as.polygons(fireFront1, dissolve=TRUE, aggregate = TRUE)
  fireFront2_poly <- as.polygons(fireFront2, dissolve=TRUE)
  # plot(fireFront1_poly)
  # plot(fireFront2_poly)
  
  # Get the outer boundary of trailing fire front
  fireFront1_line = as.lines(fireFront1_poly)
  #plot(fireFront1_line)
  
  # Get a line without the inner boundary for inverse distance of the leading fire front
  fireFront1_buff = buffer(fireFront1_poly, 0.1)
  fireFront2_line = as.lines(fireFront2_poly)
  fireFront2_line = erase(fireFront2_line, fireFront1_buff)
  # plot(fireFront2_line)
  
  # Calculate Distance to the fronts
  frontPoints$ff1_dist = terra::distance(frontPoints, fireFront1_line)
  frontPoints$ff2_dist = terra::distance(frontPoints, fireFront2_line)
  
  # Calculate the minute that the front hits each point
  frontPoints$dist_og = frontPoints$ff1_dist + frontPoints$ff2_dist
  frontPoints$spreadRate = frontPoints$dist_og/t_res
  frontPoints$position = floor(frontPoints$ff1_dist / frontPoints$spreadRate)
  #df = as.data.frame(frontPoints)
  
  # Rasterize the position field
  rosRaster <- rasterize(frontPoints, fireFront2, field="position", fun=mean)
  #plot(rosRaster)
  
  
  #############################################################################
  # 
  # Finding the nearest minute
  #
  #############################################################################
  
  # Create temp files for the calculation
  current_raster_rounded = rosRaster
  previous_raster_rounded = previousROSraster
  all_raster_rounded = firstRec
  
  # Convert to data frame
  current_df <- as.data.frame(current_raster_rounded, xy = TRUE)
  previous_df <- as.data.frame(previous_raster_rounded, xy = TRUE)
  all_df <- as.data.frame(all_raster_rounded, xy = TRUE)
  
  # Rename columns for clarity
  colnames(current_df) <- c("x", "y", "current_value")
  colnames(previous_df) <- c("x", "y", "previous_value")
  colnames(all_df) <- c("x", "y", "all_values")
  
  # Initialize an empty vector to store minimum distances
  min_distances <- numeric(nrow(current_df))
  current_df$min_distance <- min_distances
  #############################################################################################
  
  
  # Apply the function to calculate weighted distances
  result_df <- calculate_weighted_distances_nn(current_df, previous_df, all_df, wind_direction_resampled, wind_magnitude_resampled, max_wind_speed)
  
  # Check for remaining missing values
  remaining_missing <- sum(is.na(result_df$weighted_distance))
  print(paste("Remaining missing values in weighted_distance:", remaining_missing))
  
  uniq.x = unique(result_df$x)
  
  
  if (length(result_df$x) > 2) { # The data frame must have more than 1 value and the x and y coordinates cannot be the same
    
    # create an empty raster using the fireRaster's extent and resolution
    distance_raster <- rast(ext(fireRaster), res = res(fireRaster), crs = crs(fireRaster))
    
    # Convert the data frame to a SpatVector - this is because the transition from
    # the data table to a raster sometimes messes with the resolution
    points_vect <- vect(result_df[, .(x, y)], geom = c("x", "y"), crs = crs(fireRaster))
    
    # ------------------------- Euclidean Distance ----------------------------#
    
    points_vect$euc_dist <- result_df$euclidean_distance
    
    eucDist_raster <- rasterize(points_vect, distance_raster, field = "euc_dist", fun = mean, background = NA)
    
    euc_dist = mosaic(eucDist_raster, euc_dist)
    
    #plot(euc_dist)
    
    writeRaster(euc_dist, sprintf("%s\\ROS_EucDist_%s%s_%s.tif", outputpath, temporal_resolution, spatial_resolution, todays_date), overwrite = TRUE)
    
    # ------------------------- Fire Spread Direction -------------------------#
    points_vect$weighted_distance_Spreaddir <- result_df$spread_direction
    
    spread_direction_raster <- rasterize(points_vect, distance_raster, field = "weighted_distance_Spreaddir", fun = mean, background = NA)
    
    spread_dir = mosaic(spread_dir, spread_direction_raster)
    
    #plot(spread_dir)
    
    writeRaster(spread_dir, sprintf("%s\\ROS_SpreadDir_%s%s_%s.tif", outputpath, temporal_resolution, spatial_resolution, todays_date), overwrite = TRUE)
    
    #-------------------------- Wind Direction ONLY ---------------------------#
    
    # Add the weighted_distance column to the SpatVector
    points_vect$weighted_distance_dir <- result_df$weighted_distance_dirOnly
    
    # Now rasterize the points onto the empty raster, matching the resolution and extent
    distance_raster_dir <- rasterize(points_vect, distance_raster, field = "weighted_distance_dir", fun = mean, background = NA)
    
    #complete_dist = rosRaster
    complete_dist_dir = mosaic(complete_dist_dir, distance_raster_dir)
    
    #plot(complete_dist_dir)
    
    writeRaster(complete_dist, sprintf("%s\\ROS_DirOnly_%s%s_%s.tif", outputpath, temporal_resolution, spatial_resolution, todays_date), overwrite = TRUE)
    
    # ---------------------Wind Direction AND Wind Speed-----------------------#
    
    # Add the weighted_distance column to the SpatVector
    points_vect$weighted_distance <- result_df$weighted_distance
    
    # Now rasterize the points onto the empty raster, matching the resolution and extent
    distance_raster <- rasterize(points_vect, distance_raster, field = "weighted_distance", fun = mean, background = NA)
    
    #distance_raster <- rast(result_df[, .(x, y, weighted_distance)], type = "xyz", crs = crs(fireRaster))
    
    firstRec = mosaic(firstRec, rosRaster)
    previousROSraster = rosRaster
    #plot(previousROSraster)
    #plot(firstRec)
    
    #complete_dist = rosRaster
    complete_dist = mosaic(complete_dist, distance_raster)
    
    plot(complete_dist)
    gc()  
    
    writeRaster(complete_dist, sprintf("%s\\ROS_DirSpeed_%s%s_%s.tif", outputpath, temporal_resolution, spatial_resolution, todays_date), overwrite = TRUE)
    
    
    
    # #-------------- PLOt -------------#
    # # Convert rasters to data frames for ggplot
    # wd_df <- as.data.frame(complete_dist, xy = TRUE, na.rm = TRUE)
    # wd_dir_df <- as.data.frame(complete_dist_dir, xy = TRUE, na.rm = TRUE)
    # euclidean_df <- as.data.frame(euc_dist, xy = TRUE, na.rm = TRUE)
    # spread_dir_df <- as.data.frame(spread_dir, xy = TRUE, na.rm = TRUE)
    # 
    # # Create ggplot for each raster
    # p1 <- ggplot(wd_df, aes(x = x, y = y, fill = mean)) +
    #   geom_raster() +
    #   scale_fill_viridis_c() +  # Use viridis color palette for readability
    #   theme_minimal() +
    #   ggtitle("Weighted Distance (Speed + Direction)")
    # 
    # p2 <- ggplot(wd_dir_df, aes(x = x, y = y, fill = mean)) +
    #   geom_raster() +
    #   scale_fill_viridis_c() +
    #   theme_minimal() +
    #   ggtitle("Weighted Distance (Direction Only)")
    # 
    # p3 <- ggplot(euclidean_df, aes(x = x, y = y, fill = mean)) +
    #   geom_raster() +
    #   scale_fill_viridis_c() +
    #   theme_minimal() +
    #   ggtitle("Euclidean Distance")
    # 
    # p4 <- ggplot(spread_dir_df, aes(x = x, y = y, fill = mean)) +
    #   geom_raster() +
    #   scale_fill_viridis_c() +
    #   theme_minimal() +
    #   ggtitle("Spread Direction")
    # 
    # # Arrange the 4 plots into a panel
    # grid.arrange(p1, p2, p3, p4, ncol = 2, nrow = 2)
    # 
    
    
    
  }
  
  
}


#Examine the distribution of the ROS layer
summary(complete_dist_dir)
hist(values(complete_dist_dir), breaks = 100, main = "Rate of Spread Distribution", xlab = "ROS (m/hour)")

ros_values <- values(complete_dist_dir)  # Extract raster values
mean_ros <- mean(ros_values, na.rm = TRUE)
sd_ros <- sd(ros_values, na.rm = TRUE)

# Print the statistics
print(paste("Mean ROS:", mean_ros))
print(paste("Standard Deviation of ROS:", sd_ros))

threshold_spot_fire <- mean_ros + 2 * sd_ros
print(paste("Spot Fire Threshold:", threshold_spot_fire))

# Create a raster that flags spot fires
spot_fire_raster <- complete_dist_dir > threshold_spot_fire

# Set up the color palettes
ros_colors <- terrain.colors(100)  # Color palette for the ROS layer
spotfire_colors <- c(NA, "red")

# Plot the ROS layer as the base
plot(complete_dist_dir, col = ros_colors, main = "ROS and Spot Fires Overlay", legend = TRUE)

# Overlay the spot fire raster with transparency
plot(spot_fire_raster, col = spotfire_colors, add = TRUE, legend = FALSE)




# Set ROS values above the threshold to NA
ros_raster_cleaned <- complete_dist_dir  # Create a copy to keep the original intact
ros_raster_cleaned[complete_dist_dir > 9893.123] <- NA  # Remove values above the threshold

# Plot the cleaned ROS raster
plot(ros_raster_cleaned, main = "ROS Raster with Spot Fires Removed")


# Plot the cleaned ROS raster as the base
plot(ros_raster_cleaned, col = ros_colors, main = "ROS Raster with Extreme Spot Fire Behavior")

# Overlay the spot fire raster (in red)
plot(spot_fire_raster, col = c(NA, "red"), add = TRUE, legend = FALSE)



