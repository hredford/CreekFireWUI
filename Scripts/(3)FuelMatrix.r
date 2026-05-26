
#########################################################################
#
#                  Clip Buildings
#
#########################################################################


library(lidR)
library(terra)

laz_path = readLAScatalog("F:\\ssarr_raw")

dis = vect("G:\\GDrive_Backup_NOYOSE_08042025/CreekFire\\RUNS\\April25_CURRENT\\Datasets\\FilteredHouses\\FilteredHouses_PlotID.shp")
#dis = dis[c(1:10),]
#laz_path = laz_path[27]
#laz_path=laz_path[1:100]

output.path = "G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\NoBuild_0.25mBuff"

results_list = list()

fuel_strata = c("1-2",
                "2-4",
                "4-8",
                "8-16",
                "16-100",
                "maxZ+")


clip_radius = 40




output_clips = "G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\Clipped_30m"
dir.create(output_clips, showWarnings = FALSE)

# Create progress bar
pb = txtProgressBar(min = 0, max = nrow(dis), style = 3)

# Clip all points and save to individual files
for (i in 1:nrow(dis)) {
  point = dis[i]
  plotid = point$plot_id
  center_x = point$POINT_X
  center_y = point$POINT_Y
  
  output_file = file.path(output_clips, paste0(plotid, "_40mRad.laz"))
  
  # Skip if already clipped
  if (file.exists(output_file)) {
    setTxtProgressBar(pb, i)
    next
  }
  
  tryCatch({
    laz = clip_circle(laz_path, center_x, center_y, radius = clip_radius)
    
    if (!is.null(laz) && nrow(laz@data) > 0) {
      writeLAS(laz, output_file)
    }
  }, error = function(e) {
    cat("\nError clipping", plotid, ":", e$message, "\n")
  })
  
  setTxtProgressBar(pb, i)
}

close(pb)

















laz_path = list.files("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\Clipped_30m", full.names = TRUE)
dis = vect("G:\\GDrive_Backup_NOYOSE_08042025/CreekFire\\RUNS\\April25_CURRENT\\Datasets\\FilteredHouses\\FilteredHouses_PlotID.shp")
output.path = "G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\NOBUILD_0.25_3-25-26"

results_list = list()

fuel_strata = c("1-2",
                "2-8",
                "8-16",
                "16-100",
                "maxZ+")

process_laz_file <- function(laz_path) {
  
  tryCatch({
    
    laz = readLAS(laz_path)
    
    # Get center coordinates
    center_x = mean(c(laz@header@PHB$`Min X`, laz@header@PHB$`Max X`))
    center_y = mean(c(laz@header@PHB$`Min Y`, laz@header@PHB$`Max Y`))
    
    norm = normalize_height(laz, tin())
    
    # CHECK: If normalization failed
    if (is.null(norm)) {
      return(data.frame(plot = as.numeric(sub(".*/(\\d+)_30mRad\\.laz", "\\1", laz_path)),
                        center_x = center_x, center_y = center_y,
                        building_present = "no", max_height = NA,
                        error = "Normalization returned NULL"))
    }
    
    norm = filter_poi(norm, Z >= 0)
    
    # CHECK: If no points after normalization
    if (is.null(norm) || nrow(norm@data) == 0) {
      return(data.frame(plot = as.numeric(sub(".*/(\\d+)_30mRad\\.laz", "\\1", laz_path)),
                        center_x = center_x, center_y = center_y,
                        building_present = "no", max_height = NA,
                        error = "No points after normalization"))
    }
    
    buildings = filter_poi(norm, Classification == 6)
    has_building = nrow(buildings@data) > 0
    maxZ = ifelse(has_building, max(buildings$Z), NA)
    
    plot_num = as.numeric(sub(".*/(\\d+)_40mRad\\.laz", "\\1", laz_path))
    
    # Initialize metrics
    metrics = list(
      plot = plot_num,
      center_x = center_x,
      center_y = center_y,
      building_present = ifelse(has_building, "yes", "no"),
      max_height = maxZ
    )
    
    if (has_building) {
      
      # Create building polygon for buffering
      build_rast = grid_metrics(buildings, ~length(Z), res = 1)
      
      # CHECK: If grid_metrics returns empty
      if (is.null(build_rast) || all(is.na(values(build_rast)))) {
        metrics$VegOverHome = NA
        for (z in c("zone0", "zone1", "zone2")) {
          for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
            metrics[[paste0(z, "_", f)]] = NA
          }
        }
        return(as.data.frame(metrics))
      }
      
      build_rast[!is.na(build_rast)] = 1
      build_rast[build_rast > 0] = 1
      build_poly = as.polygons(rast(build_rast))
      build_sf = sf::st_as_sf(build_poly)
      
      buff = buffer(build_poly, 0.25)
      
      buff = sf::st_as_sf(buff)
      pointsInBuff = merge_spatial(norm, buff, "buff")
      
      # CHECK: If merge_spatial failed
      if (is.null(pointsInBuff)) {
        metrics$VegOverHome = NA
        for (z in c("zone0", "zone1", "zone2")) {
          for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
            metrics[[paste0(z, "_", f)]] = NA
          }
        }
        return(as.data.frame(metrics))
      }
      
      nobuild = filter_poi(pointsInBuff, Classification != 6 & !(buff == 1 & Z < maxZ + 2))
      buildings = filter_poi(pointsInBuff, Classification == 6 & (buff == 1 & Z < maxZ + 2))
      
      # CHECK: If no buildings after filtering
      if (is.null(buildings) || nrow(buildings@data) == 0) {
        metrics$VegOverHome = NA
        for (z in c("zone0", "zone1", "zone2")) {
          for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
            metrics[[paste0(z, "_", f)]] = NA
          }
        }
        return(as.data.frame(metrics))
      }
      
      # Create building polygon for buffering (second pass with filtered buildings)
      build_rast = grid_metrics(buildings, ~length(Z), res = 1)
      
      # CHECK: If grid_metrics returns empty on second pass
      if (is.null(build_rast) || all(is.na(values(build_rast)))) {
        metrics$VegOverHome = NA
        for (z in c("zone0", "zone1", "zone2")) {
          for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
            metrics[[paste0(z, "_", f)]] = NA
          }
        }
        return(as.data.frame(metrics))
      }
      
      build_rast[!is.na(build_rast)] = 1
      build_rast[build_rast > 0] = 1
      build_poly = as.polygons(rast(build_rast))
      build_sf = sf::st_as_sf(build_poly)
      
      # Separate individual building polygons
      build_poly_sep = disagg(build_poly)
      build_sf = sf::st_as_sf(build_poly_sep)
      
      # Get the center point of the entire plot
      plot_center = sf::st_point(c(center_x, center_y))
      plot_center_sf = sf::st_sfc(plot_center, crs = sf::st_crs(build_sf))
      
      # Buffer the center point by 5 meters
      center_buffer = sf::st_buffer(plot_center_sf, 5)
      
      # Find which building polygons intersect with the 5m buffer
      intersects = sf::st_intersects(center_buffer, build_sf, sparse = FALSE)
      center_building_idx = which(intersects[1,])
      
      # Check if any buildings within 5m of center
      if (length(center_building_idx) == 0) {
        metrics$VegOverHome = NA
        for (z in c("zone0", "zone1", "zone2")) {
          for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
            metrics[[paste0(z, "_", f)]] = NA
          }
        }
        return(as.data.frame(metrics))
      }
      
      # If multiple buildings, use the closest one to center
      if (length(center_building_idx) > 1) {
        distances = sf::st_distance(plot_center_sf, build_sf[center_building_idx, ])
        closest_idx = which.min(distances)
        center_building_idx = center_building_idx[closest_idx]
      }
      
      # Use only the center building for zones
      center_build_sf = build_sf[center_building_idx, ]
      
      # Define zones in meters (convert from feet)
      zones = list(
        zone0 = sf::st_buffer(center_build_sf, 2),      # for ft add 0.3048 * 5 (10,30, etc)
        zone1 = sf::st_buffer(center_build_sf, 10),     
        zone2 = sf::st_buffer(center_build_sf, 30)      
      )
      
      # Get non-overlapping zone rings
      zone0_ring = sf::st_difference(zones$zone0, center_build_sf)
      zone1_ring = sf::st_difference(zones$zone1, zones$zone0)
      zone2_ring = sf::st_difference(zones$zone2, zones$zone1)
      
      zone_rings = list(zone0_ring, zone1_ring, zone2_ring)
      zone_names = c("zone0", "zone1", "zone2")
      
      # Remove buildings for fuel metrics
      veg_only = nobuild
      
      # CHECK: If no vegetation points
      if (is.null(veg_only) || nrow(veg_only@data) == 0) {
        for (z in c("zone0", "zone1", "zone2")) {
          for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
            metrics[[paste0(z, "_", f)]] = 0
          }
        }
        metrics$VegOverHome = 0
        return(as.data.frame(metrics))
      }
      
      # Calculate metrics for each zone
      for (z in 1:3) {
        zone_pts = clip_roi(veg_only, zone_rings[[z]])
        
        # CHECK: If clip_roi returned NULL
        if (is.null(zone_pts)) {
          for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
            metric_name = paste0(zone_names[z], "_", f)
            metrics[[metric_name]] = 0
          }
          next
        }
        
        if (nrow(zone_pts@data) > 0) {
          
          # Define the height ranges for each stratum
          strata_ranges = list(
            list(lower = 1, upper = 2, name = "1to2"),
            list(lower = 2, upper = 4, name = "2to8"),   # <-- upper is 4, not 8
            list(lower = 8, upper = 16, name = "8to16"),
            list(lower = 16, upper = 100, name = "16to100"),
            list(lower = maxZ, upper = Inf, name = "maxzplus")
          )
          
          # Calculate percent cover for each fuel stratum
          for (stratum in strata_ranges) {
            lower = stratum$lower
            upper = stratum$upper
            
            if (upper == Inf) {
              stratum_pts = filter_poi(zone_pts, Z >= lower)
            } else {
              stratum_pts = filter_poi(zone_pts, Z >= lower & Z < upper)
            }
            
            # Points at or below the upper bound of this stratum
            if (upper == Inf) {
              pts_below_and_in = zone_pts  # All points for the highest stratum
            } else {
              pts_below_and_in = filter_poi(zone_pts, Z < upper)
            }
            
            # CHECK: If filter_poi returned NULL
            if (is.null(stratum_pts) || is.null(pts_below_and_in)) {
              metric_name = paste0(zone_names[z], "_", stratum$name)
              metrics[[metric_name]] = 0
              next
            }
            
            # Total points at or below this stratum
            total_points = nrow(pts_below_and_in@data)
            
            # Points in this stratum
            stratum_points = nrow(stratum_pts@data)
            
            # Percent of points in this height stratum
            pct_cover = if(total_points > 0) (stratum_points / total_points) * 100 else 0
            
            metric_name = paste0(zone_names[z], "_", stratum$name)
            metrics[[metric_name]] = pct_cover
          }
          
        } else {
          # No vegetation in zone - set all metrics to 0
          for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
            metric_name = paste0(zone_names[z], "_", f)
            metrics[[metric_name]] = 0
          }
        }
      }
      
      # Calculate vegetation overhang on building roof
      roof_veg = clip_roi(veg_only, center_build_sf)
      
      # CHECK: If clip_roi returned NULL
      if (is.null(roof_veg)) {
        metrics$VegOverHome = 0
      } else {
        # CHECK: If no roof veg points
        if (nrow(roof_veg@data) > 0) {
          roof_veg = filter_poi(roof_veg, Z >= maxZ - 0.5)
        }
        
        roof_rast = clip_roi(buildings, center_build_sf)
        
        if (!is.null(roof_veg) && !is.null(roof_rast) && 
            nrow(roof_veg@data) > 0 && nrow(roof_rast@data) > 0) {
          roof_rast_dens = rasterize_density(roof_rast, res = 1, pkg = "terra")
          overhang_rast = rasterize_density(roof_veg, res = 1, pkg = "terra")
          
          roof_cells = length(values(roof_rast_dens$density)) + length(values(overhang_rast$density))
          overhang_cells = length(values(overhang_rast$density))
          metrics$VegOverHome = (overhang_cells / roof_cells) * 100
        } else {
          metrics$VegOverHome = 0
        }
      }
      
    } else {
      # No building - set all metrics to NA
      for (z in c("zone0", "zone1", "zone2")) {
        for (f in c("1to2", "2to8", "8to16", "16to100", "maxzplus")) {
          metrics[[paste0(z, "_", f)]] = NA
        }
      }
      metrics$VegOverHome = NA
    }
    
    return(as.data.frame(metrics))
    
  }, error = function(e) {
    # Catch any unexpected errors and return info
    return(data.frame(
      plot = tryCatch(as.numeric(sub(".*/(\\d+)_30mRad\\.laz", "\\1", laz_path)), error = function(e2) NA),
      center_x = NA,
      center_y = NA,
      building_present = NA,
      max_height = NA,
      error = paste("Error:", e$message)
    ))
  })
}


# test_result = process_laz_file(laz_path[22])
# results_df_test = do.call(rbind, test_result)

# Run with parallel processing
library(parallel)
cl = makeCluster(9)
clusterEvalQ(cl, library(lidR))
clusterEvalQ(cl, library(terra))

# Export all necessary objects and ensure packages are loaded
clusterExport(cl, c("process_laz_file"))
clusterEvalQ(cl, library(sf))  

# Run the parallel processing 
results_list = parLapply(cl, laz_path, process_laz_file)
#results_list = results_list[2:length(results_list)]

# After combining results
results_df <- do.call(rbind, results_list)
stopCluster(cl)

# Join DAMAGE from dis
dis_df <- as.data.frame(dis)[, c("plot_id", "DAMAGE")]
results_df <- merge(results_df, dis_df, by.x = "plot", by.y = "plot_id", all.x = TRUE)
results_df$damage_binary <- ifelse(is.na(results_df$DAMAGE), NA, 
                                   ifelse(results_df$DAMAGE == "No Damage", 0, 1))

write.csv(results_df, "G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\NOBUILD_0.25_3-25-26\\buildheight_zoneMeters_2to8.csv")
results_df_naomit <- na.omit(results_df)
write.csv(results_df_naomit, "G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\NOBUILD_0.25_3-25-26\\buildheight_zoneMeters_2to8_naomit.csv")





















