####

# TAOs at distances from teh house

#########

library(lidR)
library(data.table)
library(fs)          # for file listing
library(stringr)     # for name parsing
library(future)      # for parallel processing
library(future.apply)
library(sf)
library(dplyr)
library(tidyr)
library(terra)


laz_files <- dir_ls("G:\\CreekFire\\Datasets\\LAZfiles\\PropertyClip", regexp = "\\.laz$")
csv = read.csv("G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyFuelMetrics.csv")

# csv$zone0sf = 0
# csv$zone0lf = 0
# csv$zone0cc = 0
# csv$zone0ntao = 0
# 
# csv$zone1sf = 0
# csv$zone1lf = 0
# csv$zone1cc = 0
# csv$zone1ntao = 0
# 
# csv$zone2sf = 0
# csv$zone2lf = 0
# csv$zone2cc = 0
# csv$zone2ntao = 0

for (i in c(1:length(laz_files))) {
  
  file = laz_files[i]
  laz = readLAS(file)
  plot = str_extract(laz_files[i], "(?<=/)[0-9]+(?=_)")
  
  if (!(plot %in% csv$ID)) {
    next  # Skip this iteration
  }
  
  laz = normalize_height(laz, tin())
  #plot(laz, color = "Classification")
  summary(laz$Classification)
  
  # Now create the polygon of the house from the LAZ Classification
  class_poly = rast(grid_metrics(laz, max(Classification), 0.5))
  class_poly <- terra::ifel(class_poly == 6, class_poly, NA)
  class_poly <- as.polygons(class_poly)
  #plot(class_poly)
  
  # Now we want the center coordinate in case ther is not building
  center_x <- (laz@header$`Min X` + laz@header$`Max X`) / 2
  center_y <- (laz@header$`Min Y` + laz@header$`Max Y`) / 2
  coords <- matrix(c(center_x, center_y), ncol = 2)
  center_pt <- terra::vect(coords, crs = crs(class_poly))
  #plot(center_pt)
  
  #################################################################################
  # Next create the buffers around that which will detect the trees
  
  if (length(class_poly) == 0) {
    buff_3m <- terra::buffer(center_pt, width = 3)
    #plot(buff_3m)
    
    buff_10m <- terra::erase(buffer(center_pt, width = 10), buff_3m)
    #plot(buff_10m)
    
    buff_30m <- terra::erase(buffer(center_pt, width = 30), buff_3m)
    buff_30m <- terra::erase(buff_30m, buff_10m)
    #plot(buff_30m)

  } else {
    
  class_poly <- makeValid(class_poly)  
  class_poly <- simplifyGeom(class_poly, tolerance = 0.1)
  
  buff_3m = terra::erase(buffer(class_poly, width= 3, quadsegs = 1), class_poly)
  #plot(buff_3m)
  
  buff_10m = terra::erase(buffer(class_poly, width= 10, quadsegs = 1), class_poly)
  buff_10m = terra::erase(buff_10m, buff_3m)
  #plot(buff_10m)

  buff_30m <- terra::erase(buffer(center_pt, width = 30), class_poly)
  buff_30m <- terra::erase(buff_30m, buff_3m)
  buff_30m <- terra::erase(buff_30m, buff_10m)
  #plot(buff_30m)
  
  }
  
  #################################################################################  
  # clip the laz file using the buffers
  laz_3m = clip_roi(laz, sf::st_as_sf(buff_3m))
  laz_10m = clip_roi(laz, sf::st_as_sf(buff_10m))
  laz_30m = clip_roi(laz, sf::st_as_sf(buff_30m))
  
  # plot(laz_3m)
  # plot(laz_10m)
  # plot(laz_30m)
  

  #################################################################################
  #################################################################################
  # NOW WE CALCULATE FUELS 
  #################################################################################
  #################################################################################
  
  # defien the function to calculate the new metrics
  calculate_fuels <- function(las) {
    las = classify_noise(las, sor(10,4))
    las = filter_poi(las, Classification < 18L)
    #plot(las)
    
    total <- npoints(las)
    if (total == 0) return(data.frame(surface = NA, ladder = NA, canopy = NA, TAOs_2m = NA))
    
    sfc  <- npoints(filter_poi(las, Z >= 0.1 & Z < 2))
    ldr  <- npoints(filter_poi(las, Z >= 2 & Z < 4))
    cpy  <- npoints(filter_poi(las, Z >= 4))
    
    
    chm <- rasterize_canopy(las = las, res = 1, algorithm = p2r())
    # Smooth CHM with focal filter (mean in 3x3 window)
    smooth <- focal(chm, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE)
    # Locate tree tops
    ttops <- locate_trees(smooth, lmf(ws = 7))
    ttops = ttops[ttops$Z > 2,]
    # plot(smooth)
    # plot(ttops, add = TRUE)
    # 
    # ##################################################################################
    # #Now let's segment the trees with the silva2016() segmentation algorithm

    # algo <- silva2016(smooth, ttops)
    # trees <- segment_trees(las, algo) # segment point cloud
    # plot(trees, color = "treeID")

    ########################### ADD TO DF ############################################
    data.frame(
      surface = sfc / total * 100,
      ladder = ldr / total * 100,
      canopy = cpy / total * 100,
      TAOs_2m = length(ttops$treeID)
    )
  }
  
  zone0metrics = calculate_fuels(laz_3m)
  csv[csv$ID == plot,]$zone0sf = zone0metrics$surface
  csv[csv$ID == plot,]$zone0lf = zone0metrics$ladder
  csv[csv$ID == plot,]$zone0cc = zone0metrics$canopy
  csv[csv$ID == plot,]$zone0ntao = zone0metrics$TAOs_2m
  
  zone1metrics = calculate_fuels(laz_10m)
  csv[csv$ID == plot,]$zone1sf = zone1metrics$surface
  csv[csv$ID == plot,]$zone1lf = zone1metrics$ladder
  csv[csv$ID == plot,]$zone1cc = zone1metrics$canopy
  csv[csv$ID == plot,]$zone1ntao = zone1metrics$TAOs_2m
  
  zone2metrics = calculate_fuels(laz_30m)
  csv[csv$ID == plot,]$zone2sf = zone2metrics$surface
  csv[csv$ID == plot,]$zone2lf = zone2metrics$ladder
  csv[csv$ID == plot,]$zone2cc = zone2metrics$canopy
  csv[csv$ID == plot,]$zone2ntao = zone2metrics$TAOs_2m
  
  write.csv(csv, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyFuelMetrics.csv")
  
}











































