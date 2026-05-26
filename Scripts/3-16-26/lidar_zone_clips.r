
##############################################################################

# LIDAR FIGURE

#############################################################################

library(lidR)
library(raster)
library(sf)
library(terra)

laz = readLAS("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\Clipped_30m\\24_40mRad.laz")
plot(laz)

norm = normalize_height(laz, tin())
plot(norm)

buildings = filter_poi(norm, Classification == 6)

plot(buildings)


build_rast = grid_metrics(buildings, ~length(Z), res = 1)
has_building = nrow(buildings@data) > 0
maxZ = ifelse(has_building, max(buildings$Z), NA)


build_rast[!is.na(build_rast)] = 1
build_rast[build_rast > 0] = 1
build_poly = as.polygons(rast(build_rast))
build_sf = sf::st_as_sf(build_poly)

buff = buffer(build_poly, 1)

buff = sf::st_as_sf(buff)
pointsInBuff = merge_spatial(norm, buff, "buff")

nobuild = filter_poi(pointsInBuff, Classification != 6 & !(buff == 1 & Z < maxZ + 2))
buildings = filter_poi(pointsInBuff, Classification == 6 & (buff == 1 & Z < maxZ + 2))

plot(nobuild)
plot(buildings)

writeLAS(buildings, "G:\\CreekFireWUI\\Visualizations\\building_points.laz")

#################################################

# Define zones in meters (convert from feet)
zones = list(
  zone0 = sf::st_buffer(buff, 2),      # for ft add 0.3048 * 5 (10,30, etc)
  zone1 = sf::st_buffer(buff, 10),     
  zone2 = sf::st_buffer(buff, 30)      
)

# Get non-overlapping zone rings
zone0_ring = sf::st_difference(zones$zone0, buff)
zone1_ring = sf::st_difference(zones$zone1, zones$zone0)
zone2_ring = sf::st_difference(zones$zone2, zones$zone1)

plot(zone0_ring)
plot(zone1_ring)
plot(zone2_ring)

zone_rings = list(zone0_ring, zone1_ring, zone2_ring)
zone_names = c("zone0", "zone1", "zone2")

# Remove buildings for fuel metrics
veg_only = nobuild

zone0_points = clip_roi(veg_only, zone0_ring)
zone1_points = clip_roi(veg_only, zone1_ring)
zone2_points = clip_roi(veg_only, zone2_ring)
plot(zone0_points)
plot(zone2_points)

writeLAS(zone0_points, "G:\\CreekFireWUI\\Visualizations\\zone0_points.laz")
writeLAS(zone1_points, "G:\\CreekFireWUI\\Visualizations\\zone1_points.laz")
writeLAS(zone2_points, "G:\\CreekFireWUI\\Visualizations\\zone2_points.laz")

###########################################################################

zone0_strat1to2 = filter_poi(zone0_points, Z >= 1 & Z < 2)
plot(zone0_strat1to2)
zone0_strat2to4 = filter_poi(zone0_points, Z >= 2 & Z < 4)
zone0_strat4to8 = filter_poi(zone0_points, Z >= 4 & Z < 8)
zone0_strat8to16 = filter_poi(zone0_points, Z >= 8 & Z < 16)
zone0_strat16to100 = filter_poi(zone0_points, Z >= 16 & Z < 100)
plot(zone0_strat16to100)

writeLAS(zone0_strat1to2, "G:\\CreekFireWUI\\Visualizations\\zone0_strat1to2.laz")
writeLAS(zone0_strat2to4, "G:\\CreekFireWUI\\Visualizations\\zone0_strat2to4.laz")
writeLAS(zone0_strat4to8, "G:\\CreekFireWUI\\Visualizations\\zone0_strat4to8.laz")
writeLAS(zone0_strat8to16, "G:\\CreekFireWUI\\Visualizations\\zone0_strat8to16.laz")
writeLAS(zone0_strat16to100, "G:\\CreekFireWUI\\Visualizations\\zone0_strat16to100.laz")





zone1_strat1to2 = filter_poi(zone1_points, Z >= 1 & Z < 2)
plot(zone1_strat1to2)
zone1_strat2to4 = filter_poi(zone1_points, Z >= 2 & Z < 4)
zone1_strat4to8 = filter_poi(zone1_points, Z >= 4 & Z < 8)
zone1_strat8to16 = filter_poi(zone1_points, Z >= 8 & Z < 16)
zone1_strat16to100 = filter_poi(zone1_points, Z >= 16 & Z < 100)
plot(zone1_strat16to100)

writeLAS(zone1_strat1to2, "G:\\CreekFireWUI\\Visualizations\\zone1_strat1to2.laz")
writeLAS(zone1_strat2to4, "G:\\CreekFireWUI\\Visualizations\\zone1_strat2to4.laz")
writeLAS(zone1_strat4to8, "G:\\CreekFireWUI\\Visualizations\\zone1_strat4to8.laz")
writeLAS(zone1_strat8to16, "G:\\CreekFireWUI\\Visualizations\\zone1_strat8to16.laz")
writeLAS(zone1_strat16to100, "G:\\CreekFireWUI\\Visualizations\\zone1_strat16to100.laz")







zone2_strat1to2 = filter_poi(zone2_points, Z >= 1 & Z < 2)
plot(zone2_strat1to2)
zone2_strat2to4 = filter_poi(zone2_points, Z >= 2 & Z < 4)
zone2_strat4to8 = filter_poi(zone2_points, Z >= 4 & Z < 8)
zone2_strat8to16 = filter_poi(zone2_points, Z >= 8 & Z < 16)
zone2_strat16to100 = filter_poi(zone2_points, Z >= 16 & Z < 100)
plot(zone2_strat16to100)

writeLAS(zone2_strat1to2, "G:\\CreekFireWUI\\Visualizations\\zone2_strat1to2.laz")
writeLAS(zone2_strat2to4, "G:\\CreekFireWUI\\Visualizations\\zone2_strat2to4.laz")
writeLAS(zone2_strat4to8, "G:\\CreekFireWUI\\Visualizations\\zone2_strat4to8.laz")
writeLAS(zone2_strat8to16, "G:\\CreekFireWUI\\Visualizations\\zone2_strat8to16.laz")
writeLAS(zone2_strat16to100, "G:\\CreekFireWUI\\Visualizations\\zone2_strat16to100.laz")











