
library(terra)
# Cleaning the wind shapefile data and clipping it to the hourly fire spread

input_folder = "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\"

fireRaster = rast(paste0(input_folder, "GOFER\\GOFER_Hourly_375.tif"))


files = list.files(paste0(input_folder, "WindNinja\\Outputs"), pattern = ".shp", full.name = TRUE)

gofer_hourly = vect(paste0(input_folder, "GOFER\\GOFERW_CreekFire.shp"))
gh.csv = as.data.frame(gofer_hourly)

# plot(gofer_hourly) DO NOT PLOT THE HOURLY it takes ages

temp.shp = 0

gofer_hourly = terra::project(gofer_hourly, vect(files[1]))


for (i in c(14:length(files))) {
  filename = files[i]
  filename = sub(".*/", "", filename)
  file = vect(files[i])
  
  csv = as.data.frame(file)
  
  month = substr(filename, 21,22)
  day = substr(filename, 24,25)
  year = substr(filename, 27,30)
  time = substr(filename, 32,35)
  
  hour = substr(time, 1,2)
  
  tLocal.wind = paste0(year, "-", month, "-", day, " ", hour, ":00:00")
  print(tLocal.wind)
  
  gofer.clip = dplyr::filter(gh.csv, tLocal == tLocal.wind)
  
  gofer.clip = terra::subset(gofer_hourly, gofer_hourly$tLocal == tLocal.wind)
  
  if (length(gofer.clip$tLocal) >= 1) {
    
    #plot(gofer.clip)
    
    wind.clip = crop(file, gofer.clip)
    
    #plot(wind.clip)
    
    if (length(temp.shp) <= 1) {
      temp.shp = wind.clip
      plot(temp.shp)
    } else {
      wind.clip = erase(wind.clip, temp.shp)
      #plot(wind.clip)
      
      if (length(wind.clip$speed) == 0L) {
        print("No Geometries Found")
      } else {
        temp.shp = union(temp.shp, wind.clip)
        #temp.shp = vect(temp.shp)
        plot(temp.shp)
      }
      
    }
  
  }

  #writeVector(temp.shp, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\WindNinja\\windNinjapointSHP.shp", overwrite = TRUE)
}

df = as.data.frame(temp.shp)

# Convert to Rasters

r = rast(temp.shp, ncols = 107, nrows = 168) # This is set to the lowest resolution of the points, 
                                            # you will have to change this because it is based off 
                                            # a subset of the entire fire. 
                                            # Eventually will be based off the fireRaster


wind.speed = rasterize(temp.shp, r, field="speed", fun=mean)
wind.speed = resample(wind.speed, fireRaster)
plot(wind.speed)

wind.dir = rasterize(temp.shp, r, field="dir", fun=mean)
wind.dir = resample(wind.dir, fireRaster)
plot(wind.dir)



writeRaster(wind.speed, paste0(input_folder, "WindNinja\\windNinja_speed.tif"), overwrite = TRUE)
writeRaster(wind.dir, paste0(input_folder, "WindNinja\\windNinja_dir.tif"), overwrite = TRUE)





























