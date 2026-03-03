
# Plotting
library(ggplot2)
library(TreeLS)
library(rgl)
library(VoxR)

file.path <- "G:\\CreekFire\\Datasets\\LAZfiles\\NoBuild"
files <- list.files(file.path, pattern = ".laz", full.names = TRUE)
list1 <- c(1:length(files))

cover_summary <- data.frame()

for (i in list1) {
  
  file1 <- files[[i]]
  laz <- readLAS(file1)
  #plot(laz)
  
  name <- sub(".*/", "", file1)  
  name <- sub("_.*", "", name)
  
  laz = normalize_height(laz, tin())
  laz <- filter_poi(laz, Z >= 0L)

  df <- as.data.frame(laz$X)
  df$y <- laz$Y
  df$z <- laz$Z
  df$intensity <- laz$Intensity
  
  colnames(df) <- c("x", "y", "z", "Intensity")
  
  voxelize <- vox(df, res = 1)
  #plot_voxels(voxelize, 1, type = "w")
  
  ############## Initialize Ground Grid ###################
  
  ### Get the number of ground voxels ###
  df2 <- as.data.frame(laz@data)

  df2$Xbin <- floor(df2$X / 1)
  df2$Ybin <- floor(df2$Y / 1)
  df2$Zbin <- floor(df2$Z / 1)
  
  # Count number of points per column
  tab <- as.data.frame(table(df2$Xbin, df2$Ybin))
  names(tab) <- c("Xbin", "Ybin", "n_points")
  
  # Keep only non-zero columns
  tab <- tab[tab$n_points > 0, ]
  
  # Convert bins back to spatial coordinates (e.g., center of each voxel column)
  tab$X <- as.numeric(as.character(tab$Xbin)) * 1 + 1 / 2
  tab$Y <- as.numeric(as.character(tab$Ybin)) * 1 + 1 / 2
  
  # Final output: X/Y and n_points
  voxel_columns <- tab[, c("X", "Y", "n_points")]
  #head(voxel_columns)
  num_columns = length(voxel_columns$X)
  
  ground.poi <- voxel_columns
  ground.list <- c(1:num_columns)
  
  ground.poi$nvox <- c(1:num_columns)
  ground.poi$nextvox <- c(1:num_columns) # next vox is the distance to the next voxel in the vertical space
  ground.poi$firstgap <- c(1:num_columns) # first gap is where there is a break in the voxel continuity (the lower value of the gap)
  ground.poi$firstgapsize <- c(1:num_columns) # first gap size is how large the break in the voxel continuity is
  ground.poi$canopybase <- c(1:num_columns) # upper boundary of first gap
  ground.poi$nbreaks <- c(1:num_columns) # number of gaps in the vertical column
  ground.poi$maxz <- c(1:num_columns) # the height of the top voxel 
  ground.poi$meanz <- c(1:num_columns) # the mean height of the voxels
  ground.poi$stdz <- c(1:num_columns) # the standard deviation height of the voxels
  
  ############## Initialize Strata Grid ###################
  
  fun1 <- ~list(q95 = quantile(Z, probs = 0.95))
  maxh = cloud_metrics(laz, fun1)
  maxh = ceiling(maxh)
  
  
  for (h in ground.list) {
    
    #print(h)
    
    x <- ground.poi[h,]$X
    y <- ground.poi[h,]$Y
    
    xleft <- x 
    xright <- x + 0.5
    ytop <- y + 0.5
    ybottom <- y 
    
    tf.df <- voxelize
    
    tf.df$condition <- ifelse((between(voxelize$x, xleft, xright)),
                              "True", "False") 
    tf.df$condition2 <- ifelse((between(voxelize$y, ybottom, ytop)),
                               "True", "False") 
    
    within.col <- tf.df[tf.df$condition == "True" & tf.df$condition2 == "True",]
    #plot_voxels(within.col, 1, type = "w")
    
    # write.csv(within.col, "G:\\CreekFire\\Datasets\\VoxelTables\\testcol_Columns.txt")
    # write.csv(voxelize, "G:\\CreekFire\\Datasets\\VoxelTables\\testPlot_Columns.txt")

    within.col.list <- c(1:length(within.col$x))
    
    ground.poi$maxz[h] <- max(within.col$z) # the height of the top voxel 
    ground.poi$meanz[h] <- mean(within.col$z) # the mean height of the voxels
    
    
    if (max(within.col$z) > 1) {
      
      
      within.col.list <- within.col.list[-(length(within.col$x))]
      
      # number of voxels
      ground.poi$nvox[h] <- length(within.col$x)
      
      # next voxel
      zvals <- sort(within.col$z)
      ground.poi$nextvox[h] <- zvals[2] - zvals[1]
      
      # where the first gap begins 
      zvals <- zvals[-(length(within.col$x))]
      zvals1 <- sort(within.col$z)
      zvals1 <- zvals1[-1]
      gap <- zvals1 - zvals
      gap <- gap > 1
      zvals <- sort(within.col$z)
      which <- which(gap == TRUE)
      if (length(which) == 0) {
        ground.poi$firstgap[h] <- max(zvals)
        ground.poi$firstgapsize[h] <- 0
        ground.poi$nbreaks[h] <- 0
        ground.poi$stdz[h] <- 0 # the standard deviation height of the voxels
        ground.poi$canopybase[h] <- 0
        
      } else {
        whichzval <- which[1]
        ground.poi$firstgap[h] <- zvals[whichzval]
        
        # First Gap Size
        ground.poi$firstgapsize[h] <- zvals[whichzval +1] - zvals[whichzval]
        
        # Canopy Base Height
        ground.poi$canopybase[h] <- zvals[whichzval+1]
        
        # standard deviation
        ground.poi$stdz[h] <- sd(within.col$z) 
      }
      
      # number of breaks 
      ground.poi$nbreaks[h] <- length(which)
      
      
    } else {
      
      ground.poi$nvox[h] <- 1
      ground.poi$nextvox[h] <- 0
      ground.poi$firstgap[h] <- 0
      ground.poi$firstgapsize[h] <- 0
      ground.poi$firstgap[h] <- 0
      ground.poi$firstgapsize[h] <- 0
      ground.poi$nbreaks[h] <- 0
      ground.poi$stdz[h] <- 0 
      ground.poi$canopybase[h] <- 0
      
    }
    
    
    
    
  }
  
  #----------------------------------------------------------------------------#
  #               Height Strata Loop
  #----------------------------------------------------------------------------#
  
  for (h in 1:maxh) {

    minVal = h-1
    maxval = h-.25
    
    strata = voxelize
    strata$condition =  ifelse((between(voxelize$z, minVal, maxval)),
                                       "True", "False") 
    within.strat <- strata[strata$condition == "True",]
    #plot_voxels(within.strat, 1, type = "w")
    
    nvox = length(within.strat$x)
    percent_occupied = nvox/num_columns
    
    cover_summary <- rbind(cover_summary, data.frame(
      plot = name,
      height_bin = paste0(minVal, "-", h),
      stratum_min = minVal,
      stratum_max = h,
      percent_occupied = percent_occupied
    ))
  }
  
  write.csv(cover_summary, "G:\\CreekFire\\Datasets\\VoxelTables\\VoxelStrata\\StrataTable.csv")


  


  write.csv(ground.poi, sprintf("G:\\CreekFire\\Datasets\\VoxelTables\\VoxelColumns\\%s_Columns.csv", name))
  
}  
