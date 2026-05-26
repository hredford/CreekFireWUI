#######################################################################################

#                   Random CF WUI Figures

#######################################################################################

# This script plots various figures including:
#
#    - Creek fire behavior stages
#    - HIZs (from lidar)
#    - Vegetation type stratification
#    - Building Desnity stratification
#
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
#                             1. LOAD DATA     
#-------------------------------------------------------------------------------

library(mgcv)
library(dplyr)
library(lidR)
library(terra)
library(ggplot2)
library(ggspatial)

all_metrics = read.csv("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\LAZfiles\\NoBuild_0.25mBuff_2m\\buildheight_zoneMeters_naomit3.csv")

day = rast("E:\\CreekFire\\Datasets\\FireProgression\\FireSpread_JulianDay\\FireSpread_Interp_JulianDay.tif")
gofer = rast("G:\\CreekFireWUI\\Datasets\\GOFER\\GOFER_Hourly_375.tif")
Sys.setenv(SHAPE_RESTORE_SHX = "YES")
aoi = vect("G:\\GDrive_Backup_NOYOSE_08042025\\CreekFire\\Datasets\\AOI\\CreekFireAOI_1028.shp")

fire_sev = rast("G:\\GDrive_Backup_NOYOSE_08042025/CreekFire\\Datasets\\AOI\\2020_CREEK_II_CBI_classified.tif")

# GET HOUR FROM GOFER
points_vect      <- vect(all_metrics, geom = c("x", "y"), crs = crs(gofer))
vals             <- terra::extract(gofer, points_vect)
all_metrics$hour <- as.numeric(as.POSIXct(vals[,2]))

#_______________________________________________________________________________

library(ggplot2)
library(sf)
library(maptiles)
library(tidyterra)
library(terra)
library(ggspatial)

# ============================================================================
# Load AOI shapefile
# ============================================================================
aoi2 <- st_as_sf(aoi)  # update path

# Make sure AOI and points share the same CRS
# Assuming your data is in some projected CRS (UTM?), get it from the AOI or define it
project_crs <- st_crs(aoi2)

# Convert house points to sf for reprojection
houses_sf <- st_as_sf(all_metrics, coords = c("x", "y"), crs = project_crs)

# ============================================================================
# Download OSM basemap tiles - with buffer
# ============================================================================
aoi_3857 <- st_transform(aoi2, 3857)

# Buffer the AOI so tiles extend well beyond the boundary
aoi_buffered <- st_buffer(aoi_3857, dist = 10000)  # 10 km buffer

# Download tiles using the buffered extent
osm_tiles <- get_tiles(aoi_buffered, provider = "OpenStreetMap", zoom = 10, crop = TRUE)

# Reproject tiles to match your project CRS
osm_proj <- project(osm_tiles, crs(vect(aoi2)))

# ============================================================================
# Build the map - with rectangular crop
# ============================================================================
house_map <- ggplot() +
  geom_spatraster_rgb(data = osm_proj) +
  geom_sf(data = aoi2, fill = NA, color = "orange", linewidth = 1.2) +
  geom_point(data = all_metrics, 
             aes(x = x, y = y, color = factor(damage_binary)),
             shape = 16, size = 1) +
  scale_color_manual(
    values = c("0" = "#4393C3", "1" = "#D6604D"),
    labels = c("0" = "No Damage", "1" = "Damaged"),
    name = "Structure Status",
    guide = guide_legend(override.aes = list(size = 4))
  ) +
  coord_sf(
    xlim = c(278000, 330000),
    ylim = c(4094000, 4171000),
    expand = FALSE
  ) +
  theme_minimal() +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 20),
    legend.position = c(0.85, 0.2),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.key.size = unit(0.3, "cm"),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    panel.background = element_blank(),
    panel.grid = element_line(color = "gray80")
  ) +
  labs(title = "Creek Fire Structure Damage") +
  annotation_scale(
    location = "br",
    width_hint = 0.2,
    text_cex = 0.6
  )

house_map

ggsave("creek_fire_structure_damage.png", house_map, 
       width = 12, height = 14, dpi = 300)

#-------------------------------------------------------------------------------
#          2. Fire Day Map
#-------------------------------------------------------------------------------

# Define the same breaks for all maps
x_breaks <- seq(270000, 335000, by = 20000)
y_breaks <- seq(4000000, 4210000, by = 20000)

all_metrics <- all_metrics %>%
  mutate(damage_binary = ifelse(DAMAGE == "No Damage", 0, 1))


# GET FIRE DAY, JULIAN DAY, DATE
all_metrics$fire_day   <- terra::extract(day, vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340"))[,2]
all_metrics$julian_day <- all_metrics$fire_day
all_metrics$date       <- as.Date(all_metrics$fire_day - 1, origin = "2020-01-01")

# GET STAGE
all_metrics$stage <- case_when(
  all_metrics$fire_day %in% 249:251 ~ "1-Blowup",
  all_metrics$fire_day %in% 252:253 ~ "2-Rapid Expansion",
  all_metrics$fire_day %in% 254:359 ~ "3-Flanking/ Containment",
  TRUE ~ NA_character_
)

# Convert day raster to dataframe
day_df <- as.data.frame(day, xy = TRUE)
names(day_df)[3] <- "fire_day"  # Rename the value column

# Create stage categories based on fire day
day_df$stage <- case_when(
  day_df$fire_day %in% 249:251 ~ "1-Blowup",
  day_df$fire_day %in% 252:253 ~ "2-Rapid Expansion",
  day_df$fire_day %in% 254:359 ~ "3-Flanking/ Containment",
  TRUE ~ NA_character_
)

# --- Stage color palette ---
stage_colors <- c("1-Blowup" = "#E6C141",
                  "2-Rapid Expansion" = "#7CAEDB", 
                  "3-Flanking/Containment" = "#999999")

# Create the map
fire_day_map <- 
  ggplot() +
  geom_raster(data = day_df, aes(x = x, y = y, fill = stage)) +
  geom_point(data = all_metrics, aes(x = x, y = y, color = "Houses"),
             shape = 16, size = 0.2) +
  scale_fill_manual(
    values = c(
      "1-Blowup" = "#E6C141",
      "2-Rapid Expansion" = "#7CAEDB", 
      "3-Flanking/ Containment" = "#CCCCCC" 
    ),
    name = "Fire Stage"
  ) +
  scale_color_manual(
    values = c("Houses" = "black"),
    name = "Feature"
  ) +
  guides(
    fill = guide_legend(order = 1),
    color = guide_legend(order = 2)
  ) +
  coord_equal(xlim = c(275000, 330000), expand = FALSE) +
  theme_minimal() +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 20),
    legend.position = c(1.02, 0.3),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.key.size = unit(0.3, "cm"),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    panel.background = element_blank(),
    panel.grid = element_line(color = "gray80")
  ) +
  labs(title = "Creek Fire Stages") +
  annotation_scale(
    location = "br",
    width_hint = 0.2,
    text_cex = 0.6
  )

fire_day_map

#------------------------------------------------------------------------------
#                Building Desnity
#------------------------------------------------------------------------------

#===============================================================================
#          DISTANCE TO NEAREST BUILDING 
#===============================================================================


library(terra)
library(ggplot2)
library(ggspatial)

#-------------------------------------------------------------------------------
# Calculate building density using focal sum
#-------------------------------------------------------------------------------

# Create a spatial vector from all_metrics
homes_vect <- vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340")

# Count buildings per cell
building_count <- rasterize(homes_vect, day, fun = "length", background = 0)

# Apply focal window to sum buildings in neighborhood
# Window size: w=11 means 11x11 cells = 330m x 330m area
density_rast <- focal(building_count, w = 11, fun = sum, na.rm = TRUE)

# Mask to fire area
density_rast <- mask(density_rast, day)

# Convert to dataframe
dist_df <- as.data.frame(density_rast, xy = TRUE, na.rm = TRUE)
names(dist_df)[3] <- "building_density"

all_metrics$cellDens_330m = terra::extract(density_rast, vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340"))[,2]
table(all_metrics$cellDens_330m)
all_metrics$dens_cat = cut(all_metrics$cellDens_330m,
                           breaks = c(0, 1, 5, 15, Inf),
                           labels = c("1", "1-5", "5-15", "15+"),
                           include.lowest = TRUE,
                           right = FALSE)

# Check the distribution
table(all_metrics$dens_cat, useNA = "ifany")




library(terra)
library(dplyr)
library(ggplot2)

# Separate damaged and survived
damaged <- all_metrics %>% filter(damage_binary == 1)
survived <- all_metrics %>% filter(damage_binary == 0)

damaged_vect <- vect(damaged, geom = c("x", "y"), crs = "EPSG:6340")
survived_vect <- vect(survived, geom = c("x", "y"), crs = "EPSG:6340")

# For SURVIVED structures: distance to nearest damaged
dist_surv_to_dam <- distance(survived_vect, damaged_vect)
survived$dist_to_damaged <- apply(dist_surv_to_dam, 1, min, na.rm = TRUE)

# For DAMAGED structures: distance to nearest OTHER damaged (exclude self)
dist_dam_to_dam <- distance(damaged_vect, damaged_vect)
diag(dist_dam_to_dam) <- NA  # Exclude self
damaged$dist_to_damaged <- apply(dist_dam_to_dam, 1, min, na.rm = TRUE)

# Combine back
all_metrics <- bind_rows(survived, damaged)

# Check distribution
summary(all_metrics$dist_to_damaged)

# Categorize
all_metrics$dist_damaged_cat <- cut(all_metrics$dist_to_damaged,
                                    breaks = c(0, 18, 30, 100, Inf),
                                    labels = c("<18m", "18-30m", "30-100m", ">100m"))

# Check relationship
table(all_metrics$dist_damaged_cat, all_metrics$damage_binary)



damage_by_dist <- all_metrics %>%
  filter(!is.na(dist_damaged_cat)) %>%
  group_by(dist_damaged_cat, damage_binary) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(dist_damaged_cat) %>%
  mutate(prop = n / sum(n) * 100)

damage_by_dist$damage_binary <- factor(damage_by_dist$damage_binary, 
                                       levels = c(1, 0),
                                       labels = c("Damaged", "Survived"))

ggplot(damage_by_dist, aes(x = dist_damaged_cat, y = prop, fill = damage_binary)) +
  geom_col(position = "stack") +
  geom_text(aes(label = paste0(round(prop), "%")), 
            position = position_stack(vjust = 0.5), size = 5, color = "white") +
  scale_fill_manual(values = c("Damaged" = "black", "Survived" = "forestgreen")) +
  labs(title = "Structure Outcomes by Distance to Nearest Damaged Structure",
       x = "Distance to Nearest Damaged Structure (m)",
       y = "Percentage",
       fill = NULL) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5))

ggplot(damage_by_dist, aes(x = dist_damaged_cat, y = n, fill = damage_binary)) +
  geom_col(position = "stack") +
  geom_text(aes(label = n), 
            position = position_stack(vjust = 0.5), size = 5, color = "grey") +
  scale_fill_manual(values = c("Damaged" = "black", "Survived" = "forestgreen")) +
  labs(title = "Structure Outcomes by Distance to Nearest Damaged Structure",
       x = "Distance to Nearest Damaged Structure (m)",
       y = "Count",
       fill = NULL) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5))

# Distance to nearest neighbor (any structure)
all_vect <- vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340")
nn_dist <- distance(all_vect, all_vect)
diag(nn_dist) <- NA
all_metrics$dist_to_nearest <- apply(nn_dist, 1, min, na.rm = TRUE)






# Distance to nearest structure (any outcome)
all_vect <- vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340")
dist_all <- distance(all_vect, all_vect)
diag(dist_all) <- NA  # Exclude self
all_metrics$dist_to_nearest <- apply(dist_all, 1, min, na.rm = TRUE)

# Categorize
all_metrics$dist_nearest_cat <- cut(all_metrics$dist_to_nearest,
                                    breaks = c(0, 18, 30, 100, Inf),
                                    labels = c("<18m", "18-30m", "30-100m", ">100m"))

# Summarize
damage_by_nearest <- all_metrics %>%
  filter(!is.na(dist_nearest_cat)) %>%
  group_by(dist_nearest_cat, damage_binary) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(dist_nearest_cat) %>%
  mutate(prop = n / sum(n) * 100)

damage_by_nearest$damage_binary <- factor(damage_by_nearest$damage_binary, 
                                          levels = c(1, 0),
                                          labels = c("Damaged", "Survived"))

# Proportional stacked bar
ggplot(damage_by_nearest, aes(x = dist_nearest_cat, y = prop, fill = damage_binary)) +
  geom_col(position = "stack") +
  geom_text(aes(label = paste0(round(prop), "%")), 
            position = position_stack(vjust = 0.5), size = 5, color = "white") +
  scale_fill_manual(values = c("Damaged" = "black", "Survived" = "forestgreen")) +
  labs(title = "Structure Outcomes by Distance to Nearest Structure",
       x = "Distance to Nearest Structure (m)",
       y = "Percentage",
       fill = NULL) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5))

ggplot(damage_by_nearest, aes(x = dist_nearest_cat, y = n, fill = damage_binary)) +
  geom_col(position = "stack") +
  geom_text(aes(label = n), 
            position = position_stack(vjust = 0.5), size = 5, color = "white") +
  scale_fill_manual(values = c("Damaged" = "#E41A1C", "Survived" = "#377EB8")) +
  labs(title = "Structure Outcomes by Distance to Nearest Structure",
       x = "Distance to Nearest Structure (m)",
       y = "Count",
       fill = NULL) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5))





isolated <- all_metrics %>% filter(dist_to_nearest > 30)

nrow(isolated)
table(isolated$damage_binary)

isolated <- all_metrics %>% 
  filter(dist_to_damaged > 30)

nrow(isolated)
table(isolated$damage_binary)

#-------------------------------------------------------------------------------
# Create the map
#-------------------------------------------------------------------------------

# Convert raster to df for plotting
fire_bg <- as.data.frame(day, xy = TRUE, na.rm = TRUE)

all_metrics$outcome <- factor(all_metrics$damage_binary, 
                              levels = c(0, 1),
                              labels = c("Survived", "Damaged"))

outcome_map <- ggplot() +
  geom_raster(data = fire_bg, aes(x = x, y = y), fill = "grey80") +
  geom_point(data = all_metrics, aes(x = x, y = y, color = outcome), size = 1) +
  scale_color_manual(
    values = c("Survived" = "forestgreen",
               "Damaged" = "black"),
    name = "Structure Outcome"
  ) +
  coord_equal(xlim = c(275000, 330000), ylim = c(4095000, 4170000), expand = FALSE) +
  theme_minimal(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 20),
    legend.position = c(1.02, 0.2),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.key.size = unit(0.3, "cm"),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    panel.background = element_blank(),
    panel.grid = element_line(color = "gray80")
  ) +
  labs(title = "Structure Outcomes") +
  annotation_scale(location = "br", width_hint = 0.2, text_cex = 0.6)

outcome_map


################################################################
# Other Map
###############################################################

x_breaks <- seq(270000, 335000, by = 20000)
y_breaks <- seq(4000000, 4210000, by = 20000)

dist_df$dens_cat <- cut(dist_df$building_density,
                        breaks = c(-0.1, 0.9, 5, 15, Inf),
                        labels = c("0", "1-5", "5-15", "15+"))

dist_map <- 
  ggplot() +
  geom_raster(data = dist_df, aes(x = x, y = y, fill = dens_cat)) +
  scale_fill_manual(
    values = c("0" = "#BDBDBD",      # Grey for 0
               "1-5" = "#FFFFCC",
               "5-15" = "#FD8D3C",
               "15+" = "#E31A1C"),
    name = "Buildings within\n330m",
    na.value = "transparent"
  ) +
  scale_x_continuous(breaks = x_breaks) +
  scale_y_continuous(breaks = y_breaks) +
  coord_equal(xlim = c(275000, 330000), expand = FALSE) +
  theme_minimal(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 20),
    legend.position = c(1.02, 0.3),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.key.size = unit(0.3, "cm"),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    panel.background = element_blank(),
    panel.grid = element_line(color = "gray80")
  ) +
  labs(title = "Building Density") +
  annotation_scale(
    location = "br",
    width_hint = 0.2,
    text_cex = 0.6
  )

dist_map

library(gridExtra)

grid.arrange(outcome_map, dist_map, ncol = 2)

#_______________________________________________________________________________

#-------------------------------------------------------------------------------
#                       3. VEGETATION TYPE
#-------------------------------------------------------------------------------

vegtype = rast("G:\\CreekFireWUI\\Datasets\\FVEG\\fveg15_1.tif")
activeCat(vegtype) <- "WHR10NAME"

all_metrics$vegType = terra::extract(vegtype, vect(all_metrics, geom = c("x", "y"), crs = "EPSG:6340"))[,2]
table(all_metrics$vegType)

library(dplyr)

all_metrics <- all_metrics %>%
  mutate(vegType_merged = case_when(
    as.character(vegType) %in% c("Herbaceous", "Shrub") ~ "Herbaceous/Shrub",
    as.character(vegType) == "Conifer" ~ "Conifer",
    as.character(vegType) == "Hardwood" ~ "Hardwood",
    TRUE ~ NA_character_
  ))

table(all_metrics$vegType_merged, useNA = "ifany")

day = extend(day, vegtype)
# Resample day to match vegtype's resolution and extent
vegtype_resampled <- resample(vegtype, day, method = "near")

# Now mask
vegtype <- mask(vegtype_resampled, day)

# Trim the raster to remove NA borders
vegtype_trimmed <- trim(vegtype)


# Get the category table
cats_df <- cats(vegtype_trimmed)[[1]]

# Create a new column with simplified categories
cats_df$vegType_simple <- case_when(
  cats_df$WHR10NAME == "Conifer" ~ "Conifer",
  cats_df$WHR10NAME == "Hardwood" ~ "Hardwood",
  cats_df$WHR10NAME %in% c("Shrub", "Herbaceous") ~ "Shrub/Herbaceous",
  TRUE ~ "Other"
)

# Update the categories
levels(vegtype_trimmed) <- cats_df

# Set the new column as active
activeCat(vegtype_trimmed) <- "vegType_simple"

library(ggplot2)
library(terra)
library(ggspatial)



# Convert to dataframe
vegtype_df <- as.data.frame(vegtype_trimmed, xy = TRUE)


# VEG TYPE MAP - with houses
veg_type_map <- 
  ggplot() +
  geom_raster(data = vegtype_df, aes(x = x, y = y, fill = vegType_simple)) +
  geom_point(data = all_metrics, aes(x = x, y = y, color = "Houses"),
             shape = 16, size = 0.2) +
  scale_fill_manual(
    values = c(
      "Conifer" = "#2E7D32",
      "Hardwood" = "#8BC34A",
      "Shrub/Herbaceous" = "#FFC107",
      "Other" = "#BDBDBD"
    ),
    name = "2015 FVEG\nClassification",
    na.value = "transparent"
  ) +
  scale_color_manual(
    values = c("Houses" = "black"),
    name = "Feature"
  ) +
  guides(
    fill = guide_legend(order = 1),
    color = guide_legend(order = 2)
  ) +
  scale_x_continuous(breaks = x_breaks) +
  scale_y_continuous(breaks = y_breaks) +
  coord_equal(xlim = c(275000, 330000), expand = FALSE) +
  theme_minimal(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 20),
    legend.position = c(1.02, 0.4),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.key.size = unit(0.3, "cm"),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20),
    panel.background = element_blank(),
    panel.grid = element_line(color = "gray80")
  ) +
  labs(title = "Vegetation Types") +
  annotation_scale(
    location = "br",
    width_hint = 0.2,
    text_cex = 0.6
  )


veg_type_map


#-------------------------------------------------------------------------------
#                       4. Combine Figures
#-------------------------------------------------------------------------------

library(patchwork)

# FIRE DAY MAP - with explicit breaks
fire_day_map <- fire_day_map +
  scale_x_continuous(breaks = x_breaks) +
  scale_y_continuous(breaks = y_breaks)

# DIST MAP - with explicit breaks  
dist_map <- dist_map +
  scale_x_continuous(breaks = x_breaks) +
  scale_y_continuous(breaks = y_breaks)

# Combine
combined_map <- fire_day_map + veg_type_map + dist_map +
  plot_layout(ncol = 3, nrow = 1)

combined_map


#write.csv(all_metrics, "G:\\CreekFireWUI\\Scripts\\3-16-26\\ResponseMatrix\\responseMatrix.csv")
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#                          Morans I and Variogram and GAM
#-------------------------------------------------------------------------------


library(mgcv)


isolated <- all_metrics %>% 
  filter(dist_to_damaged > 30)

nrow(isolated)
table(isolated$damage_binary)

library(spdep)

# Create spatial points
coords <- as.matrix(isolated[, c("x", "y")])

# Create neighbor structure (distance-based)
# Use a distance threshold - maybe based on your variogram range (~3km)?
nb <- dnearneigh(coords, d1 = 0, d2 = 3000)  # neighbors within 3km

# Create spatial weights
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

# Moran's I on raw damage outcome
moran.test(isolated$damage_binary, lw, zero.policy = TRUE)

# Extract residuals fresh
resid_vec <- as.numeric(residuals(fuel_only_gam, type = "deviance"))

# Moran's I on residuals (after GAM)
moran.test(resid_vec, lw, zero.policy = TRUE)

# Moran's I on raw damage (before GAM) - this is the important one
moran.test(as.numeric(isolated$damage_binary), lw, zero.policy = TRUE)

resid_vec <- as.numeric(residuals(fuel_only_gam, type = "deviance"))
moran.test(resid_vec, lw, zero.policy = TRUE)
############################################################################
# MORANS I NON FILTERED
############################################################################







############################################################################
# GAM MODEL
############################################################################

# Build formula with just fuel variables and spatial smooth
fuel_vars <- c("zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
               "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
               "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
               "VegOverHome")

smooth_terms <- paste0("s(", fuel_vars, ", bs='ts')", collapse = " + ")
formula_str <- paste("damage_binary ~ ", smooth_terms, "+ s(x, y, bs='ds')")

fuel_only_gam <- gam(as.formula(formula_str),
                     data = isolated,
                     family = binomial(),
                     method = "REML",
                     select = TRUE)

summary(fuel_only_gam)

plot(fuel_only_gam)

library(gstat)
library(sp)

# Extract deviance or Pearson residuals
isolated$resid <- residuals(fuel_only_gam, type = "deviance")  
# or type = "pearson"

# Create spatial object
coords <- isolated[, c("x", "y")]
resid_sp <- SpatialPointsDataFrame(coords, data = data.frame(resid = isolated$resid))

# Compute empirical variogram
vario <- variogram(resid ~ 1, data = resid_sp)
plot(vario, main = "Variogram of GAM Residuals")

vario_short <- vario[vario$dist <= 8000, ]
vario_fit <- fit.variogram(vario_short, model = vgm("Sph"))
plot(vario_short, vario_fit, main = "Fitted Variogram")

# How many pairs at each distance?
plot(vario$np ~ vario$dist, xlab = "Distance", ylab = "Number of pairs")



# Extract EDF results
model_summary <- summary(fuel_only_gam)

edf_results <- data.frame(
  variable = fuel_vars,
  edf = model_summary$s.table[1:length(fuel_vars), "edf"],
  p_value = model_summary$s.table[1:length(fuel_vars), "p-value"]
)

# Add zone category
edf_results <- edf_results %>%
  mutate(Zone = case_when(
    grepl("^zone0", variable) ~ "Zone 0 (0-2m)",
    grepl("^zone1", variable) ~ "Zone 1 (2-10m)",
    grepl("^zone2", variable) ~ "Zone 2 (10-30m)",
    TRUE ~ "Other"
  ))

# Filter to selected variables (EDF > 0.5)
selected <- edf_results %>% filter(edf > 0.75)

ggplot(selected, aes(x = reorder(variable, edf), y = edf, fill = Zone)) +
  geom_col() +
  geom_text(aes(label = paste0("p=", round(p_value, 3))), hjust = -0.1, size = 4) +
  coord_flip() +
  scale_fill_manual(values = c("Zone 0 (0-2m)" = "#2C7BB6",
                               "Zone 1 (2-10m)" = "#74ADD1",
                               "Zone 2 (10-30m)" = "#ABD9E9")) +
  labs(title = "Selected Fuel Variables (Isolated Structures)",
       subtitle = "Variables with EDF > 0.5 from spatial GAM",
       x = NULL,
       y = "Effective Degrees of Freedom") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.75),
        plot.subtitle = element_text(hjust = 0.75)) +
  expand_limits(y = max(selected$edf) * 1.3)



# Extract EDF results
model_summary <- summary(fuel_only_gam)

edf_results <- data.frame(
  variable = fuel_vars,
  edf = model_summary$s.table[1:length(fuel_vars), "edf"],
  p_value = model_summary$s.table[1:length(fuel_vars), "p-value"]
)

# Select variables with EDF > 0.5
selected_vars <- edf_results$variable[edf_results$edf > 0.5]

par(mfrow = c(2, 3))
for (var in selected_vars) {
  plot(fuel_only_gam, select = which(fuel_vars == var), 
       shade = TRUE, shade.col = "lightblue",
       main = var, ylab = "Partial Effect (log-odds)")
}
par(mfrow = c(1, 1))
##################################################
# SHAP

library(fastshap)
library(ggplot2)

# Define your fuel variables
fuel_vars <- c("zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
               "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
               "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
               "VegOverHome")

# Prediction wrapper for the GAM
pred_wrapper <- function(object, newdata) {
  # Need to add x, y back for the spatial smooth
  # Use median values as "background" for spatial term
  newdata$x <- median(isolated$x)
  newdata$y <- median(isolated$y)
  predict(object, newdata = newdata, type = "response")
}

# Prepare feature matrix (fuel variables only)
X <- isolated[, fuel_vars]

# Compute SHAP values
set.seed(42)
shap_values <- explain(
  fuel_only_gam,
  X = X,
  pred_wrapper = pred_wrapper,
  nsim = 50,  # Start lower, increase if needed
  adjust = TRUE
)

# Convert to data frame for plotting
shap_df <- as.data.frame(shap_values)

# Mean absolute SHAP for variable importance
importance <- data.frame(
  variable = fuel_vars,
  mean_abs_shap = sapply(shap_df, function(x) mean(abs(x)))
)
importance <- importance[order(-importance$mean_abs_shap), ]

# Plot variable importance
ggplot(importance, aes(x = reorder(variable, mean_abs_shap), y = mean_abs_shap)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(x = NULL, y = "Mean |SHAP|", 
       title = "Variable Importance: Fuel Metrics") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

library(tidyr)
library(dplyr)
library(ggplot2)

# Reshape data (same as before)
shap_df <- as.data.frame(shap_values)
importance <- sapply(shap_df, function(x) mean(abs(x)))
nonzero_vars <- names(importance[importance > 0.001])

shap_subset <- shap_df[, nonzero_vars]
X_subset <- X[, nonzero_vars]

shap_long <- shap_subset %>%
  mutate(id = row_number()) %>%
  pivot_longer(-id, names_to = "variable", values_to = "shap")

feature_long <- X_subset %>%
  mutate(id = row_number()) %>%
  pivot_longer(-id, names_to = "variable", values_to = "feature_value")

plot_data <- left_join(shap_long, feature_long, by = c("id", "variable")) %>%
  group_by(variable) %>%
  mutate(feature_scaled = (feature_value - min(feature_value)) / 
           (max(feature_value) - min(feature_value) + 0.001)) %>%
  ungroup()

library(ggbeeswarm)

# Define the order you want (Zone 0 first, then 1, then 2)
var_order <- c("zone0_16to100", 
               "zone1_1to2", 
               "zone1_8to16",
               "zone2_1to2", 
               "zone2_16to100")

# Apply as factor
plot_data$variable <- factor(plot_data$variable, levels = rev(var_order))

# Then plot without reorder()
ggplot(plot_data, aes(x = shap, y = variable)) +
  geom_hline(aes(yintercept = variable), color = "gray85", linewidth = 0.3,
             data = plot_data %>% distinct(variable)) +
  geom_quasirandom(aes(color = feature_scaled), 
                   groupOnX = FALSE, 
                   alpha = 0.6, 
                   size = 0.8,
                   bandwidth = 0.4) +
  scale_color_gradient(low = "blue", high = "red", 
                       name = "Vegetation\nCover",
                       breaks = c(0, 1),
                       labels = c("Low", "High"),
                       limits = c(0, 1)) +
  geom_vline(xintercept = 0, color = "gray30", linewidth = 0.4) +
  scale_y_discrete(labels = c(
    "zone2_16to100" = "Zone 2 (10-30m): >16m Vegetation Cover",
    "zone2_1to2" = "Zone 2 (10-30m): 1-2m Vegetation Cover",
    "zone0_16to100" = "Zone 0 (0-2m): >16m Vegetation Cover",
    "zone1_1to2" = "Zone 1 (2-10m): 1-2m Vegetation Cover",
    "zone1_8to16" = "Zone 1 (2-10m): 8-16m Vegetation Cover"
  )) +
  labs(x = "SHAP value (impact on model output)", y = NULL,
       title = "SHAP Summary Plot") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(size = 13),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )


#############################
# GAM.HP

library(gam.hp)

# Run hierarchical partitioning
hp_results <- gam.hp(fuel_only_gam, type = "dev")

# View results
print(hp_results)

# Plot
plot(hp_results)

# =============================================================================
# Spatial Effect Analysis: GAM Spatial Term vs Fire Severity (RBR)
# =============================================================================

library(tidyverse)
library(sf)
library(terra)
library(tidyterra)
library(patchwork)

# =============================================================================
# 1. Setup and Data Preparation
# =============================================================================

# Load RBR raster
rbr <- rast("G:/GDrive_Backup_NOYOSE_08042025/CreekFire/Datasets/AOI/2020_CREEK_II_rbr_w_offset.tif")

# Reproject AOI to match working CRS
aoi_sf <- st_as_sf(project(aoi, crs(day)))

# Project RBR to match AOI CRS
rbr_utm <- project(rbr, crs(aoi_sf))

# =============================================================================
# 2. Create Prediction Grid for GAM Spatial Term
# =============================================================================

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
  pred_grid[[v]] <- median(isolated[[v]], na.rm = TRUE)
}

# Predict spatial term from GAM
pred_terms <- predict(fuel_only_gam, newdata = pred_grid, type = "terms", se.fit = TRUE)
spatial_col <- grep("x,y", colnames(pred_terms$fit), value = TRUE)
pred_grid$spatial_effect <- pred_terms$fit[, spatial_col]

# =============================================================================
# 3. Extract RBR at House Locations
# =============================================================================

# Convert pred_grid to raster (if not already done)
pred_rast <- rast(pred_grid[, c("x", "y", "spatial_effect")], type = "xyz")
crs(pred_rast) <- crs(aoi_sf)

# Extract spatial effect at house locations
house_pts <- vect(all_metrics, geom = c("x", "y"), crs = crs(aoi_sf))
all_metrics$spatial_effect <- terra::extract(pred_rast, house_pts)[, 2]

# Now calculate correlation
cor_pearson <- cor(all_metrics$spatial_effect, all_metrics$rbr, 
                   use = "complete.obs", method = "pearson")
cor_pearson

# =============================================================================
# 5. Clip Rasters to AOI
# =============================================================================

# Clip RBR
rbr_clip <- crop(rbr_utm, vect(aoi_sf)) %>% mask(vect(aoi_sf))

# Convert prediction grid to raster and clip
pred_rast <- rast(pred_grid, type = "xyz")
crs(pred_rast) <- crs(aoi_sf)
pred_clip <- crop(pred_rast["spatial_effect"], vect(aoi_sf)) %>% mask(vect(aoi_sf))

# Resample to match RBR resolution for display
pred_clip_resamp <- resample(pred_clip, rbr_clip, method = "bilinear")

# =============================================================================
# 6. Visualization
# =============================================================================

# Create sf object from house coordinates if you haven't already
house_points <- st_as_sf(all_metrics, coords = c("x", "y"), crs = st_crs(rbr_clip))

# --- Side-by-side map comparison ---
p_rbr <- ggplot() +
  geom_spatraster(data = rbr_clip) +
  geom_sf(data = house_points, aes(color = factor(damage_binary)), shape = ".", size = 0.5, alpha = 0.7) +
  scale_fill_gradientn(
    colors = c("#FFFFB2", "#FECC5C", "#FD8D3C", "#F03B20", "#BD0026"),
    na.value = "transparent",
    name = "RBR"
  ) +
  scale_color_manual(
    values = c("0" = "forestgreen", "1" = "black"),
    labels = c("Survived", "Destroyed"),
    name = "Outcome"
  ) +
  labs(title = "Fire Severity (RBR)") +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5))

p_spatial <- ggplot() +
  geom_spatraster(data = pred_clip_resamp) +
  geom_sf(data = house_points, aes(color = factor(damage_binary)), shape = ".", size = 0.5, alpha = 0.7) +
  scale_fill_viridis_c(
    option = "mako",
    na.value = "transparent",
    name = "Spatial\nEffect"
  ) +
  scale_color_manual(
    values = c("0" = "forestgreen", "1" = "black"),
    labels = c("Survived", "Destroyed"),
    name = "Outcome"
  ) +
  labs(title = "GAM Spatial Term s(x,y)") +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5))

p_rbr + p_spatial + plot_layout(guides = "collect")

gc()

# --- Scatterplot: Spatial effect vs RBR ---
ggplot(all_metrics %>% filter(!is.na(rbr)),
       aes(x = rbr, y = spatial_effect, color = factor(damage_binary))) +
  geom_point(alpha = 0.5) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", se = TRUE) +
  scale_color_manual(
    values = c("0" = "forestgreen", "1" = "black"),
    labels = c("Survived", "Destroyed"),
    name = "Outcome"
  ) +
  labs(
    x = "RBR (Relativized Burn Ratio)",
    y = "Spatial Effect from GAM",
    title = "Spatial Effect vs. Fire Severity",
    subtitle = paste0("Spearman's Correlation (ρ) = ", round(cor_spearman, 2))
  ) +
  theme_minimal()

# Create sf object from house coordinates
house_points <- st_as_sf(all_metrics, coords = c("x", "y"), crs = st_crs(rbr_clip))

library(sf)
library(terra)
library(dplyr)

# Buffer distances to test
buffer_distances <- c(5, 10, 30, 50, 100, 200, 500, 1000, 2000, 5000)

# Store results
cor_results <- data.frame(
  buffer_m = buffer_distances,
  pearson_r = NA,
  r_squared = NA,
  n_cells = NA
)

for (i in seq_along(buffer_distances)) {
  d <- buffer_distances[i]
  cat("Processing buffer:", d, "m\n")
  
  # Create buffer around house points
  house_buffer <- st_buffer(house_points, dist = d) %>% st_union()
  
  # Clip both rasters to the buffer
  rbr_wui <- crop(rbr_clip, vect(house_buffer)) %>% mask(vect(house_buffer))
  spatial_wui <- crop(pred_clip_resamp, vect(house_buffer)) %>% mask(vect(house_buffer))
  
  # Extract values
  raster_df <- data.frame(
    rbr = as.vector(values(rbr_wui)),
    spatial_effect = as.vector(values(spatial_wui))
  ) %>%
    filter(!is.na(rbr) & !is.na(spatial_effect))
  
  # Calculate correlation
  cor_results$pearson_r[i] <- cor(raster_df$rbr, raster_df$spatial_effect, method = "pearson")
  cor_results$r_squared[i] <- cor_results$pearson_r[i]^2
  cor_results$n_cells[i] <- nrow(raster_df)
}

print(cor_results)

# Find best distance
best_idx <- which.max(cor_results$pearson_r)
cat("\nBest distance:", cor_results$buffer_m[best_idx], "m (r =", round(cor_results$pearson_r[best_idx], 3), ")\n")

# Plot
ggplot(cor_results, aes(x = buffer_m, y = pearson_r)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  labs(x = "Buffer Distance (m)", y = "Pearson r",
       title = "Spatial Effect vs RBR Correlation by Buffer Distance") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# # Plot
# ggplot(raster_df, aes(x = rbr, y = spatial_effect)) +
#   geom_point(alpha = 0.3, size = 0.5) +
#   geom_smooth(method = "lm", color = "red", se = TRUE) +
#   labs(
#     x = "RBR (Relativized Burn Ratio)",
#     y = "Spatial Effect from GAM",
#     title = "Spatial Effect vs. Fire Severity (5km WUI Buffer)",
#     subtitle = paste0("n = ", format(nrow(raster_df), big.mark = ","), 
#                       " cells | Pearson r = ", round(cor_pearson, 3), 
#                       ", Spearman ρ = ", round(cor_spearman, 3))
#   ) +
#   theme_minimal() +
#   theme(plot.title = element_text(hjust = 0.5))




#------------------------------------------------------------------------------
#             Temporal/ Spatial Analysis
#------------------------------------------------------------------------------
library(pROC)
library(ggplot2)

isolated_complete <- isolated_from_damage %>%
  filter(!is.na(hour))

nrow(isolated_complete)

# Selected fuel smooths
selected_smooth <- paste0("s(", selected_vars, ", bs='ts')", collapse = " + ")

# 1. Non-Spatial (fuels only)
formula_nonspatial <- as.formula(paste("damage_binary ~", selected_smooth))

# 2. Spatial (fuels + space)
formula_spatial <- as.formula(paste("damage_binary ~", selected_smooth, "+ s(x, y, bs='ds')"))

# 3. Temporal (fuels + hour)
formula_temporal <- as.formula(paste("damage_binary ~", selected_smooth, "+ s(hour, bs='ts')"))

# 4. Spatio-temporal (fuels + space + hour)
formula_spatiotemporal <- as.formula(paste("damage_binary ~", selected_smooth, "+ s(x, y, bs='ds') + s(hour, bs='ts')"))


# Refit ALL models on the same complete dataset
m_nonspatial <- gam(formula_nonspatial, data = isolated_complete, family = binomial(), method = "REML")
m_spatial <- gam(formula_spatial, data = isolated_complete, family = binomial(), method = "REML")
m_temporal <- gam(formula_temporal, data = isolated_complete, family = binomial(), method = "REML")
m_spatiotemporal <- gam(formula_spatiotemporal, data = isolated_complete, family = binomial(), method = "REML")

# Predictions
pred_nonspatial <- predict(m_nonspatial, type = "response")
pred_spatial <- predict(m_spatial, type = "response")
pred_temporal <- predict(m_temporal, type = "response")
pred_spatiotemporal <- predict(m_spatiotemporal, type = "response")

# AUCs
roc_nonspatial <- roc(isolated_complete$damage_binary, pred_nonspatial)
roc_spatial <- roc(isolated_complete$damage_binary, pred_spatial)
roc_temporal <- roc(isolated_complete$damage_binary, pred_temporal)
roc_spatiotemporal <- roc(isolated_complete$damage_binary, pred_spatiotemporal)

auc_results <- data.frame(
  Model = c("Non-Spatial", "Spatial", "Temporal", "Spatio-Temporal"),
  AUC = c(auc(roc_nonspatial), auc(roc_spatial), auc(roc_temporal), auc(roc_spatiotemporal)),
  Lower = c(ci.auc(roc_nonspatial)[1], ci.auc(roc_spatial)[1], ci.auc(roc_temporal)[1], ci.auc(roc_spatiotemporal)[1]),
  Upper = c(ci.auc(roc_nonspatial)[3], ci.auc(roc_spatial)[3], ci.auc(roc_temporal)[3], ci.auc(roc_spatiotemporal)[3])
)

print(auc_results)

# Plot
auc_results$Model <- factor(auc_results$Model, levels = c("Non-Spatial", "Temporal", "Spatial", "Spatio-Temporal"))

ggplot(auc_results, aes(x = Model, y = AUC, fill = Model)) +
  geom_col() +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.2) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50") +
  geom_point(size = 3, color = "black") +
  scale_fill_manual(values = c("Non-Spatial" = "#E41A1C", 
                               "Temporal" = "#984EA3",
                               "Spatial" = "#4DAF4A", 
                               "Spatio-Temporal" = "#377EB8")) +
  labs(title = "Model Performance Comparison",
       subtitle = "Structures >30m from nearest damaged structure (n=1,577)",
       y = "AUC (95% CI)",
       x = NULL) +
  ylim(0.4, 1) +
  theme_minimal(base_size = 18) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, size = 22),
        plot.subtitle = element_text(hjust = 0.5, size = 16),
        axis.title.y = element_text(size = 18),
        axis.text = element_text(size = 14))




# 
# # Build formula with just fuel variables and spatial smooth
# fuel_vars <- c("zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
#                "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
#                "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
#                "VegOverHome")
# 
# smooth_terms <- paste0("s(", fuel_vars, ", bs='ts')", collapse = " + ")
# formula_str <- paste("damage_binary ~ vegType_merged +", smooth_terms, "+ s(x, y, bs='ds')")
# 
# fuel_type_gam <- gam(as.formula(formula_str),
#                      data = isolated,
#                      family = binomial(),
#                      method = "REML",
#                      select = TRUE)
# 
# summary(fuel_type_gam)
# 
# 
# # Extract EDF results from fuel variables
# model_summary <- summary(fuel_type_gam)
# 
# edf_results <- data.frame(
#   variable = fuel_vars,
#   edf = model_summary$s.table[1:length(fuel_vars), "edf"],
#   p_value = model_summary$s.table[1:length(fuel_vars), "p-value"]
# )
# 
# # Add vegetation type from parametric coefficients
# param_table <- as.data.frame(model_summary$p.table)
# param_table$variable <- rownames(param_table)
# 
# # Get veg type rows (exclude intercept)
# veg_params <- param_table %>%
#   filter(grepl("vegType", variable)) %>%
#   mutate(
#     edf = 1,  # Parametric terms have EDF = 1
#     p_value = `Pr(>|z|)`
#   ) %>%
#   select(variable, edf, p_value)
# 
# # Combine
# edf_results <- bind_rows(edf_results, veg_params)
# 
# # Add zone category
# edf_results <- edf_results %>%
#   mutate(Zone = case_when(
#     grepl("^zone0", variable) ~ "Zone 0 (0-2m)",
#     grepl("^zone1", variable) ~ "Zone 1 (2-10m)",
#     grepl("^zone2", variable) ~ "Zone 2 (10-30m)",
#     grepl("vegType_merged", variable) ~ "Vegetation Type",
#     TRUE ~ "Other"
#   ))
# 
# # Select significant variables (EDF > 0.5 for smooths, or veg type)
# selected <- edf_results %>% filter(edf > 0.5 | grepl("vegType_merged", variable))
# 
# print(selected)
# 
# # Plot
# ggplot(selected, aes(x = reorder(variable, edf), y = edf, fill = Zone)) +
#   geom_col() +
#   geom_text(aes(label = paste0("p=", round(p_value, 3))), hjust = -0.1, size = 5) +
#   coord_flip() +
#   scale_fill_manual(values = c("Zone 0 (0-2m)" = "#2C7BB6",
#                                "Zone 1 (2-10m)" = "#74ADD1",
#                                "Zone 2 (10-30m)" = "#ABD9E9",
#                                "Vegetation Type" = "#FDB863")) +
#   labs(title = "Selected Variables",
#        subtitle = "Structures >30m from nearest damaged (n=1,487)",
#        x = NULL,
#        y = "Effective Degrees of Freedom") +
#   theme_minimal(base_size = 16) +
#   theme(legend.position = "right",
#         plot.title = element_text(hjust = 0.5),
#         plot.subtitle = element_text(hjust = 0.5)) +
#   expand_limits(y = max(selected$edf) * 1.4)


table(isolated_from_damage$stage, isolated_from_damage$damage_binary)

#--------------------------------------------------------------------------------
#            RBR SPLIT
##--------------------------------------------------------------------------------

all_metrics$rbr_Class = ifelse(all_metrics$rbr < 100, "Low (<100)", "High (≥100)")

table(all_metrics$damage_binary, all_metrics$rbr_Class)


# Check spatial spread in each subset
ggplot(all_metrics, aes(x = x, y = y, color = factor(damage_binary))) +
  geom_point(alpha = 0.5) +
  facet_wrap(~rbr_Class) +
  scale_color_manual(values = c("0" = "forestgreen", "1" = "black")) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))



library(mgcv)
library(dplyr)
library(ggplot2)
library(patchwork)

# Split data by RBR class
high_rbr <- all_metrics %>% filter(rbr_Class == "High (≥100)")
low_rbr <- all_metrics %>% filter(rbr_Class == "Low (<100)")

# Define your predictors (adjust these to match your actual variable names)
# Example predictors - replace with your actual fuel/structure variables
predictors <- c("zone0_1to2", "zone0_2to4", "zone0_4to8", "zone0_8to16", "zone0_16to100",
                "zone1_1to2", "zone1_2to4", "zone1_4to8", "zone1_8to16", "zone1_16to100",
                "zone2_1to2", "zone2_2to4", "zone2_4to8", "zone2_8to16", "zone2_16to100",
                "VegOverHome")

# Build formula
# Adjust k based on sample size - lower for high RBR (n=502), higher for low RBR (n=1196)
formula_high <- as.formula(paste0(
  "damage_binary ~ s(x, y, k = 20, bs = 'tp') + ",
  paste0("s(", predictors, ", k = 5)", collapse = " + ")
))

formula_low <- as.formula(paste0(
  "damage_binary ~ s(x, y, k = 30, bs = 'tp') + ",
  paste0("s(", predictors, ", k = 5)", collapse = " + ")
))

# Fit models
gam_high <- gam(formula_high, 
                data = high_rbr, 
                family = binomial(link = "logit"),
                method = "REML",
                select = TRUE)
summary(gam_high)

gam_low <- gam(formula_low, 
               data = low_rbr, 
               family = binomial(link = "logit"),
               method = "REML",
               select = TRUE)
summary(gam_low)

rlibrary(mgcv)
library(dplyr)
library(ggplot2)
library(patchwork)

# Split data by RBR class
high_rbr <- all_metrics %>% filter(rbr_class == "High (≥100)")
low_rbr <- all_metrics %>% filter(rbr_class == "Low (<100)")

# Define your predictors (adjust these to match your actual variable names)
predictors <- c("canopy_cover", "canopy_height", "ladder_fuels", "surface_fuels",
                "dist_to_damaged", "slope", "aspect")

# Build formula
formula_high <- as.formula(paste0(
  "damage_binary ~ s(x, y, k = 20, bs = 'tp') + ",
  paste0("s(", predictors, ", k = 5)", collapse = " + ")
))

formula_low <- as.formula(paste0(
  "damage_binary ~ s(x, y, k = 30, bs = 'tp') + ",
  paste0("s(", predictors, ", k = 5)", collapse = " + ")
))

# Fit models
gam_high <- gam(formula_high, 
                data = high_rbr, 
                family = binomial(link = "logit"),
                method = "REML")

gam_low <- gam(formula_low, 
               data = low_rbr, 
               family = binomial(link = "logit"),
               method = "REML")

# --- Variable Importance Function ---
calc_var_importance_chisq <- function(model) {
  s <- summary(model)
  
  smooth_table <- as.data.frame(s$s.table)
  smooth_table$term <- rownames(smooth_table)
  
  importance <- smooth_table %>%
    select(term, edf, `Chi.sq`, `p-value`) %>%
    rename(chi_sq = `Chi.sq`, p_value = `p-value`) %>%
    arrange(desc(chi_sq))
  
  return(importance)
}

# Calculate importance for both models
importance_high <- calc_var_importance_chisq(gam_high)
importance_low <- calc_var_importance_chisq(gam_low)

importance_high$model <- "High RBR (≥100)"
importance_low$model <- "Low RBR (<100)"

# Print results
cat("=== HIGH RBR MODEL ===\n")
print(summary(gam_high))
cat("\nVariable Importance:\n")
print(importance_high)

cat("\n=== LOW RBR MODEL ===\n")
print(summary(gam_low))
cat("\nVariable Importance:\n")
print(importance_low)

# --- Variable Importance Plots ---
p_importance_high <- ggplot(importance_high, aes(x = reorder(term, chi_sq), y = chi_sq)) +
  geom_col(fill = "#E41A1C") +
  geom_text(aes(label = sprintf("%.1f", chi_sq)), hjust = -0.1, size = 3.5) +
  coord_flip() +
  labs(title = "High RBR (≥100)",
       subtitle = paste0("n = ", nrow(high_rbr), " | Dev. expl. = ", 
                         round(summary(gam_high)$dev.expl * 100, 1), "%"),
       x = NULL,
       y = "Chi-square statistic") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

p_importance_low <- ggplot(importance_low, aes(x = reorder(term, chi_sq), y = chi_sq)) +
  geom_col(fill = "#377EB8") +
  geom_text(aes(label = sprintf("%.1f", chi_sq)), hjust = -0.1, size = 3.5) +
  coord_flip() +
  labs(title = "Low RBR (<100)",
       subtitle = paste0("n = ", nrow(low_rbr), " | Dev. expl. = ", 
                         round(summary(gam_low)$dev.expl * 100, 1), "%"),
       x = NULL,
       y = "Chi-square statistic") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

p_importance_high + p_importance_low + 
  plot_annotation(title = "Variable Importance by Fire Severity Class",
                  theme = theme(plot.title = element_text(hjust = 0.5)))

# --- Partial Effects Plots (only chi_sq > 1) ---

# Get indices of terms with chi_sq > 1
important_terms_high <- importance_high %>% filter(chi_sq > 1) %>% pull(term)
important_terms_low <- importance_low %>% filter(chi_sq > 1) %>% pull(term)

# Get the select indices (match term names to smooth labels in model)
get_select_indices <- function(model, important_terms) {
  smooth_labels <- sapply(model$smooth, function(s) s$label)
  which(smooth_labels %in% important_terms)
}

select_high <- get_select_indices(gam_high, important_terms_high)
select_low <- get_select_indices(gam_low, important_terms_low)

# Plot only important terms
cat("\n=== HIGH RBR: Partial effects for terms with Chi-sq > 1 ===\n")
cat("Terms:", paste(important_terms_high, collapse = ", "), "\n")

if (length(select_high) > 0) {
  n_plots <- length(select_high)
  n_cols <- min(3, n_plots)
  n_rows <- ceiling(n_plots / n_cols)
  par(mfrow = c(n_rows, n_cols))
  plot(gam_high, select = select_high, scheme = 2, shade = TRUE)
  par(mfrow = c(1, 1))
}

cat("\n=== LOW RBR: Partial effects for terms with Chi-sq > 1 ===\n")
cat("Terms:", paste(important_terms_low, collapse = ", "), "\n")

if (length(select_low) > 0) {
  n_plots <- length(select_low)
  n_cols <- min(3, n_plots)
  n_rows <- ceiling(n_plots / n_cols)
  par(mfrow = c(n_rows, n_cols))
  plot(gam_low, select = select_low, scheme = 2, shade = TRUE)
  par(mfrow = c(1, 1))
}

# --- Combined Importance Table ---
importance_combined <- bind_rows(importance_high, importance_low)

ggplot(importance_combined, aes(x = reorder(term, chi_sq), y = chi_sq, fill = model)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("High RBR (≥100)" = "#E41A1C", "Low RBR (<100)" = "#377EB8")) +
  labs(title = "Variable Importance Comparison",
       x = NULL,
       y = "Chi-square statistic",
       fill = NULL) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "top")

















all_metrics = all_metrics[,c(1:44)]


age = read.csv("G:\\CreekFireWUI\\Datasets\\FULLDF.csv")
age = age[c(2,24)]
colnames(age) = c("plot", "YearBuilt")
all_metrics = merge(all_metrics, age, by = "plot")


# Categorize year built
all_metrics$year_built_cat <- cut(all_metrics$YearBuilt,
                                  breaks = c(-Inf, 1950, 1970, 1990, 2010, Inf),
                                  labels = c("Pre-1950", "1950-1970", "1970-1990", "1990-2010", "Post-2010"))


# Summarize
damage_by_year <- all_metrics %>%
  filter(YearBuilt > 1) %>%
  filter(!is.na(year_built_cat)) %>%
  group_by(year_built_cat, damage_binary) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(year_built_cat) %>%
  mutate(prop = n / sum(n) * 100)

damage_by_year = na.omit(damage_by_year)

damage_by_year$damage_binary <- factor(damage_by_year$damage_binary, 
                                       levels = c(1, 0),
                                       labels = c("Destroyed", "Survived"))

# Proportional stacked bar
ggplot(damage_by_year, aes(x = year_built_cat, y = prop, fill = damage_binary)) +
  geom_col(position = "stack") +
  geom_text(aes(label = paste0(round(prop), "%")), 
            position = position_stack(vjust = 0.5), size = 5, color = "white") +
  scale_fill_manual(values = c("Destroyed" = "black", "Survived" = "forestgreen")) +
  labs(title = "Structure Outcomes by Year Built",
       x = "Year Built",
       y = "Percentage",
       fill = NULL) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5))

# Count stacked bar
ggplot(damage_by_year, aes(x = year_built_cat, y = n, fill = damage_binary)) +
  geom_col(position = "stack") +
  geom_text(aes(label = n), 
            position = position_stack(vjust = 0.5), size = 5, color = "white") +
  scale_fill_manual(values = c("Destroyed" = "black", "Survived" = "forestgreen")) +
  labs(title = "Structure Outcomes by Year Built",
       x = "Year Built",
       y = "Count",
       fill = NULL) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top",
        plot.title = element_text(hjust = 0.5))


# Compare Post-2010 vs everything else
table(all_metrics$year_built_cat2, all_metrics$damage_binary) %>% 
  chisq.test()

# Or just Post-2010 vs Pre-2010
fisher.test(table(
  all_metrics$year_built_cat2 == "Post-2010",
  all_metrics$damage_binary
))

###########################################################################


colnames(all_metrics)


library(randomForest)
library(caret)

# Filter for valid year built
rf_data <- all_metrics %>%
  filter(YearBuilt > 1 & !is.na(YearBuilt)) %>%
  filter(!is.na(damage_binary))

# Select predictors
rf_data <- rf_data %>%
  select(
    damage_binary,
    # Fuel vars
    zone0_1to2, zone0_2to4, zone0_4to8, zone0_8to16, zone0_16to100,
    zone1_1to2, zone1_2to4, zone1_4to8, zone1_8to16, zone1_16to100,
    zone2_1to2, zone2_2to4, zone2_4to8, zone2_8to16, zone2_16to100,
    VegOverHome,
    # Distance vars
    dist_to_nearest, dist_to_damaged,
    # Other predictors
    dens_cat, vegType_merged, rbr, YearBuilt
  ) %>%
  # Remove any rows with NAs
  na.omit()

# Convert response to factor
rf_data$damage_binary <- factor(rf_data$damage_binary, levels = c(0, 1), labels = c("Survived", "Damaged"))

# Convert categorical predictors to factors
rf_data$dens_cat <- as.factor(rf_data$dens_cat)
rf_data$vegType_merged <- as.factor(rf_data$vegType_merged)

# Balance the data via downsampling
set.seed(42)
rf_data_balanced <- downSample(x = rf_data %>% select(-damage_binary),
                               y = rf_data$damage_binary,
                               yname = "damage_binary")

cat("Balanced sample sizes:\n")
print(table(rf_data_balanced$damage_binary))

# Run random forest
set.seed(123)
rf_model <- randomForest(
  damage_binary ~ .,
  data = rf_data_balanced,
  ntree = 500,
  importance = TRUE,
  mtry = floor(sqrt(ncol(rf_data_balanced) - 1))
)

# Print model summary
print(rf_model)

# Variable importance
importance_df <- as.data.frame(importance(rf_model))
importance_df$variable <- rownames(importance_df)

# Plot Mean Decrease Accuracy
ggplot(importance_df, aes(x = reorder(variable, MeanDecreaseAccuracy), y = MeanDecreaseAccuracy)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(title = "Variable Importance (Mean Decrease Accuracy)",
       x = NULL,
       y = "Mean Decrease Accuracy") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# Plot Mean Decrease Gini
ggplot(importance_df, aes(x = reorder(variable, MeanDecreaseGini), y = MeanDecreaseGini)) +
  geom_col(fill = "darkred") +
  coord_flip() +
  labs(title = "Variable Importance (Mean Decrease Gini)",
       x = NULL,
       y = "Mean Decrease Gini") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# Confusion matrix
confusionMatrix(rf_model$predicted, rf_data_balanced$damage_binary)


















