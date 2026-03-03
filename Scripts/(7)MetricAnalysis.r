#################
#
#
# ALL METRICS
#
#
################
library(terra)
library(tidyr)
library(dplyr)
library(randomForest)
library(caret)

prop_metrics = vect("G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyMetrics.shp")
comm_metrics = vect("G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\CommunityMetrics.shp")

prop_metrics = terra::project(prop_metrics, comm_metrics)

prop_metrics2 = read.csv("G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\PropertyFuelMetrics.csv")
prop_metrics2 = prop_metrics2[,c(122:133)]
prop_metrics = cbind(prop_metrics, prop_metrics2)
propDF = as.data.frame(prop_metrics)
commDF = as.data.frame(comm_metrics)


all_metrics = terra::extract(comm_metrics, prop_metrics)
all_metrics = all_metrics[,-c(2, 4)]
colnames(all_metrics)[1] = "ID"
all_metrics = merge(propDF, all_metrics, by = "ID")


################################################################################
#
#
#                                   ANALYSIS
#
#
# This analysis starts with the property and community metrics modeled seperatly 
# then brings them together to model
#
################################################################################


#################### PROPERTY METRICS ##########################################

propDF$DAMAGE = ifelse(propDF$DAMAGE == "No Damage", 0, 1)
propDF = propDF[,c(3:length(propDF))]
######## Balance DF ###############

# Count each class
table(propDF$DAMAGE)
propDF = na.omit(propDF)

# Split data by class
df_0 <- propDF %>% filter(DAMAGE == 0)
df_1 <- propDF %>% filter(DAMAGE == 1)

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
# rf_data = rf_data[,c(2:length(rf_data))]
# #rf_data = rf_data[,c(1:29, 31:79)]

# names(rf_data) <- ifelse(grepl("^[0-9]", names(rf_data)), 
#                          paste0("s", names(rf_data)), 
#                          names(rf_data))
# names(rf_data) <- gsub("-", "_", names(rf_data))
# rf_data = na.omit(rf_data)
# #rf_data = rf_data[,c(1, 117:128)]
# 
# # Ensure your response is a factor if you're doing classification
# rf_data$DAMAGE <- as.factor(rf_data$DAMAGE)
# 
# # Basic Random Forest model (adjust formula as needed)
# rf_model <- randomForest(DAMAGE ~ ., data = rf_data, ntree = 500, importance = TRUE)
# 
# # If you want to use all variables except the response as predictors:
# # rf_model <- randomForest(response ~ ., data = rf_data, ntree = 500, importance = TRUE)
# 
# print(rf_model)
# randomForest::importance(rf_model)
# varImpPlot(rf_model)


write.csv(rf_data, "G:\\CreekFire\\RUNS\\April25_CURRENT\\Datasets\\ResponseMatrix\\DefensibleSpaceFuels.csv")

fuels = rf_data[,c(2:4, 120:131)]

library(mgcv)

# Assume rf_data has: DAMAGE (0/1), coords x and y, and a grouping variable (like "community")

model <- bam(
  DAMAGE ~ s(x, y, bs = "gp") + 
    s(community, bs = "re") + 
    fwd + canopy_cover + fuel_load,  # your fuel variables
  data = ,
  family = binomial(link = "logit"),
  method = "fREML"
)



















####################### PLOTTING PROPERTY METRICS ##############################
# Set up a 2x2 plotting window
par(mfrow = c(2, 2))

# 0–1m
pdp_cov24 <- pdp::partial(rf_model, pred.var = "ppt_avg_p0", train = rf_data, prob = TRUE)
plot(pdp_cov24, 
     main = "Average Precipitation",
     ylab = "Predicted Probability of Survival",
     xlab = "Percent Cover (0–1m)",
     cex.main = 1.5,    # title size
     cex.lab = 1.5,     # axis labels size
     cex.axis = 1.3     # axis tick labels size
)

# 1–2m
pdp_rumple <- pdp::partial(rf_model, pred.var = "elevation0", train = rf_data, prob = TRUE)
plot(pdp_rumple, 
     main = "Elevation",
     ylab = "Predicted Probability of Survival",
     xlab = "Percent Cover (1–2m)",
     cex.main = 1.5,
     cex.lab = 1.5,
     cex.axis = 1.3
)

# 2–3m
pdp_gap <- pdp::partial(rf_model, pred.var = "dist_lake0", train = rf_data, prob = TRUE)
plot(pdp_gap, 
     main = "Distance to Lake",
     ylab = "Predicted Probability of Survival",
     xlab = "Percent Cover (2–3m)",
     cex.main = 1.5,
     cex.lab = 1.5,
     cex.axis = 1.3
)

# 3–4m
pdp_cov12 <- pdp::partial(rf_model, pred.var = "tmin_avg_0", train = rf_data, prob = TRUE)
plot(pdp_cov12, 
     main = "Average Minumum Temperature",
     ylab = "Predicted Probability of Survival",
     xlab = "Percent Cover (3–4m)",
     cex.main = 1.5,
     cex.lab = 1.5,
     cex.axis = 1.3
)

# Reset layout
par(mfrow = c(1, 1))


################################################################################
#  COMMUNITY METRICS 
################################################################################

all_metrics$DAMAGE = ifelse(all_metrics$DAMAGE == "No Damage", 0, 1)

######## Balance DF ###############

# Count each class
table(all_metrics$DAMAGE)
all_metrics = na.omit(all_metrics)

# Split data by class
df_0 <- all_metrics %>% filter(DAMAGE == 0)
df_1 <- all_metrics %>% filter(DAMAGE == 1)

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
rf_data = rf_data[,c(2, 5:length(rf_data))]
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
#randomForest::importance(rf_model)
varImpPlot(rf_model)


































