library(tidyverse)
library(janitor)
library(randomForest) 

set.seed(324)
rm(list = ls())

# Set working directory
setwd("/biotransformation_k_R/")

# Read and write tables - only curated files with the selected substances
data_model_btrules_in <- read_csv("data/df_model_bt.csv") %>%
  clean_names() %>%
  na.omit %>%
  select(!c(smiles, x4lettercode, uchem_id, koriginal, location, btgroup, logk, logkfc))

data_model_maccs_in <- read_csv("data/df_model_maccs.csv") %>%
  clean_names() %>%
  mutate(maccs_key = as.factor(maccs_key)) %>%
  na.omit %>%
  select(!c(smiles, x4lettercode, uchem_id, koriginal, 
            location, maccs_key, logk, logkfc))

hist(data_model_btrules_in$logktss, 
     probability = TRUE,       
     main = "Histogram of logktss", 
     xlab = "logktss", 
     col = "lightblue", 
     border = "black")

##############################################################################
#1 delete uninformative predictors -> variance == 0
# Exclude specific columns
column_excl <- c("technology", "mean_influent_ug_l", "logktss", "substance")

# Compute variance for the remaining columns and filter out columns with variance = 0
btrules_1 <- data_model_btrules_in %>%
  select(-all_of(column_excl)) %>% 
  select(where(~ var(.) > 0)) %>% 
  select(!(starts_with("struc"))) %>% 
  select(!(starts_with("eawag"))) %>%
  select(ends_with("_1")) %>%
  bind_cols(data_model_btrules_in %>% select(all_of(column_excl)))

maccs_1 <- data_model_maccs_in %>%
  select(-all_of(column_excl)) %>% 
  select(where(~ var(.) > 0)) %>% 
  bind_cols(data_model_maccs_in %>% select(all_of(column_excl)))

#####################################################################################
#2 checking for colinearity of predictors
library(reshape2)

##btrules
# Compute correlation matrix
cor_btrules <- btrules_1 %>%
  select(-all_of(column_excl)) %>% 
  cor()  %>%
  melt()

# Plot heatmap
ggplot(cor_btrules, aes(Var1, Var2, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  theme_minimal() +
  labs(title = "Correlation Heatmap")

#find correlation pairs
pairs_btrules <- cor_btrules %>%
  filter(value > 0.95, Var1 != Var2) %>% 
  filter(as.character(Var1) < as.character(Var2)) %>%  
  arrange(desc(value), Var2)   

pairs_btrules

exclude_btrules <- pairs_btrules %>%
  distinct(Var2) %>%
  pull(Var2) %>%
  as.character()

btrules_2 <- btrules_1 %>%
  select(-all_of(exclude_btrules))

##maccs
# find correlation pairs
pairs_maccs <- maccs_1 %>%
  select(-all_of(column_excl)) %>% 
  cor()  %>%
  as.data.frame() %>%
  rownames_to_column(var = "Var1") %>%
  pivot_longer(-Var1, names_to = "Var2", values_to = "value") %>%
  filter(value > 0.95, Var1 != Var2) %>% 
  filter(as.character(Var1) < as.character(Var2)) %>%  
  arrange(desc(value), Var2)

pairs_maccs

exclude_maccs <- pairs_maccs %>%
  distinct(Var2) %>%
  pull(Var2) %>%
  as.character()

maccs_2 <- maccs_1 %>%
  select(-all_of(exclude_maccs))

#check if there is no colinearity anymore!
#############################################################################
#3 scale predictors
library(scales)

btrules_3 <- btrules_2 %>%
  mutate(mean_influent_ug_l = rescale(mean_influent_ug_l, to = c(0,1)))

maccs_3 <- maccs_2 %>%
  mutate(mean_influent_ug_l = rescale(mean_influent_ug_l, to = c(0,1)))

#############################################################################  
#linear models

##no chemical identifier
lm <- lm(logktss ~ technology * mean_influent_ug_l,
         data = btrules_3 %>% select(-substance))

summary(lm)

par(mfrow=c(2,2))
plot(lm)

##btrules 
lm_btrules <- lm(logktss ~ . , 
                 data = btrules_3 %>% select(-substance))

# Summary of the model to see weights
summary(lm_btrules)

plot(lm_btrules)

## maccs 
lm_maccs <- lm(logktss ~ . , 
               data = maccs_3 %>% select(-substance))

# Summary of the model to see weights
summary(lm_maccs)

plot(lm_maccs)

#####################################################################################
#random forest model

##no chemical identifier
rf <- randomForest(logktss ~ technology + mean_influent_ug_l,
                   data = btrules_3 %>% select(-substance),
                   importance = TRUE,
                   ntree = 500,
                   mtry = 2)

rf

##btrules 
rf_btrules <- randomForest(logktss ~ .,
                           data = btrules_3 %>% select(-substance),
                           importance = TRUE,   # To calculate variable importance
                           ntree = 500,         # Number of trees
                           mtry = 20)          # 61/3

rf_btrules

importance(rf_btrules)
varImpPlot(rf_btrules)

##maccs 
rf_maccs <- randomForest(logktss ~ .,
                         data =maccs_3 %>% select(-substance),
                         importance = TRUE,   # To calculate variable importance
                         ntree = 500,         # Number of trees
                         mtry = 45)            # 136/3
rf_maccs

importance(rf_maccs)
varImpPlot(rf_maccs)

importance_scores <- data.frame(variable = rownames(importance(rf_maccs)),
                                importance = importance(rf_maccs)[, 1],
                                row.names = NULL) %>%
  arrange(desc(importance))

print(importance_scores[1:20, ])


####################################################################################
#randomize

##only with maccs
maccs_4inf <- maccs_3 %>%
  mutate(mean_influent_ug_l = sample(mean_influent_ug_l))

rf_maccs_4inf <- randomForest(logktss ~ .,
                              data = maccs_4inf %>% select(-substance),
                              importance = TRUE,   
                              ntree = 500,         
                              mtry = 45)          

rf_maccs_4inf
importance(rf_maccs_4inf)
varImpPlot(rf_maccs_4inf)

maccs_4tech <- maccs_3 %>%
  mutate(technology = sample(technology))

rf_maccs_4tech <- randomForest(logktss ~ .,
                                data = maccs_4tech %>% select(-substance),
                                importance = TRUE,  
                                ntree = 500,         
                                mtry = 45)          

rf_maccs_4tech
importance(rf_maccs_4tech)
varImpPlot(rf_maccs_4tech)

maccs_4y <- maccs_3 %>%
  mutate(logktss = sample(logktss))

rf_maccs_4y <- randomForest(logktss ~ .,
                                 data = maccs_4y %>% select(-substance),
                                 importance = TRUE,   
                                 ntree = 500,       
                                 mtry = 45)         

rf_maccs_4y
importance(rf_maccs_4y)
varImpPlot(rf_maccs_4y)

##################################################################################
#cross validation
library(caret) 

folds <- groupKFold(maccs_3$substance, k = 10)

control <- trainControl(
  method = "cv",
  index = folds)

#cross validation linear model
##maccs
lm_cv_maccs <- train(logktss ~ .,
                     data = maccs_3 %>% select(-substance),
                     method = "lm",
                     trControl = control)

print(lm_cv_maccs)

varI_lm_maccs = varImp(lm_cv_maccs, scale=TRUE)
plot(varI_lm_maccs)

##btrules
lm_cv_btrules <- train(logktss ~ .,
                     data = btrules_3 %>% select(-substance),
                     method = "lm",
                     trControl = control)

print(lm_cv_btrules)

varI_lm_btrules = varImp(lm_cv_btrules, scale=TRUE)
plot(varI_lm_btrules)

#cross validation random forest
##maccs
tune_grid_maccs <- expand.grid(mtry = c(40)) #mtry = floor(n_predictors/3)

rf_cv_maccs <- train(logktss ~ .,
                     data = maccs_3 %>% select(-substance),
                     method = "rf",
                     trControl = control,
                     tuneGrid = tune_grid_maccs)  

print(rf_cv_maccs)

varI_rf_maccs = varImp(rf_cv_maccs, scale=TRUE)
varI_rf_maccs
plot(varI_rf_maccs)

##btrules
tune_grid_btrules <- expand.grid(mtry = c(20)) #mtry = floor(n_predictors/3)

rf_cv_btrules <- train(logktss ~ .,
                     data = btrules_3 %>% select(-substance),
                     method = "rf",
                     trControl = control,
                     tuneGrid = tune_grid_btrules)  

print(rf_cv_btrules)

varI_rf_btrules = varImp(rf_cv_btrules, scale=TRUE)
varI_rf_btrules
plot(varI_rf_btrules)

