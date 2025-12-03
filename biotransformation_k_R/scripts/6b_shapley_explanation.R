library(tidyverse)
library(janitor)
library(randomForest) 
library(iml)
library(data.table)
library(ggbeeswarm)

rm(list = ls())
set.seed(324)

setwd("/biotransformation_k_R/")

groupI_persistent <- c("Ifosfamide", "Crotamiton", "Mesotrione", "Diuron", "Amisulpride", "Metoxuron", "Atrazine", 
                       "Bentazon", "Carbamazepine", "Carbendazim", "Cyclophosphamide", "Lamotrigine", "Monuron", 
                       "Olmesartan", "Perindopril", "Primidone", "Simeton", "Vildagliptin", "Dimefuron", "Terbuthylazine", 
                       "Torsemide", "Tebufenozide", "Isoproturon", "Terbutryn", "Prometryn", "Flonicamid", "Napropamide", 
                       "4-Chloro-N,N-dimethylbenzamide", "Enzalutamide")

groupII_degr <- c("Ranitidine", "Pargyline", "Metolachlor", "Trazodone", "Metoprolol", "Flufenacet", "Dimethenamid",
                  "Metoclopramide", "Lisinopril", "Quetiapine", "Apalutamide", "Mexiletine", "Diphenhydramine", 
                  "Vorinostat", "Emtricitabine", "Atenolol", "Alachlor", "Mirtazapine", "Sulfathiazole", "Fenhexamid",
                  "Pioglitazone", "Capecitabine", "Pseudoephedrine", "Deprenyl", "Cilastatin", "Propachlor",
                  "Sitagliptin", "Caffeine", "Flufenamic acid",  "Clomethiazole", "Sulfapyridine", "Paracetamol",
                  "Sulfadiazine", "Fenoxycarb", "Cyclamate", "Sulfamethoxazole", "Rivastigmine", "Lamivudine",
                  "Trinexapac-ethyl", "Acetamiprid", "Sulfamethazine", "Venlafaxine", "Bromoxynil", "Sacubitril",
                  "Tenofovir", "Valsartan", "Bezafibrate", "Sotalol", "Saccharin", "Mefenamic acid", "Codeine",
                  "Icaridin", "Rivaroxaban", "Naloxone", "Levetiracetam", "Abacavir", "Naloxegol", "Doxylamine", 
                  "Rufinamide", "Mirabegron", "Albuterol")

groupIII_var <- c("Tramadol", "Ketamine", "Normorphine", "Gliclazide", "Morphine", "Naproxen", "Ganciclovir", "Darunavir",
                  "Ibuprofen", "Levamisole", "Losartan", "Picoxystrobin", "Chlorotoluron", "Mycophenolic acid", "Carbetamide",
                  "Moclobemide", "Etodolac", "Sucralose", "Tebutam", "Iprovalicarb", "Fexofenadine", "Benzophenone",
                  "Clopidogrel carboxylic acid", "Clomazone",  "Diazepam", "DEET",  "Furosemide", "Pravastatin", "Ketoprofen",
                  "Mecoprop", "Clofibric acid", "Diclofenac", "Pirfenidone", "Acesulfame", "Rosuvastatin")

sub_superfast <- c("Levetiracetam", "Saccharin", "Valsartan", "Tenofovir", "Cyclamate", "Paracetamol", "Caffeine", "Lisinopril", "Mirabegron", "Icaridin")

data_model_maccs_in <- read_csv("data/df_model_maccs.csv") %>%
  clean_names() %>%
  mutate(maccs_key = as.factor(maccs_key)) %>%
  na.omit %>%
  select(!c(smiles, x4lettercode, uchem_id, koriginal, 
            location, maccs_key, logk, logkfc)) 

data_model_btrules_in <- read_csv("data/df_model_bt.csv") %>%
  clean_names() %>%
  na.omit %>%
  select(!c(smiles, x4lettercode, uchem_id, koriginal, location, btgroup, logk, logkfc)) 

column_excl <- c("technology", "mean_influent_ug_l", "logktss", "substance")

###################################################################################
#1 exclude all columns with var = 0
maccs_1 <- data_model_maccs_in %>%
  select(-all_of(column_excl)) %>% 
  select(where(~ var(.) > 0)) %>% 
  bind_cols(data_model_maccs_in %>% select(all_of(column_excl)))

btrules_1 <- data_model_btrules_in %>%
  select(-all_of(column_excl)) %>% 
  select(starts_with("bt")) %>% 
  select(ends_with("_1")) %>%
  select(where(~ var(.) > 0)) %>% 
  rename_with(~ sub("_1$", "", .x)) %>%
  bind_cols(data_model_btrules_in %>% select(all_of(column_excl))) 

################################################################################
#2 checking for colinearity of predictors

#maccs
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

#btrules
# find correlation pairs
pairs_btrules <- btrules_1 %>%
  select(-all_of(column_excl)) %>% 
  cor()  %>%
  as.data.frame() %>%
  rownames_to_column(var = "Var1") %>%
  pivot_longer(-Var1, names_to = "Var2", values_to = "value") %>%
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

################################################################################
#selections
#2 co-metabolic MPs, all tech
maccs_cometa_alltech <- maccs_2 %>%
  filter(substance %in% c(groupII_degr, groupI_persistent),
         !(substance %in% sub_superfast)) %>%
  filter(!mean_influent_ug_l>= 1) %>%
  select(!c(technology)) 

btrules_cometa_alltech <- btrules_2 %>%
  filter(substance %in% c(groupII_degr, groupI_persistent),
         !(substance %in% sub_superfast)) %>%
  filter(!mean_influent_ug_l>= 1) %>%
  select(!c(technology))

#3 catabolic & persistent MPs, only MBBR, low influent
maccs_catperlow_MBBR <- maccs_2 %>%
  filter(technology == "MBBR") %>%
  filter(!mean_influent_ug_l>= 1) %>%
  select(!c(technology, mean_influent_ug_l)) %>%
  filter(substance %in% c(groupIII_var, groupI_persistent))

btrules_catperlow_MBBR <- btrules_2 %>%
  filter(technology == "MBBR") %>%
  filter(!mean_influent_ug_l>= 1) %>%
  select(!c(technology, mean_influent_ug_l)) %>%
  filter(substance %in% c(groupIII_var, groupI_persistent))

#############################################################################
#3 scale predictors
library(scales)

btrules_3 <- btrules_2 %>%
  mutate(mean_influent_ug_l = rescale(mean_influent_ug_l, to = c(0,1)))

maccs_3 <- maccs_2 %>%
  mutate(mean_influent_ug_l = rescale(mean_influent_ug_l, to = c(0,1)))

############################################################################
#choose top features
#insert your dataframe and adjust mtry
model <- randomForest(logktss ~ .,
                      data = btrules_3 %>% select(-substance), #insert your dataframe
                      importance = TRUE,   
                      ntree = 500,        
                      mtry = 20)            # insert the mtry: #of features/3 (20 for btrules, 40 for maccs)

model

importance(model)
varImpPlot(model, n.var = 20)

png("plots/SI/varImpPlot_XXX.png", width = 1000, height = 800, units = "px", res = 150) #XXX change to appropriate name
varImpPlot(model, n.var = 20)
dev.off()

importance(model)[order(importance(model)[, 1], decreasing = TRUE), ][1:20, ] 

importance_scores <- data.frame(variable = rownames(importance(model)),
                                importance = importance(model)[, 1],
                                row.names = NULL)

rownames_top20 <- importance_scores %>% 
  filter(!(variable %in% c("technology", "mean_influent_ug_l"))) %>% #inactivate, if technology & mean_influent are already out)
  arrange(desc(importance)) %>%
  slice(1:20) %>%
  pull(variable)

########################################################################################
# Create the new dataframe with only the top 20 features
dataframe_select <- btrules_3 %>%  #insert your dataframe
  select(logktss, all_of(rownames_top20))

###################################################################################
#insert your prepared data frame & train model
model_select <- randomForest(logktss ~ ., 
                      data = dataframe_select, 
                      importance = TRUE, 
                      ntree = 500, 
                      mtry = 7) #as there are 21 features (21/3)

x_var <- rownames_top20

# Define predictor and Shapley object
predictor <- Predictor$new(model_select, 
                           data = dataframe_select[, x_var],  
                           y = dataframe_select$logktss)  

# Calculate SHAP values for entire dataset
shapley_values <- Shapley$new(predictor, 
                              x.interest = dataframe_select[1, x_var])   

all_shap <- rbindlist(lapply(1:nrow(dataframe_select), function(i) 
  {shap <- Shapley$new(predictor, x.interest = dataframe_select[i, x_var]) 
  res <- shap$results
  matched_values <- sapply(res$feature, function(f) shap$x.interest[[f]])
  data.frame(feature_value = as.numeric(matched_values),
             shap_value = res$phi,
             variable = res$feature,
             row = i)}))

varimp_df <- importance(model, type = 1) %>% 
  as.data.frame() %>% 
  rownames_to_column("variable") %>% 
  rename(inc_mse = `%IncMSE`)

all_shap_ordered <- all_shap %>%
  left_join(varimp_df, by = "variable")

ggplot(all_shap_ordered, aes(x = reorder(variable, inc_mse), y = shap_value, color = factor(feature_value))) +
  geom_quasirandom(alpha = 0.6, width = 0.4) +
  scale_color_manual(values = c("0" = "blue", "1" = "red"), name = "Feature Value", labels = c("False", "True")) +
  coord_flip() +
  labs(x = "Feature", 
       y = "SHAP Value", 
       title = "SHAP for XXX") + #XXX change the title according to inserted dataframe
  theme_minimal() 

ggsave("plots/SI/SHAP_XXX.png", plot = last_plot(), width = 18, height = 15, dpi = 150, units = "cm") #XXX change title appropriately

