library(tidyverse)
library(readxl) 
library(janitor) 

rm(list = ls())

#Set working directory
setwd("/biotransformation_k_R/")

#MPs to be sorted out
mi_sub <- c("Allopurinol", "Asulam", "Benserazide", "Clotrimazole", "Canagliflozin", "Dasatinib", "Dolutegravir", "Gemfibrozil",
            "Hydroxychloroquine", "Lovastatin", "Mesalazine", "Metformin", "Neohesperidin dihydrochalcone", "Nintedanib",
            "Olanzapine", "Piracetam", "Sertraline", "Simvastatin", "Spironolactone", "Terbinafine", "Regorafenib")

ab_sub <- c("Acemetacin", "Aliskiren", "Apremilast", "Atorvastatin", "Bisacodyl", "Dexlansoprazole", "Diltiazem", 
            "Edoxaban", "Irbesartan", "Kresoxim-methyl", "Neotame", "Omeprazole", "Tolperisone", "Valaciclovir")

#########################################################################
#read .csv file
abiotic_in <- read_csv("data/abio_full.csv") %>% 
  clean_names() %>%
  select(uchem_id, substance, x4lettercode, experiment, replicate, time_point, conc_nmol) %>%
  filter(!time_point == "-1") %>%
  mutate(ln_conc_nmol = log(conc_nmol)) %>%
  filter(!(substance %in% mi_sub))

# Derivation of k for each replicate
# Model
model <- function(df) lm(ln_conc_nmol ~ time_point, data = df, na.action=na.omit)
lm_summary <- function(mod) summary(mod)
lm_slope <- function(mod) coef(mod)["time_point"]
lm_intercept <- function(mod) coef(mod)["(Intercept)"]
lm_R2 <- function(mod) summary(mod)$r.squared
lm_p <- function(mod) summary(mod)$coefficients["time_point",4]
# Model p-value: If you want to obtain the p-value of the overall regression model, this blog post outlines a function to return the p-value:
# https://stackoverflow.com/questions/5587676/pull-out-p-values-and-r-squared-from-a-linear-regression
# In the case of a simple regression with one predictor, the model p-value and the p-value for the coefficient will be the same. 

abiotic_k <- abiotic_in %>%
  group_by(substance, x4lettercode, experiment) %>%
  reframe(slope = lm_slope(model(pick(ln_conc_nmol, time_point))),
          intercept = lm_intercept(model(pick(ln_conc_nmol, time_point))),
          R2 = lm_R2(model(pick(ln_conc_nmol, time_point))),
          p = lm_p(model(pick(ln_conc_nmol, time_point)))) %>%
  ungroup() %>%
  mutate(k = -slope, 
         t05 = log(2)/k) 

write.csv(abiotic_k, "data/abiotic_k.csv")

