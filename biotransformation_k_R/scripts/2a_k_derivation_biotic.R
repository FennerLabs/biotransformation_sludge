library(tidyverse)
library(readxl) 
library(janitor) 

rm(list = ls())

# Set working directory
setwd("/biotransformation_k_R/")

#########################################################################
#read .csv file
data_in <- read_csv("data/biotic_full.csv") %>% 
  clean_names() %>%
  select(uchem_id, substance, smiles, x4lettercode, location, site, type, replicate, time_point, conc_nmol)

#MPs to be sorted out
mi_sub <- c("Allopurinol", "Asulam", "Benserazide", "Clotrimazole", "Canagliflozin", "Dasatinib", "Dolutegravir", "Gemfibrozil",
            "Hydroxychloroquine", "Lovastatin", "Mesalazine", "Metformin", "Neohesperidin dihydrochalcone", "Nintedanib",
            "Olanzapine", "Piracetam", "Sertraline", "Simvastatin", "Spironolactone", "Terbinafine", "Regorafenib", "Elvitegravir") #MPs with measurement issues (MI)

ab_sub <- c("Acemetacin", "Aliskiren", "Apremilast", "Atorvastatin", "Bisacodyl", "Dexlansoprazole", "Diltiazem", 
            "Edoxaban", "Irbesartan", "Kresoxim-methyl", "Neotame", "Omeprazole", "Tolperisone", "Valaciclovir") #MPs being abiotically transformed (AB)

################################################################################
#select only for activated sludge (asb)
data <- data_in %>%
  filter(!substance %in% c(mi_sub, ab_sub)) %>%       #filter out MI and AB MPs
  filter(!(location %in% c("air", "oli") & time_point == 48)) %>%   #filter out time_point 48 of Fie1
  mutate(loc_batch = paste(location, site, replicate, sep = "_"))

#declare sorption for MPs showing more than 30% sorption (below 7nM) within 24h (t=0-24) in type "sc"
data_sorp <- data %>%
  filter(!(time_point %in% c(48, 72, 96)) & type == "sc") %>%
  group_by(loc_batch, substance) %>%
  mutate(min_conc = min(conc_nmol, na.rm = TRUE)) %>%
  mutate(sorp_control = case_when(min_conc < 7 ~ TRUE,
                                  TRUE ~ FALSE)) %>%
  ungroup() %>%
  select(substance, sorp_control, loc_batch)

data_full <-  left_join(data, data_sorp, by = c("substance", "loc_batch"), multiple ="all") %>%
  unique() %>%
  filter(!(type == "sc"))

#remove MPs per site, which do not have any or just one data point(s), #manual deletion of certain values
data_error <- data_full %>%
  mutate(conc_nmol = case_when(substance == "Cyclamate" & time_point == "24" & loc_batch == "kol_asb_r2" ~ NA,
                               substance == "Levamisole" & loc_batch == "air_asb_r2" ~ NA,
                               TRUE ~ conc_nmol)) %>%
  group_by(substance, location, loc_batch) %>%
  mutate(n = sum(!is.na(conc_nmol))) %>%
  ungroup() %>%
  mutate(comp_loc_batch = paste(substance, loc_batch, sep = "_"),
         comp_loc = paste(substance, location, sep = "_")) %>%
  mutate(ln_conc_nmol = log(conc_nmol))
 
data_MP_error <- data_error %>%
  group_by(substance, loc_batch) %>%
  slice(1)%>%
  filter(n < 2) %>%
  ungroup() %>%
  select(!c(time_point))

###################################################################################
#k derivation
data_for_k <- data_error %>%
  filter(n >= 2)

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

# Derivation of k for each replicate
asb_k <- data_for_k %>%
  group_by(substance, x4lettercode, loc_batch) %>%
  reframe(slope = lm_slope(model(pick(ln_conc_nmol, time_point))),
          intercept = lm_intercept(model(pick(ln_conc_nmol, time_point))),
          R2 = lm_R2(model(pick(ln_conc_nmol, time_point))),
          p = lm_p(model(pick(ln_conc_nmol, time_point)))) %>%
  ungroup() %>%
  mutate(k = -slope, # 1st order rate constant [1/h]
         t05 = log(2)/k) #, # half-life [h]

asb_k_2 <- data_for_k %>%
  group_by(substance, x4lettercode, location) %>%
  reframe(slope = lm_slope(model(pick(ln_conc_nmol, time_point))),
          intercept = lm_intercept(model(pick(ln_conc_nmol, time_point))),
          R2mean = lm_R2(model(pick(ln_conc_nmol, time_point))),
          pmean = lm_p(model(pick(ln_conc_nmol, time_point)))) %>%
  ungroup() %>%
  mutate(kmean = -slope) %>% # 1st order rate constant [1/h]
  select(substance, x4lettercode, location, kmean, R2mean, pmean)
         
asb_k_full1 <- left_join(data_for_k, asb_k,
                   by = c("substance", "x4lettercode", "loc_batch")) %>%
  group_by(substance, comp_loc, loc_batch) %>%
  slice(1) %>%
  ungroup () %>%
  select(!c("time_point", "ln_conc_nmol", "conc_nmol")) 

asb_k_full <- left_join(asb_k_full1, asb_k_2,
                        by = c("substance", "x4lettercode", "location"))

missing_cols <- setdiff(names(asb_k_full), names(data_MP_error))

for (col in missing_cols) {
  data_MP_error[[col]] <- NA}

data_MP_error2 <- data_MP_error[names(asb_k_full)]

asb_combined <- rbind(asb_k_full, data_MP_error2) %>%
  select(!c("type", "comp_loc")) %>%
  rename(n_time_points = n)

substanceselection <- unique(asb_combined$substance)

df_missing_loc <- read_csv("data/namelist_loc_batch.csv") %>%
  clean_names() %>%
  select(!(x1)) %>%
  filter(substance %in% substanceselection)

data_subclass <- read_csv2("data/namelist_cluster.csv") %>%
  clean_names() %>%
  select(uchem_id, substance, x4lettercode, substance_class) %>%
  filter(substance %in% substanceselection)

asb_combined_fullloc <- left_join(df_missing_loc, asb_combined, by = c("uchem_id", "substance", "loc_batch")) %>%
  left_join(data_subclass, by = c("uchem_id", "substance", "x4lettercode")) %>%
  group_by(substance) %>%
  select(!comp_loc_batch) %>%
  mutate(across(c(x4lettercode, substance_class),
                ~ ifelse(is.na(.), first(.[!is.na(.)]), .))) %>%
  mutate(location = word(loc_batch, 1, sep = "\\_"),
         replicate = word(loc_batch, 3, sep = "\\_"))

###################################################################################
#label persistent (kmin) and kmax substances
#label compounds showing less than 10% dissipation (c(t)/c0 = e^-kt = 9/10, t=96h, exclude if k<= -ln(0.9)/96 [h])
#label compounds over kmax -> At least 3 time points with known concentration (more than 10%): k>= -ln(0.1)/2 [h]
asb_label1 <- asb_combined_fullloc %>%
  mutate(kmin = case_when(k <= -log(0.9)/96 ~ TRUE,
                          R2 < 0.8 & k < 0.005 ~ TRUE,
                          TRUE ~ FALSE)) %>%
  mutate(greater_kmax = case_when(k >= -log(0.1)/1 ~ TRUE,
                                  n_time_points <= 2 ~ TRUE,
                                  TRUE ~ FALSE)) %>%
  mutate(kmin_kmean = case_when(kmean <= -log(0.9)/96 ~ TRUE, 
                                R2mean < 0.8 & kmean < 0.005 ~ TRUE,
                                TRUE ~ FALSE),
         greater_kmax_kmean = case_when(kmean >= -log(0.1)/1 ~ TRUE,
                                        n_time_points <= 2 ~ TRUE,
                                        TRUE ~ FALSE)) %>%
  mutate(qualityflag = ifelse(R2mean < 0.8 & pmean > 0.05, TRUE, FALSE))


###################################################################################
#manual correction of k values based on visual ct consultation
asb_label <- asb_label1 %>%
  mutate(across(c(R2, p, k, n_time_points, slope, intercept, t05), ~ case_when(substance == "Indomethacin" & location %in% c("kol", "bir", "oli", "air") ~ NA_real_,
                                                                               substance == "Levamisole" & loc_batch == "air_asb_r2" ~ NA_real_,
                                                                               TRUE ~ .))) %>%
  mutate(across(c(R2, p, slope, intercept, t05), ~ ifelse(greater_kmax == TRUE, NA_real_, .))) %>%
  mutate(greater_kmax = case_when(substance == "Ibuprofen" & location %in% c("kol", "bir") ~ TRUE,
                                  TRUE ~ greater_kmax),
         greater_kmax_kmean = case_when(substance == "Ibuprofen" & location %in% c("kol", "bir") ~ TRUE,
                                  TRUE ~ greater_kmax_kmean),
         kmin = case_when(substance == "Indomethacin" & location %in% c("kol", "bir", "oli", "air") ~ FALSE,
                          substance == "Levamisole" & loc_batch == "air_asb_r2" ~ FALSE, 
                          TRUE ~ kmin),
         kmin_kmean = case_when(substance == "Indomethacin" & location %in% c("kol", "bir", "oli", "air") ~ FALSE,
                          TRUE ~ kmin_kmean))

write_csv(asb_label, "data/asb_tot_all_kderi.csv")


