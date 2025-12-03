library(tidyverse)
library(janitor)
library(readxl)
library(rstatix)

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
                  "Rivaroxaban", "Naloxone", "Levetiracetam", "Abacavir", "Naloxegol", "Doxylamine", 
                  "Rufinamide", "Mirabegron", "Albuterol")

groupIII_var <- c("Tramadol", "Ketamine", "Normorphine", "Gliclazide", "Morphine", "Naproxen", "Ganciclovir", "Darunavir",
                  "Ibuprofen", "Levamisole", "Losartan", "Picoxystrobin", "Chlorotoluron", "Mycophenolic acid", "Carbetamide",
                  "Moclobemide", "Etodolac", "Sucralose", "Tebutam", "Iprovalicarb", "Fexofenadine", "Benzophenone",
                  "Clopidogrel carboxylic acid", "Clomazone",  "Diazepam", "DEET",  "Furosemide", "Pravastatin", "Ketoprofen",
                  "Mecoprop", "Clofibric acid", "Diclofenac", "Pirfenidone", "Acesulfame", "Rosuvastatin")

sub_superfast <- c("Levetiracetam", "Saccharin", "Valsartan", "Tenofovir", "Cyclamate", "Paracetamol", "Caffeine", "Lisinopril", "Mirabegron", "Icaridin")

# Read and write tables - only curated files with the selected substances
data_in <- read_csv("data/data_k_var.csv") %>%
  mutate(technology = case_when(location %in% c("air", "oli") ~ "Celim",
                                location %in% c("bir", "kol") ~ "DeNit",
                                location %in% c("ehr", "alt") ~ "MBBR",
                                TRUE ~ NA)) %>%
  filter(substance %in% c(groupI_persistent, groupII_degr, groupIII_var, sub_superfast)) %>%
  select(x4lettercode, substance, substance_class, location, technology, 
         inf_air, inf_oli, inf_bir, inf_kol, inf_alt, inf_ehr,
         inf_tot_mean, inf_tot_sd, inf_tot_mean_with_loq, logk, var_logk, logktss, var_logktss) %>%
  mutate(group = case_when(substance %in% groupI_persistent ~ "grI",
                           substance %in% groupII_degr ~ "grII",
                           substance %in% groupIII_var ~ "grIII", 
                           TRUE ~ NA))%>%
  group_by(substance)%>%
  mutate(trans = ifelse(var_logktss > 0.4 | inf_tot_mean_with_loq == 1, "cata", "co-meta"),
         varigroup = ifelse(var_logktss > 0.4, "highvar", "lowvar"))%>%
  ungroup()

################################################################################
#Test1 is the mean_inf significant higher in grIII than grII&grI (take out all with Cinf = 1)
dt_test1 <- data_in %>%
  group_by(substance) %>%
  slice(1) %>%
  ungroup() %>%
  select(substance, x4lettercode, inf_tot_mean_with_loq, var_logktss, trans) %>% 
  filter(inf_tot_mean_with_loq < 1) 

#normality test
  dt_test1 %>%
    group_by(trans) %>%
    shapiro_test(inf_tot_mean_with_loq)
#If p < 0.05, the data is not normally distributed, and non-parametric tests are recommended.

#homogeneity test
levene_test(inf_tot_mean_with_loq ~ trans, data = dt_test1)
#If p > 0.05, there are equal variances 

#Choose appropriate significance test (for two groups):
#If both groups are normal & variances are equal → Student's t-test (independent t-test)
#If both groups are normal but variances are unequal → Welch's t-test
#If at least one group is not normal → Wilcoxon rank-sum test (Mann–Whitney U test)

#Choose appropriate significance test (for more than two groups:
#If normal & equal variances: ANOVA
#If normal but unequal variances: Welch's ANOVA
#If not normal: Kruskal–Wallis test

wilcox.test(inf_tot_mean_with_loq ~ trans, data = dt_test1)

################################################################################
#test2: if high_var significantly higher for grIII than others, keep Cinf
dt_test2 <- data_in %>%
  group_by(substance) %>%
  slice(1) %>%
  ungroup() %>%
  select(substance, x4lettercode, inf_tot_mean_with_loq, var_logktss, varigroup) 

#normality test
dt_test2 %>%
  group_by(varigroup) %>%
  shapiro_test(inf_tot_mean_with_loq)
#If p < 0.05, the data is not normally distributed, and non-parametric tests are recommended.

#homogeneity test
levene_test(inf_tot_mean_with_loq ~ varigroup, data = dt_test2)
#If p > 0.05, there are equal variances 

wilcox.test(inf_tot_mean_with_loq ~ varigroup, data = dt_test2)

################################################################################
#test3: if Cinf significantly higher in MBBR than others for all MPs
dt_test3 <- data_in %>%
  select(substance, x4lettercode, inf_tot_mean_with_loq, technology)
  
#normality test
dt_test3 %>%
  group_by(technology) %>%
  shapiro_test(inf_tot_mean_with_loq)
#If p < 0.05, the data is not normally distributed, and non-parametric tests are recommended.

#homogeneity test
levene_test(inf_tot_mean_with_loq ~ technology, data = dt_test3)
#If p > 0.05, there are equal variances 

kruskal.test(inf_tot_mean_with_loq ~ technology, data = dt_test3)

#if p<0.05, one group is significantly different - which one? 
#Post-hoc test (Dunn's test (for kruskal) and Tukey's Honest Significant Difference (HSD) test (for Anova))
#library(FSA)       # for dunnTest
#dunnTest(inf_tot_mean_with_loq ~ technology, data = dt_test3, method = "bonferroni")
#anova_model <- aov(inf_tot_mean_with_loq ~ technology, data = dt_test3)
#TukeyHSD(anova_model)

################################################################################
#test4: if Cinf significantly higher in MBBR than others in groupIII
dt_test4 <- data_in %>%
  filter(group == "grIII") %>%
  select(substance, x4lettercode, inf_tot_mean_with_loq, technology)

#normality test
dt_test4 %>%
  group_by(technology) %>%
  shapiro_test(inf_tot_mean_with_loq)
#If p < 0.05, the data is not normally distributed, and non-parametric tests are recommended.

#homogeneity test
levene_test(inf_tot_mean_with_loq ~ technology, data = dt_test4)
#If p > 0.05, there are equal variances 

kruskal.test(inf_tot_mean_with_loq ~ technology, data = dt_test4)

################################################################################
#test5: only MBBR values, if Cinf significantly higher in groupIII than groupI
dt_test5 <- data_in %>%
  filter(!substance %in% groupII_degr) %>%
  filter(technology == "MBBR") %>%
  select(substance, x4lettercode, inf_tot_mean_with_loq, technology, group)

#normality test
dt_test5 %>%
  group_by(group) %>%
  shapiro_test(inf_tot_mean_with_loq)
#If p < 0.05, the data is not normally distributed, and non-parametric tests are recommended.

#homogeneity test
levene_test(inf_tot_mean_with_loq ~ group, data = dt_test5)
#If p > 0.05, there are equal variances 

wilcox.test(inf_tot_mean_with_loq ~ group, data = dt_test5)

################################################################################
#test6: all tech, if Cinf significantly higher in groupIII than groupI
dt_test6 <- data_in %>%
  filter(!substance %in% groupII_degr) %>%
  select(substance, x4lettercode, inf_tot_mean_with_loq, technology, group)

#normality test
dt_test6 %>%
  group_by(group) %>%
  shapiro_test(inf_tot_mean_with_loq)
#If p < 0.05, the data is not normally distributed, and non-parametric tests are recommended.

#homogeneity test
levene_test(inf_tot_mean_with_loq ~ group, data = dt_test6)
#If p > 0.05, there are equal variances 

wilcox.test(inf_tot_mean_with_loq ~ group, data = dt_test6)

################################################################################
#test7: all tech, if Cinf sigificantly higher in catabolic than persist
dt_test7 <- data_in  %>%
  mutate(test7 = case_when(substance %in% c(groupIII_var, sub_superfast) ~ "cata",
                           substance %in% groupI_persistent~ "persistent",
                           TRUE ~ "out")) %>%
  filter(!test7 == "out") %>%
  select(substance, inf_tot_mean_with_loq, test7)

#normality test
dt_test7 %>%
  group_by(test7) %>%
  shapiro_test(inf_tot_mean_with_loq)
#If p < 0.05, the data is not normally distributed, and non-parametric tests are recommended.

#homogeneity test
levene_test(inf_tot_mean_with_loq ~ test7, data = dt_test7)
#If p > 0.05, there are equal variances 

wilcox.test(inf_tot_mean_with_loq ~ test7, data = dt_test7)
