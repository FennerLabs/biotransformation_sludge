library(tidyverse)
library(glue)
library(dendextend)
library(readxl)
library(janitor) 
library(RColorBrewer)
library(rstatix)

rm(list = ls())

#Set working directory
setwd("/biotransformation_k_R/")

#functions
to_annotation <- function(df, rownames = "substance") {
  df_ann <- df %>%
    select(-all_of(rownames)) %>%
    as.data.frame()
  rownames(df_ann) <- df %>% pull(rownames)
  return(df_ann)}

to_matrix <- function(df, rownames = "substance") {
  df_mat <- df %>%
    select(-all_of(rownames)) %>%
    as.matrix()
  rownames(df_mat) <- df %>% pull(rownames)
  return(df_mat)}

#define klim: less than 10% dissipation over experiment duration (72h)
klimnum <- -log(0.9)/96
#define kmax: more than 90% dissipation over three time points (2h)
kmaxnum <- -log(0.1)/1
#define validation criteria
R2val <- 0.80
pval <- 0.05

################################################################################
#MPs to be taken out 
mi_sub <- c("Allopurinol", "Asulam", "Benserazide", "Clotrimazole", "Canagliflozin", "Dasatinib", "Dolutegravir", "Gemfibrozil",
            "Hydroxychloroquine", "Lovastatin", "Mesalazine", "Metformin", "Neohesperidin dihydrochalcone", "Nintedanib",
            "Olanzapine", "Piracetam", "Sertraline", "Simvastatin", "Spironolactone", "Terbinafine", "Regorafenib")

ab_sub <- c("Acemetacin", "Aliskiren", "Apremilast", "Atorvastatin", "Bisacodyl", "Dexlansoprazole", "Diltiazem", 
            "Edoxaban", "Irbesartan", "Kresoxim-methyl", "Neotame", "Omeprazole", "Tolperisone", "Valaciclovir")

sorp_sub_LOQ <- c("Amlodipine", "Atovaquone", "Bupropion", "Clomipramine", "Diosmin", "Duloxetine", "Efavirenz", "Elvitegravir", 
                  "Entacapone", "Fludioxonil", "Fluoxetine", "Ticlopidine", "Trimipramine", "Clozapine") 

sorp_sub_noBT <- c("Apixaban", "Atomoxetine", "Climbazole", "Cyromazine", "Dextromethorphan", "Febuxostat", "Fenfluramine", "Fipronil", 
                   "Irgarol", "Oseltamivir", "Pantoprazole", "Phenytoin", "Propranolol", "Sulfasalazine")

#################################################################################
# Read and write tables - only curated files with the selected substances
data_in <- read_csv("data/asb_tot_all_kderi.csv") %>% 
  clean_names() %>%
  group_by(location, substance) %>%
  slice(1) %>%
  ungroup()%>%
  select(!c("slope", "intercept", "t05", "replicate", "r2", "p", "k", "kmin", "greater_kmax", "n_time_points")) %>%
  rename("greater_kmax" = "greater_kmax_kmean",
         "kmin" = "kmin_kmean") %>%
  mutate(koriginal = as.numeric(kmean),
         neg_k = ifelse(koriginal < 0, TRUE, FALSE)) %>%
  mutate(kmean = case_when(greater_kmax ~ kmaxnum, #curated k with thresholds
                           is.na(koriginal) ~ NA,
                           kmin ~ klimnum,
                           qualityflag == TRUE & kmin == FALSE & greater_kmax == FALSE ~ NA,
                           neg_k ~ klimnum,
                           r2mean < 0.8 & pmean > 0.05 ~ NA,
                           TRUE ~ kmean)) %>%
  filter(substance != "Indomethacin") %>%
  filter(!substance %in% c(sorp_sub_noBT, sorp_sub_LOQ, ab_sub, mi_sub)) %>%
  mutate(classification = case_when(substance_class == "n.a." ~ "HI",
                                    substance_class == "Pharmaceutical"~"PH",
                                    substance_class == "Artificial sweetener"~"HI",
                                    substance_class == "Insecticide"~"PE",
                                    substance_class == "Herbicide" ~ "PE",
                                    substance_class == "Personal care" ~ "HI",
                                    substance_class == "Fungicide"~ "PE", 
                                    substance_class == "Antibiotic"~"PH",
                                    is.na(substance_class) ~ "PH",
                                    TRUE ~ NA),
         substance_class = ifelse(classification == "HI", "Household & Industrial Chemical", substance_class))

################################################################################
#read and write additional data
#influent/effluent table
data_infeff <- read_csv("data/inf_eff.csv") %>% 
  clean_names()

#biomass table
data_biomass <- read_csv("data/biomass.csv") %>% 
  clean_names() 
  
data <- data_in %>%
  left_join(data_infeff, by = c("uchem_id", "location")) %>%
  left_join(data_biomass, by = "location") %>%
  mutate(ktss = kmean/tss,
         kafdm = kmean/afdm,
         kfc = kmean/fc) %>%
  mutate(logk = log10(kmean),
         logktss = log10(ktss),
         logkafdm = log10(kafdm),
         logkfc = log10(kfc))
  
################################################################################
#find variance of k, and logk, logktss, logkfc, per substance, ignore NAs
data_var <- data %>%
  group_by(substance) %>%
  mutate(var_logk = sd(logk, na.rm = TRUE),
         var_logktss = sd(logktss, na.rm = TRUE),
         var_logkafdm = sd(logkafdm, na.rm = TRUE), 
         var_logkfc = sd(logkfc, na.rm = TRUE),
         sorption_flag    = sum(sorp_control, na.rm = TRUE) > 3) %>%
  ungroup()

write_csv(data_var, "data/data_k_var.csv")

#################################################################################
#boxplot of logkmean_tss
group_colors <- c("groupI" = "purple4", "groupII" = "grey50", "groupIII" = "chocolate3")

data_box <- data_var %>%
  group_by(substance) %>%
  mutate(logkmeansub = mean(logk, na.rm = TRUE),
         logktsssub = mean(logktss, na.rm = TRUE)) %>%
  ungroup() %>%
  arrange(desc(logkmeansub)) %>%
  arrange(desc(logktsssub)) %>%
  arrange(var_logk) %>%
  arrange(var_logktss) %>%
  mutate(substance_label = paste0(substance, " - ", x4lettercode)) %>%
  mutate(group = case_when(var_logktss > 0.4 ~ "groupIII", 
                           var_logktss <= 0.4 & logktsssub > -2.5 & inf_tot_mean == 1 ~ "groupIII",
                           var_logktss <= 0.4 & logktsssub > -2.5 ~ "groupII",
                           var_logktss <= 0.4 & logktsssub <= -2.5 ~ "groupI",
                           TRUE ~ NA)) %>%
  mutate(group = factor(group, levels = c("groupI", "groupII", "groupIII"))) %>%
  mutate(substance_label_colored = paste0(substance, " - ",
                                          "<span style='color:", group_colors[as.character(group)], 
                                          "'>", x4lettercode, "</span>")) %>%
  mutate(inf_tot_mean_with_loq = ifelse(inf_tot_mean_with_loq > 1, 1, inf_tot_mean_with_loq)) %>%
  mutate(substance_class = ifelse(substance_class %in% c("Industrial Chemical", "Personal care"), 
                                  "Household & Industrial Chemical", substance_class)) %>%
  mutate(substance_class = factor(substance_class, 
                                  levels = c("Pharmaceutical", "Antibiotic", "Household & Industrial Chemical", 
                                             "Artificial sweetener", "Fungicide", "Herbicide", "Insecticide"))) %>%
  mutate(location = factor(location, levels = c("air", "oli", "bir", "kol", "alt", "ehr")))

loc_colors <- c("air" = "blue1", "oli" = "blue4", 
                "bir" = "seagreen3", "kol" = "seagreen4", 
                "alt" = "orange", "ehr" = "orange3")

var_logk_colors <- scales::seq_gradient_pal("white", "darkgreen")(seq(0, 1, length.out = 100))
influent_colors <- scales::seq_gradient_pal("peachpuff", "orangered4")(seq(0,1, length.out = 101))

sub_class_colors <- c("Antibiotic" = "#9370DB", "Pharmaceutical" = "#4B0082",
                      "Household & Industrial Chemical" = "#3333FF", "Fungicide" = "#9ACD32", 
                      "Insecticide" = "#228B22", "Herbicide" = "#669966")

#vertical with logktss and var_logktss and grouping lines
library(ggforce)
library(ggtext)
library(ggnewscale) 

# Get substance order
sub_order <- with(data_box, levels(reorder(substance, var_logktss)))

# Find the positions
pos_top <- which(sub_order == "Rosuvastatin")
pos_tram <- which(sub_order == "Tramadol")
pos_albu  <- which(sub_order == "Albuterol")
pos_down <- which(sub_order == "Ranitidine")
pos_mid <- mean(c(pos_tram, pos_albu))
pos_glic <- which(sub_order == "Gliclazide")
pos_doxy <- which(sub_order == "Doxylamine")

grad <- adjustcolor(grDevices::colorRampPalette(colors = c("purple4", "grey"), alpha = TRUE)(100), alpha.f = 0.3)
grad_mat <- matrix(grad, nrow = 1)

ggplot(data_box, aes(y = reorder(substance_label_colored, var_logktss), x = logktss)) +
  annotate("rect", xmin = -3.75, xmax = 0.5, ymin = pos_top, ymax = pos_mid,
           fill = "chocolate3", alpha = 0.3, color = NA) +
  annotate("rect", xmin = -3.75, xmax = -2.5, ymin = pos_mid, ymax = pos_down,
           fill = "purple4", alpha = 0.4, color = NA) +
  annotation_raster(grad_mat, xmin = -2.5, xmax = 0.5, ymin = pos_mid, ymax = pos_down) +
  geom_boxplot(outlier.shape = NA, fill = "grey", color = "black") +  
  geom_jitter(aes(color = location), width = 0, height = 0.2, alpha = 1, size = 2) +
  stat_summary(fun = "mean", geom = "point", shape = 18, size = 2, color = "white") + 
  geom_segment(aes(x = -2.5, xend = -2.5, y = pos_mid, yend = pos_down), color = "black", 
               linetype = "dashed", size = 1) +
  geom_segment(aes(x = -3.77, xend = 0.5, y = pos_mid, yend = pos_mid), color = "black", 
               size = 1, linetype = "dashed") +
  geom_tile(aes(y = reorder(substance_label_colored, var_logktss), x = -3.8, fill = var_logktss), 
            inherit.aes = FALSE, width = 0.1, height = 1) +  
  scale_color_manual(values = loc_colors) +
  scale_fill_gradientn(colors = var_logk_colors, na.value = "grey", name = "variance") +
  new_scale_fill() +  
  geom_tile(aes(y = reorder(substance_label_colored, var_logktss), x = -3.95, fill = inf_tot_mean_with_loq), 
            inherit.aes = FALSE, width = 0.1, height = 1) +  
  scale_fill_gradientn(colors = influent_colors, na.value = "grey", name = "inf. conc [µg/L]") +  
  new_scale_fill() +
  geom_tile(aes(y = reorder(substance_label_colored, var_logktss), x = -4.1, fill = substance_class), 
            inherit.aes = FALSE, width = 0.1, height = 1) +  
  scale_fill_manual(values = sub_class_colors, na.value = "grey", name = "substance class") +
  labs(y = "Micropollutant", x = "logktss", title = "") +
  scale_x_continuous(breaks = seq(-3.5, 0, by = 0.5)) +
  theme_minimal() +
  theme(axis.text.y = element_markdown(hjust = 1, size = 10),   
        axis.text.x = element_text(size = 10, face = "bold")) +
  coord_cartesian(xlim = c(-4, 0.25)) +
  annotate("text", x = -3.7, y = pos_glic, label = "high var.\n> 0.4", 
           color = "black", size = 2.5, hjust = 0) +
  annotate("text", x = -3.7, y = pos_doxy, label = "low var.\n< 0.4", 
           color = "black", size = 2.5, hjust = 0)

ggsave("plots/main/boxplot_fig3.png",
       plot = last_plot(),  
       width = 30,
       height = 40,
       units = "cm",
       dpi = 300)

######################################################################################
#violinplots
data_inf_violin <- data_var %>%
  mutate(location = factor(location, levels = c("air","oli", "bir", "kol", "alt", "ehr"))) %>%
  mutate(influent_concentration = case_when(location == "air" ~ inf_air,
                               location == "oli" ~ inf_oli,
                               location == "bir" ~ inf_bir,
                               location == "kol" ~ inf_kol,
                               location == "alt" ~ inf_alt,
                               location == "ehr" ~ inf_ehr)) %>%
  filter(!is.na(influent_concentration)) %>%
  mutate(inf_levels = paste0(location, ifelse(influent_concentration >= 1, "_>1ug/L", "_<1ug/L"))) %>%
  select(substance, logk, location, influent_concentration, inf_levels, mean_removal_percent) %>%
  mutate(inf_levels = factor(inf_levels, levels = c("air_>1ug/L", "air_<1ug/L", "oli_>1ug/L", "oli_<1ug/L",
                                                "bir_>1ug/L", "bir_<1ug/L", "kol_>1ug/L", "kol_<1ug/L",
                                                "alt_>1ug/L", "alt_<1ug/L", "ehr_>1ug/L", "ehr_<1ug/L")))

n_inf_levels <- data_inf_violin %>%
  count(inf_levels, name = "n")

ggplot(data = data_inf_violin, aes(x = inf_levels, y = logk, fill = as.factor(location))) +
  geom_violin(position = position_dodge(width = 0.8), trim = FALSE, alpha = 0.75) +
  geom_boxplot(color = "black", fill = NA, width = 0.2, outlier.shape = NA) +
  geom_jitter(color = "black", width = 0.1, size = 1, alpha = 0.7, shape = 1) +  
  stat_summary(fun = "mean", geom = "point", shape = 18, size = 4, color = "white") +  
  scale_fill_manual(name = "Location", values = loc_colors) + 
  labs(x = "Location", y = "logk") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14)) +
  geom_text(data = n_inf_levels, aes(x = inf_levels, y = 2, label = paste0("n = ", n)), 
            inherit.aes = FALSE, color = "black", size = 4, angle = 45, 
            hjust = 0.5)

ggsave("plots/main/Violin_fig1c.png", plot = last_plot(), width = 8, height = 6, dpi = 300)

data_remov <- data_inf_violin %>%
  drop_na(mean_removal_percent) %>%
  group_by(substance) %>%
  add_count(substance, name = "n") %>%
  ungroup() %>%
  group_by(substance, location) %>%
  slice(1)%>%
  ungroup() %>%
  filter(n == 6) %>%
  select(!n)

min_rem <- min(data_remov$mean_removal_percent, na.rm = TRUE)
max_rem <- max(data_remov$mean_removal_percent, na.rm = TRUE)
n_inf_levels <- data_remov %>% count(inf_levels, name = "n") 

ggplot(data = data_remov, aes(x = inf_levels, y = mean_removal_percent, fill = as.factor(location))) +
  geom_violin(position = position_dodge(width = 0.8), trim = FALSE, alpha = 0.75) +
  geom_boxplot(color = "black", fill = NA, width = 0.2, outlier.shape = NA) +
  geom_jitter(color = "black", width = 0.1, size = 1, alpha = 0.7, shape = 1) +  
  stat_summary(fun = "mean", geom = "point", shape = 18, size = 4, color = "white") +  
  scale_fill_manual(name = "Location", values = loc_colors) + 
  labs(x = "Location", y = "removal in %", title = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14)) +
  geom_text(data = n_inf_levels, aes(x = inf_levels, y = 150, label = paste0("n = ", n)), 
            inherit.aes = FALSE, color = "black", size = 4, angle = 45, hjust = 0.5)

ggsave("plots/main/removal_fig1B.png", plot = last_plot(), width = 8, height = 6, dpi = 300)
######################################################################################
library(ggsignif)

#violinplots k vs. ktss vs. kfc
data_violin <- data_var %>%
  mutate(location = factor(location, levels = c("air", "oli", "bir", "kol", "alt", "ehr"))) %>%
  mutate(logk = case_when(kmin ~ min(logk, na.rm = TRUE), greater_kmax ~ max(logk, na.rm = TRUE), TRUE ~ logk),
         logktss_new = case_when(kmin ~ min(logktss, na.rm = TRUE), greater_kmax ~ max(logktss, na.rm = TRUE), TRUE ~ logktss),
         logkfc_new = case_when(kmin ~ min(logkfc, na.rm = TRUE), greater_kmax ~ max(logkfc, na.rm = TRUE), TRUE ~ logkfc))

pairwise_results_logk <- pairwise.wilcox.test(data_violin$logk, data_violin$location, p.adjust.method = "bonferroni")
pairwise_results_logk

significant_pairs_logk <- as.data.frame(pairwise_results_logk$p.value) %>%
  rownames_to_column(var = "Group1") %>%
  pivot_longer(cols = -Group1, names_to = "Group2", values_to = "p_value") %>%
  filter(p_value < 0.05) %>%
  arrange(p_value) %>%
  mutate(signif_label = case_when(p_value < 0.001 ~ "***",
                                  p_value < 0.01  ~ "**",
                                  p_value < 0.05  ~ "*"))

significant_pairs_logk$y_position <- seq(1.75, by = 0.4, length.out = nrow(significant_pairs_logk))

comparisons_logk <- split(significant_pairs_logk[, c("Group1", "Group2")], seq(nrow(significant_pairs_logk)))
comparisons_logk <- lapply(comparisons_logk, unlist)

ggplot(data_violin, aes(x = location, y = logk, fill = location)) +
  geom_violin(position = position_dodge(width = 0.8), trim = FALSE, alpha = 0.75) +  
  geom_boxplot(color = "black", fill = NA, width = 0.2, outlier.shape = NA) +
  geom_jitter(color = "black", width = 0.1, size = 1, alpha = 0.7, shape = 1) +  
  stat_summary(fun = "mean", geom = "point", shape = 18, size = 4, color = "white") +  
  scale_fill_manual(values = loc_colors) +  
  labs(x = "Location", y = "logk") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14)) +
  geom_signif(comparisons = comparisons_logk,
              annotations = significant_pairs_logk$signif_label,
              y_position = significant_pairs_logk$y_position,
              textsize = 4, 
              tip_length = 0.03)

ggsave("plots/SI/Distribution_logk.png", plot = last_plot() , width = 8, height = 6, dpi = 300)

#with logktss
pairwise_results_logktss <- pairwise.wilcox.test(data_violin$logktss, data_violin$location, p.adjust.method = "bonferroni")
pairwise_results_logktss

significant_pairs_logktss <- as.data.frame(pairwise_results_logktss$p.value) %>%
  rownames_to_column(var = "Group1") %>%
  pivot_longer(cols = -Group1, names_to = "Group2", values_to = "p_value") %>%
  filter(p_value < 0.05) %>%
  arrange(p_value) %>%
  mutate(signif_label = case_when(p_value < 0.001 ~ "***",
                                  p_value < 0.01  ~ "**",
                                  p_value < 0.05  ~ "*"))

significant_pairs_logktss$y_position <- seq(1.75, by = 0.4, length.out = nrow(significant_pairs_logktss))

comparisons_logktss <- split(significant_pairs_logktss[, c("Group1", "Group2")], seq(nrow(significant_pairs_logktss)))
comparisons_logktss <- lapply(comparisons_logktss, unlist)

ggplot(data_violin, aes(x = location, y = logktss, fill = location)) +
  geom_violin(position = position_dodge(width = 0.8), trim = FALSE, alpha = 0.75) +  
  geom_boxplot(color = "black", fill = NA, width = 0.2, outlier.shape = NA) +
  geom_jitter(color = "black", width = 0.1, size = 1, alpha = 0.7, shape = 1) +  
  stat_summary(fun = "mean", geom = "point", shape = 18, size = 4, color = "white") +  
  scale_fill_manual(values = loc_colors) +  
  labs(x = "Location", y = "logktss") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14)) +
  geom_signif(comparisons = comparisons_logktss,
              annotations = significant_pairs_logktss$signif_label,
              y_position = significant_pairs_logktss$y_position,
              textsize = 4, 
              tip_length = 0.03)

ggsave("plots/main/Fig2a.png", plot = last_plot(), width = 8, height = 6, dpi = 300)

#############################################################################################
data_vardiff <- data_var %>%
  group_by(substance)%>%
  slice(1) %>%
  ungroup() %>%
  select(substance, var_logk, var_logktss, var_logkafdm, var_logkfc) %>%
  pivot_longer(cols = -substance, names_to = "variance_type", values_to = "variance_value") %>%
  mutate(variance_type = str_remove(variance_type, "^var_"),
         variance_type = ifelse(variance_type == "logkafdm", "logkvss", variance_type),
         variance_type = factor(variance_type, levels = c("logk", "logktss", "logkvss", "logkfc")))

ggplot(data_vardiff, aes(x = variance_type, y = variance_value, fill = variance_type)) +
  geom_violin(position = position_dodge(width = 0.8), trim = FALSE) +  
  geom_boxplot(color = "black", fill = NA, width = 0.2, outlier.shape = NA) +
  geom_jitter(color = "black", width = 0.1, size = 1, alpha = 0.7, shape = 1) +  
  stat_summary(fun = "mean", geom = "point", shape = 18, size = 4, color = "white") +  
  labs(x = "Biomass Normalization", y = "Variance") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14))

ggsave("plots/SI/violin_biomass_norm.png", plot = last_plot(), width = 8, height = 6, dpi = 300)

############################################################################################

