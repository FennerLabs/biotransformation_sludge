library(tidyverse)
library(readxl) 
library(janitor) 

rm(list = ls())

# Set working directory
setwd("/biotransformation_k_R/")

#########################################################################
#read .csv file
biotic_full <- read_csv("data/biotic_full.csv") %>% 
  clean_names() %>%
  select(substance, x4lettercode, location, site, type, replicate, time_point, conc_nmol)

MP_sel <- biotic_full %>%
  group_by(substance) %>%
  slice(1) %>%
  ungroup() %>%
  pull(substance)

################################################################################
assign_facet <- function(s, t){
  case_when(str_detect(s, "r1") & t == "bt" ~ "r1_bt",
            str_detect(s, "r2") & t == "bt" ~ "r2_bt",
            str_detect(s, "r1") & t == "sc" ~ "r1_sc",
            str_detect(s, "r2") & t == "sc" ~ "r2_sc")  
}

colors_plot <- c("air" = "blue1", "oli" = "blue4", "bir" = "seagreen3", "kol" = "seagreen4", 
                 "alt" = "orange", "ehr" = "orange3")

for (i in 1:length(MP_sel)) {
  cmp <- biotic_full %>%
    filter(substance == MP_sel[i]) %>%
    mutate(facet = assign_facet(replicate, type) %>% fct_relevel("r1_bt", "r2_bt", "r1_sc", "r2_sc"))
  
  cmp_conc_plot <- ggplot(cmp, aes(x = time_point, y = conc_nmol)) +
    geom_line(aes(color = location, linetype = replicate)) +
    geom_point(aes(color = location, shape = replicate)) +
    labs(x = "time [h]", y = "concentration [nM]", color = "") +
    ylim(0, 15) +
    facet_wrap(~facet) +
    theme_minimal() +
    scale_color_manual(values = colors_plot) +
    ggtitle(biotic_full %>%
              filter(substance == MP_sel[i]) %>%
              pull(substance) %>%
              unique())
  
  ggsave(
    paste0("plots/biotic/tot_conc_time_series/", MP_sel[i], ".png"),
    cmp_conc_plot,
    device = "png",
    dpi = 150,
    units = "px",
    width = 3500,
    height = 3000
  )
}

################################################################################
#ctseries for paper
mi_sub <- c("Allopurinol", "Asulam", "Benserazide", "Clotrimazole", "Canagliflozin", "Dasatinib", "Dolutegravir", "Gemfibrozil",
            "Hydroxychloroquine", "Lovastatin", "Mesalazine", "Metformin", "Neohesperidin dihydrochalcone", "Nintedanib",
            "Olanzapine", "Piracetam", "Sertraline", "Simvastatin", "Spironolactone", "Terbinafine", "Regorafenib")

ab_sub <- c("Acemetacin", "Aliskiren", "Apremilast", "Atorvastatin", "Bisacodyl", "Dexlansoprazole", "Diltiazem", 
            "Edoxaban", "Irbesartan", "Kresoxim-methyl", "Neotame", "Omeprazole", "Tolperisone", "Valaciclovir")

sorp_sub_LOQ <- c("Amlodipine", "Atovaquone", "Bupropion", "Clomipramine", "Diosmin", "Duloxetine", "Efavirenz", "Elvitegravir", 
                  "Entacapone", "Fludioxonil", "Fluoxetine", "Ticlopidine", "Trimipramine", "Clozapine") 

sorp_sub_noBT <- c("Apixaban", "Atomoxetine", "Climbazole", "Cyromazine", "Dextromethorphan", "Febuxostat", "Fenfluramine", "Fipronil", 
                   "Irgarol", "Oseltamivir", "Pantoprazole", "Phenytoin", "Propranolol", "Sulfasalazine")

data_ct_paper <- biotic_full %>%
  filter(!(type == "sc"),
         !(time_point == "-1")) %>%
  group_by(substance, location, time_point) %>%
  mutate(mean_conc = mean(conc_nmol, na.rm = TRUE),
         sd_conc = sd(conc_nmol, na.rm = TRUE)) %>%
  ungroup() %>%
  group_by(substance, location) %>%
  mutate(across(c(mean_conc, sd_conc), ~ ifelse(is.nan(.), NA, .))) %>%
  mutate(mean_norm_max = mean_conc/max(mean_conc, na.rm = TRUE),
         sd_norm_max = sd_conc / max(mean_conc, na.rm = TRUE)) %>%
  ungroup() %>%
  select(x4lettercode, substance, location, replicate, conc_nmol, mean_conc, sd_conc, time_point, mean_norm_max, sd_norm_max) %>%
  filter(!(substance %in% c(ab_sub, sorp_sub_LOQ, sorp_sub_noBT, mi_sub))) %>%
  mutate(location = factor(location, levels = c("air", "oli", "bir", "kol", "alt", "ehr")))

sub_select <- data_ct_paper %>% 
  group_by(substance) %>%
  slice(1) %>%
  pull(substance)

#plot with mean +- sd
for (i in seq_along(sub_select)) {cmp3 <- data_ct_paper %>%
    filter(substance == sub_select[i])
  
  cmp_conc_plot <- ggplot(cmp3, aes(x = time_point, y = mean_conc, color = location)) +
    geom_line() +
    geom_point() +
    geom_errorbar(aes(ymin = mean_conc - sd_conc, ymax = mean_conc + sd_conc), width = 2) +
    labs(x = "Time [h]", y = "Mean Concentration [nM]", color = "") +
    scale_x_continuous(breaks = c(0, 24, 48, 72, 96)) +
    scale_y_continuous(breaks = seq(0, 12, 2), limits = c(0, 12)) +
    theme_minimal() +
    scale_color_manual(values = colors_plot) +
    theme(legend.position = "bottom",
          legend.direction = "horizontal",
          legend.title = element_blank(),
          legend.box = "horizontal") +
    guides(color = guide_legend(nrow = 1, byrow = TRUE)) +
    ggtitle(unique(cmp3$substance))
  
  ggsave(paste0("plots/biotic/mean_conc/", sub_select[i], ".png"),
         cmp_conc_plot,
         device = "png",
         dpi = 150,
         units = "px",
         width = 1200,
         height = 1200)
}

#plot with mean_norm +- sd_norm
for (i in seq_along(sub_select)) {cmp3 <- data_ct_paper %>%
  filter(substance == sub_select[i])

cmp_conc_plot <- ggplot(cmp3, aes(x = time_point, y = mean_norm_max, color = location)) +
  geom_line() +
  geom_point() +
  geom_errorbar(aes(ymin = mean_norm_max - sd_norm_max, ymax = mean_norm_max + sd_norm_max), width = 2) +
  labs(x = "Time [h]", y = "Mean Concentration normated [nM]", color = "") +
  scale_x_continuous(breaks = c(0, 24, 48, 72, 96)) +
  scale_y_continuous(breaks = seq(0, 1.2, 0.2), limits = c(0, 1.2)) +
  theme_minimal() +
  scale_color_manual(values = colors_plot) +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.title = element_blank(),
        legend.box = "horizontal") +
  guides(color = guide_legend(nrow = 1, byrow = TRUE)) +
  ggtitle(unique(cmp3$substance))

ggsave(paste0("plots/biotic/mean_norm/", sub_select[i], ".png"),
       cmp_conc_plot,
       device = "png",
       dpi = 150,
       units = "px",
       width = 1200,
       height = 1200)
}
