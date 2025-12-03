library(tidyverse)
library(readxl) 
library(janitor) 

rm(list = ls())

# Set working directory
setwd("/biotransformation_k_R/")

########################################################################
#MP showing Measurement Issues
mi_sub <- c("Allopurinol", "Asulam", "Benserazide", "Clotrimazole", "Canagliflozin", "Dasatinib", "Dolutegravir", "Gemfibrozil",
            "Hydroxychloroquine", "Lovastatin", "Mesalazine", "Metformin", "Neohesperidin dihydrochalcone", "Nintedanib",
            "Olanzapine", "Piracetam", "Sertraline", "Simvastatin", "Spironolactone", "Terbinafine", "Regorafenib")

#read tables
abio_full <- read_csv("data/abio_full.csv") %>% 
  clean_names() %>%
  filter(!substance %in% mi_sub) %>%
  filter(!(time_point == "-1"))

MP_sel <- abio_full %>%
  group_by(substance) %>%
  slice(1) %>%
  ungroup() %>%
  pull(substance)

########################################################################
#plot concentration time series per experiment
assign_facet <- function(s){
  case_when(str_detect(s, "Evianlight") ~ "abiotic_light",
            str_detect(s, "Eviandark")  ~ "abiotic_dark")}

colors_plot <- c( "Evianlight" = "seagreen4", "Eviandark" = "deepskyblue4")

for (i in 1:length(MP_sel)) {
  cmp <- abio_full %>%
    filter(substance == MP_sel[i]) %>% 
    mutate(facet = assign_facet(experiment) %>% fct_relevel("abiotic_light", "abiotic_dark"))
  
  cmp_conc_plot <- ggplot(cmp, aes(x = time_point, y = conc_nmol)) +
    geom_line(aes(color = experiment, linetype = replicate)) +
    geom_point(aes(color = experiment, shape = replicate)) +
    labs(x = "time [h]", y = "concentration [nM]", color = "") +
    ylim(0,15)+
    facet_wrap(~facet) +
    theme_minimal() +
    scale_color_manual(values = colors_plot) +
    ggtitle(abio_full %>%
              filter(substance == MP_sel[i]) %>%
              pull(substance) %>%
              unique())
  
  ggsave(paste0("plots/abio/per_exp/", MP_sel[i], ".png"),
         cmp_conc_plot,
         device = "png",
         dpi = 150,
         units = "px",
         width = 3500,
         height = 2000)
}

########################################################################
#plot concentration time series in replicates
data_ctseries_rep <- abio_full %>%
  group_by(substance, experiment, time_point) %>%
  mutate(mean_conc = mean(conc_nmol),
         stdv_conc = sd(conc_nmol)) %>%
  slice(1)%>%
  select(!c(replicate, experiment_replicate, experiment_replicate_time_point)) %>%
  ungroup

for (i in 1:length(MP_sel)) {
  cmp2 <- data_ctseries_rep %>%
    filter(substance == MP_sel[i]) 
  
  cmp_conc_plot <- ggplot(cmp2, aes(x = time_point, y = mean_conc)) +
    geom_line(aes(color = experiment)) +
    geom_point(aes(color = experiment)) +
    geom_errorbar(aes(color = experiment, ymin = mean_conc - stdv_conc, ymax = mean_conc + stdv_conc), width = 2) +
    labs(x = "time [h]", y = "mean concentration [nM]", color = "") +
    ylim(0,15) +
    theme_minimal() +
    scale_color_manual(values = colors_plot) +
    ggtitle(data_ctseries_rep %>%
              filter(substance == MP_sel[i]) %>%
              pull(substance) %>%
              unique())
  
  ggsave(paste0("plots/abio/per_repl/", MP_sel[i], ".png"),
         cmp_conc_plot,
         device = "png",
         dpi = 150,
         units = "px",
         width = 1500,
         height = 1500)
}
