library(tidyverse)
library(glue)
library(ggpattern)
library(readxl) 
library(janitor)

rm(list = ls())

# Set working directory
setwd("/biotransformation_k_R/")

loc_colors <- c("air" = "blue1", "oli" = "blue4", 
                "bir" = "seagreen3", "kol" = "seagreen4", 
                "alt" = "orange", "ehr" = "orange3")

loc_order <- c("air", "oli", "bir", "kol", "alt", "ehr")
reactor_order <- c("bt", "bc", "sc") 
loc_rep_order <- c("air_r1", "air_r2", "oli_r1", "oli_r2", "bir_r1", "bir_r2",
                   "kol_r1", "kol_r2", "alt_r1", "alt_r2", "ehr_r1", "ehr_r2")

# Read and write tables - only curated files with the selected substances
data_in_k <- read_csv("data/asb_tot_all_kderi.csv") %>%
  clean_names()

data_in_tss <- read_xlsx("data/all_biomass_asb.xlsx") %>%
  clean_names() %>%
  select(loc_batch, tss_gl_0, tss_gl_48, tss_gl_96) %>%
  mutate(reactor = word(loc_batch, 4, sep = "\\_"),
         location = word(loc_batch, 1, sep = "\\_"),
         replicate = word(loc_batch, 3, sep = "\\_"),
         loc_rep = paste(location, replicate, sep = "_")) %>%
  pivot_longer(cols = starts_with("tss_gl_"), 
               names_to = "timepoint", 
               names_prefix = "tss_gl_", 
               values_to = "tss_gl") %>%
  mutate(tss_gl = round(tss_gl, 2)) %>%
  mutate(location = factor(location, levels = loc_order),
         reactor = factor(reactor, levels = reactor_order),
         loc_rep = factor(loc_rep, levels = loc_rep_order))

data_in_afdm <- read_xlsx("data/all_biomass_asb.xlsx") %>%
  clean_names() %>%
  select(loc_batch, afdm_g_l_0, afdm_g_l_48, afdm_g_l_96) %>%
  mutate(reactor = word(loc_batch, 4, sep = "\\_"),
         location = word(loc_batch, 1, sep = "\\_"),
         replicate = word(loc_batch, 3, sep = "\\_"),
         loc_rep = paste(location, replicate, sep = "_")) %>%
  pivot_longer(cols = starts_with("afdm_g_l_"), 
               names_to = "timepoint", 
               names_prefix = "afdm_g_l_", 
               values_to = "afdm_gl") %>%
  mutate(afdm_gl = round(afdm_gl, 2)) %>%
  mutate(location = factor(location, levels = loc_order),
         reactor = factor(reactor, levels = reactor_order),
         loc_rep = factor(loc_rep, levels = loc_rep_order))

data_in_pH <- read_xlsx("data/all_biomass_asb.xlsx") %>%
  clean_names() %>%
  select(loc_batch, p_h_0, p_h_48, p_h_96) %>%
  mutate(reactor = word(loc_batch, 4, sep = "\\_"),
         location = word(loc_batch, 1, sep = "\\_"),
         replicate = word(loc_batch, 3, sep = "\\_"),
         loc_rep = paste(location, replicate, sep = "_")) %>%
  pivot_longer(cols = starts_with("p_h_"), 
               names_to = "timepoint", 
               names_prefix = "p_h_", 
               values_to = "pH") %>%
  mutate(pH = round(as.numeric(pH), 2)) %>%
  mutate(location = factor(location, levels = loc_order),
         reactor = factor(reactor, levels = reactor_order),
         loc_rep = factor(loc_rep, levels = loc_rep_order)) %>%
  mutate(timepoint = ifelse(timepoint == "0", "-1", timepoint))

data_in_OD <- read_xlsx("data/all_biomass_asb.xlsx") %>%
  clean_names() %>%
  select(loc_batch, od) %>%
  mutate(location = word(loc_batch, 1, sep = "\\_")) %>%
  group_by(location) %>%
  slice(1) %>%
  select(location, od)
  
data_in_fc <- read_xlsx("data/all_biomass_asb.xlsx") %>%
  clean_names() %>%
  mutate(reactor = word(loc_batch, 4, sep = "\\_"),
         location = word(loc_batch, 1, sep = "\\_"),
         replicate = word(loc_batch, 3, sep = "\\_"),
         loc_rep = paste(location, replicate, sep = "_")) %>%
  rename(icc_nl_0 = icc_n_l_1_0,
         icc_nl_48 = icc_n_l_1_48,
         icc_nl_96 = icc_n_l_1_96) %>%
  select(reactor, location, replicate, icc_nl_0, icc_nl_48, icc_nl_96) %>%
  pivot_longer(cols = starts_with("icc_nl_"), 
               names_to = "timepoint", 
               names_prefix = "icc_nl_", 
               values_to = "icc_nl") %>%
  mutate(icc_nl = round(icc_nl, 0)) %>%
  mutate(location = factor(location, levels = loc_order),
         reactor = factor(reactor, levels = reactor_order))

data_a <- left_join(data_in_fc, data_in_afdm, by = c("location", "reactor", "replicate", "timepoint"))
data <- left_join(data_a, data_in_tss, by = c("location", "reactor", "replicate", "timepoint", "loc_batch", "loc_rep"))

data_mean <- data %>%
  group_by(location, reactor, timepoint) %>%
  mutate(icc_mean = mean(icc_nl),
         icc_sd = sd(icc_nl),
         afdm_mean = mean(afdm_gl),
         afdm_sd = sd(afdm_gl),
         tss_mean = mean(tss_gl),
         tss_sd = sd(tss_gl)) %>%
  slice(1) %>%
  ungroup() %>%
  select(!c("replicate", "loc_rep", "afdm_gl", "tss_gl", "icc_nl", "loc_batch")) %>%
  mutate(timepoint = ifelse(timepoint == 0, -1, timepoint))

#############################################################################
#create barplot for VSS
ggplot(data_mean, aes(x = location, y = afdm_mean, fill = location, pattern = reactor)) +
  geom_bar_pattern(stat = "identity",
                   position = position_dodge(width = 0.9), 
                   color = "black",          
                   alpha = 0.75,             
                   pattern_fill = "black",   
                   pattern_alpha = 1) +
  geom_errorbar(aes(ymin = afdm_mean - afdm_sd, ymax = afdm_mean + afdm_sd),
                position = position_dodge(width = 0.9), width = 0.5, color = "black") +
  facet_wrap(~timepoint, scales = "free", ncol = 3) +
  scale_fill_manual(values = loc_colors) +
  scale_pattern_manual(values = c("bt" = "none", "bc" = "stripe", "sc" = "circle")) +
  scale_y_continuous(breaks = c(0, 1, 2, 3), limits = c(0, 3.5)) +
  theme_minimal() +
  labs(x = "Location", y = "VSS [g/L]", fill = "Location", pattern = "Reactor") +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid = element_line(color = "lightgrey", linewidth = 0.15))

ggsave("plots/SI/VSS_barplot.png", plot = last_plot(), width = 10, height = 6, dpi = 150)

#create barplot for TSS
ggplot(data_mean, aes(x = location, y = tss_mean, fill = location, pattern = reactor)) +
  geom_bar_pattern(stat = "identity",
                   position = position_dodge(width = 0.9), 
                   color = "black",          
                   alpha = 0.75,             
                   pattern_fill = "black",   
                   pattern_alpha = 1) +
  geom_errorbar(aes(ymin = tss_mean - tss_sd, ymax = tss_mean + tss_sd),
                position = position_dodge(width = 0.9), 
                width = 0.25, color = "black") +
  facet_wrap(~timepoint, scales = "free", ncol = 3) +
  scale_fill_manual(values = loc_colors) +
  scale_pattern_manual(values = c("bt" = "none", "bc" = "stripe", "sc" = "circle")) +
  scale_y_continuous(breaks = c(0, 1, 2, 3, 4, 5), limits = c(0, 5)) +
  theme_minimal() +
  labs(x = "Location",
       y = "TSS [g/L]",
       fill = "Location",
       pattern = "Reactor") +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid = element_line(color = "lightgrey", linewidth = 0.15))

ggsave("plots/SI/TSS_barplot.png", plot = last_plot() , width = 10, height = 6, dpi = 150)

#create barplot with FC
ggplot(data_mean, aes(x = location, y = icc_mean, fill = location, pattern = reactor)) +
  geom_bar_pattern(stat = "identity",
                   position = position_dodge(width = 0.9), 
                   color = "black",          
                   alpha = 0.75,             
                   pattern_fill = "black",   
                   pattern_alpha = 1) +
  geom_errorbar(aes(ymin = icc_mean - icc_sd, ymax = icc_mean + icc_sd),
                position = position_dodge(width = 0.9), 
                width = 0.25, color = "black") +
  facet_wrap(~timepoint, scales = "free", ncol = 3,
             labeller = labeller(timepoint = function(x) ifelse(x == "-1", "0", x))) +
  scale_fill_manual(values = loc_colors) +
  scale_pattern_manual(values = c("bt" = "none", "bc" = "stripe", "sc" = "circle")) +
  scale_y_continuous(limits = c(0, 300000)) +
  theme_minimal() +
  labs(x = "Location",
       y = "ICC [intact cells/nL]",
       fill = "Location",
       pattern = "Reactor") +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid = element_line(color = "lightgrey", linewidth = 0.15))

ggsave("plots/SI/ICC_barplot.png", plot = last_plot() , width = 10, height = 6, dpi = 150)

#create barplot with FC_2
ggplot(data_mean, aes(x = location, y = icc_mean, fill = location, pattern = timepoint)) +
  geom_bar_pattern(stat = "identity",
                   position = position_dodge(width = 0.9), 
                   color = "black",          
                   alpha = 0.75,             
                   pattern_fill = "black",   
                   pattern_alpha = 1) +
  geom_errorbar(aes(ymin = icc_mean - icc_sd, ymax = icc_mean + icc_sd),
                position = position_dodge(width = 0.9), 
                width = 0.25, color = "black") +
  facet_wrap(~reactor, scales = "free", ncol = 3) +
  scale_fill_manual(values = loc_colors) +
  scale_pattern_manual(values = c("-1" = "none", "48" = "stripe", "96" = "circle")) +
  scale_y_continuous(limits = c(0, 300000)) +
  theme_minimal() +
  labs(x = "Location",
       y = "ICC [intact cells/nL]",
       fill = "Location",
       pattern = "Time Point") +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid = element_line(color = "lightgrey", linewidth = 0.15))

ggsave("plots/SI/ICC_barplot_2.png", plot = last_plot(), width = 10, height = 6, dpi = 150)

#scatterplot TSS/VSS vs. ICC
ggplot(data_mean %>% filter(reactor == "bt" & timepoint == "-1"), 
                               aes(x = icc_mean, color = location)) + 
  geom_point(aes(y = tss_mean), size = 4) + 
  geom_point(aes(y = afdm_mean), size = 4, shape = 15) +  
  scale_color_manual(values = loc_colors) +
  labs(x = "ICC [cells/nL]", 
       y = "TSS [g/L] (circle) - VSS [g/L] (square)") + 
  theme_minimal()

ggsave("plots/SI/scatter_TSS_VSSvsICC.png", plot = last_plot(), width = 8, height = 6, dpi = 150)

#pH plot
data_pH <- data_in_pH %>%
  group_by(location, reactor, timepoint) %>%
  mutate(pH_mean = mean(pH, na.rm = TRUE),
         pH_sd = sd(pH, na.rm = TRUE)) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(pH_mean = ifelse(pH_mean == "NaN", NA, pH_mean),
         pH_sd = ifelse(pH_sd == "NaN", NA, pH_sd)) %>%
  select(location, reactor, timepoint, pH_mean, pH_sd)

ggplot(data_pH, aes(x = location, y = pH_mean, fill = location, pattern = timepoint)) +
  geom_bar_pattern(stat = "identity",
                   position = position_dodge(width = 0.9), 
                   color = "black",          
                   alpha = 0.75,             
                   pattern_fill = "black",   
                   pattern_alpha = 1) +
  geom_errorbar(aes(ymin = pH_mean - pH_sd, ymax = pH_mean + pH_sd),
                position = position_dodge(width = 0.9), 
                width = 0.25, color = "black") +
  facet_wrap(~reactor, scales = "free", ncol = 3) +
  scale_fill_manual(values = loc_colors) +
  scale_pattern_manual(values = c("-1" = "none", "48" = "stripe", "96" = "circle")) +
  scale_y_continuous(breaks = c(0, 2, 4, 6, 8), limits = c(0, 9)) +
  theme_minimal() +
  labs(x = "Location",
       y = "pH",
       fill = "Location",
       pattern = "timepoint") +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid = element_line(color = "lightgrey", linewidth = 0.15))

ggsave("plots/SI/pH_barplot.png", plot = last_plot(), width = 10, height = 6, dpi = 150)
######################################################################################
