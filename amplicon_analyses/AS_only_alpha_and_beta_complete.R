library(qiime2R)
library(phyloseq)
library(tidyverse)

# Load all data ----

SVs<-read_qza("dada_results/filtered_no_singleton_table.qza")$data

metadata<-read_q2metadata("metadata_necessary.txt")

# add to metadata info on field campaign and technology
metadata <- metadata %>% 
  mutate(Field_campaign = case_when(
    Location %in% c("Air", "Oli") ~ "Field_1",
    Location %in% c("Bir", "Kol") ~ "Field_2",
    Location %in% c("Alt", "Ehr") ~ "Field_3",
    TRUE ~ NA_character_  # default case, in case Location has any other value
  ),
  Technology = case_when(
    Field_campaign == "Field_1" ~ "Celim",
    Field_campaign == "Field_2" ~ "DeNit",
    Field_campaign == "Field_3" ~ "MBBR",
    TRUE ~ NA_character_  # default case, in case Location has any other value
  ))

taxonomy<-read_qza("silva_tax_classification/taxonomy.qza")$data %>% parse_taxonomy() 
# head(taxonomy)

physeq<-qza_to_phyloseq(
  features="dada_results/filtered_no_singleton_table.qza",
  tree="dada_results/rooted-tree.qza",
  taxonomy="silva_tax_classification/taxonomy.qza",
  metadata = "metadata_necessary.txt"
)

# transform ASV count and extrat only Sites of interest
SV.dataframe <- SVs %>% 
  as.data.frame() %>%
  rownames_to_column("SampleID")

# Focus on AS samples only ----

# Alpha diversity ----
# Shannon ----

# set colors to standard
group.colors <- c("Air" = "blue1", "Oli" = "blue4", "Bir" = "seagreen3", "Kol" = "seagreen4",
                  "Alt" = "orange", "Ehr" = "orange3")


tmp <- read_qza("AS_only_core-metrics-results-5k/shannon_vector.qza")$data %>%
  as.data.frame() %>%
  rownames_to_column("SampleID") %>% # to allow a smooth joining with the metadata
  left_join(metadata) %>%
  filter(Site %in% c("AS")) 

# reorder by field campaign
tmp$Location <- factor(tmp$Location, levels = c("Air", "Oli", "Bir", "Kol", "Alt", "Ehr"))

tmp %>% 
  ggplot(
    aes(
      x=Location, 
      y=shannon_entropy, 
      fill=Location,
      # group=Location, 
      color=Location
    )
  ) +
  # geom_boxplot(outlier.shape = NA) +
  geom_point(size = 6, alpha = 0.75) +
  scale_fill_manual(values = group.colors) +
  scale_color_manual(values = group.colors) + 
  facet_wrap(~Technology, scales = "free_x") + #make a separate plot for each subject
  theme_light()
ggsave(filename = "diversity_plots/AS_shannon_alpha_div_by_Location.png", dpi = 300)
ggsave(filename = "diversity_plots/AS_shannon_alpha_div_by_Location.pdf", dpi = 300)

# Faith ----

read_qza("AS_only_core-metrics-results-5k/faith_pd_vector.qza")$data %>%
  as.data.frame() %>%
  # rownames_to_column("V1") %>% # to allow a smooth joining with the metadata
  rename(SampleID = "V1", Faith_pd = "V2") %>% 
  left_join(metadata) %>%
  filter(Site %in% c("AS")) %>% 
  ggplot(
    aes(
      x=Location, 
      y=Faith_pd, 
      fill=Location,
      # group=Location, 
      color=Location
    )
  ) +
  # geom_boxplot(outlier.shape = NA) +
  geom_point(size = 6) +
  scale_fill_manual(values = group.colors) +
  scale_color_manual(values = group.colors) + 
  facet_wrap(~Technology, scales = "free_x") + 
  theme_light()
ggsave(filename = "diversity_plots/AS_faith_alpha_div_by_Location.png", dpi = 300)
ggsave(filename = "diversity_plots/AS_faith_alpha_div_by_Location.pdf", dpi = 300)

# Observed Features (i.e. number of ASVs)----
read_qza("AS_only_core-metrics-results-5k/observed_features_vector.qza")$data %>%
  as.data.frame() %>%   
  rownames_to_column("SampleID") %>% 
  # to allow a smooth joining with the metadata   
  # rename(SampleID = "V1") %>%    
  left_join(metadata) %>%   
  filter(Site %in% c("AS")) %>%    
  ggplot(
    aes(
      x=Location,
      y=observed_features,
      fill=Location,
      # group=Location,
      color=Location     )   ) +   
  geom_point(size = 6) +   
  scale_fill_manual(values = group.colors) +
  scale_color_manual(values = group.colors) +
  facet_wrap(~Technology, scales = "free_x") +
  theme_light() 
ggsave(filename = "diversity_plots/AS_observed_species_alpha_div_by_Location.png", dpi = 300) 
ggsave(filename = "diversity_plots/AS_observed_species_alpha_div_by_Location.pdf", dpi = 300)

# Composition ----
taxasums<-summarize_taxa(SVs, taxonomy)$Genus

# find the samples to keep:
to_keep <- grep("AS", colnames(taxasums), value = T)

taxasums_necessary <- taxasums %>% select(all_of(to_keep))
# make sample names more readable
colnames(taxasums_necessary) <- gsub("KH6L3_YJ004_16s_0523_23s001536-1-1_Gross_lane1","",colnames(taxasums_necessary))

metadata_necessary <- metadata %>% filter(Site %in% c("AS"))
metadata_necessary$SampleID <- gsub("KH6L3_YJ004_16s_0523_23s001536-1-1_Gross_lane1","",metadata_necessary$SampleID)

# reorder by field campaign
metadata_necessary$Location <- factor(metadata_necessary$Location, levels = c("Air", "Oli", "Bir", "Kol", "Alt", "Ehr"))

# Plot barplots ----
taxa_barplot(taxasums_necessary, metadata_necessary, "Location")

ggsave("composition_plots/barplot.pdf", height=6, width=10, device="pdf", dpi = 300) 

# Beta diversity ----
# Bray-Curtis ----
  
bcurtis<-read_qza("AS_only_core-metrics-results-5k/bray_curtis_pcoa_results.qza")

p1 <- bcurtis$data$Vectors %>% select(SampleID, PC1, PC2) %>% 
  left_join(metadata) %>% 
  filter(Site %in% c("AS")) %>%
  ggplot(aes(x=PC1, y=PC2, color=Location)) + 
  geom_point(alpha=0.75, size = 6, aes(shape = Technology)) + 
  #alpha controls transparency and helps when points are overlapping 
  theme_light() + 
  scale_color_manual(values = group.colors) + 
  xlab(paste("PC1, ", round(bcurtis$data$ProportionExplained$PC1*100, 2), "%",sep = "")) +
  ylab(paste("PC2, ", round(bcurtis$data$ProportionExplained$PC2*100, 2), "%",sep = ""))

ggsave(plot = p1, "diversity_plots/AS_PCoA_reduced_BrayCurtis_PC12.pdf", height=4, width=5, device="pdf", dpi = 300) 
ggsave(plot = p1, "diversity_plots/AS_PCoA_reduced_BrayCurtis_PC12.png", height=4, width=5, device="png", dpi = 300)

p2 <- bcurtis$data$Vectors %>% 
  select(SampleID, PC1, PC3) %>% 
  left_join(metadata) %>% 
  ggplot(aes(x=PC1, y=PC3, color=Location)) + 
  geom_point(alpha=0.75, size = 6, aes(shape = Technology)) + 
  theme_light() + 
  scale_color_manual(values = group.colors) + 
  xlab(paste("PC1, ", round(bcurtis$data$ProportionExplained$PC1*100, 2), "%",sep = "")) +
  ylab(paste("PC3, ", round(bcurtis$data$ProportionExplained$PC3*100, 2), "%",sep = ""))
  
ggsave(plot = p2, "diversity_plots/AS_PCoA_reduced_BrayCurtis_PC13.pdf", height=4, width=5, device="pdf", dpi = 300) 
ggsave(plot = p2, "diversity_plots/AS_PCoA_reduced_BrayCurtis_PC13.png", height=4, width=5, device="png", dpi = 300)

p3 <- bcurtis$data$Vectors %>% 
  select(SampleID, PC2, PC3) %>% 
  left_join(metadata) %>% 
  ggplot(aes(x=PC2, y=PC3, color=Location)) + 
  geom_point(alpha=0.75, size = 6, aes(shape = Technology)) +
  theme_light() + # 
  scale_color_manual(values = group.colors) + 
  xlab(paste("PC2, ", round(bcurtis$data$ProportionExplained$PC2*100, 2), "%",sep = "")) +
  ylab(paste("PC3, ", round(bcurtis$data$ProportionExplained$PC3*100, 2), "%",sep = ""))

ggsave(plot = p3, "diversity_plots/AS_PCoA_reduced_BrayCurtis_PC23.pdf", height=4, width=5, device="pdf", dpi = 300) 
ggsave(plot = p3, "diversity_plots/AS_PCoA_reduced_BrayCurtis_PC23.png", height=4, width=5, device="png", dpi = 300)

# Join all plots
library(patchwork)

layout <- "AA##
           BBCC"

p1 + p2 + p3 + plot_layout(design = layout, guides = 'collect')
ggsave("diversity_plots/AS_PCoA_reduced_BrayCurtis_all.pdf", height=6, width=6, device="pdf", dpi = 300) 
ggsave("diversity_plots/AS_PCoA_reduced_BrayCurtis_all.png", height=6, width=6, device="png", dpi = 300)

# Weighted Unifrac

wunifrac<-read_qza("AS_only_core-metrics-results-5k/weighted_unifrac_pcoa_results.qza")

p4 <- wunifrac$data$Vectors %>% 
  select(SampleID, PC1, PC2) %>% 
  left_join(metadata) %>% 
  ggplot(aes(x=PC1, y=PC2, color=Location)) + 
  geom_point(alpha=0.75, size = 6, aes(shape = Technology)) +
  theme_light() + # 
  scale_color_manual(values = group.colors) + 
  xlab(paste("PC1, ", round(bcurtis$data$ProportionExplained$PC1*100, 2), "%",sep = "")) +
  ylab(paste("PC2, ", round(bcurtis$data$ProportionExplained$PC2*100, 2), "%",sep = ""))
  
ggsave(plot = p4, "diversity_plots/AS_PCoA_reduced_wUnifrac_PC12.pdf", height=4, width=5, device="pdf", dpi = 300) 
ggsave(plot = p4, "diversity_plots/AS_PCoA_reduced_wUnifrac_PC12.png", height=4, width=5, device="png", dpi = 300)

p5 <- wunifrac$data$Vectors %>% 
  select(SampleID, PC1, PC3) %>% 
  left_join(metadata) %>% 
  ggplot(aes(x=PC1, y=PC3, color=Location)) + 
  geom_point(alpha=0.75, size = 6, aes(shape = Technology)) +
  theme_light() + # 
  scale_color_manual(values = group.colors) + 
  xlab(paste("PC1, ", round(bcurtis$data$ProportionExplained$PC1*100, 2), "%",sep = "")) +
  ylab(paste("PC3, ", round(bcurtis$data$ProportionExplained$PC3*100, 2), "%",sep = ""))
  
  
ggsave(plot = p5, "diversity_plots/AS_PCoA_reduced_wUnifrac_PC13.pdf", height=4, width=5, device="pdf", dpi = 300) 
ggsave(plot = p5, "diversity_plots/AS_PCoA_reduced_wUnifrac_PC13.png", height=4, width=5, device="png", dpi = 300)

p6 <- wunifrac$data$Vectors %>% 
  select(SampleID, PC2, PC3) %>% 
  left_join(metadata) %>% 
  ggplot(aes(x=PC2, y=PC3, color=Location)) + 
  geom_point(alpha=0.75, size = 6, aes(shape = Technology)) +
  theme_light() + # 
  scale_color_manual(values = group.colors) + 
  xlab(paste("PC2, ", round(bcurtis$data$ProportionExplained$PC2*100, 2), "%",sep = "")) +
  ylab(paste("PC3, ", round(bcurtis$data$ProportionExplained$PC3*100, 2), "%",sep = ""))
  
ggsave(plot = p6, "diversity_plots/AS_PCoA_reduced_wUnifrac_PC23.pdf", height=4, width=5, device="pdf", dpi = 300) 
ggsave(plot = p6, "diversity_plots/AS_PCoA_reduced_wUnifrac_PC23.png", height=4, width=5, device="png", dpi = 300) 
  
# Join all plots
library(patchwork)

layout <- "AA##
           BBCC"

p4 + p5 + p6 + plot_layout(design = layout, guides = 'collect')
ggsave("diversity_plots/AS_PCoA_reduced_wUnifrac_all.pdf", height=6, width=6, device="pdf", dpi = 300) 
ggsave("diversity_plots/AS_PCoA_reduced_wUnifrac_all.png", height=6, width=6, device="png", dpi = 300)

