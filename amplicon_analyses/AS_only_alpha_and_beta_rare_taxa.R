library(qiime2R)
library(phyloseq)
library(tidyverse)

# Load all data ----

SVs<-read_qza("dada_results/filtered_no_singleton_table.qza")$data

metadata<-read_q2metadata("metadata.txt")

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
      color=Location
    )
  ) +
  # geom_boxplot(outlier.shape = NA) +
  geom_point(size = 6, alpha = 0.75) +
  scale_fill_manual(values = group.colors) +
  scale_color_manual(values = group.colors) + 
  facet_wrap(~Technology, scales = "free_x") + #make a separate plot for each subject
  theme_light()
#ggsave(filename = "diversity_plots/AS_shannon_alpha_div_by_Location.png", dpi = 300)
#ggsave(filename = "diversity_plots/AS_shannon_alpha_div_by_Location.pdf", dpi = 300)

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
#ggsave(filename = "diversity_plots/AS_faith_alpha_div_by_Location.png", dpi = 300)
#ggsave(filename = "diversity_plots/AS_faith_alpha_div_by_Location.pdf", dpi = 300)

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
      color=Location     )   ) +   
  geom_point(size = 6) +   
  scale_fill_manual(values = group.colors) +
  scale_color_manual(values = group.colors) +
  facet_wrap(~Technology, scales = "free_x") +
  theme_light() 
#ggsave(filename = "diversity_plots/AS_observed_species_alpha_div_by_Location.png", dpi = 300) 
#ggsave(filename = "diversity_plots/AS_observed_species_alpha_div_by_Location.pdf", dpi = 300)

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

# Now filter by rare taxa based on relative abundance
taxasums_necessary <- taxasums %>%
  select(all_of(to_keep))

proptax <- sweep(taxasums_necessary, 2, colSums(taxasums_necessary), '/')

raretax <- proptax %>%
  rownames_to_column("id") %>%
  rowwise() %>% # Treat operations as row-by-row
  filter(!if_any(where(is.numeric), ~ .x > 0.05)) %>% # filter by rare taxa # 0.01 was also run
  filter(!if_all(where(is.numeric), ~ .x == 0)) # Filter out any rowSums which are 0

tax_for_bray <- raretax %>%
  dplyr::select(-1)
rownames(tax_for_bray) <- raretax$id

# Do the Bray-Curtis analysis for only the rare taxa
dist_method <- "bray"
dist_mat <-  t(tax_for_bray) %>%
  vegan::vegdist(method = dist_method)

#Compute pcoa
pcoa <- ape::pcoa(dist_mat)
pcoa_dat <- pcoa_plot_dat <- tibble::tibble(SampleID  = rownames(pcoa$vectors), PC1 = pcoa$vectors[,1], PC2 = pcoa$vectors[,2]) %>%
  dplyr::left_join(metadata, by = c("SampleID"))

p0 <-  ggplot(data = pcoa_dat, aes(x=PC1, y=PC2, color=Location)) + 
  geom_point(alpha=0.75, size = 6, aes(shape = Technology)) + 
  #alpha controls transparency and helps when points are overlapping 
  theme_light() + 
  scale_color_manual(values = group.colors) + 
  ggplot2::labs(x = paste0("PC1 (", as.character(round(pcoa$values$Relative_eig[1]*100, 1)), " %)"),
                y = paste0("PC2 (", as.character(round(pcoa$values$Relative_eig[2]*100, 1)), " %)")) 
p0
#ggsave(plot = p0, "diversity_plots/AS_PCoA_raretax_5percent_BrayCurtis_PC12.pdf", height=4, width=5, device="pdf", dpi = 300) 
#ggsave(plot = p0, "diversity_plots/AS_PCoA_raretax_5percent_BrayCurtis_PC12.png", height=4, width=5, device="png", dpi = 300)

# Extract sample coordinates for the first two axes (PCo1 and PCo2)
sample_scores <- pcoa$vectors[, 1:2]
feature_data <- t(tax_for_bray)
feature_correlations <- cor(feature_data, sample_scores, method = "pearson") 

# Convert to a data frame for analysis and plotting
loadings_df <- as.data.frame(feature_correlations)
colnames(loadings_df) <- c("PCo1_r", "PCo2_r")

# --- Analyze PCo1 importance ---
PCo1_importance <- loadings_df %>%
  dplyr::mutate(
    Feature = rownames(.),
    Abs_PCo1_r = abs(PCo1_r),
  ) %>%
  dplyr::arrange(dplyr::desc(PCo1_r)) %>%
    head(10) # Get the top 10 most influential positive features
PCo1_importance

write_csv(PCo1_importance, "output/top10_loadings.csv")

