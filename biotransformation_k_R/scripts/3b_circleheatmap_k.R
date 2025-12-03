library(tidyverse)
library(readxl)
library(janitor) 
library(circlize)
library(ComplexHeatmap)
rm(list = ls())

# Set working directory
setwd("/biotransformation_k_R/")

#functions
to_annotation <- function(df, rownames = "x4lettercode") {
  df_ann <- df %>%
    select(-all_of(rownames)) %>%
    as.data.frame()
  rownames(df_ann) <- df %>% pull(rownames)
  return(df_ann)}

to_matrix <- function(df, rownames = "x4lettercode") {
  df_mat <- df %>%
    select(-all_of(rownames)) %>%
    as.matrix()
  rownames(df_mat) <- df %>% pull(rownames)
  return(df_mat)}

#################################################################################
# Read and write tables - only curated files with the selected substances
data_in <- read_csv("data/heatmap_data.csv") %>% 
  clean_names() 

clustermatrix_logk <- data_in %>%
  select(x4lettercode, location, logk) %>%
  pivot_wider(id_cols = x4lettercode, names_from = location, values_from = logk) %>%
  to_matrix()

# Cluster rows
row_dist <- dist(clustermatrix_logk, method = "euclidean")
row_clust <- hclust(row_dist, method = "complete")
row_order <- order.dendrogram(as.dendrogram(row_clust))

# Cluster columns
col_dist <- dist(t(clustermatrix_logk), method = "euclidean")
col_clust <- hclust(col_dist, method = "complete")
col_order <- order.dendrogram(as.dendrogram(col_clust))

# Reorder matrix
clustermatrix_logk_ordered <- clustermatrix_logk[row_order, col_order]

# annotations
annot_var <- data_in %>%
  group_by(x4lettercode) %>%
  slice(1) %>%
  select(x4lettercode, var_logk) %>%
  ungroup() %>%
  to_annotation() %>%
  .[rownames(clustermatrix_logk_ordered), , drop = FALSE]

annot_inf <- data_in %>%
  group_by(x4lettercode) %>%
  slice(1) %>%
  select(x4lettercode, inf_tot_mean_with_loq) %>%
  ungroup() %>%
  to_annotation() %>%
  .[rownames(clustermatrix_logk_ordered), , drop = FALSE] 

annot_SC <- data_in %>%
  group_by(x4lettercode) %>%
  slice(1) %>%
  select(x4lettercode, sorption_flag) %>%
  ungroup() %>%
  rename(SC = sorption_flag) %>%
  mutate(SC = ifelse(SC == TRUE, 1, 0)) %>%
  mutate(SC = ifelse(is.na(SC), 0, SC)) %>%
  to_annotation() %>%
  .[rownames(clustermatrix_logk_ordered), , drop = FALSE] 

annot_BA <- data_in %>%
  group_by(x4lettercode) %>%
  slice(1) %>%
  select(x4lettercode, ba_flag) %>%
  ungroup() %>%
  mutate(ba_flag = ifelse(is.na(ba_flag), FALSE, ba_flag)) %>%
  mutate(ba_flag = ifelse(ba_flag == TRUE, 1, 0)) %>%
  to_annotation() %>%
  .[rownames(clustermatrix_logk_ordered), , drop = FALSE]

# Set colors
col_k <- colorRamp2(c(min(clustermatrix_logk_ordered, na.rm = TRUE), median(clustermatrix_logk_ordered, na.rm = TRUE), max(clustermatrix_logk_ordered, na.rm = TRUE)),
                    c("blue", "#800080", "red"))

col_inf <- colorRamp2(c(min(annot_inf, na.rm = TRUE), max(annot_inf, na.rm = TRUE)), c("peachpuff", "orangered4"))

col_var <- colorRamp2(c(min(annot_var, na.rm = TRUE), max(annot_var, na.rm = TRUE)), c("white", "darkgreen"))

col_SC <- colorRamp2(c(min(annot_SC, na.rm = TRUE), max(annot_SC, na.rm = TRUE)), c("#F5F5F5",  "#722F37"))

col_BA <- colorRamp2(c(min(annot_BA, na.rm = TRUE), max(annot_BA, na.rm = TRUE)), c("#F5F5F5", "#051650"))

# Create groups (3 clusters) based on row clustering
row_clusters <- cutree(row_clust, k = 3)  
row_group <- row_clusters[row_order]    

# Gap setup: 3 groups -> 3 gaps of 5° + one big gap (18°) after last
n_rows <- nrow(clustermatrix_logk_ordered)
group_sizes <- table(row_group)
gap_after <- c(rep(3, length(group_sizes) - 1), 18) 

png("plots/main/circosHM_Fig1a.png", width = 2400, height = 1800, res = 300)
circos.clear()
circos.par(gap.after = gap_after)

# Plot heatmap with column clusters as sectors and row clusters as split
circos.heatmap(clustermatrix_logk_ordered,
               col = col_k,
               rownames.side = "outside",
               split = row_group,
               track.height = 0.2)

circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 3) { 
  cn = colnames(clustermatrix_logk_ordered)
  n = length(cn)
  circos.text(rep(CELL_META$cell.xlim[2], n) + convert_x(11, "mm"), 
              n:1 - 0.4, cn, 
              cex = 0.5, adj = c(0, 0.5), facing = "inside")}}, bg.border = NA)

circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 3) {
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
                CELL_META$cell.xlim[2] + convert_x(10, "mm"), 2,
                col = "blue", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(5, "mm"), 1,
                "Celim", cex = 0.5, facing = "inside")
    
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 2,
                CELL_META$cell.xlim[2] + convert_x(10, "mm"), 4,
                col = "green4", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(5, "mm"), 3,
                "DeNit", cex = 0.5, facing = "inside")
    
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 4,
                CELL_META$cell.xlim[2] + convert_x(10, "mm"), 6,
                col = "orange", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(5, "mm"), 5,
                "MBBR", cex = 0.5, facing = "inside")}}, bg.border = NA)

circos.heatmap(annot_inf, col = col_inf,
              track.height = 0.02)
circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 3) { 
    circos.text(CELL_META$cell.xlim[2] + convert_x(4, "mm"), 0.5,
                "Cinf", cex = 0.5, facing = "inside")}}, bg.border = NA)

circos.heatmap(annot_BA, col = col_BA, track.height = 0.02)
circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 3) { 
    circos.text(CELL_META$cell.xlim[2] + convert_x(4, "mm"), 0.5,
                "BA", cex = 0.5, facing = "inside")}}, bg.border = NA)

circos.heatmap(annot_SC, col = col_SC, track.height = 0.02)
circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 3) { 
    circos.text(CELL_META$cell.xlim[2] + convert_x(4, "mm"), 0.5,
                "SC", cex = 0.5, facing = "inside")}}, bg.border = NA)

circos.heatmap(annot_var, col = col_var, track.height = 0.02, dend.side = "inside")
circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 3) { 
    circos.text(CELL_META$cell.xlim[2] + convert_x(4, "mm"), 5.5,
                "sd(logk)", cex = 0.5, facing = "inside")}}, bg.border = NA)

# Add legends to the right
lgd1 <- Legend(title = "logK", col_fun = col_k)
lgd2 <- Legend(title = "Cinf [ug/L]", col_fun = col_inf)
lgd3 <- Legend(title = "sd(logK)", col_fun = col_var)

draw(packLegend(lgd1, lgd2, lgd3, direction = "vertical"), 
     x = unit(1, "npc") - unit(5, "mm"), 
     y = unit(1, "npc") - unit(10, "mm"), 
     just = c("right", "top"))

circos.clear()
dev.off()

