rm(list = ls(all.names = TRUE)) # will clear all objects including hidden objects
options(stringsAsFactors = F) 
#Load packages
#remotes::install_github("omnideconv/immunedeconv")

library(R.utils) #R utility functions
library(dplyr) #data wrangling 
library(ggplot2) #plotting
library(tidyr) #tidy data
library(tibble) #tibble objects
library(RColorBrewer) #color palette
library(immunedeconv) #Cibersort


project = "ccrtegs6/Jambore_2025"
working_dir = paste0("/data/CCRCCDI/analysis/",project,"/analysis_CIBERSORT_all")

setwd(working_dir)
getwd()
list.files(working_dir)
input_path = "01_input"
metadata_dir = "02_metadata_summary"
preprocess_path = "03_output_QC"
cibersort_dir = "05_immunedeconv_output"
dir.create(cibersort_dir,showWarnings = F,recursive = T)

getwd()


color_palette = c("#1B9E77" ,"#738040", "#fc8d62", "#C5A07A" ,"#979EC1", "#9B58A5", "#D03792", "#DB98AE", "navy", "#7FA718", "#a50026", "#DDA305",
                  "#40e0d0", "#FFED6F", "#CCEBC5", "#666666","#1f78b4")

#CIBERSORT
# To use CIBERSORT with immunedeconv package, need to register on cibersort website, obtain a license, and download the CIBERSORT source code.
# The source code package contains two files, which are required:
# CIBERSORT.R and LM22.txt
set_cibersort_binary(file.path(working_dir,"scripts/Maxwell_Zenodo/TCGA/Cibersort/CIBERSORT/CIBERSORT.R"))
set_cibersort_mat(file.path(working_dir, "scripts/Maxwell_Zenodo/TCGA/Cibersort/CIBERSORT/LM22.txt"))

# load TPM or CPM data
tpm_counts =  read.table(file.path(preprocess_path,"RSEM.genes.TPM.48samples_filtered.txt" ), header = TRUE,sep="\t") %>%
  dplyr::rename(gene = symbol) %>%
  filter(!grepl("^ENSG", gene))

dim(tpm_counts)
tpm_counts[1:5,1:5]

#tpm_counts[,-1]
dim(tpm_counts)
tpm_counts_used = tpm_counts[,-1]  %>%                 # gene column required
  as.data.frame(check.names = FALSE)        # keep sample names as-is

#keep only the highest expressed gene for duplicated gene name
tpm_counts_used <- tpm_counts_used %>%
  mutate(.expr = rowSums(across(-gene), na.rm = TRUE)) %>%   # or rowMeans(...)
  group_by(gene) %>%
  slice_max(.expr, n = 1, with_ties = FALSE) %>%             # keep 1 row per gene
  ungroup() %>%
  select(-.expr) %>%                 # gene column required
  as.data.frame(check.names = FALSE) 
dim(tpm_counts_used )
rownames(tpm_counts_used ) = tpm_counts_used$gene
num_cols <- setdiff(names(tpm_counts_used), "gene")
tpm_counts_used[num_cols] <- lapply(tpm_counts_used[num_cols], function(x) as.numeric(as.character(x)))
tpm_counts_used = tpm_counts_used[,-1]
colnames(tpm_counts_used)

#run cibersort from immunedeconv
tpm_cibersort_result <- deconvolute(tpm_counts_used, method =  "cibersort",arrays = FALSE,  perm=100)
tpm_cibersort_result 
write.table(tpm_cibersort_result , file.path(cibersort_dir,"immunedeconv_CIBERSORT_results.csv"),
            row.names = F, quote = F,sep = ",")
dim(tpm_cibersort_result)
#run cibersort from CIBERSORT
source(file.path(working_dir,"scripts/Maxwell_Zenodo/TCGA/Cibersort/CIBERSORT/CIBERSORT.R"))
tpm_cibersort_result_new = CIBERSORT(sig_matrix = file.path(working_dir,"scripts/Maxwell_Zenodo/TCGA/Cibersort/CIBERSORT/LM22.txt"),
                                     mixture_file = "03_output_QC/RSEM.genes.TPM.48samples_filtered_forCIBERSORT.txt",  perm = 100,QN = FALSE)

tpm_cibersort_result_new_new = as.data.frame(tpm_cibersort_result_new) %>%
  rownames_to_column(var="Sample")
dim(tpm_cibersort_result_new_new )
write.table(tpm_cibersort_result_new_new, file.path(cibersort_dir,"CIBERSORT_results.csv"),
            row.names = F, quote = F,sep = ",")

#run ESTIMATE to get immune/stromal proportion, tumor purity
dim(tpm_counts_used)
tpm_estimate = immunedeconv::deconvolute_estimate(tpm_counts_used)
tpm_estimate.t = as.data.frame(t(tpm_estimate))
tpm_estimate.t[tpm_estimate.t$TumorPurity<0.7,]


# install.packages("ComplexHeatmap")
#####newplot
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tibble)
library(grid)

df <- tpm_estimate.t %>%
  as.data.frame() %>%
  rownames_to_column("sample") %>%
  arrange(TumorPurity)
write.table(df,file.path(cibersort_dir,"immunedeconv_estimate_results.csv"),
            row.name=F, quote=F, sep=",")

mat <- as.matrix(df[, c("StromalScore", "ImmuneScore")])
rownames(mat) <- df$sample

#load metadata
design_file = paste0(metadata_dir, "/phs002790_48_combine_diagnosis_with_image_select48.tsv")
design_file
df_all <- read.table(design_file, stringsAsFactors = FALSE,  quote = "\"", comment.char = "",
                     blank.lines.skip = TRUE,sep="\t",header=T)
dim(df_all)
participant_need = readLines(file.path(input_path,"selected_48_participant.txt"))
participant_need 
colnames(df_all)
sum(table(df_all$Paper_Diagnosis))
df_need = df_all[,c("participant","first_diagnosis","Paper_Diagnosis","sample.sample_id","age_at_diagnosis_participant" ,"diagnosis_comment" ,"anatomic_site.x","fixation_method")] %>%
  filter(participant %in% participant_need)
colnames(df_need) = c("participant","first_diagnosis","participant_diagnosis","sample_id","age_at_diagnosis_participant","diagnosis_comment","anatomic_site","fixation_method")
head(df_need)
dim(df_need)
df_need = df_need %>%
  mutate(Fastq = paste0(participant,"_",sample_id)) %>%
  mutate(Sample = Fastq)
colnames(df_need) 
table(df_need$Fastq)
design <- df_need  
design = design[match(participant_need, design$participant),]
design
rownames(design) = design$Sample
head(design)

sample_order = design$Sample
sample_order 
match(sample_order,design$Sample)

#design$Group = paste0(design$Stage,"_",design$Condition)
#design$Group= gsub(", NOS","",design$participant_diagnosis)
design$Group = gsub(", ","_", design$participant_diagnosis)
design$Group = gsub("-","_", design$Group)
design$Group = gsub(" ","_", design$Group)
design$Group

design = design %>%
  mutate(fixation_method = ifelse(fixation_method=="f","FFPE","OCT"))

groups = design$Group ###here is the group for raw read count and normalized expression
groups
table(groups)
length(table(groups))

anno = design
colnames(anno)
# Align annotation to rows
anno2 <- anno %>%
  select(Sample, Group) %>%
  filter(Sample %in% rownames(mat))  %>%
  .[rownames(mat), , drop = FALSE]
anno2$Group = factor(anno2$Group, levels=unique(anno$Group))
dim(anno2)
anno2$Group


# 0-centered color mapping
lo <- min(mat, na.rm = TRUE); hi <- max(mat, na.rm = TRUE)
if (lo > 0) lo <- 0
if (hi < 0) hi <- 0
col_fun <- colorRamp2(c(lo, 0, hi), c("#1F78B4", "white", "#b6363b"))
#c("#2B8CBE", "#BDBDBD", "#B2182B")
#c("#1F78B4", "#C0C0C0", "#B30000")
# Left (row) annotation for groups
grp_lvls <- unique(anno2$Group)
#grp_cols <- setNames(RColorBrewer::brewer.pal(max(3, length(grp_lvls)), "Set2")[seq_along(grp_lvls)], grp_lvls)
grp_cols <- c("#1B9E77" ,"#738040", "#fc8d62", "#C5A07A" ,"#979EC1", "#9B58A5", "#D03792", "#DB98AE", "navy", "#7FA718", "#a50026", "#DDA305",
              "#40e0d0", "#FFED6F", "#CCEBC5", "#666666","#1f78b4")
unique(anno$group)
names(grp_cols) = levels(anno2$Group)
#left_annot <- rowAnnotation(
#  Group = anno_simple(anno2$Group, col = grp_cols, gp = gpar(col = NA)),
#  annotation_legend_param = list(nrow = 2, title = "Group")  # just a list
#)
anno2$Diagnosis =anno2$Group
left_annot <- rowAnnotation(
  Diagnosis = anno_simple(anno2$Group, col = grp_cols, gp = gpar(col = NA)),
  annotation_legend_param = list(
    title = "Diagnosis",
    ncol = 8,                      # lay out 16 groups in 4 columns
    legend_direction = "vertical",
    labels_gp = gpar(fontsize = 8),
    grid_width  = unit(4, "mm"),
    grid_height = unit(4, "mm")
  )
)
#left_annot
# add sample names explicitly as a row annotation (left side)
left_annot <- left_annot + 
  rowAnnotation(Sample = anno_text(
    rownames(mat),
    gp = gpar(fontsize = 8),
    just = "right",
    location = 0.95
  ))

# right-side barplot for TumorPurity, aligned
right_annot <- rowAnnotation(
  TumorPurity = anno_barplot(df$TumorPurity, width = unit(2.5, "cm"), axis = TRUE),
  annotation_width = unit.c(unit(2.5, "cm"))
)

purity_vals <- df$TumorPurity
purity_lab  <- sprintf("%.0f%%", purity_vals * 100)

right_annot <- rowAnnotation(
  TumorPurity = anno_barplot(
    purity_vals,
    width  = unit(2.5, "cm"),
    axis   = TRUE,
    border = FALSE
  ),
  PurityLabel = anno_text(
    purity_lab,
    gp = gpar(fontsize = 9),
    just = "left",                  # align text to left edge of its panel
    location = unit(0, "npc"),      # place at left edge of this annotation slot
    width = unit(1, "cm")           # space reserved for labels
  )
)

ht <- Heatmap(
  mat,
  name = "Score",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  column_names_centered = TRUE,
  row_names_gp = gpar(fontsize = 8),
  column_title = "ESTIMATE Scores",
  column_names_rot = 0
)

#draw(left_annot + ht + right_annot)
lgd_group <- Legend(
  at = levels(anno2$Group),
  title = "Diagnosis",
  ncol = 1,
  direction = "horizontal",
  labels_gp = gpar(fontsize = 8),
  grid_width  = unit(4, "mm"),
  grid_height = unit(4, "mm"),
  legend_gp = gpar(fill = grp_cols[levels(anno2$Group)])
)

pdf(file.path(cibersort_dir,"immunedeconv_estimate_results.pdf"), height = 8, width = 10)
draw(
  left_annot + ht + right_annot,
  annotation_legend_side = "right",           # try bottom to ensure space
  heatmap_legend_side    = "right",
  annotation_legend_list = list(lgd_group)     # <- explicitly include
)

dev.off()

###load online cibersort results
tpm_cibersort_online = read.table(file.path(cibersort_dir,"TPM_48samples_CIBERSORTx_Job4_Results.txt"),sep="\t",header=T)
tpm_cibersort_online = tpm_cibersort_online %>%
  arrange(P.value) %>%
  mutate(P.value2 = ifelse(P.value <0.0000000001, 0.0000000001, P.value)) %>%
  mutate(logP = -log10(P.value2))
tpm_cibersort_online
colnames(tpm_cibersort_online)
mat2 = as.matrix(tpm_cibersort_online[,2:23])
rownames(mat2) = tpm_cibersort_online$Mixture

anno3 <- anno %>%
  select(Sample, Group) %>%
  filter(Sample %in% rownames(mat2))  %>%
  .[rownames(mat2), , drop = FALSE]
anno3$Group = factor(anno3$Group, levels=unique(anno$Group))
dim(anno3)
anno3$Group

left_annot <- rowAnnotation(
  Diagnosis = anno_simple(anno3$Group, col = grp_cols, gp = gpar(col = NA)),
  annotation_legend_param = list(
    title = "Diagnosis",
    ncol = 8,                      # lay out 16 groups in 4 columns
    legend_direction = "vertical",
    labels_gp = gpar(fontsize = 8),
    grid_width  = unit(4, "mm"),
    grid_height = unit(4, "mm")
  )
)
#left_annot
# add sample names explicitly as a row annotation (left side)
left_annot <- left_annot + 
  rowAnnotation(Sample = anno_text(
    rownames(mat),
    gp = gpar(fontsize = 8),
    just = "right",
    location = 0.95
  ))

# right-side barplot for TumorPurity, aligned
right_annot <- rowAnnotation(
  `-log10(P.value)` = anno_barplot(tpm_cibersort_online$logP, width = unit(2.5, "cm"), axis = TRUE),
  annotation_width = unit.c(unit(2.5, "cm"))
)

p_vals <- tpm_cibersort_online$logP
p_lab  <- purity_lab <- sprintf("%.3f", tpm_cibersort_online$P.value)

right_annot <- rowAnnotation(
  `-log10(P.value)` = anno_barplot(
    p_vals,
    width  = unit(2.5, "cm"),
    axis   = TRUE,
    border = FALSE
  ),
  PvalueLabel = anno_text(
    p_lab,
    gp = gpar(fontsize = 9),
    just = "left",                  # align text to left edge of its panel
    location = unit(0, "npc"),      # place at left edge of this annotation slot
    width = unit(1, "cm")           # space reserved for labels
  )
)

# Color function: 0 -> blue, 0.05 -> white, 0.30 -> red
brks <- c(0, 0.05, 0.30)
col_fun <- colorRamp2(brks, c("#08306B", "white", "#A50F15"))  # dark blue → white → dark red

# Cluster samples only (rows). Use Spearman correlation distance (robust for compositions).
row_dist <- function(x) as.dist(1 - cor(t(x), method = "spearman", use = "pairwise.complete.obs"))

ht <- Heatmap(
  mat2,
  name = "Fraction",
  col = col_fun,
  cluster_rows = F,
  cluster_columns = F,         # don't cluster cell types (keep your 22 columns as-is)
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_centered = F,
  row_names_gp = gpar(fontsize = 8),
  column_names_gp = gpar(cex = 0.7),
  heatmap_legend_param = list(at = brks, labels = c("0", "0.05", "0.3")),
  cell_fun = function(j, i, x, y, w, h, col) {
    v <- mat2[i, j]                 # show the *original* value
    if (is.na(v)) return()
    # Pick text color for contrast based on the background color at mat_cap[i,j]
    bg <- col_fun(mat2[i, j])
    rgb <- col2rgb(bg)/255
    lum <- 0.2126*rgb[1] + 0.7152*rgb[2] + 0.0722*rgb[3]
    txt_col <- if (lum < 0.5) "white" else "black"
    grid.text(sprintf("%.2f", v), x, y, gp = gpar(col = txt_col, fontsize = 8))
    # If you only want labels for bigger values, e.g. >= 0.05, use:
    # if (v >= 0.05) grid.text(sprintf("%.2f", v), x, y, gp=gpar(col=txt_col, fontsize=8))
  },
  column_title = "Immune cell types",
  #row_title = "Samples",
  column_names_rot = 90
)

pdf(file.path(cibersort_dir,"TPM_cibersort_online_results_sortPvalue.pdf"), height = 8, width = 15)
draw(
  left_annot + ht + right_annot,
  annotation_legend_side = "right",           # try bottom to ensure space
  heatmap_legend_side    = "right",
  annotation_legend_list = list(lgd_group)     # <- explicitly include
)

dev.off()

###barchart
## --- 2) Stacked barplot in the same sample order --------------------------

df_long <- as.data.frame(mat2) |>
  rownames_to_column("Sample") |>
  pivot_longer(-Sample, names_to = "Cell", values_to = "Fraction")

# Make sure each sample sums to 1 (optional; comment out if you already normalized)
#df_long <- df_long |>
#  group_by(Sample) |>
#  mutate(Fraction = Fraction / sum(Fraction, na.rm = TRUE)) |>
#  ungroup()

# Use the clustered sample order from the heatmap
df_long$Sample <- factor(df_long$Sample, levels = rownames(mat2))

# Plot (horizontal for readability)
p <- ggplot(df_long, aes(x = Sample, y = Fraction, fill = Cell)) +
  geom_bar(stat = "identity", width = 0.9) +
  coord_flip() +
  #scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Composition (fraction)", fill = "Immune cell") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "right"
  )

print(p)

samp_levels <- df_long %>% distinct(Sample) %>% pull(Sample) %>% as.character()
df_long$Sample <- factor(df_long$Sample, levels = samp_levels)

anno3 <- anno3 %>% distinct(Sample, Group) %>%
  filter(Sample %in% samp_levels) %>%
  mutate(Sample = factor(Sample, levels = samp_levels))

head(anno3)
dim(anno3)
anno3$Sample
anno3$Group

p <- ggplot(df_long, aes(x = Sample, y = Fraction, fill = Cell)) +
  geom_bar(stat = "identity", width = 0.9) +
  coord_flip() +
  labs(x = NULL, y = "Composition (fraction)", fill = "Immune cell") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "right")
p
# --- add the sample-annotation strip on the left ---
p_strip <- ggplot(anno3, aes(x = Sample, y = 0.5, fill = Group)) +
  geom_tile(height = 0.9, width = 1) +      # one colored tile per sample
  coord_flip() +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_fill_manual(values = grp_cols, name = "Group") +
  theme_void(base_size = 12) +
  theme(legend.position = "right")
p_strip
p_combined <- p_strip + p + plot_layout(widths = c(0.08, 1))
p_combined
library(patchwork)   # load this before combining


p_combined <- (p_strip + p) +
  plot_layout(widths = c(0.04, 1), guides = "collect") &
  theme(legend.position = "right")
p_combined

ggsave(file.path(cibersort_dir,"TPM_cibersort_online_results_sortPvalue_barplot.pdf"),p_combined,height=10, width=15)

# Color function: 0 -> blue, 0.05 -> white, 0.30 -> red
brks <- c(0, 0.05, 0.30)
col_fun <- colorRamp2(brks, c("#08306B", "white", "#A50F15"))  # dark blue → white → dark red

# Cluster samples only (rows). Use Spearman correlation distance (robust for compositions).
row_dist <- function(x) as.dist(1 - cor(t(x), method = "spearman", use = "pairwise.complete.obs"))

ht <- Heatmap(
  mat2,
  name = "Fraction",
  col = col_fun,
  cluster_rows = T,
  clustering_distance_rows = row_dist,
  clustering_method_rows = "ward.D2",
  cluster_columns = F,         # don't cluster cell types (keep your 22 columns as-is)
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_gp = gpar(cex = 0.6),
  column_names_gp = gpar(cex = 0.7),
  heatmap_legend_param = list(at = brks, labels = c("0", "0.05", "0.3")),
  cell_fun = function(j, i, x, y, w, h, col) {
    v <- mat2[i, j]                 # show the *original* value
    if (is.na(v)) return()
    # Pick text color for contrast based on the background color at mat_cap[i,j]
    bg <- col_fun(mat2[i, j])
    rgb <- col2rgb(bg)/255
    lum <- 0.2126*rgb[1] + 0.7152*rgb[2] + 0.0722*rgb[3]
    txt_col <- if (lum < 0.5) "white" else "black"
    grid.text(sprintf("%.2f", v), x, y, gp = gpar(col = txt_col, fontsize = 8))
    # If you only want labels for bigger values, e.g. >= 0.05, use:
    # if (v >= 0.05) grid.text(sprintf("%.2f", v), x, y, gp=gpar(col=txt_col, fontsize=8))
    },
  column_title = "Immune cell types",
  row_title = "Samples"
)

ht_drawn <- draw(ht)
sample_order <- rownames(mat2)[ row_order(ht_drawn) ]  # order of samples in the heatmap


#draw(left_annot + ht + right_annot)
lgd_group <- Legend(
  at = levels(anno2$Group),
  title = "Diagnosis",
  ncol = 1,
  direction = "horizontal",
  labels_gp = gpar(fontsize = 8),
  grid_width  = unit(4, "mm"),
  grid_height = unit(4, "mm"),
  legend_gp = gpar(fill = grp_cols[levels(anno2$Group)])
)

pdf(file.path(cibersort_dir,"immunedeconv_estimate_results.pdf"), height = 8, width = 10)
draw(
  left_annot + ht + right_annot,
  annotation_legend_side = "right",           # try bottom to ensure space
  heatmap_legend_side    = "right",
  annotation_legend_list = list(lgd_group)     # <- explicitly include
)

dev.off()
