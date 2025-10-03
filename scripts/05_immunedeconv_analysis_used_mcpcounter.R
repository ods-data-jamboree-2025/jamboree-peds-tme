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


color_palette = c("#1B9E77" ,"#738040", "#fc8d62", "#C5A07A" ,"#979EC1", "#9B58A5", "#D03792", "#DB98AE", 
                  "navy", "#7FA718", "#a50026", "#DDA305","#40e0d0", "#FFED6F", "#CCEBC5", "#666666","#1f78b4")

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


grp_lvls <- unique(anno$Group)
#grp_cols <- setNames(RColorBrewer::brewer.pal(max(3, length(grp_lvls)), "Set2")[seq_along(grp_lvls)], grp_lvls)
grp_cols <- c("#1B9E77" ,"#738040", "#fc8d62", "#C5A07A" ,"#979EC1", "#9B58A5", "#D03792", "#DB98AE", "navy", "#7FA718", "#a50026", "#DDA305",
              "#40e0d0", "#FFED6F", "#CCEBC5", "#666666","#1f78b4")
unique(anno$Group)
names(grp_cols) = unique(anno$Group)
grp_cols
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
  as.data.frame(check.names = FALSE) %>% 
  dplyr::select(-.expr)                 # gene column required
  
dim(tpm_counts_used )
rownames(tpm_counts_used ) = tpm_counts_used$gene
num_cols <- setdiff(names(tpm_counts_used), "gene")
tpm_counts_used[num_cols] <- lapply(tpm_counts_used[num_cols], function(x) as.numeric(as.character(x)))
tpm_counts_used = tpm_counts_used[,-1]
colnames(tpm_counts_used)

#run mcpcounter from immunedeconv
tpm_quantiseq_result <- immunedeconv::deconvolute(tpm_counts_used, "quantiseq")
tpm_quantiseq_result
write.table(tpm_quantiseq_result, file.path(cibersort_dir,"immunedeconv_quantiseq_results.csv"),
            row.names = F, quote = F,sep = ",")

tpm_mcpcounter_result <- immunedeconv::deconvolute(tpm_counts_used, "mcp_counter") %>% as.data.frame()
head(tpm_mcpcounter_result )
dim(tpm_mcpcounter_result)
tpm_mcpcounter_result = tpm_mcpcounter_result %>% mutate(cell_type = gsub(" ", "_", cell_type))
tpm_mcpcounter_result_t <- tpm_mcpcounter_result %>%
  pivot_longer(-cell_type, names_to = "Sample", values_to = "Score") %>%
  pivot_wider(names_from = cell_type, values_from = Score)
tpm_mcpcounter_result_t = tpm_mcpcounter_result_t[,-c(7)]

head(tpm_mcpcounter_result_t)
dim(tpm_mcpcounter_result_t)
colnames(tpm_mcpcounter_result_t)

head(tpm_mcpcounter_result_t)
dim(tpm_mcpcounter_result_t)

write.table(tpm_mcpcounter_result, file.path(cibersort_dir,"immunedeconv_MCPcounter_results.csv"),
            row.names = F, quote = F,sep = ",")


#run ESTIMATE to get immune/stromal proportion, tumor purity
dim(tpm_counts_used)
tpm_estimate = immunedeconv::deconvolute_estimate(tpm_counts_used)
tpm_estimate.t = as.data.frame(t(tpm_estimate)) %>%
  rownames_to_column(var="Sample")
tpm_estimate.t[tpm_estimate.t$TumorPurity<0.7,]



mcpcounter_estimate_df = tpm_mcpcounter_result_t %>%
  left_join(tpm_estimate.t, by = "Sample")
mcpcounter_estimate_df


colnames(mcpcounter_estimate_df)


library(dplyr)
library(tidyr)
library(ggplot2)
library(broom)

plot_df <-  mcpcounter_estimate_df

# 1) Tidy the data: columns 2–12 are predictors, column 14 is ImmuneScore

pred_cols <- names(mcpcounter_estimate_df)[2:12]

long_df <- mcpcounter_estimate_df %>%
  dplyr::select(Sample, ImmuneScore, all_of(pred_cols)) %>%
  pivot_longer(
    cols = all_of(pred_cols),
    names_to = "feature",
    values_to = "MCPcounter_score"
  ) %>%
  left_join(anno[,c("Sample","Group")],by="Sample")
head(long_df)

####get stats
stats_df <- long_df %>%
  group_by(feature) %>%
  summarise(
    r    = suppressWarnings(cor(MCPcounter_score, ImmuneScore, use = "pairwise.complete.obs", method = "pearson")),
    pval = tryCatch(cor.test(MCPcounter_score, ImmuneScore, method = "pearson")$p.value, error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(label = sprintf("r = %.2f, p = %.3g", r, pval))

# 2) pick a label position inside each facet
pos_df <- long_df %>%
  group_by(feature) %>%
  summarise(
    x_pos = max(MCPcounter_score, na.rm = TRUE) * 1,
    y_pos = max(ImmuneScore, na.rm = TRUE) * 1.3,
    .groups = "drop"
  )

ann_df <- left_join(stats_df, pos_df, by = "feature")

# plot
pred_cols 
long_df$Group = factor(long_df$Group, levels = names(grp_cols))
long_df$feature = factor(long_df$feature, levels = pred_cols )
ann_df$feature <- factor(ann_df$feature, levels = pred_cols)
lm_plot = ggplot(long_df, aes(x = MCPcounter_score, y = ImmuneScore)) +
  geom_point(aes(color = Group), alpha = 0.8, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.7, color = "grey50") +
  facet_wrap(~ feature, scales = "free_x") +
  geom_text(data = ann_df,
            aes(x = x_pos, y = y_pos, label = label),
            inherit.aes = FALSE,
            hjust = 1, vjust = 0.5, size = 4) +
  labs(x = "MCPcounter cell_type score", y = "ESTIMATE Immune score",color = "Diagnosis",
       title = "Correlation of MCPcounter features with ImmuneScore") +
  scale_color_manual(values = grp_cols, drop = FALSE) +   # <-- use your custom palette
  theme_bw(base_size = 15) +
  theme(panel.grid.minor = element_blank())
lm_plot
ggsave(file.path(cibersort_dir,"MCPcounter_ESTIMATE_cor.pdf"),lm_plot,height = 8, width = 15)

colnames(tpm_mcpcounter_result_t)
tpm_mcpcounter_result_t

## do heatmap
library(pheatmap)

gex_matrix = as.matrix(tpm_mcpcounter_result[,-1])
rownames(gex_matrix) = tpm_mcpcounter_result$cell_type

my_palette <- colorRampPalette(c("#4575b4", "#ffffbf", "#a50026"))(100)
my_palette2 <- colorRampPalette(c("blue", "red"))(100)
design_need = design %>%
  arrange(match(Sample, colnames(gex_matrix)))

design_need
design_need$Sample
dim(design_need)
colnames(design_need)
annotation = as.data.frame(design_need)
rownames(annotation) = annotation$Sample



breaks <- seq(-3, 3, length.out = 101)
rownames(gex_matrix)

grp_lvls <- unique(design$Group)
#grp_cols <- setNames(RColorBrewer::brewer.pal(max(3, length(grp_lvls)), "Set2")[seq_along(grp_lvls)], grp_lvls)
color_map <- c("#1B9E77" ,"#738040", "#fc8d62", "#C5A07A" ,"#979EC1", "#9B58A5", "#D03792", "#DB98AE", "navy", "#7FA718", "#a50026", "#DDA305",
               "#40e0d0", "#FFED6F", "#CCEBC5", "#666666","#1f78b4")
names(color_map) = unique(design$Group)
color_map

annotation_colors <- list(
  Diagnosis = color_map
)


annotation_colors
annotation$Diagnosis = annotation$Group
my_palette <-colorRampPalette(c("#4575b4", "#f7f7f7", "#d73027"))(100)
#  "Monocyte"   ==  "Macrophage/Monocyte"
# "Cancer_associated_fibroblast" is higher for all, so removed
gex_matrix = gex_matrix[-c(6,11),]
rownames(gex_matrix)
heatmap_object <- pheatmap::pheatmap(
  gex_matrix,
  scale = "row",
  cluster_rows = T,
  cluster_cols = T,
  #clustering_distance_rows = "correlation",
  #clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  color = my_palette,            # Use custom color palette
  breaks =seq(-3, 3, length.out = 101),               # Scale between -3 and 3
  main = "heatmap for MCPcounter score (scale=row)",
  border_color = NA,
  angle_col = 90,
  annotation_col = dplyr::select(annotation,Diagnosis),
  annotation_colors = annotation_colors,
  #gaps_col = gaps_col,
  #annotation_row = gene_df_need,
  show_rownames = T,
  legend_breaks = c(-3, 0, 3),
  legend = T,
  #annotation_legend_param = list(
  #  ncol = 2                    # Splits legend into 2 columns
  #),
)



heatmap_file_path <- file.path(cibersort_dir,"MCPcounter_score_results_scale.pdf")
pdf(heatmap_file_path,width=15,height=6)
print(heatmap_object)
dev.off()

new_order = heatmap_object[["tree_col"]][["order"]]
sample_order_new = colnames(gex_matrix)[new_order]
sample_order_new


heatmap_file_path <- file.path(cibersort_dir,"MCPcounter_score_results_scale_short.pdf")
pdf(heatmap_file_path,width=15,height=4)
print(heatmap_object)
dev.off()


####run GSVA
library('GSEABase')
library(GSVA)
library(msigdbr)
tpm_mcpcounter_result_t_new =gex_matrix[,sample_order_new]
# IFN-TAMs
list_of_genesets = list()
list_of_genesets$IFN_TAMs <- c(
  "CASP1", "CASP4",
  "CCL2", "CCL3", "CCL4", "CCL7", "CCL8",
  "CD274", "CD40",
  "CXCL2", "CXCL3", "CXCL9", "CXCL10", "CXCL11",
  "IDO1", "IFI6", "IFIT1", "IFIT2", "IFIT3",
  "IFITM1", "IFITM3", "IRF1", "IRF7",
  "ISG15", "LAMP3",
  "PDCD1LG2", "TNFSF10",
  "C1QA", "C1QC", "CD38", "IL4I1",
  "IFI44L"
)

# Inflam-TAMs
list_of_genesets$Inflam_TAMs <- c(
  "CCL2", "CCL3", "CCL4", "CCL5", "CCL20",
  "CCL3L1", "CCL3L3",
  "CCL4L2", "CCL4L4",
  "CXCL1", "CXCL2", "CXCL3", "CXCL5", "CXCL8",
  "G0S2", "IL1B", "IL1RN",
  "IL6", "INHBA", "KLF2", "KLF6",
  "NEDD9", "PMAIP1",
  "S100A8", "S100A9", "SPP1"
)

# LA-TAMs
list_of_genesets$LA_TAMs <- c(
  "ACP5", "AOPE", "APOC1",
  "ATF1", "C1QA", "C1QB", "C1QC",
  "CCL18", "CD163", "CD36",
  "CD63", "CHI3L1",
  "CTSB", "CTSD", "CTSL", "F13A1",
  "FABP5", "FOLR2",
  "GPNMB", "IRF3",
  "LGALS3", "LIPA", "LPL",
  "MACRO", "MERTK",
  "MMP7", "MMP9", "MMP12", "MRC1",
  "NR1H3", "NRF1", "NUPR1",
  "PLA2G7", "RNASE1",
  "SPARC", "SPP1", "TFDP2",
  "TREM2", "ZEB1"
)

# Angio-TAMs
list_of_genesets$Angio_TAMs <- c(
  "ADAM8", "AREG", "BNIP3",
  "CCL2", "CCL4", "CCL20", "CD163",
  "CD300E", "CD44", "CD55",
  "CEBPB", "CLEC5A",
  "CTSB", "EREG", "FCN1",
  "FLT1", "FN1", "HES1", "IL1B",
  "IL1RN", "IL8", "MAF", "MIF",
  "NR1H3", "OLR1",
  "PPARG", "S100A8", "S100A9", "S100A12",
  "SERPINB2", "SLC2A1",
  "SPIC", "SPP1", "THBS1",
  "TIMP1", "VCAN", "VEGFA"
)

# Reg-TAMs
list_of_genesets$Reg_TAMs <- c(
  "CCL2", "CD274", "CD40",
  "CD80", "CD86", "CHIT1",
  "CX3CR1", "HLA-A", "HLA-C",
  "HLA-DQA1", "HLA-DQB1",
  "HLA-DRA", "HLA-DRB1", "HLA-DRB5",
  "ICOSLG", "IL10", "ITGA4",
  "LGALS9", "MACRO",
  "MRC1", "TGFB2"
)

# Prolif-TAMs
list_of_genesets$Prolif_TAMs <- c(
  "CCNA2", "CDC45",
  "CDK1", "H2AFZ",   # H2AFC likely = H2AFZ
  "HIST1H4C", "HMGB1",
  "HMGN2", "MKI67",
  "RRM2", "STMN1",
  "TOP2A", "TUBA1B",
  "TUBB", "TYMS"
)
list_of_genesets
#goi_df = do.call(rbind,list_of_genesets)
names(list_of_genesets)
#goi_df = read.csv(paste0(base_dir,"/1.input_for_iDEP2.0/goi/marker_set2_paper2_figure2L.csv"),header=T) 
#goi_df$gene_name = toupper(goi_df$gene_name)
#goi = goi_df$gene_name
#goi_df

gene_list <- list (
  IFN_TAMs = list_of_genesets$IFN_TAMs,
  Inflam_TAMs = list_of_genesets$Inflam_TAMs,
  LA_TAMs = list_of_genesets$LA_TAMs,
  Angio_TAMs = list_of_genesets$Angio_TAMs,
  Reg_TAMs = list_of_genesets$Reg_TAMs,
  Prolif_TAMs = list_of_genesets$Prolif_TAMs
)
gene_list = readRDS("01_input/all_immune_genes.RDS")
names(gene_list)
gene_list2 <- list(
  Cinsarc = c(
    "ANLN","ASPM","AURKA","AURKB","BIRC5","BUB1","BUB1B","C13orf34","CCNA2","CCNB1","CCNB2",
    "CDC2","CDC20","CDC45L","CDC6","CDC7","CDCA2","CDCA3","CDCA8","CENPA","CENPE","CENPL",
    "CEP55","CHEK1","CKS2","ECT2","ESPL1","FBXO5","FOXM1","H2AFX","HP1BP3","KIAA1794",
    "KIF11","KIF14","KIF15","KIF18A","KIF20A","KIF23","KIF2C","KIF4A","KIFC1","MAD2L1",
    "MCM2","MCM7","MELK","NCAPH","NDE1","NEK2","NUF2","OIP5","PAK3","UBE2C","PBK","PLK4",
    "PRC1","PTTG1","RAD51AP1","RNASEH2A","RRM2","SGOL2","SMC2","SPAG5","SPBC25","TOP2A",
    "TPX2","TRIP13","TTK","ZWINT")
)
length(gene_list2[["Cinsarc"]])
geneSets = c(gene_list, gene_list2)
length(geneSets)
length(gene_list)
sum(geneSets$Cinsarc %in% geneSets$Prolif_TAMs)
length(geneSets$Prolif_TAMs)
tpm_counts_used_new = tpm_counts_used[,sample_order_new]
GSVA_param_pseudo = gsvaParam(as.matrix(tpm_counts_used_new), 
                              geneSets, 
                              maxDiff=T, # normal distribution: T，binomal: F
                              kcdf="Gaussian") # #CPM, RPKM, TPM using "Gaussian"， read count using "Poisson"，
colnames(tpm_counts_used)
GSVA_hall_pseudo <- gsva(GSVA_param_pseudo)
#parallel.sz=4) 
head(GSVA_hall_pseudo)
dim(GSVA_hall_pseudo)
colnames(GSVA_hall_pseudo)
sample_order_new
dim(GSVA_hall_pseudo)
head(GSVA_hall_pseudo)

heatmap_object3 <- pheatmap::pheatmap(
  GSVA_hall_pseudo,
  scale = "row",
  cluster_rows = T,
  cluster_cols = T,
  #clustering_distance_rows = "correlation",
  #clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  color = my_palette,            # Use custom color palette
  breaks =seq(-3, 3, length.out = 101),               # Scale between -3 and 3
  main = "heatmap for GSVA score (scale=row)",
  border_color = NA,
  angle_col = 90,
  annotation_col = dplyr::select(annotation,Diagnosis),
  annotation_colors = annotation_colors,
  #gaps_col = gaps_col,
  #annotation_row = gene_df_need,
  show_rownames = T,
  legend_breaks = c(-3, 0, 3),
  legend = T,
  #annotation_legend_param = list(
  #  ncol = 2                    # Splits legend into 2 columns
  #),
)

sample_order_new3 <- colnames(GSVA_hall_pseudo)[ heatmap_object3[["tree_col"]][["order"]] ]  # order of samples in the heatmap

sample_order_new3 

heatmap_object2 <- pheatmap::pheatmap(
  GSVA_hall_pseudo,
  scale = "row",
  cluster_rows = T,
  cluster_cols = F,
  #clustering_distance_rows = "correlation",
  #clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  color = my_palette,            # Use custom color palette
  breaks =seq(-3, 3, length.out = 101),               # Scale between -3 and 3
  main = "heatmap for GSVA score (scale=row)",
  border_color = NA,
  angle_col = 90,
  annotation_col = dplyr::select(annotation,Diagnosis),
  annotation_colors = annotation_colors,
  #gaps_col = gaps_col,
  #annotation_row = gene_df_need,
  show_rownames = T,
  legend_breaks = c(-3, 0, 3),
  legend = T,
  #annotation_legend_param = list(
  #  ncol = 2                    # Splits legend into 2 columns
  #),
)
heatmap_file_path <- file.path(cibersort_dir,"GSVA_score_results_scale.pdf")
pdf(heatmap_file_path,width=15,height=6)
print(heatmap_object2)
dev.off()


heatmap_file_path <- file.path(cibersort_dir,"GSVA_score_results_scale_clusterCol.pdf")
pdf(heatmap_file_path,width=15,height=6)
print(heatmap_object3)
dev.off()

###heatmap for selected gene
goi <- c(
  "CD274", #check
  "HAVCR2", #check
  "LAG3", #check
  "PDCD1", #check
  "CXCL13", #TLS/tumor cells
  "CD276", #check
  "MKI67" # has potential to be correlated
)
tpm_matrix = tpm_counts_used[goi,sample_order_new3]
tpm_matrix 
heatmap_object4 <- pheatmap::pheatmap(
  tpm_matrix,
  scale = "row",
  cluster_rows = T,
  cluster_cols = F,
  #clustering_distance_rows = "correlation",
  #clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  color = my_palette,            # Use custom color palette
  breaks =seq(-3, 3, length.out = 101),               # Scale between -3 and 3
  main = "heatmap for goi TPM (scale=row)",
  border_color = NA,
  angle_col = 90,
  annotation_col = dplyr::select(annotation,Diagnosis),
  annotation_colors = annotation_colors,
  #gaps_col = gaps_col,
  #annotation_row = gene_df_need,
  show_rownames = T,
  legend_breaks = c(-3, 0, 3),
  legend = T,
  #annotation_legend_param = list(
  #  ncol = 2                    # Splits legend into 2 columns
  #),
)
heatmap_file_path <- file.path(cibersort_dir,"TPM_goi_heatmap_scale_GSVA_order.pdf")
pdf(heatmap_file_path,width=15,height=4)
print(heatmap_object4)
dev.off()


heatmap_object5 <- pheatmap::pheatmap(
  tpm_matrix[,sample_order_new],
  scale = "row",
  cluster_rows = T,
  cluster_cols = F,
  #clustering_distance_rows = "correlation",
  #clustering_distance_cols = "correlation",
  clustering_method = "ward.D2",
  color = my_palette,            # Use custom color palette
  breaks =seq(-3, 3, length.out = 101),               # Scale between -3 and 3
  main = "heatmap for goi TPM (scale=row)",
  border_color = NA,
  angle_col = 90,
  annotation_col = dplyr::select(annotation,Diagnosis),
  annotation_colors = annotation_colors,
  #gaps_col = gaps_col,
  #annotation_row = gene_df_need,
  show_rownames = T,
  legend_breaks = c(-3, 0, 3),
  legend = T,
  #annotation_legend_param = list(
  #  ncol = 2                    # Splits legend into 2 columns
  #),
)
heatmap_file_path <- file.path(cibersort_dir,"TPM_goi_heatmap_scale_mcpcounter_order.pdf")
pdf(heatmap_file_path,width=15,height=4)
print(heatmap_object5)
dev.off()
