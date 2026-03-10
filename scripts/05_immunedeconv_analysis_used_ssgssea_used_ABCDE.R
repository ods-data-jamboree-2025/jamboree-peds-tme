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
library(readxl)
library(purrr)
library(tidyverse)

project = "ccrtegs57/analysis_set2_set1"
working_dir = "/data/CCRCCDI/analysis/ccrtegs57/analysis_set2_set1/"

setwd(working_dir)
getwd()
list.files(working_dir)
input_path = "01_input"
metadata_dir = "02_metadata_summary"
preprocess_path = "03_output_QC"
cibersort_dir = "05_immunedeconv_output"
dir.create(cibersort_dir,showWarnings = F,recursive = T)
ssgsea_dir = "05_ssGSEA_output"
dir.create(ssgsea_dir,showWarnings = F,recursive = T)
getwd()
ssgsea_dir =  "05_ssGSEA_output_ABCDE"
dir.create(ssgsea_dir ,showWarnings = F)

#color_palette = c("#1B9E77" ,"#738040", "#fc8d62", "#C5A07A" ,"#979EC1", "#9B58A5", "#D03792", "#DB98AE", 
#                  "navy", "#7FA718", "#a50026", "#DDA305","#40e0d0", "#FFED6F", "#CCEBC5", "#666666","#1f78b4")

#color_palette = c("#66C2A5" ,"#85B696", "#A5AB88", "#C5A07A", "#E5956C", "#F58E68", "#DD927E", "#C69694", "#AE9AAB", "#979EC1",
 # "#979DCA" ,"#AB98C8", "#BE93C6", "#D18FC4", "#E48AC3", "#DB98AE", "#CDA897", "#BFB97F", "#B1C968", "#A8D852",
#  "#BBD84B" ,"#CED843" ,"#E1D83B" ,"#F4D833", "#FCD738", "#F7D24D", "#F1CE63", "#ECC978", "#E6C58D", "#DDC198",
#  "#D2BD9F" ,"#C8BAA5" ,"#BDB6AC" ,"#B3B3B3")
color_df = read.table(paste0(preprocess_path,"/color_palette.tsv"),sep="\t", header=T,comment.char = "",
                       stringsAsFactors = FALSE)
color_df
dim(color_df)

#color_palette = c("#66C2A5", "#87B695", "#A9AA86" ,"#CB9E77" ,"#ED9268", "#ED8F6F", "#D49387", "#BB989E", "#A29CB6", "#8F9FCA",
##                  "#A49AC8" ,"#B895C7" ,"#CC90C5", "#E18BC3", "#DC96B1", "#CDA898", "#BFB97E", "#B0CB65", "#ABD851", "#BFD849",
#                  "#D3D840", "#E8D838", "#FCD830", "#F9D442", "#F4D059", "#EECB70", "#E8C686", "#E0C297", "#D4BE9E", "#C9BAA4",
#                  "#BEB6AC" ,"#B3B3B3")
color_palette = color_df$Color
names(color_palette) = color_df$Group
color_palette 

#load metadata
design_file = paste0(metadata_dir, "/phs002790_116_combine_diagnosis_with_image.tsv")
design_file
df_all <- read.table(design_file, stringsAsFactors = FALSE,  quote = "\"", comment.char = "",
                     blank.lines.skip = TRUE,sep="\t",header=T)
dim(df_all)
participant_need = readLines(file.path(input_path,"selected_116_participant.txt"))
participant_need 
length(participant_need)
colnames(df_all)

sum(table(df_all$Paper_Diagnosis))

df_need = df_all[,c("participant","first_diagnosis","Paper_Diagnosis","sample_id","age_at_diagnosis_participant" ,"diagnosis_comment" ,"anatomic_site.x","fixation_method")] %>%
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

design$Group = gsub(", ","_", design$participant_diagnosis)
design$Group = gsub("-","_", design$Group)
design$Group = gsub(" ","_", design$Group)
design$Group = gsub("::","_", design$Group)
design$Group = gsub("/","_", design$Group)
design$Group
table(design$Group)

design = design %>%
  mutate(fixation_method = ifelse(fixation_method=="f","FFPE","OCT"))
table(design$fixation_method)

groups = design$Group ###here is the group for raw read count and normalized expression
groups
table(groups)
length(table(groups))

anno = design
colnames(anno)


grp_lvls <- unique(anno$Group)
#grp_cols <- setNames(RColorBrewer::brewer.pal(max(3, length(grp_lvls)), "Set2")[seq_along(grp_lvls)], grp_lvls)
grp_cols <- color_palette

unique(anno$Group)
names(grp_cols) = unique(anno$Group)
grp_cols

#########################################################################
#load survival data
survival_file = file.path(input_path,"Copy of EFS OS data25FEB2026.xlsx")
# pick tabs by name
tabs <- c("summary")

# read each tab into a named list of data frames
dfs <- tabs |> setNames(tabs) |>
  map(~ read_excel(survival_file, sheet = .x, col_types = "text", .name_repair = "unique"))

survival_data = dfs$summary %>%
  filter(USI %in% design$participant)
dim(survival_data)
colnames(survival_data)
survival_data[1:5,1:5]

design = design %>%
  left_join(survival_data,by = c("participant"="USI"))
design$OS_Event = as.factor(design$OS_Event)
design$EFS_Event = as.factor(design$EFS_Event)
anno = design

# load TPM or CPM data
tpm_counts =  read.table(file.path(preprocess_path,"RSEM.genes.TPM.116samples_filtered.txt" ), header = TRUE,sep="\t") %>%
  dplyr::rename(gene = symbol) %>%
  filter(!grepl("^ENSG", gene))
dim(tpm_counts)
tpm_counts = tpm_counts[rowSums(tpm_counts[,-c(1,2)]) > 0,]
dim(tpm_counts)
write.table(tpm_counts,file.path(preprocess_path,"RSEM.genes.TPM.116samples_filtered_new.txt" ), row.names=F, quote=F, sep="\t")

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
dim(tpm_counts_used)

tpm_counts_used = tpm_counts_used[rowSums(tpm_counts_used[,-1]) > 0,]
dim(tpm_counts_used )
rownames(tpm_counts_used ) = tpm_counts_used$gene
num_cols <- setdiff(names(tpm_counts_used), "gene")
tpm_counts_used[num_cols] <- lapply(tpm_counts_used[num_cols], function(x) as.numeric(as.character(x)))
tpm_counts_used = tpm_counts_used[,-1]
colnames(tpm_counts_used)

# install.packages(c("GSVA","GSEABase","readr","dplyr","tibble","msigdbr","pheatmap"))
library(readr); library(dplyr); library(tibble)
library(GSVA); library(GSEABase); library(msigdbr)



# Log-transform for stability (OK for TPM)
expr_log <- log2(tpm_counts_used + 1)
head(expr_log )


####run GSVA
gene_list = readRDS("01_input/all_immune_genes.RDS")
names(gene_list)
geneSets = c(gene_list)
length(geneSets)
length(gene_list)
#sum(geneSets$Cinsarc %in% geneSets$Prolif_TAMs)
length(geneSets$Prolif_TAMs)
#tpm_counts_used_new = tpm_counts_used[,sample_order_new]
#GSVA_param_pseudo = gsvaParam(as.matrix(expr_log), 
#                              geneSets, method = "ssgsea",
#                              maxDiff=T, # normal distribution: T，binomal: F
#                              kcdf="Gaussian") # #CPM, RPKM, TPM using "Gaussian"， read count using "Poisson"，

library(ggridges)
library(ggpubr)
library(ggplotify)
library(pheatmap)

###use this color palette
#my_color_palette = colorRampPalette(c("#4575b4", "#f7f7f7", "#d73027"))(100)
my_color_palette <- colorRampPalette(c("blue", "white", "red"))(100)
#my_color_palette <- colorRampPalette(c("#4575b4", "#ffffbf", "#a50026"))(100)
anno_color_palette = color_palette
names(anno_color_palette) =  unique(design$Group)

colnames(design)
design$diagnosis = design$Group
col_annot = design[,c("diagnosis","OS_Event","EFS_Event"),drop=F]
rownames(col_annot) = design$Sample
diagnosis_levels <- unique(col_annot$diagnosis)
colnames(anno)
OS_Event_level = unique(col_annot$OS_Event)
EFS_Event_level = unique(col_annot$EFS_Event)
annotation_colors <- list(
  diagnosis = setNames(
    # annotation_colors <- colorRampPalette(brewer.pal(12, "Paired"))(16),
    anno_color_palette ,
    diagnosis_levels
  ),
  OS_Event = setNames(c("#66C2A5", "#E76F51"),OS_Event_level),
  EFS_Event = setNames(c("#66C2A5", "#E76F51"),EFS_Event_level)
)
annotation_colors

###get freq table
freq_table <- col_annot %>%
  group_by(diagnosis) %>%
  summarise(
    OS_0  = sum(OS_Event == 0, na.rm = TRUE),
    OS_1  = sum(OS_Event == 1, na.rm = TRUE),
    EFS_0 = sum(EFS_Event == 0, na.rm = TRUE),
    EFS_1 = sum(EFS_Event == 1, na.rm = TRUE)
  )

freq_table <- freq_table %>%
  mutate(
    diagnosis_label = paste0(
      diagnosis,
      " (OS ", OS_0, "/", OS_1,
      ", EFS ", EFS_0, "/", EFS_1, ")"
    )
  )


freq_table = freq_table[match(names(color_palette), freq_table$diagnosis),]

unique(design$diagnosis)
label_map <- setNames(freq_table$diagnosis_label,
                      freq_table$diagnosis)

col_annot$diagnosis <- label_map[col_annot$diagnosis]
col_annot$diagnosis <- factor(col_annot$diagnosis, levels= unique(col_annot$diagnosis))
levels(col_annot$diagnosis)

old_colors <- annotation_colors$diagnosis
old_names  <- names(old_colors)

new_levels <- levels(col_annot$diagnosis)

# Match by original diagnosis name
annotation_colors$diagnosis <- setNames(
  old_colors[match(freq_table$diagnosis, old_names)],
  new_levels
)


###define function
{
  perform_ssGSEA <- function(df, list_of_genes) {
    s <- ssgseaParam(as.matrix(df), list_of_genes)
    g <- gsva(s, verbose = F)
    return(g)
  }
  
  plotHeatmap <- function(df, genes, annots, scale_by, name, annotation_colors, cluster_col= cluster_col) {
    p <- df %>% 
      dplyr::filter(row.names(df) %in% genes) %>%
      pheatmap(scale = scale_by,breaks =seq(-3, 3, length.out = 101),
               color = my_color_palette, show_colnames = T, cluster_rows = T,cluster_cols = F,
               main = name, annotation_col = col_annot, 
               annotation_colors = annotation_colors,)
    
    return(p)
    
  }
  
  plot_ssGSEA_heatmap <- function(scores, annots = NULL, annot_colors = annotation_colors,cluster_col =cluster_col) {
    p <- pheatmap(scores, scale = "row", breaks =seq(-3, 3, length.out = 101), annotation_col = col_annot, 
                  annotation_colors = annot_colors,
                  color = my_color_palette, show_colnames = T, cluster_rows = T, cluster_cols=cluster_col,
                  main = "heatmap for ssGSEA score (scale=row)",
                  border_color = NA,
                  angle_col = 90)
    
    return(p)
  }
  
  
  
  runGeneSigs <- function(data, geneset_name, genes, col_annot = NULL, name, variables = NULL, annotation_colors = NULL) {
    plotHeatmap(df = data, genes = genes, annots = col_annot, scale_by = "row", name, annotation_colors)}

}
rownames(expr_log)[rownames(expr_log) %in% "COL2A1"]
expr_log[grepl("IGHV",rownames(expr_log)),]
scores1 <- perform_ssGSEA(expr_log, geneSets)
dim(scores1)
scores1[1:5,1:5]
#names(scores) <- names(expr_log)
p2 <- plot_ssGSEA_heatmap(scores1,annot_colors = annotation_colors,cluster_col=T)
p2

heatmap_file_path <- file.path(ssgsea_dir ,"ssGSEA_score_results_scale.pdf")
pdf(heatmap_file_path,width=14,height=9)
print(p2)
dev.off()

heatmap_file_path <- file.path(ssgsea_dir ,"ssGSEA_score_results_scale_wide.pdf")
pdf(heatmap_file_path,width=24,height=9)
print(p2)
dev.off()

cluster = cutree(p2$tree_col, k = 5)

cluster = ifelse(cluster == 5, 0, cluster)
cluster = ifelse(cluster == 4, 5, cluster)
cluster = ifelse(cluster == 3, 4, cluster)
cluster = ifelse(cluster == 0, 3, cluster)

cluster = ifelse(cluster == 1, "A", cluster)
cluster = ifelse(cluster == 2, "B", cluster)
cluster = ifelse(cluster == 3, "C", cluster)
cluster = ifelse(cluster == 4, "D", cluster)
cluster = ifelse(cluster == 5, "E", cluster)


names(cluster)[c(1:5)]
names(tpm_counts_used)[c(1:5)]

clusters <- data.frame(
  samples = names(tpm_counts_used),
  cluster = as.factor(cluster)
)
rownames(clusters) = clusters$samples
#col_annot = design[,c("diagnosis","OS_Event","EFS_Event"),drop=F]

col_annot <- inner_join(col_annot %>% rownames_to_column(var = "pt"), clusters %>% rownames_to_column(var = "pt"), by = "pt") %>%
  column_to_rownames(var = "pt") %>%
  dplyr::select(-samples)


annotation_colors$cluster <- c(
  "A" = "#0072B2",  
  "B" =  "#009E73",
  "C" = "#E6C84F" ,
  "D" =  "#CC79A7",
  "E" = "#D55E5E"
)



p3=plot_ssGSEA_heatmap(scores1, annots = col_annot, annot_colors = annotation_colors,cluster_col = T)
print(p3)
heatmap_file_path <- file.path(ssgsea_dir ,"ssGSEA_score_results_scale_addcluster_withcluster.pdf")
pdf(heatmap_file_path,width=14,height=10)
print(p3)
dev.off()

heatmap_file_path <- file.path(ssgsea_dir ,"ssGSEA_score_results_scale_addcluster_wide_withcluster.pdf")
pdf(heatmap_file_path,width=24,height=10)
print(p3)
dev.off()

###now lets reorder the sample and make the heatmap looks better
sample_order = p3[["tree_col"]][["order"]]
cluster_order = cluster[sample_order]
cluster1_sample = names(cluster_order[cluster_order=="A"])
cluster2_sample = names(cluster_order[cluster_order=="B"])
cluster3_sample = names(cluster_order[cluster_order=="C"])
cluster4_sample = names(cluster_order[cluster_order=="D"])
cluster5_sample = names(cluster_order[cluster_order=="E"])
new_sample_order = c(cluster1_sample,cluster2_sample,cluster3_sample,cluster4_sample,cluster5_sample)


p4=plot_ssGSEA_heatmap(scores1[,new_sample_order], annots = col_annot, annot_colors = annotation_colors,cluster_col = F)
print(p4)

heatmap_file_path <- file.path(ssgsea_dir ,"ssGSEA_score_results_scale_addcluster_reorder.pdf")
pdf(heatmap_file_path,width=14,height=10)
print(p4)
dev.off()

heatmap_file_path <- file.path(ssgsea_dir ,"ssGSEA_score_results_scale_addcluster_wide_reorder.pdf")
pdf(heatmap_file_path,width=24,height=10)
print(p4)
dev.off()


expr_log_ordered = expr_log[,new_sample_order]
gene_set1 = c("COL2A1","PRPH","PRAME","EEF1A2","B4GALNT4", "ZIC2","NXPH4","BARX1","TCEAL2","CRABP1", "SALL1",  "TMEM59L", "SIM2", "KIF1A", 
              "SCX", "CA9", "KCNQ2", "C1QL4", "KLHDC8A", "DPF1")
gene_set2 = c("CCL13","TRAV12-2","CXCL9", "IGHV1-2", "UBD", "IGKV2-28", "IGHV1-69D", "IGHM", "IGKV3-15", "IGKV3-20", "TRAV9-2", "IGKV1-9",
              "IGHV4-59", "SH2D1A", "IGHV3-30", "IGHV3-7", "IGHV5-51", "IGKV4-1", "IGHV3-23", "IGHV1-18")
gene_set3 = c("DPP10","KCNK3","GPR20","GLP2R","PROM1","PDE4C","PENK","DEFB124", "FOXF1", "PRKCQ", "ANXA3","CIB4", "KIT","DKK4", "ADGRB3",
              "EDN3", "CCDC68,","ANO1","LY6H", "CA2")
length(gene_set1)
length(gene_set2)

gene_set1 = gene_set1[gene_set1 %in% rownames(expr_log_ordered)]
gene_set2 = gene_set2[gene_set2 %in% rownames(expr_log_ordered)]
gene_set3 = gene_set3[gene_set3 %in% rownames(expr_log_ordered)]
ph1<- plotHeatmap(expr_log_ordered, gene_set1, annots, "row","heatmap", annotation_colors,F)
ph2<- plotHeatmap(expr_log_ordered, gene_set2, annots, "row","heatmap", annotation_colors,F)
ph3<- plotHeatmap(expr_log_ordered, gene_set3, annots, "row","heatmap", annotation_colors,F)


heatmap_file_path <- file.path(ssgsea_dir ,"paper_geneset1_heatmap.pdf")
pdf(heatmap_file_path,width=14,height=10)
print(ph1)
dev.off()

heatmap_file_path <- file.path(ssgsea_dir ,"paper_geneset2_heatmap.pdf")
pdf(heatmap_file_path,width=14,height=10)
print(ph2)
dev.off()

heatmap_file_path <- file.path(ssgsea_dir ,"paper_geneset3_heatmap.pdf")
pdf(heatmap_file_path,width=14,height=10)
print(ph3)
dev.off()

##check expression of marker genes

tpm.l <- tpm_counts_used%>%
  rownames_to_column(var = "gene") %>%
  pivot_longer(cols = -gene, names_to = "sample", values_to = "tpm")

tpm.l <- tpm.l %>%
  dplyr::inner_join(col_annot %>% rownames_to_column(var = "sample"), by = "sample")


tpm.l %>%
  dplyr::filter(gene %in% c("PDCD1", "CD274", "HAVCR2", "CXCL13", "IGHG1", "IGHA1", "FDCSP", "CCL19", "CCL21")) %>%
  ggplot(aes(y = log2(tpm+1), x = gene, fill = cluster))+
  geom_boxplot()+
  geom_point(position = position_jitterdodge(jitter.width = 0.1))+
  scale_fill_manual(values = c(  "1" = "#0072B2",  
                                 "2" =  "#009E73",
                                 "3" = "#E6C84F" ,
                                 "4" =  "#CC79A7",
                                 "5" = "#D55E5E"))

p4 =tpm.l %>%
  dplyr::filter(gene %in% c(
    "PDCD1", "CD274", "HAVCR2", "CXCL13",
    "IGHG1", "IGHA1", "FDCSP", "CCL19", "CCL21"
  )) %>%
  ggplot(aes(
    x = gene,
    y = log2(tpm + 1),
    fill = cluster
  )) +
  geom_boxplot(
    width = 0.8,
    outlier.shape = NA,
    alpha = 0.85
  ) +
  #geom_point(
  #  color = "gray90",
  #  alpha = 0.5,              # ← transparency
  #  size = 0.6,
  #  position = position_jitterdodge(
  #    jitter.width = 0.15,
  #    dodge.width = 0.6
  #  )
  #) +
  scale_fill_manual(values = c(
    "A" = "#0072B2",  
    "B" =  "#009E73",
    "C" = "#E6C84F" ,
    "D" =  "#CC79A7",
    "E" = "#D55E5E"
  )) +
  labs(
    x = NULL,
    y = expression(log[2]~"(TPM + 1)"),
    fill = "Cluster"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.line = element_line(linewidth = 0.6),
    axis.ticks = element_line(linewidth = 0.6),
    legend.position = "top"
  )
p4
ggsave(file.path(ssgsea_dir,"marker_gene_boxplot.pdf"),p4, width = 5, height = 4)


design_cluster = design %>% 
  left_join (clusters, by = c("Sample"="samples")) %>%
  dplyr::select(c("participant","participant_diagnosis","diagnosis","sample_id","age_at_diagnosis_participant","anatomic_site","fixation_method",
         "Sample","cluster"))
rownames(design_cluster)[c(2,3)] =c("paper_diagnosis","diagnosis_plot")
length(table(design_cluster$diagnosis))

write.table(design_cluster,file.path(ssgsea_dir,"metadata_add_cluster.tsv"), sep = "\t",row.names=F, quote=F)

unique(design_cluster$cluster)
