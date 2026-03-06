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
result_dir = "04_myeloid_score"
dir.create(result_dir,showWarnings = F,recursive = T)

getwd()


color_palette = c("#1B9E77" ,"#738040", "#fc8d62", "#C5A07A" ,"#979EC1", "#9B58A5", "#D03792", "#DB98AE", "navy", "#7FA718", "#a50026", "#DDA305",
                  "#40e0d0", "#FFED6F", "#CCEBC5", "#666666","#1f78b4")

#CIBERSORT
# To use CIBERSORT with immunedeconv package, need to register on cibersort website, obtain a license, and download the CIBERSORT source code.
# The source code package contains two files, which are required:
# CIBERSORT.R and LM22.txt
set_cibersort_binary(file.path(working_dir,"scripts/Maxwell_Zenodo/TCGA/Cibersort/CIBERSORT/CIBERSORT.R"))
set_cibersort_mat(file.path(working_dir, "scripts/Maxwell_Zenodo/TCGA/Cibersort/CIBERSORT/LM22.txt"))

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
#tpm_counts_used = tpm_counts_used[,-1]
colnames(tpm_counts_used)

dim(tpm_counts_used)
TPM_needed = tpm_counts_used
dataset = TPM_needed
rownames(dataset) <- make.names(TPM_needed$gene, unique = TRUE)
length(unique(TPM_needed$gene))

# set gene names as row header
head(dataset)
dim(dataset)
colnames(dataset)
dataset5 <- dataset[, -c(1)]
dim(dataset5 )
head(dataset5)
sample_order
# load metadata 
sample_meta = as.data.frame(design) %>%
  arrange(match(colnames(dataset5),Sample))

sample_meta$Sample
colnames(dataset5)
identical(sample_meta$Sample, colnames(dataset5))

rownames(dataset5)
rownames(sample_meta) = sample_meta$Sample
rownames(sample_meta)
# Create Seurat object
library(Matrix)

# Convert to sparse matrix
sparse_dataset5 <- Matrix(as.matrix(dataset5), sparse = TRUE)
colnames(sparse_dataset5)
rownames(sparse_dataset5)[grepl("ENS",rownames(sparse_dataset5))]
# Create the Seurat object
sample_seurat <- CreateSeuratObject(counts = as.matrix(dataset5))
colnames(sample_seurat)
rownames(sample_seurat)
sample_seurat <- AddMetaData(sample_seurat, metadata = sample_meta)

as.matrix(sample_seurat@assays$RNA@layers$counts)[c(1:5),c(1:48)]
# log-transform (as data are already TPM, do not perform "NormalizeData")
counts <-as.matrix(sample_seurat[["RNA"]]$counts)
counts_log <-log1p(counts)
#colnames(counts) = colnames(sample_seurat)
#rownames(counts) = rownames(sample_seurat)
counts[1:5,1:5]
counts_log[1:5,1:5]
colnames(counts)

# Re-create Seurat object with log-transformed counts
sample_seurat2 <- CreateSeuratObject(counts = counts_log)
#sample_seurat@assays$RNA@layers$data <- sample_seurat2[["RNA"]]$counts
sample_seurat[["RNA"]]$data = sample_seurat2[["RNA"]]$counts
# Reoder levels
sample_seurat$Group <- factor(x =sample_seurat$Group, levels =unique(sample_seurat$Group) )

# Score datasets with gene signatures  ------------------------------------------------

#Muscle signature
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
gene_list

gene_list = readRDS("01_input/all_immune_genes.RDS")
# Add scores using "Addmodulescore" fct
sample_seurat <- AddModuleScore(object = sample_seurat, assay = 'RNA', features = gene_list, name = names(gene_list),search=F,ctrl=100)
# rename metadata names of scores
col_start <- length(colnames(sample_seurat@meta.data)) - length(names(gene_list)) + 1
# identify number of last column with metadata scores
col_end <- length(colnames(sample_seurat@meta.data))
col_start 
col_end

# rename columns with score name
colnames(sample_seurat@meta.data)[col_start:col_end] <- names(gene_list)
colnames(sample_seurat@meta.data)


# Scale data
sample_seurat
ScaleData(sample_seurat)

# save object
result_dir
dir.create(result_dir,showWarnings = F)
saveRDS(sample_seurat, file.path(result_dir, 'sample_seurat_processed_allSig.rds'))

###heatmap
colnames(sample_seurat@meta.data)
heatmap_data = sample_seurat@meta.data[,c(15:ncol(sample_seurat@meta.data))]


heatmap_data.t = t(heatmap_data)
heatmap_data.t[1:5,1:5]



# install.packages("ComplexHeatmap")
#####newplot
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tibble)
library(grid)


library(pheatmap)

gex_matrix = as.matrix(heatmap_data.t)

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



breaks <- seq(-2, 2, length.out = 101)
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
heatmap_object <- pheatmap::pheatmap(
  gex_matrix,
  scale = "none",
  cluster_rows = T,
  cluster_cols = T,
  color = my_palette,            # Use custom color palette
  breaks =seq(-2, 2, length.out = 101),               # Scale between -3 and 3
  main = "heatmap for signature score (scale=row)",
  border_color = NA,
  angle_col = 90,
  annotation_col = dplyr::select(annotation,Diagnosis),
  annotation_colors = annotation_colors,
  #gaps_col = gaps_col,
  #annotation_row = gene_df_need,
  show_rownames = T,
  legend_breaks = c(-2, 0, 2),
  legend = T,
  #annotation_legend_param = list(
  #  ncol = 2                    # Splits legend into 2 columns
  #),
)



heatmap_file_path <- file.path(result_dir,"myeloid_score_results_scale_allsig.pdf")
pdf(heatmap_file_path,width=15,height=8)
print(heatmap_object)
dev.off()
