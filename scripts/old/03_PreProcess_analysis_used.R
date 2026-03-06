rm(list = ls(all.names = TRUE)) # will clear all objects including hidden objects
options(stringsAsFactors = F) 

library(tidyverse) 
library(RColorBrewer)
library(magrittr)
library(msigdbr)
library(tidyr)
library(dplyr)
library(DESeq2)
library(tibble)
## 0. show folder list
project = "ccrtegs6/Jambore_2025"
working_dir = paste0("/data/CCRCCDI/analysis/",project,"/analysis_CIBERSORT_all")

setwd(working_dir)
getwd()
list.files(working_dir)
input_path = "01_input"
metadata_dir = "02_metadata_summary"
preprocess_path = "03_output_QC"
dir.create(preprocess_path,showWarnings = F,recursive = T)

getwd()

alpha <- 0.1 # independent filtering, default

#  Prepare data --------------------
#design_file = paste0(metadata_dir, "/phs002790_323_combine_diagnosis.tsv")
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

expression_file = paste0(input_path,"/RSEM.genes.expected_count.all_samples.txt")
data <- read.table(
  expression_file ,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  quote = "\"",
  comment.char = "",
  blank.lines.skip = TRUE
)

dim(data) 
data[c(1:5),c(1:5)]
colnames(data) 
sample_order

data_new = data[,c("gene_id","GeneName",sample_order)]
data_new[c(1:25),c(1:5)]
colnames(data_new)

data = data_new

data$GeneName[grepl("_rRNA",data$GeneName)]
data <- data %>%
  mutate(gene_id = sub("\\.\\d+$", "",gene_id ))%>%
  mutate(GeneName= ifelse(grepl("rRNA",GeneName), gene_id,GeneName)) %>%
  mutate(GeneName= ifelse(grepl("7SK",GeneName), gene_id,GeneName)) %>%
  dplyr::rename(symbol = GeneName) 

data[c(1:25),c(1:5)]
safe_numeric_conversion <- function(x) {
  converted <- suppressWarnings(as.numeric(gsub(",", "", x)))
  ifelse(is.na(converted), NA, converted)
}

data[, -c(1,2)] <- lapply(data[, -c(1,2)], function(col) {
  if (is.character(col)) {
    return(sapply(col, safe_numeric_conversion))
  } else {
    return(col)
  }
})
data[, 1] <- iconv(data[, 1], "latin1", "UTF-8")
data[, 1] <- gsub(" |\"|\'", "", data[, 1])
dim(data)
data <- data[!duplicated(data[, 1]), ]
dim(data)
data[c(1:5),c(1:5)]

# Remove rows without genes IDs----------
dim(data)
data <- data[!is.na(data[, 1]), ]
dim(data)
rownames(data) <- data[, 1]
colnames(data)
sample_order
data_original = data[,c("gene_id","symbol",sample_order)]
data_original[c(1:5),c(1:5)]
write.table(data_original,paste0(preprocess_path,"/raw_count_48samples.txt"), sep = "\t",row.names = F, quote=F)
#data = data_original
# gete row count matrix now 
data <- as.matrix(data[, -c(1,2)])   
data = data[, match(sample_order, colnames(data))]
# Remove "-" or "." from sample names ----------
colnames(data) <- gsub("-", "", colnames(data))
colnames(data) <- gsub("\\.", "", colnames(data))
dim(data)
data[c(1:30),c(1:8)]


expr = as.data.frame(design)
rownames(expr) = design$Sample
colnames(expr) <- gsub("-", "", colnames(expr))
colnames(expr) <- gsub("\\.", "", colnames(expr))
rownames(expr) <- gsub("-", "", rownames(expr))
rownames(expr) <- gsub("\\.", "", rownames(expr))
rownames(expr) <- gsub(" ", "", rownames(expr))
expr

matches <- match(
  colnames(data), expr$Sample
)
matches
if (sum(is.na(matches))>0){
  matches <- matches[which(is.na(matches))] # remove NA
  cat("data and design do not match\n")
}

if ((length(unique(matches)) != ncol(data) ||
    nrow(expr) == 0 ||  nrow(expr) > 500)) {
  cat("Error!!! Sample information file not recognized. Column names
       must be exactly the same. Each row is a factor. Each column
       represent a sample.  Please see documentation on format.
       Please click on the Reset button and try again.")
}

################################################################################
# Here is the default parameter for preprocess the data
# This is to keep cells with min CPM >1 in at least 2 or 10% of samples which ever is bigger
min_counts = 1
n_min_samples_count = 2
sample_number = ncol(data)
if (sample_number/10 >2){
  n_min_samples_count = floor(sample_number/10)
}
n_min_samples_count
#n_min_samples_count =3
counts_transform = 1 #count_transform 2 is for VST: variance stabilizing transformation; 3 is for rlog; 1 is for EdgeR log2(CPM+1)
counts_log_start = 1 # this is pseudo count that will add to cpm for log2

data <- round(data, 0)
# Check if any columns have all zeros
if (any(apply(data, 2, function(col) all(col == 0)))) {
  cat("why some column has all 0 \n")
}

library(edgeR)
cat ("now filter out low expression genes and \n keep genes with min_counts > ",min_counts, ", in > ",n_min_samples_count, "samples\n")
data_filtered <- data[which(apply(edgeR::cpm(edgeR::DGEList(counts = data)),1,
  function(y) sum(y >= min_counts)) >= n_min_samples_count), ]
rownames(data_filtered) 
dim(data_filtered)

if(max(data_filtered) > 2e9) {
  scale_factor <- max(data_filtered) / (2^32 - 1)
  #round up scale_factor to the nearest integer
  scale_factor <- ceiling(scale_factor / 10 + 1) * 10 #  just to be safe.
  # divide by scale factor and round to the nearest integer, for the entire matrix, data
  data_filtered <- round(data_filtered / scale_factor)       
  # warning message via the showNotification function
  showNotification(paste("Data includes counts bigger than 2.15 billion (2^32). The data was divided by ", scale_factor,". Double check the data file. Is this really counts data? Proceed with caution."), duration = 60, type = "warning")
}


data[c(1:30),c(1:8)]
data_filtered[c(1:30),c(1:8)]
design
expr

#data[rownames(data)=="ENSG00000204531",]
#data_filtered[rownames(data_filtered)=="ENSG00000204531",]

#tem <- rep("A", dim(data_filtered)[2])
#tem[1] <- "B"
#print(tem)
tem = design$Group
col_data <- as.data.frame(cbind(colnames(data), tem))
colnames(col_data) <- c("sample", "groups")
col_data$groups <- factor(col_data$groups)
col_data 
dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = data_filtered,
  colData = col_data,
  design = ~groups
)
dds <- DESeq2::estimateSizeFactors(dds)

cat ("now select transform method ", counts_transform, ": EdgeR: log2(CPM + ", counts_log_start, ")\n")
if (counts_transform == 3) {
  data_processed <- DESeq2::rlog(dds, blind = TRUE)
  data_processed <- SummarizedExperiment::assay(data)
} else if (counts_transform == 2) {
  data_processed <- DESeq2::vst(dds, blind = TRUE)
  data_processed<- SummarizedExperiment::assay(data)
} else {
  data_processed <- log2(BiocGenerics::counts(
    dds,
    normalized = TRUE
  ) + counts_log_start)
}

data_processed_nolog <- BiocGenerics::counts(dds,normalized = TRUE)

df_processed = as.data.frame(data_processed) %>%
  rownames_to_column(var="gene_id") %>%
  left_join(data_original[,c(1,2)],by="gene_id") %>%
  relocate(symbol, .after = 1)
df_processed[c(1:5),c(1:5)]
colnames(df_processed)

df_processed_nolog = as.data.frame(data_processed_nolog) %>%
  rownames_to_column(var="gene_id") %>%
  left_join(data_original[,c(1,2)],by="gene_id") %>%
  relocate(symbol, .after = 1)
df_processed_nolog[c(1:5),c(1:5)]
colnames(df_processed)

write.table(df_processed,paste0(preprocess_path,"/preprocessed_data_48samples.txt"),sep="\t",row.names=F, quote=F)
write.table(df_processed_nolog,paste0(preprocess_path,"/preprocessed_data_48samples_nolog.txt"),sep="\t",row.names=F, quote=F)

write.table(df_processed[,-1],paste0(preprocess_path,"/preprocessed_data_48samples_forCIBERSORT.txt"),sep="\t",row.names=F, quote=F)
write.table(df_processed_nolog[,-1],paste0(preprocess_path,"/preprocessed_data_48samples_forCIBERSORT_nolog.txt"),sep="\t",row.names=F, quote=F)


dim(df_processed)
dim(df_processed_nolog)
colnames(df_processed)
colnames(df_processed_nolog)

#################load TPM####################################################
tpmcount_file = paste0(working_dir,"/",input_path,"/RSEM.genes.TPM.all_samples.txt")
tpmcount = read.table(tpmcount_file , header = TRUE,sep="\t")
dim(tpmcount)
tpmcount_new <- tpmcount[!grepl("PAR_Y", tpmcount$gene_id), ] %>%
  mutate(gene_id = sub("\\.\\d+$", "",gene_id ))%>%
  mutate(GeneName= ifelse(grepl("rRNA",GeneName), gene_id,GeneName)) %>%
  mutate(GeneName= ifelse(grepl("7SK",GeneName), gene_id,GeneName)) %>%
  dplyr::rename(symbol = GeneName) %>%
  filter(gene_id %in% df_processed$gene_id)
colnames(tpmcount_new)
tpmcount_new = tpmcount_new[,c("gene_id","symbol",sample_order)]
dim(tpmcount_new)
tpmcount_new[c(1:30),c(1:5)]
colnames(tpmcount_new)
head(tpmcount_new)
dim(tpmcount_new)

tpmcount_new_ori = as.matrix(tpmcount_new[,-c(1,2)])
rownames(tpmcount_new_ori) = tpmcount_new$gene_id
tpmcount_new_ori[1:5,1:5]



write.table(tpmcount_new,paste0(working_dir,"/",preprocess_path,"/RSEM.genes.TPM.48samples_filtered.txt"),  row.names=F, sep="\t",
            quote=F)
write.table(tpmcount_new[,-1],paste0(preprocess_path,"/RSEM.genes.TPM.48samples_filtered_forCIBERSORT.txt"),sep="\t",row.names=F, quote=F)


################################################################################
######Now let's do the raw count plot
generate_colors <- function(n, palette_name = "Set1") {
  # Ensure RColorBrewer is available
  if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
    stop("Package 'RColorBrewer' is required but not installed.")
  }
  
  # Validate palette name and get the maximum number of colors available
  if (!palette_name %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Invalid palette name provided. Please choose a valid palette name from RColorBrewer.")
  }
  
  max_colors <- RColorBrewer::brewer.pal.info[palette_name, "maxcolors"]
  
  if (n <= max_colors) {
    # If n is less than or equal to max_colors, use brewer.pal() directly
    return(RColorBrewer::brewer.pal(n, name = palette_name))
  } else {
    # If n is greater than max_colors, interpolate new colors
    base_colors <- RColorBrewer::brewer.pal(max_colors, name = palette_name)
    additional_colors_needed <- n - max_colors
    # Interpolate additional colors using grDevices
    additional_colors <- grDevices::colorRampPalette(base_colors)(n)
    return(additional_colors)
  }
}
counts = data_filtered
type = "raw"
if (ncol(counts) < 31) {
  x_axis_labels <- 16
} else {
  x_axis_labels <- 10
}


if (length(unique(groups)) <= 1 || length(unique(groups)) > 20) {
  plot_data <- data.frame(
    sample = as.factor(colnames(counts)),
    counts = colSums(counts) / 1e6,
    group = groups
  )
  
  plot <- ggplot2::ggplot(
    data = plot_data,
    ggplot2::aes(x = sample, y = counts)
  )
} else {
  grouping <- groups
  grouping
  color_palette <- generate_colors(n = length(unique(grouping)), palette_name = "Set2")
  
  plot_data <- data.frame(
    sample = factor(colnames(counts), levels = sample_order),
    counts = colSums(counts) / 1e6,
    group = factor(groups,levels = unique(groups)),
    grouping = factor(grouping, levels = unique(groups))
  )
  plot_data$sample
  plot <- ggplot2::ggplot(
    data = plot_data,
    ggplot2::aes(x = sample, y = counts, fill = grouping)
  ) +
    ggplot2::scale_fill_manual(values = color_palette)
}
plot <- plot +
  ggplot2::geom_bar(stat = "identity") +
  ggplot2::theme_light() +
  ggplot2::theme(
    legend.position = "right",
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(
      color = "black",
      size = 14
    ),
    axis.text.x = ggplot2::element_text(
      angle = 90,
      size = x_axis_labels,
      hjust = 1,vjust=0.5
    
    ),
    axis.text.y = ggplot2::element_text(
      size = 16
    ),
    plot.title = ggplot2::element_text(
      color = "black",
      size = 16,
      face = "bold",
      hjust = .5
    )
  ) +
  ggplot2::labs(
    title = paste("Total", type, "Read Counts (Millions)"),
    y = paste(type, "Counts (Millions)")
  )

plot
ggsave(paste0(preprocess_path,"/barplot_rawcount.pdf"),plot, height=6, width = 12)

################################################################################
## Now let's plot the normalized log2(CPM+1)
type = "processed"
counts = data_processed
#if (nlevels(groups) <= 1 | nlevels(groups) > 20) {
#  grouping <- NULL
#} else {
#  grouping <- groups
#}
#grouping
if (ncol(counts) < 31) {
  x_axis_labels <- 16
} else {
  x_axis_labels <- 10
}

longer_data <- tidyr::pivot_longer(
  data = as.data.frame(counts),
  colnames(counts),
  names_to = "sample",
  values_to = "expression"
)
longer_data$sample = factor(longer_data$sample,levels=sample_order)
grouping = groups
#longer_data$groups <- rep(groups, nrow(counts))
longer_data$grouping <- rep(grouping, nrow(counts))
longer_data$grouping = factor(longer_data$grouping, levels = unique(grouping))
#grouping <- groups
color_palette <- generate_colors(n = length(unique(grouping)), palette_name = "Set2")
color_palette 

generate_colors(n = 17, palette_name = "Dark2")
generate_colors(n = 12, palette_name = "Spectral")
generate_colors(n = 12, palette_name = "Pastel1")


plot_transform <- ggplot2::ggplot(
  data = longer_data,
  ggplot2::aes(x = sample, y = expression, fill = grouping)
) +
  ggplot2::scale_fill_manual(values = color_palette) +
  ggplot2::geom_boxplot(outlier.size = 0.5) +  # Make outlier dots smaller
  ggplot2::theme_light() +
  ggplot2::theme(
    legend.position = "right",
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(
      color = "black",
      size = 14
    ),
    axis.text.x = ggplot2::element_text(
      angle = 90,
      size = x_axis_labels,
      hjust=1,vjust=0.5
    ),
    axis.text.y = ggplot2::element_text(
      size = 16
    ),
    plot.title = ggplot2::element_text(
      color = "black",
      size = 16,
      face = "bold",
      hjust = .5
    )
  ) +
  ggplot2::labs(
    title = paste("Distribution of Transformed Data"),
    y = "Transformed Expression"
  )

plot_transform
ggsave(paste0(preprocess_path,"/boxplot_normalized_count.pdf"),plot_transform, height=6, width = 12)

################################################################################
## Now let's do heatmap
getwd()
source("scripts/iDEP2_scripts/fct_03_clustering_WY.R")
source("scripts/iDEP2_scripts/utils_analysis_random_WY.R")

dim(df_processed)
df_processed$User_ID =  df_processed$gene_id
df_processed$ensembl_ID = df_processed$gene_id
colnames(data_processed)
data_processed = data_processed[,c(sample_order)]
heatmap_data <- process_heatmap_data(
  data = data_processed,
  n_genes_max = 2000,
  # n_genes_min = 50,
  gene_centering = TRUE,
  gene_normalize = TRUE,
  sample_centering = FALSE,
  sample_normalize = FALSE,
  all_gene_names = df_processed[,c("ensembl_ID","symbol","User_ID")],
  select_gene_id = "User_ID"
)
dim(heatmap_data)
colnames(heatmap_data)
#install.packages("factoextra")
library(factoextra)

pdf(paste0(preprocess_path, "/kmean_elbow.pdf"),height= 4, width = 6)
k_means_elbow(heatmap_data = heatmap_data)
dev.off()

################################################################################
## Generate heatmap now
pdf(paste0(preprocess_path,"/heatmap_top2000.pdf"),height = 9, width=11)
expr$Group = factor(expr$Group,levels=unique(expr$Group))

expr
dim(expr)
dim(heatmap_data)

gene_need = rownames(heatmap_data)

library(RColorBrewer)

generate_colors <- function(n, palette_name = "Set2") {
  info <- RColorBrewer::brewer.pal.info
  stopifnot(palette_name %in% rownames(info))
  max_n <- info[palette_name, "maxcolors"]
  base_cols <- RColorBrewer::brewer.pal(max_n, palette_name)
  grDevices::colorRampPalette(base_cols)(n)
}

ht <- heatmap_main(
  data = heatmap_data,
  cluster_meth = "1",
  heatmap_cutoff = 5,
  sample_info = expr[,c(11,8),drop = FALSE],
  select_factors_heatmap = "All factors",
  dist_funs = dist_functions(),
  dist_function = "1",
  hclust_function = "average",
  sample_clustering = T,
  heatmap_color_select = c("blue", "white", "red"),
  row_dend = TRUE,
  k_clusters = NULL,
  re_run = FALSE,
  selected_genes = NULL
)
dev.off()
dim(heatmap_data)

################################################################################
################################################################################
## Here is to generate sample tree
tree_data = data_processed
max_gene <- apply(data_processed, 1, max)
# Remove bottom 25% lowly expressed genes, which inflate the PPC
tree_data <- tree_data[which(max_gene > quantile(max_gene)[3]), ]
# Center by gene
gene_centering = TRUE
gene_normalize = FALSE
sample_centering = FALSE
sample_normalize = FALSE
dist_funs = dist_functions()
dist_function = "1"
hclust_function = "average"
hclust_funs = hcluster_functions()
if (gene_centering) {
  tree_data <- tree_data - apply(tree_data, 1, mean)
}
# Normalize by gene
if (gene_normalize) {
  tree_data <- tree_data / apply(tree_data, 1, sd)
}
# Center and normalize by sample
tree_data <- scale(
  tree_data,
  center = sample_centering,
  scale = sample_normalize)

pdf(paste0(preprocess_path,"/sample_tree.pdf"), height = 12, width = 6)
par(mar = c(5, 4, 4, 12) + 0.1) 
plot(
  stats::as.dendrogram(
    hclust_funs[[hclust_function]]
    (dist_funs[[as.numeric(dist_function)]](t(tree_data)))
  ),
  xlab = "",
  ylab = paste(
    names(dist_funs)[as.numeric(dist_function)], "(",
    hclust_function, "linkage", ")"
  ),
  type = "rectangle",
  # leaflab = "textlike"
  horiz = TRUE
)
dev.off()



color_palette = c("#1B9E77" ,"#738040", "#fc8d62", "#C5A07A" ,"#979EC1", "#9B58A5", "#D03792", "#DB98AE", "navy", "#7FA718", "#a50026", "#DDA305",
                  "#40e0d0", "#FFED6F", "#CCEBC5", "#666666","#1f78b4")
#c( "#1B9E77", "#738040", "#CC6309", "#B16548", "#826D9B", "#9B58A5", "#D03792", "#C44A6D" ,"#88843A" ,
#                   "#7FA718", "#BBA90B", "#DDA305","#BF8B12", "#A17421" ,"#836D43" ,"#666666")
names(color_palette) = unique(expr$Group)
##########do PCA now
# PCA
library(PCAtools)
#gene_exp = tpmcount_new2[,-c(1,2)]
subset = "all"
for (subset in c("all")){
  dim(data_processed)
  gene_exp = data_processed  #[,-c(1,2)]
  dim(gene_exp)
  pca_result <- prcomp(gene_exp, scale. = TRUE)  # Perform PCA
  pcs <- pca_result$x  # Extract PC scores
  sample_info =as.data.frame(design) 
  match(  rownames(sample_info),colnames(gene_exp))
  sample_info <- sample_info[colnames(gene_exp), ]

  rownames(sample_info)
  pca_path = file.path(preprocess_path,"pca")
  dir.create(pca_path,showWarnings = F,recursive = T)
  if (subset != "all") {
    cell_line = subset
    sample_info = sample_info[sample_info$Cell_Line == cell_line,]
    gene_exp = data_processed[,rownames(sample_info)]
    dim(gene_exp)
    pca_result <- prcomp(gene_exp, scale. = TRUE)  # Perform PCA
    pcs <- pca_result$x  # Extract PC scores
  }
  
  p1 = pca(gene_exp, metadata = sample_info, removeVar = 0.3)
  p1
  pc_scores <- p1$rotated
  pca_data <- data.frame(pc_scores, p1$metadata)
  head(pca_data)
  pca_factors <- c("Group") 

  anova_results_df <- data.frame(Factor = character(),
                                 PC = character(),
                                 PValue = numeric(),
                                 stringsAsFactors = FALSE)
  for (factor in pca_factors) {
    for (pc in colnames(pca_data)[1:3]) { 
      # Perform ANOVA
      anova_result <- aov(as.formula(paste(pc, "~", factor)), data = pca_data)
      
      # Extract p-value
      p_value <- summary(anova_result)[[1]]["Pr(>F)"][1,1]
      
      # Store results
      anova_results_df <- rbind(anova_results_df, 
                                data.frame(Factor = factor, PC = pc, PValue = p_value))
    }
  }
  anova_results_df
  # View the ANOVA results
  anova_results_df = anova_results_df %>%
    mutate(Significance = ifelse(PValue <0.05, "significant", "ns"))
  print(anova_results_df)
  write.table(anova_results_df,paste0(pca_path,"/Jambore_2025_pca_cor_",subset,".tab"),sep="\t",row.names=F,quote=F)
  
  p_scr = screeplot(p1, axisLabSize = 12, titleLabSize = 22)
  p_scr
  ggsave(paste0(pca_path,"/Jambore_2025_scree_",subset,".pdf"),p_scr,width=8,height=6)
  
  
  custom_shapes <- c(16, 17, 15, 3, 7, 8, 10, 12, 13, 18, 25, 9) 
  for (i in c("PC1","PC2")) {
    for (j in c("PC2","PC3")) {
      if (i != j){
        p_now = biplot(p1,
                       x = i,
                       y = j,
                       colby = pca_factors[1],
                       #shape = pca_factors[2],
                       #hline = 0, vline = 0,
                       #encircle = T, encircleFill = T,
                       pointSize = 4,
                       legendPosition = 'right') +
          scale_color_manual(values = color_palette)
          #scale_shape_manual(values = custom_shapes[1:12])
        file = paste0(pca_path,"/Jambore_2025_biplot_",i,j,"_",subset,".pdf")
        print(file)
        ggsave(file,plot =p_now, width=11,height=6.5)
      }
      else{
        print(i)
        print(j)
      }
    }
  }
  
  for (i in c("PC1","PC2")) {
    for (j in c("PC2","PC3")) {
      if (i != j){
        p_now = biplot(p1,
                       x = i,
                       y = j,
                       colby = pca_factors[1],
                       #shape = pca_factors[2],
                       #hline = 0, vline = 0,
                       #encircle = T, encircleFill = T,
                       pointSize = 4,  labSize = 0,drawConnectors=F,
                       legendPosition = 'right') +
          #scale_shape_manual(values = custom_shapes[1:12]) +
          scale_color_manual(values = color_palette)
        file = paste0(pca_path,"/Jambore_2025_biplot_",i,j,"_nolabel_",subset,".pdf")
        print(file)
        ggsave(file,plot =p_now, width=10,height=6)
      }
      else{
        print(i)
        print(j)
      }
    }
  }
  
}
