################################################################################
# Bulk RNA-seq Data Preprocessing Pipeline
# Project: ccrtegs75/analysis_set2_set1
# Purpose: Quality control, normalization, and exploratory analysis of RNA-seq data
# Part of the code are form iDEP2 platform
################################################################################

# ============================================================================ #
# 0. ENVIRONMENT SETUP
# ============================================================================ #

# Clear workspace
rm(list = ls(all.names = TRUE))
options(stringsAsFactors = FALSE)

# Load required libraries
library(tidyverse)
library(RColorBrewer)
library(magrittr)
library(msigdbr)
library(tidyr)
library(dplyr)
library(DESeq2)
library(tibble)
library(edgeR)
library(factoextra)
library(ComplexHeatmap)
library(dendextend)
library(PCAtools)


# ============================================================================ #
# 1. DIRECTORY CONFIGURATION
# ============================================================================ #

# Set project and working directories
project <- "ccrtegs57/analysis_set2_set1"
working_dir <- "/data/CCRCCDI/analysis/ccrtegs57/analysis_set2_set1/"

setwd(working_dir)
cat("Working directory:", getwd(), "\n")
list.files(working_dir)

# Define input/output paths
input_path <- "01_input"
metadata_dir <- "02_metadata_summary"
preprocess_path <- "03_output_QC"
dir.create(preprocess_path, showWarnings = FALSE, recursive = TRUE)

# Set statistical parameters
alpha <- 0.1  # Threshold for independent filtering (DESeq2 default)



# ============================================================================ #
# 2. LOAD AND PREPARE METADATA
# ============================================================================ #

# Load sample metadata with diagnosis information
design_file <- paste0(metadata_dir, "/phs002790_116_combine_diagnosis_with_image.tsv")
cat("Loading metadata from:", design_file, "\n")

df_all <- read.table(
  design_file, 
  stringsAsFactors = FALSE,
  quote = "\"",
  comment.char = "",
  blank.lines.skip = TRUE,
  sep = "\t",
  header = TRUE
)

cat("Total samples in metadata:", nrow(df_all), "\n")

# Load selected participant IDs
participant_need <- readLines(file.path(input_path, "selected_116_participant.txt"))
cat("Number of selected participants:", length(participant_need), "\n")

# Filter and select relevant metadata columns
df_need <- df_all[, c(
  "participant",
  "first_diagnosis",
  "Paper_Diagnosis",
  "sample_id",
  "age_at_diagnosis_participant",
  "diagnosis_comment",
  "anatomic_site.x",
  "fixation_method"
)] %>%
  dplyr::filter(participant %in% participant_need)
dim(df_need)

# Rename columns for clarity
colnames(df_need) <- c(
  "participant",
  "first_diagnosis",
  "participant_diagnosis",
  "sample_id",
  "age_at_diagnosis_participant",
  "diagnosis_comment",
  "anatomic_site",
  "fixation_method"
)

# Create unique sample identifiers
df_need <- df_need %>%
  mutate(
    Fastq = paste0(participant, "_", sample_id),
    Sample = Fastq
  )

# Order design matrix by participant order
design <- df_need
design <- design[match(participant_need, design$participant), ]
rownames(design) <- design$Sample

sample_order <- design$Sample
cat("Sample order established. Total samples:", length(sample_order), "\n")

# ============================================================================ #
# 3. PROCESS GROUP INFORMATION using Paper_diagnosis (now participant_diagnosis)
# ============================================================================ #

# Clean up diagnosis names for grouping (remove special characters)
design$Group <- design$participant_diagnosis %>%
  gsub(", ", "_", .) %>%
  gsub("-", "_", .) %>%
  gsub(" ", "_", .) %>%
  gsub("::", "_", .) %>%
  gsub("/", "_", .)

cat("Diagnosis groups:\n")
print(table(design$Group))
cat("Total unique groups:", length(table(design$Group)), "\n")

# Recode fixation method
design <- design %>%
  mutate(fixation_method = ifelse(fixation_method == "f", "FFPE", "OCT"))

groups <- design$Group
table(groups)
length(table(groups))



# ============================================================================ #
# 4. LOAD GENE EXPRESSION DATA
# ============================================================================ #

# Load RSEM expected counts
expression_file <- paste0(input_path, "/RSEM.genes.expected_count.all_samples.txt")
cat("Loading expression data from:", expression_file, "\n")

data <- read.table(
  expression_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  quote = "\"",
  comment.char = "",
  blank.lines.skip = TRUE
)

cat("Expression matrix dimensions:", dim(data), "\n")

# Reorder samples to match design matrix
length(sample_order)
data_new <- data[, c("gene_id", "GeneName", sample_order)]
data <- data_new
dim(data)



# ============================================================================ #
# 5. CLEAN GENE ANNOTATIONS
# ============================================================================ #

# Process gene IDs and symbols
# - Remove version numbers from Ensembl IDs
# - Use Ensembl ID for rRNA and 7SK genes (no standard symbols)
data <- data %>%
  mutate(gene_id = sub("\\.\\d+$", "", gene_id)) %>%
  mutate(GeneName = ifelse(grepl("rRNA", GeneName), gene_id, GeneName)) %>%
  mutate(GeneName = ifelse(grepl("7SK", GeneName), gene_id, GeneName)) %>%
  dplyr::rename(symbol = GeneName)

# Convert all count columns to numeric
safe_numeric_conversion <- function(x) {
  converted <- suppressWarnings(as.numeric(gsub(",", "", x)))
  ifelse(is.na(converted), NA, converted)
}

data[, -c(1, 2)] <- lapply(data[, -c(1, 2)], function(col) {
  if (is.character(col)) {
    return(sapply(col, safe_numeric_conversion))
  } else {
    return(col)
  }
})

# Clean gene IDs
data[, 1] <- iconv(data[, 1], "latin1", "UTF-8")
data[, 1] <- gsub(" |\"|\'", "", data[, 1])

# Remove duplicate gene IDs
cat("Genes before duplicate removal:", nrow(data), "\n")
data <- data[!duplicated(data[, 1]), ]
cat("Genes after duplicate removal:", nrow(data), "\n")

# Remove rows without gene IDs
data <- data[!is.na(data[, 1]), ]
rownames(data) <- data[, 1]
cat("Genes after non geneid removal:", nrow(data), "\n")

# Save original data with annotations
data_original <- data[, c("gene_id", "symbol", sample_order)]
write.table(
  data_original,
  paste0(preprocess_path, "/raw_count_116samples.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("Raw count matrix saved.\n")


# ============================================================================ #
# 6. PREPARE COUNT MATRIX
# ============================================================================ #

# Extract count matrix
data <- as.matrix(data[, -c(1, 2)])
data <- data[, match(sample_order, colnames(data))]

# Remove special characters from column names
colnames(data) <- gsub("-", "", colnames(data))
colnames(data) <- gsub("\\.", "", colnames(data))

# Prepare expression metadata
expr <- as.data.frame(design)
rownames(expr) <- design$Sample
colnames(expr) <- gsub("-", "", colnames(expr))
colnames(expr) <- gsub("\\.", "", colnames(expr))
rownames(expr) <- gsub("-", "", rownames(expr))
rownames(expr) <- gsub("\\.", "", rownames(expr))
rownames(expr) <- gsub(" ", "", rownames(expr))

# Validate sample matching
matches <- match(colnames(data), expr$Sample)
matches
if (sum(is.na(matches)) > 0) {
  cat("WARNING: Data and design matrices do not match!\n")
}

if ((length(unique(matches)) != ncol(data) ||
    nrow(expr) == 0 ||  nrow(expr) > 500)) {
  cat("Error!!! Sample information file not recognized. Column names
       must be exactly the same. Each row is a factor. Each column
       represent a sample.")
}



# ============================================================================ #
# 7. FILTER LOW EXPRESSION GENES
# ============================================================================ #

# Set filtering parameters
min_counts <- 1  # Minimum CPM threshold
n_min_samples_count <- 2  # Minimum number of samples
sample_number <- ncol(data)

# Adjust sample threshold for larger datasets (5% of samples)
if (sample_number / 10 > 2) {
  n_min_samples_count <- floor(sample_number / 20)
}

cat("Filtering genes with CPM >", min_counts, "in at least", n_min_samples_count, "samples\n")
#Filtering genes with CPM > 1 in at least 5 samples

# Round counts to integers
data <- round(data, 0)

# Check for all-zero columns
if (any(apply(data, 2, function(col) all(col == 0)))) {
  cat("WARNING: Some samples have all zero counts!\n")
}

# Filter genes using edgeR CPM
data_filtered <- data[which(
  apply(edgeR::cpm(edgeR::DGEList(counts = data)), 1,
        function(y) sum(y >= min_counts)) >= n_min_samples_count
), ]

cat("Genes before filtering:", nrow(data), "\n")
cat("Genes after filtering:", nrow(data_filtered), "\n")
#Genes after filtering: 25810 

# Handle extremely large count values (if any)
if (max(data_filtered) > 2e9) {
  scale_factor <- ceiling((max(data_filtered) / (2^32 - 1)) / 10 + 1) * 10
  data_filtered <- round(data_filtered / scale_factor)
  cat("WARNING: Counts exceed 2^32. Data scaled by factor:", scale_factor, "\n") 
}

# ============================================================================ #
# 8. NORMALIZATION WITH DESEQ2
# ============================================================================ #

# Set transformation method
counts_transform <- 1  # 1 = log2(CPM+1), 2 = VST, 3 = rlog
counts_log_start <- 1  # Pseudo-count for log transformation

# Create DESeq2 dataset
match(colnames(data_filtered), rownames(design))
col_data <- data.frame(
  sample = colnames(data_filtered),
  groups = design$Group
)
col_data$groups <- factor(col_data$groups)

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = data_filtered,
  colData = col_data,
  design = ~groups
)

# Estimate size factors for normalization
dds <- DESeq2::estimateSizeFactors(dds)
dds

# Apply selected transformation
cat("Applying transformation method:", counts_transform, "\n")
##We are using log2(CPM+1) method for normalization
if (counts_transform == 3) {
  # Regularized log transformation
  data_processed <- DESeq2::rlog(dds, blind = TRUE)
  data_processed <- SummarizedExperiment::assay(data_processed)
} else if (counts_transform == 2) {
  # Variance stabilizing transformation
  data_processed <- DESeq2::vst(dds, blind = TRUE)
  data_processed <- SummarizedExperiment::assay(data_processed)
} else {
  # Log2(CPM + 1)
  print("We are using log2(CPM+1) method for normalization")
  data_processed <- log2(
    BiocGenerics::counts(dds, normalized = TRUE) + counts_log_start
  )
}

# Get normalized counts without log transformation
data_processed_nolog <- BiocGenerics::counts(dds, normalized = TRUE)



# ============================================================================ #
# 9. SAVE PROCESSED DATA
# ============================================================================ #

# Add gene annotations to processed data
df_processed <- as.data.frame(data_processed) %>%
  rownames_to_column(var = "gene_id") %>%
  left_join(data_original[, c(1, 2)], by = "gene_id") %>%
  relocate(symbol, .after = 1)

df_processed_nolog <- as.data.frame(data_processed_nolog) %>%
  rownames_to_column(var = "gene_id") %>%
  left_join(data_original[, c(1, 2)], by = "gene_id") %>%
  relocate(symbol, .after = 1)

# Save processed matrices
write.table(
  df_processed,
  paste0(preprocess_path, "/preprocessed_data_116samples.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  df_processed_nolog,
  paste0(preprocess_path, "/preprocessed_data_116samples_nolog.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Save CIBERSORT-compatible format (without gene_id column)
write.table(
  df_processed[, -1],
  paste0(preprocess_path, "/preprocessed_data_116samples_forCIBERSORT.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  df_processed_nolog[, -1],
  paste0(preprocess_path, "/preprocessed_data_116samples_forCIBERSORT_nolog.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("Processed data saved successfully.\n")



# ============================================================================ #
# 10. PROCESS TPM DATA
# ============================================================================ #

# Load TPM counts from RSEM
tpmcount_file <- paste0(working_dir, "/", input_path, "/RSEM.genes.TPM.all_samples.txt")
tpmcount <- read.table(tpmcount_file, header = TRUE, sep = "\t")

cat("Processing TPM data. Original dimensions:", dim(tpmcount), "\n")

# Filter and process TPM data
tpmcount_new <- tpmcount %>%
  dplyr::filter(!grepl("PAR_Y", gene_id)) %>%
  mutate(gene_id = sub("\\.\\d+$", "", gene_id)) %>%
  mutate(GeneName = ifelse(grepl("rRNA", GeneName), gene_id, GeneName)) %>%
  mutate(GeneName = ifelse(grepl("7SK", GeneName), gene_id, GeneName)) %>%
  dplyr::rename(symbol = GeneName) %>%
  dplyr::filter(gene_id %in% df_processed$gene_id) %>%
  dplyr::select(gene_id, symbol, all_of(sample_order))

cat("Filtered TPM dimensions:", dim(tpmcount_new), "\n")

                                      
# Save TPM data
write.table(
  tpmcount_new,
  paste0(preprocess_path, "/RSEM.genes.TPM.116samples_filtered.txt"),
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)

write.table(
  tpmcount_new[, -1],
  paste0(preprocess_path, "/RSEM.genes.TPM.116samples_filtered_forCIBERSORT.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)



# ============================================================================ #
# 11. HELPER FUNCTION: GENERATE COLORS
# ============================================================================ #

generate_colors <- function(n, palette_name = "Set1") {
  if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
    stop("Package 'RColorBrewer' is required but not installed.")
  }
  
  if (!palette_name %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Invalid palette name. Choose a valid RColorBrewer palette.")
  }
  
  max_colors <- RColorBrewer::brewer.pal.info[palette_name, "maxcolors"]
  
  if (n <= max_colors) {
    return(RColorBrewer::brewer.pal(n, name = palette_name))
  } else {
    base_colors <- RColorBrewer::brewer.pal(max_colors, name = palette_name)
    return(grDevices::colorRampPalette(base_colors)(n))
  }
}




# ============================================================================ #
# 12. QUALITY CONTROL PLOTS: RAW COUNTS
# ============================================================================ #

cat("\n=== Generating QC plots ===\n")

counts <- data_filtered
type <- "raw"

# Adjust label size based on sample count
x_axis_labels <- ifelse(ncol(counts) < 31, 16, 10)

# Prepare plot data
grouping <- groups
color_palette <- generate_colors(
  n = length(unique(grouping)),
  palette_name = "Set2"
)

#[1] "#66C2A5" "#87B695" "#A9AA86" "#CB9E77" "#ED9268" "#ED8F6F" "#D49387" "#BB989E" "#A29CB6" "#8F9FCA"
#[11] "#A49AC8" "#B895C7" "#CC90C5" "#E18BC3" "#DC96B1" "#CDA898" "#BFB97E" "#B0CB65" "#ABD851" "#BFD849"
#[21] "#D3D840" "#E8D838" "#FCD830" "#F9D442" "#F4D059" "#EECB70" "#E8C686" "#E0C297" "#D4BE9E" "#C9BAA4"
#[31] "#BEB6AC" "#B3B3B3"

if (length(unique(groups)) <= 1 || length(unique(groups)) > 40) {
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
  groups
  sample_order_by_group <- order(factor(groups, levels = unique(groups)))
  plot_data <- data.frame(
    sample = factor(colnames(counts)[sample_order_by_group], 
                    levels = colnames(counts)[sample_order_by_group]),
    counts = colSums(counts)[sample_order_by_group] / 1e6,
    group = factor(groups[sample_order_by_group], levels = unique(groups)),
    grouping = factor(grouping[sample_order_by_group], levels = unique(groups))
  )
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
ggsave(paste0(preprocess_path,"/barplot_rawcount.pdf"),plot, height=6, width = 24)

################################################################################
# ============================================================================ #
# 12. QUALITY CONTROL PLOTS: Log2(CPM+1) normalized count
# ============================================================================ #

type = "processed"
counts = data_processed
ordered_sample_names <- colnames(counts)[sample_order_by_group]
ordered_groups <- grouping[sample_order_by_group]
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
longer_data$sample =  factor(longer_data$sample, levels = ordered_sample_names)
longer_data$grouping <- rep(grouping, nrow(counts))
longer_data$grouping = factor(longer_data$grouping, levels = unique(grouping))
#grouping <- groups
#color_palette <- generate_colors(n = length(unique(grouping)), palette_name = "Set2")
color_palette 

#generate_colors(n = 17, palette_name = "Dark2")
#generate_colors(n = 12, palette_name = "Spectral")
#generate_colors(n = 12, palette_name = "Pastel1")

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
ggsave(paste0(preprocess_path,"/boxplot_normalized_count.pdf"),plot_transform, height=6, width = 24)

################################################################################
# ============================================================================ #
# 14. HEATMAP ANALYSIS
# ============================================================================ #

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
pdf(paste0(preprocess_path,"/heatmap_top2000.pdf"),height = 10, width=20)
expr$Group = factor(expr$Group,levels=unique(expr$Group))

expr
dim(expr)
dim(heatmap_data)

gene_need = rownames(heatmap_data)

ht <- heatmap_main(
  data = heatmap_data,
  cluster_meth = "1",
  heatmap_cutoff = 5,
  sample_info = expr[,c(11),drop = FALSE], ##expr[,c(11),drop = FALSE] this is for diagnosis and fixation methods
  select_factors_heatmap = "All factors",
  dist_funs = dist_functions(),
  dist_function = "1",
  hclust_function = "average",
  sample_clustering = T,
  heatmap_color_select = c("blue", "white", "red"),
  row_dend = TRUE,
  k_clusters = NULL,
  re_run = FALSE,
  selected_genes = NULL,
  color_palette = color_palette
)
dev.off()
dim(heatmap_data)

library(ComplexHeatmap)
ht2 <- ht                 # important: realize clustering + layout
col_ord <- column_order(ht2)    # returns the column order
colnames(heatmap_data)[col_ord]
design$participant_diagnosis[col_ord]
design_heatmap_ordered = design[col_ord,]
write.table(design_heatmap_ordered, paste0(preprocess_path,"/design_heatmap_order.tsv"),sep="\t", row.names=F, quote=F)

################################################################################
# ============================================================================ #
# 15. HIERARCHICAL CLUSTERING: SAMPLE TREE
# ============================================================================ #

## Here is to generate sample tree
tree_data = data_processed
max_gene <- apply(data_processed, 1, max)
# Remove bottom 25% lowly expressed genes, which inflate the PPC
#tree_data <- tree_data[which(max_gene > quantile(max_gene)[3]), ]
tree_data <- tree_data[max_gene > quantile(max_gene, 0.25), ]
dim(tree_data)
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

pdf(paste0(preprocess_path,"/sample_tree.pdf"), height = 24, width = 6)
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

pdf(paste0(preprocess_path,"/sample_tree_vertical.pdf"), height = 6, width = 24)
par(mar = c(12, 4, 5, 4) + 0.1) 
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
  horiz = F
)
dev.off()



# ============================================================================ #
# 16. ENHANCED DENDROGRAM WITH COLORED BARS
# ============================================================================ #

# Make a named vector: diagnosis per sample
diag_vec <- setNames(as.character(col_data$groups), col_data$sample)
# reorder to match expression matrix columns
diag_vec <- diag_vec[colnames(tree_data)]

d  <- dist_funs[[as.numeric(dist_function)]](t(tree_data))
hc <- hclust_funs[[hclust_function]](d)
dend <- as.dendrogram(hc)
labels(dend)
sample_tree_order <- colnames(tree_data)[hc$order]   # or rownames(t(tree_data))[hc$order]
sample_tree_order

diag_fac <- factor(diag_vec[sample_tree_order])
levs <- levels(diag_fac)


diag_cols_map <- color_palette
names(diag_cols_map ) =unique(expr$Group)
diag_cols <- diag_cols_map[as.character(diag_fac)]

library(dendextend)

pdf(paste0(preprocess_path,"/sample_tree_new.pdf"), height = 24, width = 10)

par(mar = c(4, 4, 4, 20) + 0.1)

plot(dend, horiz = TRUE, xlab = "", 
     ylab = paste(names(dist_funs)[as.numeric(dist_function)], "(",
                  hclust_function, "linkage", ")"),
     type = "rectangle")

# add diagnosis color bar aligned to leaves

colored_bars(
  colors = diag_cols,
  dend = dend,
  rowLabels = "participant_diagnosis",
  horiz = TRUE,
  sort_by_labels_order = FALSE,
  y_shift = -0.1
)
par(xpd = NA)  # allow drawing outside plot region

legend(
  "right",
  inset = c(-1, 0),   # negative x inset pushes legend outward
  legend = levs,
  fill = diag_cols_map[levs],
  cex = 0.7,
  bty = "n"
)

dev.off()


pdf(paste0(preprocess_path,"/sample_tree_new_vertical.pdf"), height = 10, width = 24)

par(mar = c(25, 4, 4, 4) + 0.1)

plot(dend, horiz = F, xlab = "", 
     ylab = paste(names(dist_funs)[as.numeric(dist_function)], "(",
                  hclust_function, "linkage", ")"),
     type = "rectangle")

# add diagnosis color bar aligned to leaves

colored_bars(
  colors = diag_cols,
  dend = dend,
  rowLabels = "participant_diagnosis",
  horiz = F,
  sort_by_labels_order = FALSE
)
par(xpd = NA)  # allow drawing outside plot region

legend(
  "bottom",
  inset = c(0, -0.8),   # negative x inset pushes legend outward
  legend = levs,
  fill = diag_cols_map[levs],
  ncol = 5,
  cex = 1,
  bty = "n"
)

dev.off()

design_tree_ordered = design[match(sample_tree_order,design$Sample),]
design_tree_ordered[1:5,1:5]
write.table(design_tree_ordered, paste0(preprocess_path,"/design_sampleTree_order.tsv"),sep="\t", row.names=F, quote=F)


color_palette = color_palette
names(color_palette) = unique(expr$Group)
color_df = data.frame(
  Group = unique(expr$Group),
  Color = color_palette
)

color_df 
write.table(color_df, paste0(preprocess_path,"/color_palette.tsv"),sep="\t", row.names=F, quote=F)

# ============================================================================ #
# 17. PRINCIPAL COMPONENT ANALYSIS (PCA)
# ============================================================================ #

cat("\n=== Performing PCA ===\n")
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
  ggsave(paste0(pca_path,"/Jambore_2025_scree_",subset,".pdf"),p_scr,width=12,height=6)
  
  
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
        ggsave(file,plot =p_now, width=32,height=13)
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
        ggsave(file,plot =p_now, width=15,height=6)
      }
      else{
        print(i)
        print(j)
      }
    }
  }
  
}
