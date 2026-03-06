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
library(readr)
library(purrr)
## 0. show folder list
project = "ccrtegs57/analysis_set2_set1"
working_dir = "/data/CCRCCDI/analysis/ccrtegs57/analysis_set2_set1/"

setwd(working_dir)
getwd()
list.files(working_dir)
input_path = "01_input"
metadata_dir = "02_metadata_summary"
preprocess_path = "03_output_QC"
fusion_dir = "04_fusion_summary"
fusion_raw = "/data/CCRCCDI/analysis/ccrtegs57/RENEE_MCI_117_hg38_36/fusions"
dir.create(preprocess_path,showWarnings = F,recursive = T)
dir.create(fusion_dir ,showWarnings = F,recursive = T)
getwd()

alpha <- 0.1 # independent filtering, default

## get fusion results files

read_arriba_fusions <- function(f) {
  # read and clean header
  hdr <- readLines(f, n = 1)
  hdr <- sub("^#", "", hdr)  # remove leading '#'
  hdr <- gsub("transcript_id2direction1", "transcript_id2\tdirection1", hdr)  # fix missing tab
  
  cn <- strsplit(hdr, "\t", fixed = TRUE)[[1]]
  
  # read data (skip header line)
  x <- read_tsv(
    f,
    skip = 1,
    col_names = cn,
    show_col_types = FALSE
  )
  
  x %>% mutate(sample = sub("_fusions\\.tsv$", "", basename(f)))
}

fusion_files <- list.files(
  path = fusion_raw ,
  pattern = "\\_fusions\\.tsv$",
  full.names = TRUE
)
fusion_files = fusion_files[!grepl("0E8EZ7", fusion_files)]
length(fusion_files)
fusion_df <- purrr::map_dfr(fusion_files, read_arriba_fusions)  
fusion_df 


fusion_df <- fusion_df %>%
  mutate(fusion = paste(pmin(gene1, gene2), pmax(gene1, gene2), sep = "--")) %>%
  mutate(supporting_reads_split = split_reads1 + split_reads2) %>%
  mutate(supporting_reads_all  = split_reads1 + split_reads2 + discordant_mates) %>%
  arrange(sample, desc(supporting_reads_all)) 
colnames(fusion_df )
dim(fusion_df) #18151    34
write.table (fusion_df, paste0(fusion_dir,"/fusion_all.tsv"), row.names=F, quote = F,sep="\t")


fusion_df  = fusion_df  %>%
  filter (confidence != "low") %>%
  filter (supporting_reads_all > 5) %>%
  mutate(
    FOXO1_fusion =
      ifelse(
        fusion == "FOXO1--PAX3", "FOXO1--PAX3",
        ifelse(
          fusion == "FOXO1--PAX7", "FOXO1--PAX7",
          ifelse(
            grepl("FOXO1", fusion), "FOXO1--other",
            "Other"
          )
        )
      )
  )
  
dim(fusion_df) #1076   35
#now fusion_df contains only high and medium confidence fusion and supporting reads >5
write.table (fusion_df, paste0(fusion_dir,"/fusion_filtered.tsv"), row.names=F, quote = F,sep="\t")


table(fusion_df$confidence)


fusion_summary <- fusion_df %>%
  group_by(fusion) %>%
  summarise(
    n_samples = n_distinct(sample),
    samples = paste(unique(sample), collapse = ", "),
    max_support = max(supporting_reads_all, na.rm = TRUE),
    confidence_levels = paste(unique(confidence), collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(desc(n_samples), desc(max_support))

fusion_summary
write.table (fusion_summary, paste0(fusion_dir,"/fusion_filtered_summary.tsv"), row.names=F, quote = F,sep="\t")
dim(fusion_summary) #[1] 773   5


sample_summary <- fusion_df %>%
  # 1. Sort by supporting_reads_all descending within each sample
  arrange(sample, desc(supporting_reads_all)) %>%
  group_by(sample) %>%
  summarise(
    n_fusions = n(),
    # 2. Collapses fusions in the new sorted order
    fusions = paste(fusion, collapse = ", "),
    # 3. Extracts first and second fusion by index
    best_fusion = fusion[1],
    second_best_fusion = ifelse(n() >= 2, fusion[2], NA_character_),
    .groups = "drop"
  ) %>%
  mutate(
    FOXO1_fusion = dplyr::case_when(
      grepl("FOXO1--PAX3", fusions) & grepl("FOXO1--PAX7", fusions)
      ~ "FOXO1--PAX3,FOXO1--PAX7",
      grepl("FOXO1--PAX3", fusions)
      ~ "FOXO1--PAX3",
      grepl("FOXO1--PAX7", fusions)
      ~ "FOXO1--PAX7",
      grepl("FOXO1", fusions)
      ~ "FOXO1--other",
      TRUE
      ~ "Other"
    )
  )
dim(sample_summary) #[1] 112   6
table(sample_summary$FOXO1_fusion)
#FOXO1--PAX3 FOXO1--PAX7       Other 
#12           4          96 

write.table (sample_summary, paste0(fusion_dir,"/fusion_filtered_summary_sample.tsv"), row.names=F, quote = F,sep="\t")



fusion_matrix <- fusion_df %>%
  distinct(sample, fusion) %>%
  mutate(present = 1) %>%
  tidyr::pivot_wider(
    names_from = sample,
    values_from = present,
    values_fill = 0
  )
write.table (fusion_matrix , paste0(fusion_dir,"/fusion_filtered_matrix_sample.tsv"), row.names=F, quote = F,sep="\t")
