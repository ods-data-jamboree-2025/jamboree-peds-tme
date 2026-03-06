rm(list = ls(all.names = TRUE)) # will clear all objects including hidden objects
options(stringsAsFactors = F) 

library(readxl)
library(purrr)
library(dplyr)
library(tidyverse)

working_dir = "/data/CCRCCDI/analysis/ccrtegs57/analysis_set2_set1/"
setwd(working_dir)
metadata_dir = "01_input"
accession = "phs002790"
summary_dir = "02_metadata_summary"
dir.create(summary_dir, showWarnings = F)

metadata_file = file.path(metadata_dir,"CCDI_Submission_Template_v3.1.0_phs002790_JoinRy_2025-11-10_ori.xlsx")

# pick tabs by name
tabs <- c("sequencing_file", "sample", "participant","diagnosis","treatment_response","pathology_file")

# read each tab into a named list of data frames
dfs <- tabs |> setNames(tabs) |>
  map(~ read_excel(metadata_file, sheet = .x, col_types = "text", .name_repair = "unique"))

# access
dfs$sequencing_file
colnames(dfs$sequencing_file)
sequences_file_need = dfs$sequencing_file[dfs$sequencing_file$library_strategy=="RNA-Seq",]
sample_needed = unique(sequences_file_need$sample.sample_id)
dim(sequences_file_need)


# get sample datafram with only the one with RNASeq sample_df_need
sample_df_need = dfs$sample[ dfs$sample$sample_id %in% sample_needed,]
dim(sample_df_need )
colnames(sample_df_need)
#[1] "type"                          "participant.participant_id"    "pdx.pdx_id"                   
#[4] "cell_line.cell_line_id"        "sample_id"                     "tumor_classification"         
#[7] "anatomic_site"                 "participant_age_at_collection" "sample_tumor_status"          
#[10] "sample_description"            "percent_tumor"                 "percent_necrosis"             
#[13] "crdc_id"                       "id"                            "participant.id"               
#[16] "pdx.id"                        "cell_line.id"                 
table(sample_df_need$sample_tumor_status)
participant_need = unique(sample_df_need$participant.participant_id)
length(participant_need)
#total 639 samples from 639 participant

# load sample.id for first set and second set
# set1 has 323 samples, set2 has 316 samples. 639 samples in total
set1_sample = readLines(file.path(metadata_dir,"sample.id_set1.txt"))
set2_sample = readLines(file.path(metadata_dir,"sample.id_set2.txt"))
#set2_sample = set2_sample[!set2_sample %in% "0E8EZ7"]
length(set1_sample) #323 samples
length(set2_sample) #316 samples - "0E8EZ7" = 315samples

set1_participant = readLines(file.path(metadata_dir,"participant_set1.txt"))
set2_participant = readLines(file.path(metadata_dir,"participant_set2.txt"))
#set2_participant = set2_participant[!set2_participant %in% "PBCCFK"]
length(set1_participant) #323 participant
length(set2_participant) #316 participant - "PBCCFK" = 315 participant


# get participant needed participant_df_need
participant_df_need = dfs$participant[dfs$participant$participant_id %in% participant_need,]
dim(participant_df_need)
table(participant_df_need$race)
table(participant_df_need$sex_at_birth)
table(participant_df_need$race, participant_df_need$sex_at_birth)
df_wide <- as.data.frame.matrix(with(participant_df_need,
                                     table(race, sex_at_birth, useNA = "ifany")))
df_wide$Total = df_wide$Female + df_wide$Male
df_wide = df_wide %>%
  arrange(-Total)
df_wide <- rbind(df_wide, Total = colSums(df_wide, na.rm = TRUE)) 
df_wide
write.table(df_wide,file.path(working_dir,"02_metadata_summary/phs002790_participant_summary.tsv"), sep="\t", quote=F, row.names=T)


# get diagnosis needed diagnosis_df_need
colnames( dfs$diagnosis)
#####only the first set samples has diagnosis for sample. the second set of samples only have diagnosis for participant.
#diagnosis_df_need= dfs$diagnosis[dfs$diagnosis$sample.sample_id %in% sample_needed,]
diagnosis_df_need= dfs$diagnosis[dfs$diagnosis$participant.participant_id %in% participant_df_need$participant_id,]
dim(diagnosis_df_need)

#diagnosis_df_need$participant = gsub("_diag.*","",diagnosis_df_need$diagnosis_id)
diagnosis_df_need$participant = diagnosis_df_need$participant.participant_id
diagnosis_df_need = diagnosis_df_need[,-2]
diagnosis_df_need <- diagnosis_df_need %>% relocate(participant, .after = 1)
dim(diagnosis_df_need)
diagnosis_df_need = diagnosis_df_need %>%
  mutate(set = ifelse(participant %in% set1_participant,"set1","set2"))
diagnosis_df_need = diagnosis_df_need %>%
  mutate(set = ifelse(participant %in% set1_participant,"set1","set2"))
diagnosis_df_need = diagnosis_df_need  %>%
  distinct(participant, .keep_all = TRUE)
dim(diagnosis_df_need)

diagnosis_sum = as.data.frame(table(diagnosis_df_need$diagnosis_comment))
diagnosis_sum = as.data.frame(table(diagnosis_df_need$diagnosis, diagnosis_df_need$set))
dim(diagnosis_sum)
diagnosis_wide <- diagnosis_df_need %>%
  dplyr::count(diagnosis, set) %>% 
  pivot_wider(
    names_from  = set,
    values_from = n,
    values_fill = 0
  ) %>%
  mutate(
    Total = rowSums(across(where(is.numeric)))
  ) %>%
  arrange(-Total)

# Add the totals row
totals_row <- diagnosis_wide %>%
  summarise(
    diagnosis = "Total",
    across(where(is.numeric), sum)
  )

diagnosis_wide <- bind_rows(diagnosis_wide, totals_row)

diagnosis_wide

#dim(diagnosis_df_need)
#table(diagnosis_df_need$participant)
#diagnosis_table = as.data.frame(table(diagnosis_df_need$diagnosis_comment))
#colnames(diagnosis_table) = c("diagnosis","count")
#diagnosis_table = diagnosis_table %>%
#  arrange(-count)
#diagnosis_table
diagnosis_table = diagnosis_wide
head(diagnosis_table)
write.table(diagnosis_table,file.path(working_dir,"02_metadata_summary/phs002790_diagonosis_summary.tsv"), sep="\t", quote=F, row.names=F)


diagnosis_df_need_participant= dfs$diagnosis[dfs$diagnosis$participant.participant_id %in% participant_need,]
dim(diagnosis_df_need_participant)
library(dplyr)
length(unique(diagnosis_df_need_participant$participant.participant_id))
diagnosis_participant_kept <- diagnosis_df_need_participant %>%
  group_by(participant.participant_id) %>%
  mutate(
    number_diagnosis = length(diagnosis[!is.na(diagnosis)]),
    first_diagnosis = { x <- diagnosis[!is.na(diagnosis)]; if (length(x)) x[1] else NA_character_ },
    all_diagnosis = {
      x <- diagnosis[!is.na(diagnosis)]
      if (length(x) >= 1) paste(x, collapse = ", ") else NA_character_
    }
  ) %>%
  mutate(diagnosis_index = row_number()) %>%
  filter(number_diagnosis == 1 | diagnosis_index ==1) %>%
  ungroup() 

colnames(diagnosis_df_need_participant)
dim(diagnosis_participant_kept)
colnames(diagnosis_participant_kept)[2] = "participant"
colnames(diagnosis_participant_kept)[6] = "diagnosis_category_participant"
colnames(diagnosis_participant_kept)[7] = "diagnosis_classification_system_participant"
colnames(diagnosis_participant_kept)[8] = "diagnosis_basis_participant"
colnames(diagnosis_participant_kept)[13] = "age_at_diagnosis_participant"

###get image df
df_image = read.csv(file.path(metadata_dir,"phs002790_image_manifest_20250919_082538_new.csv"))
colnames(df_image)
df_image_need = df_image %>%
  filter(PatientID %in% participant_need)
dim(df_image_need)
length(unique(df_image_need$PatientID))
# There 574 patients has image data

head(df_image_need)
dim(diagnosis_df_need)

###get pathology df not useful
df_pathology = dfs$pathology_file
df_pathology$sample.sample_id
colnames(df_pathology)
df_pathology_need = df_pathology %>%
  filter(sample.sample_id %in% sample_needed) %>%
  mutate(fixation = ifelse(grepl("OCT", fixation_embedding_method), "OCT",
                           ifelse(grepl("FFPE",fixation_embedding_method), "FFPE",
                                  ifelse(grepl("Cytospin", fixation_embedding_method),"CYTOSPIN","NA")))) %>%
  dplyr::select(-id, -sample.id)
sum(df_pathology$sample.sample_id %in% sample_needed)
sum(df_pathology$sample.sample_id %in% sample_needed)
sample_needed

colnames(df_pathology_need)
df_pathology_need$fixation_embedding_method
###non of the sample.id in df_pathology dataframe overlap with sample_neeeded

###here is the df for participant/sample with image files
df_participant_need_new = participant_df_need %>%
  filter(participant_id %in% df_image_need$PatientID)
dim(df_participant_need_new )

sum(table(diagnosis_df_need$participant))

###load Adyti image metadata
df_image_aditya = read.table(file.path(metadata_dir, "url_metadata_48pts.csv"), header = T, sep=",")
colnames(df_image_aditya)
colnames(df_image_aditya)[3] = "fixation_method"
colnames(df_image_aditya)[4] = "if_biopsy"
colnames(df_image_aditya)[5] = "Priority_of_analysis"
colnames(df_image_aditya)[6] = "not_analyzable_reason"
df_image_aditya_need = df_image_aditya[,c(1:6)]


###load Jack clean diagnosis

metadata_file3 = file.path(metadata_dir,"MCI_STS_3-21-25_Jacks_670_addRNASeq_20251215.xlsx")

# pick tabs by name
tabs3 <- c("MCI_STS_3_18_2025_merge_add2")

# read each tab into a named list of data frames
dfs3 <- tabs3 |> setNames(tabs3) |>
  map(~ read_excel(metadata_file3, sheet = .x, col_types = "text", .name_repair = "unique"))

# access
df_Jack = dfs3$MCI_STS_3_18_2025_merge_add2

dim(df_Jack)
df_Jack_need = df_Jack[,c("Sample","Paper Diagnosis","In_670")]
colnames(df_Jack_need) = c("patient","Paper_Diagnosis","In_670")
df_Jack_need
sum(table(df_Jack_need$Paper_Diagnosis,useNA="ifany"))
sum(table(df_Jack_need$Paper_Diagnosis))
table(table(df_Jack_need$In_670))
##combin sequencing data with jack df
colnames(sample_df_need)
df_jack_combine = df_Jack_need %>%
  left_join(sample_df_need[,c(2,5)], by=c("patient"="participant.participant_id")) %>%
  mutate(if_RNASeq = ifelse(is.na(sample_id),"N","Y")) #%>%
  #filter(!sample_id %in% c("0E8EZ7"))
#dim(df_jack_combine) ##total 905 now, "PBCCFK_0E8EZ7" was removed

df_jack_combine[1:5,1:4]
table(df_jack_combine$if_RNASeq)
colnames(df_jack_combine)
length(df_jack_combine$patient)
length(unique(df_jack_combine$patient))
df_jack_combine$patient[is.na(df_jack_combine$Paper_Diagnosis) & df_jack_combine$if_RNASeq == "Y"]
tail(df_jack_combine)
dim(df_jack_combine)
df_jack_combine_670 = df_jack_combine %>%
  filter(In_670=="Y" | sample_id %in% c("0E7M02","0E7M4A")) 
dim(df_jack_combine_670 ) #in total, there are 672 samples
table(df_jack_combine_670$if_RNASeq)
table(df_jack_combine$if_RNASeq)
df_jack_combine$patient[df_jack_combine$if_RNASeq == "Y" & df_jack_combine$In_670=="N"]

write.table(df_jack_combine_670,file.path(summary_dir, "MCI_STS_Paper_n_670_add2_withRNASeq.txt"),row.names = F, quote=F,sep="\t")
write.table(df_jack_combine,file.path(summary_dir, "MCI_STS_Paper_n_904_add2_withRNASeq.txt"),row.names = F, quote=F,sep="\t")

###combin sample, participant diagnosis, sequencing, image
colnames(diagnosis_participant_kept)
dim(diagnosis_participant_kept)

table(df_image_need$PatientID)[table(df_image_need$PatientID)>1]
df_image_need = df_image_need %>%
  group_by(PatientID) %>%
  summarise(across(everything(), ~ paste(unique(.), collapse = "; ")),
            .groups = "drop")
dim(df_Jack_need)
combine_df = diagnosis_participant_kept[ ,c(2,26:29,6,7,8,13)] %>%
  left_join(df_Jack_need,by=c("participant"="patient")) %>%
  left_join(diagnosis_df_need[,c(1:22)], by=c("participant"="participant")) %>% 
  left_join(sample_df_need[,c(1,2,5,7,8,9,10,11,12)], by = c("participant" = "participant.participant_id")) %>%
  left_join(participant_df_need[,c(1:5)], by = c("participant" ="participant_id" )) %>%
  left_join(df_image_need,by=c("participant" = "PatientID")) %>%
  left_join(df_image_aditya_need, by = c("participant"="pt_id"))
  #left_join(df_pathology_need,by=c("sample.sample_id" = "sample.sample_id"))
colnames(combine_df)
colnames(diagnosis_df_need)
dim(combine_df)
sum(table(combine_df$`Paper_Diagnosis`))
colnames(df_image_aditya_need)[colnames(df_image_aditya_need) %in% colnames(combine_df)]
dim(combine_df)

###here is the 574 sample with image
combine_df_294 = combine_df[combine_df$participant %in% df_image_need$PatientID,]
dim(combine_df_294)
dim(combine_df_294)
table(combine_df$diagnosis[!is.na(combine_df$Paper_Diagnosis)])
sum(table(combine_df$diagnosis[!is.na(combine_df$Paper_Diagnosis)]))
selected_participant1 = combine_df$participant[grepl("sarcoma",combine_df$diagnosis,ignore.case = TRUE)]
length(selected_participant1)

###here only 90 samples with sarcoma in the diagnosis
selected_participant2 = combine_df$participant[!is.na(combine_df$Paper_Diagnosis)]
length(selected_participant2)
selected_participant1[!selected_participant1 %in% selected_participant2]

patient_117 = df_jack_combine$patient[df_jack_combine$if_RNASeq == "Y"]
patient_117[!patient_117 %in% selected_participant2 ]
#selected_paticipant = readLines(file.path(metadata_dir,"selected_48_participant.txt"))
selected_paticipant = selected_participant2 
length(selected_paticipant)
#117 samples with diagnosis in Jack's paper diagnosis
combine_df_48 = combine_df[combine_df$participant %in% selected_paticipant,]  #%>%
  #mutate(Paper_Diagnosis = ifelse(participant == "PBCADN", "Embryonal rhabdomyosarcoma_new",
  #                                ifelse(participant == "PBCJNH", "CNS Sarcoma_new",Paper_Diagnosis)))
combine_df_48_new = combine_df_48 %>% 
  filter(!sample_id %in% "0E8EZ7")
dim(combine_df_48_new)
table(combine_df_48$diagnosis)
dim(combine_df_48)
sum(table(combine_df_48$`Paper_Diagnosis`))
dim(combine_df_294)

write.table(combine_df,file.path(summary_dir,"phs002790_639_combine_diagnosis.tsv"),row.names = F, quote = F,sep="\t")
write.table(combine_df_294,file.path(summary_dir,"phs002790_574_combine_diagnosis_with_image.tsv"),row.names = F, quote = F,sep="\t")
write.table(combine_df_48,file.path(summary_dir,"phs002790_117_combine_diagnosis_with_image.tsv"),row.names = F, quote = F,sep="\t")
write.table(combine_df_48_new,file.path(summary_dir,"phs002790_116_combine_diagnosis_with_image.tsv"),row.names = F, quote = F,sep="\t")

dim(combine_df)
dim(combine_df_294)
dim(combine_df_48)

library(writexl)
write_xlsx(
  list(
    phs002790_323  = combine_df,
    phs002790_294_with_image = combine_df_294,
    phs002790_48_selected  = combine_df_48
  ),
  path = file.path(summary_dir,"phs002790_combined_metadata.xlsx")
)

dim(combine_df)
diagnosis_table2 = as.data.frame(table(combine_df$first_diagnosis))
colnames(diagnosis_table2) = c("diagnosis","count")
diagnosis_table2 = diagnosis_table2 %>%
  arrange(-count)
diagnosis_table2
head(diagnosis_table2)
write.table(diagnosis_table2,file.path(working_dir,"02_metadata_summary/phs002790_participant_diagonosis_summary.tsv"), sep="\t", quote=F, row.names=F)


diagnosis_table3 = as.data.frame(table(combine_df_294$first_diagnosis))
colnames(diagnosis_table3) = c("diagnosis","count")
diagnosis_table3 = diagnosis_table3 %>%
  arrange(-count)
diagnosis_table3

head(diagnosis_table3)
write.table(diagnosis_table3,file.path(working_dir,"02_metadata_summary/phs002790_participant_diagonosis_summary_574.tsv"), sep="\t", quote=F, row.names=F)


diagnosis_table4 = as.data.frame(table(combine_df_48_new$first_diagnosis))
colnames(diagnosis_table4) = c("diagnosis","count")
diagnosis_table4 = diagnosis_table4 %>%
  arrange(-count)
diagnosis_table4
head(diagnosis_table4)
write.table(diagnosis_table4,file.path(working_dir,"02_metadata_summary/phs002790_participant_diagonosis_summary_116.tsv"), sep="\t", quote=F, row.names=F)

dim(combine_df_48)


diagnosis_paper = as.data.frame(table(combine_df_48_new$Paper_Diagnosis))
colnames(diagnosis_paper) = c("diagnosis","count")
diagnosis_paper = diagnosis_paper %>%
  arrange(-count)
diagnosis_paper
head(diagnosis_paper)
write.table(diagnosis_paper,file.path(working_dir,"02_metadata_summary/phs002790_participant_PaperDiagonosis_summary_116.tsv"), sep="\t", quote=F, row.names=F)


diagnosis_paper
table(combine_df_48$fixation_method)
dim(combine_df_48)
table(combine_df_48$participant)



