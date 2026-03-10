rm(list = ls(all.names = TRUE)) # will clear all objects including hidden objects
options(stringsAsFactors = F) 
#Load packages
#remotes::install_github("omnideconv/immunedeconv")
#new_path = "/vf/users/CCRCCDI/software/lib/R/library_4.3.2_survival"
##.libPaths(c(new_path,.libPaths()))
#.libPaths()
#remotes::install_github("kassambara/survminer",lib = new_path)

library(ggplot2) #plotting
library(survival)
library(survminer)

library(R.utils) #R utility functions
library(dplyr) #data wrangling 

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
ssgsea_dir = "05_ssGSEA_output_ABCDE"
dir.create(ssgsea_dir,showWarnings = F,recursive = T)
getwd()

survival_dir = "06_survival_results_ABCDE"
dir.create(survival_dir,showWarnings = F,recursive = T)
getwd()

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
design_file = file.path(ssgsea_dir,"metadata_add_cluster.tsv")
design_cluster= read.table(design_file,sep="\t", header =T)
design_cluster[1:5,1:5]

#load survival data
survival_file = file.path(input_path,"Copy of EFS OS data25FEB2026.xlsx")
# pick tabs by name
tabs <- c("summary")

# read each tab into a named list of data frames
dfs <- tabs |> setNames(tabs) |>
  map(~ read_excel(survival_file, sheet = .x, col_types = "text", .name_repair = "unique"))

survival_data = dfs$summary %>%
  filter(USI %in% design_cluster$participant)
dim(survival_data)
colnames(survival_data)
survival_data[1:5,1:5]

# run Kaplan–Meier survival curve.
#install.packages("survival")
#install.packages("survminer")

df = as.data.frame(survival_data) %>%
  left_join(design_cluster,by=c("USI" = "participant"))
colnames(df)
df$cluster<- as.factor(df$cluster)
# keep the raw column so we can inspect bad values later
df$OS_Time_raw  <- df$OS_Time
df$OS_Event_raw <- df$OS_Event

# 1) Inspect current type and a few values
str(df$OS_Time)
head(df$OS_Time_raw, 20)
table(head(df$OS_Time_raw, 50))

# 2) Safe numeric conversion (works whether it's character or factor)
df$OS_Time <- as.numeric(as.character(df$OS_Time_raw))

# 3) Check for conversion problems (NAs introduced)
bad_time_idx <- which(is.na(df$OS_Time) & !is.na(df$OS_Time_raw))
length(bad_time_idx)            # how many problematic rows
if (length(bad_time_idx) > 0) {
  df[bad_time_idx, c("OS_Time_raw", "OS_Time")]
}

# 4) Convert event to numeric 0/1 — adjust mapping if your events are "Alive"/"Dead" etc.
# If OS_Event is already "0"/"1" as text or factor:
df$OS_Event <- as.numeric(as.character(df$OS_Event_raw))


df_diagnosis <- df %>%
  group_by(diagnosis, cluster) %>%
  summarise(Total_sample = n(), 
            OS_Event_0 = sum(OS_Event == 0, na.rm = TRUE),
            OS_Event_1 = sum(OS_Event == 1, na.rm = TRUE),
            EFS_Event_0 = sum(EFS_Event == 0, na.rm = TRUE),
            EFS_Event_1 = sum(EFS_Event == 1, na.rm = TRUE),
            .groups = "drop")
df_diagnosis
write.table(df_diagnosis, paste0(survival_dir, "/diagnosis_cluster_OS_EFS_event.tsv"),sep = "\t", row.names = F, quote = F)

# 6) Create survival object
surv_object_os <- Surv(time = df$OS_Time, event = df$OS_Event)
fit_os <- survfit(Surv(OS_Time, OS_Event) ~ cluster, data = df)

cluster_color <- c( "#0072B2",  "#009E73","#E6C84F" , "#CC79A7", "#D55E5E")
table(df$cluster)
ggsur_os = ggsurvplot(
  fit_os,
  data = df[, c("USI","OS_Time","OS_Event","cluster")],
  pval = F,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "Cluster"
)

plot1 = ggsur_os$plot +
  scale_color_manual(name = "Cluster", values = cluster_color)
ggsave(plot1,file = paste0(survival_dir,"/KM_survival_curve_OS_5clusters.pdf"), height = 4, width = 6)

#EFS
df$EFS_Event = as.numeric(df$EFS_Event)
df$EFS_Time= as.numeric(df$EFS_Time)
surv_object_efs <- Surv(time = df$EFS_Time, event = df$EFS_Event)
fit_efs <- survfit(Surv(EFS_Time, EFS_Event) ~ cluster, data = df)

cluster_color <- c( "#0072B2",  "#009E73","#E6C84F" , "#CC79A7", "#D55E5E")
table(df$cluster)
ggsur_efs = ggsurvplot(
  fit_efs,
  data = df[, c("USI","EFS_Time","EFS_Event","cluster")],
  pval = F,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "Cluster"
)

plot2 = ggsur_efs$plot +
  scale_color_manual(name = "Cluster", values = cluster_color)
plot2 
ggsave(plot2,file = paste0(survival_dir,"/KM_survival_curve_EFS_5clusters.pdf"), height = 4, width = 6)

#combine cluster
unique(df$cluster)
df2 = df %>%
  mutate(cluster_ori = cluster,
         cluster = case_when(
           cluster_ori %in% c("D", "E") ~ "D_E",
           cluster_ori == "A" ~ "A",
           TRUE ~ "B_C"
         ))
df2$cluster = as.factor(df2$cluster)
unique(df2$cluster)
surv_os2 <- Surv(time = df2$OS_Time, event = df2$OS_Event)
fit_os2 <- survfit(Surv(OS_Time, OS_Event) ~ cluster, data = df2)
cluster_color <- c(
  "A" = "#0072B2",  
  "B_C" =  "#009E73",
  "D_E" = "#D55E5E"
)
cluster_color <- c( "#0072B2",  "#009E73", "#D55E5E"
)

ggsur_os2 = ggsurvplot(
  fit_os2,
  data = df2[, c("USI","OS_Time","OS_Event","cluster")],
  pval = F,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "Cluster"
)


plot3 = ggsur_os2$plot +
  scale_color_manual(name = "Cluster", values = cluster_color)
plot3
ggsave(plot3,file = paste0(survival_dir,"/KM_survival_curve_OS_A_BC_DE_clusters.pdf"), height = 4, width = 6)

##efs
surv_efs2 <- Surv(time = df2$EFS_Time, event = df2$EFS_Event)
fit_efs2 <- survfit(Surv(EFS_Time, EFS_Event) ~ cluster, data = df2)
cluster_color <- c( "#0072B2",  "#009E73", "#D55E5E"
)

ggsur_efs2 = ggsurvplot(
  fit_efs2,
  data = df2[, c("USI","EFS_Time","EFS_Event","cluster")],
  pval = F,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "Cluster"
)


plot4 = ggsur_efs2$plot +
  scale_color_manual(name = "Cluster", values = cluster_color)
plot4
ggsave(plot4,file = paste0(survival_dir,"/KM_survival_curve_EFS_A_BC_DE_clusters.pdf"), height = 4, width = 6)

############################################################################################################
#combine cluster 1 vs others
df2 =df %>%
  mutate(cluster_ori = cluster,
         cluster = case_when(
           cluster_ori == "A" ~ "A",
           TRUE ~ "B_C_D_E"
         ))
df2$cluster = as.factor(df2$cluster)
surv_os2 <- Surv(time = df2$OS_Time, event = df2$OS_Event)
fit_os2 <- survfit(Surv(OS_Time, OS_Event) ~ cluster, data = df2)

cluster_color <- c( "#0072B2", "#D55E5E"
)

ggsur_os2 = ggsurvplot(
  fit_os2,
  data = df2[, c("USI","OS_Time","OS_Event","cluster")],
  pval = F,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "Cluster"
)


plot3 = ggsur_os2$plot +
  scale_color_manual(name = "Cluster", values = cluster_color)
plot3
ggsave(plot3,file = paste0(survival_dir,"/KM_survival_curve_OS_cluster_A_other.pdf"), height = 4, width = 6)

##efs
surv_efs2 <- Surv(time = df2$EFS_Time, event = df2$EFS_Event)
fit_efs2 <- survfit(Surv(EFS_Time, EFS_Event) ~ cluster, data = df2)

cluster_color <- c( "#0072B2", "#D55E5E"
)

ggsur_efs2 = ggsurvplot(
  fit_efs2,
  data = df2[, c("USI","EFS_Time","EFS_Event","cluster")],
  pval = F,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "Cluster"
)


plot4 = ggsur_efs2$plot +
  scale_color_manual(name = "Cluster", values = cluster_color)
plot4
ggsave(plot4,file = paste0(survival_dir,"/KM_survival_curve_EFS_cluster_A_other.pdf"), height = 4, width = 6)

############################################################################################################
#combine cluster 45 vs others
df2 = df %>%
  mutate(cluster_ori = cluster,
         cluster = case_when(
           cluster_ori %in% c("D", "E") ~ "D_E",
           TRUE ~ "A_B_C"
         ))
df2$cluster = as.factor(df2$cluster)
surv_os2 <- Surv(time = df2$OS_Time, event = df2$OS_Event)
fit_os2 <- survfit(Surv(OS_Time, OS_Event) ~ cluster, data = df2)

cluster_color <- c( "#0072B2", "#D55E5E"
)

ggsur_os2 = ggsurvplot(
  fit_os2,
  data = df2[, c("USI","OS_Time","OS_Event","cluster")],
  pval = F,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "Cluster"
)


plot3 = ggsur_os2$plot +
  scale_color_manual(name = "Cluster", values = cluster_color)
plot3
ggsave(plot3,file = paste0(survival_dir,"/KM_survival_curve_OS_cluster_DE_other.pdf"), height = 4, width = 6)

##efs
surv_efs2 <- Surv(time = df2$EFS_Time, event = df2$EFS_Event)
fit_efs2 <- survfit(Surv(EFS_Time, EFS_Event) ~ cluster, data = df2)

cluster_color <- c( "#0072B2", "#D55E5E"
)

ggsur_efs2 = ggsurvplot(
  fit_efs2,
  data = df2[, c("USI","EFS_Time","EFS_Event","cluster")],
  pval = F,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "Cluster"
)


plot4 = ggsur_efs2$plot +
  scale_color_manual(name = "Cluster", values = cluster_color)
plot4
ggsave(plot4,file = paste0(survival_dir,"/KM_survival_curve_EFS_cluster_DE_other.pdf"), height = 4, width = 6)
