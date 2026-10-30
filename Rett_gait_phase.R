library(tidyverse)
#Set the working directory to project location before running "here"
setwd("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev")
library(here)


#Import the gait phase data and combine to one file. ----
gait_phase <- list.files(
            path = "Gait_phase_analysis/",
            pattern = "phase-curves-speed",
            recursive = TRUE,
            full.names = TRUE) |> 
  read_csv() 

#Extract MouseID and TestDate from Recording field
gait_phase$MouseID <- str_split_i(gait_phase$Recording, "/", i=9)
gait_phase$MouseID <- str_split_i(gait_phase$MouseID, "_", i=1)

gait_phase$TestDate <- str_split_i(gait_phase$Recording, "/", i=8)

#Import the metadata file for merging ----
metadata <- read.csv(here("metadata.csv"))

#Merge metadata with phase data.
gait_phase_meta <- left_join(gait_phase, metadata, by = "MouseID")

#Calculate TestAge
gait_phase_meta$TestDate <- ymd(gait_phase_meta$TestDate)
gait_phase_meta$DOB <- mdy(gait_phase_meta$DOB)
gait_phase_meta <- gait_phase_meta %>% mutate(TestAge_wks = difftime(TestDate, DOB, units = "weeks"), .after = "TestDate")
gait_phase_meta$TestAge_wks <- as.numeric(gait_phase_meta$TestAge_wks)

#Make an age category based on age.
gait_phase_meta <- gait_phase_meta %>% 
                  mutate(TestWeek = case_when(TestDate == "2025-03-13" ~ 3,
                                             TestDate == "2025-03-20" ~ 4,
                                             TestDate == "2025-03-27" ~ 5,
                                             TestDate == "2025-04-03" ~ 6,
                                             TestDate == "2025-04-10" ~ 7,
                                             TestDate == "2025-04-17" ~ 8,
                                             TestDate == "2025-04-19" ~ 8,
                                             TestDate == "2025-04-24" ~ 9,
                                             TestDate == "2025-05-01" ~ 10,
                                             TestDate == "2025-05-08" ~ 11),
                                                 .after = TestAge_wks)

#PLOTTING----
my_theme <- theme(axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8),
                  axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12),
                  legend.title = element_text(size=10), legend.text = element_text(size=9),
                  strip.text = element_text(size = 8), panel.grid.major = element_blank(), 
                  panel.grid.minor = element_blank())
colors <-  c("navyblue","firebrick4" )
fill <- c( "white", "grey90")

#Change some variables to Dates and Factors.----
gait_phase_meta$Genotype <- factor(gait_phase_meta$Genotype, 
                levels = c("WT ", "Hemi "))

#Make phase plots ----
week_labels <- c(`3` = "Week 3",`4` = "Week 4", `5` = "Week 5", `6` = "Week 6", 
                  `7` = "Week 7", `8` = "Week 8", `9` = "Week 9", `10` = "Week 10", `11` = "Week 11" )
speed_labels <- c(`10` = "10 cm/s", `15` = "15 cm/s", `20` = "20 cm/s", `25` = "25 cm/s" )

phase_plots <- list()

for (lm_name in unique(gait_phase_meta$Landmark)) {
  phase_plots[[lm_name]] <- gait_phase_meta %>%
    filter(Landmark == lm_name) %>%
    ggplot(aes(x = PercentStride, y = MeanDisplacement, color = Genotype)) +
    geom_smooth() +
    facet_grid(vars(SpeedBin), vars(TestWeek), labeller = labeller(TestWeek = week_labels, SpeedBin = speed_labels)) +
    scale_color_manual(values = colors) +
    labs(y = paste("Mean", lm_name, "Displacement"), x = "Percent Stride", color = "Genotype") +
    theme_bw() +
    my_theme

  print(phase_plots[[lm_name]])

  ggsave(here("Figures/", paste0("gait_phase_", str_replace_all(lm_name, " ", "_"), ".png")),
         plot = phase_plots[[lm_name]], width = 10, height = 8, dpi = 300)
}
  ggsave(here("Figures/", paste0("gait_phase_", str_replace_all(lm_name, " ", "_"), ".png")),
         plot = phase_plots[[lm_name]], width = 10, height = 8, dpi = 300)

#Optional section if needed to combine phase1 data with phase offset gait data.----
#Read in final phase1 dataset

Phase1 <- read.csv("/Users/bergem/Desktop/git_repositories/Rett_analysis/RETT_p1_rev_final_nextflow_dataset_withthetas_bird_reordered.csv")

#check.names = FALSE keeps the spaces, which are then replaced with underscores to match Phase1 naming
Gait_phase <- read.csv("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Nextflow_Output/final_nextflow_feature_data/gait_final_wphase.csv",
                       check.names = FALSE)
names(Gait_phase) <- str_replace_all(names(Gait_phase), " ", "_")

#Extract MouseID and TestDate from NetworkFilename (e.g. .../2025-03-13/RE51301_Mecp2_M_49510_trimmed.mp4)
Gait_phase <- Gait_phase %>%
  mutate(MouseID = str_split_i(basename(NetworkFilename), "_", i = 1),
         TestDate = ymd(str_extract(NetworkFilename, "\\d{4}-\\d{2}-\\d{2}")))

#Phase1 TestDate is m/d/yy; convert to Date so it matches
Phase1$TestDate <- mdy(Phase1$TestDate)

#Replace Phase1 Distance_Traveled:Amplitude_Tail_Tip.25 with Gait_phase Distance_Traveled:Trough_Offset_Tail_Tip_Average_First.25
Gait_cols <- Gait_phase %>%
  select(MouseID, TestDate, Distance_Traveled:Trough_Offset_Tail_Tip_Average_First.25)

Phase1_wphase <- Phase1 %>%
  select(-(Distance_Traveled:Amplitude_Tail_Tip.25)) %>%
  left_join(Gait_cols, by = c("MouseID", "TestDate"))

#Checks: no rows lost/duplicated and every row matched
stopifnot(nrow(Phase1_wphase) == nrow(Phase1),
          !anyNA(Phase1_wphase$Distance_Traveled))

#Put the gait columns back where the old ones were, and restore TestDate to the original m/d/yy format
Phase1_wphase <- Phase1_wphase %>%
  relocate(all_of(names(Gait_cols)[-(1:2)]), .after = Cohort) %>%
  mutate(TestDate = paste0(month(TestDate), "/", mday(TestDate), "/", format(TestDate, "%y")))

write.csv(Phase1_wphase, here("RETT_p1_rev_final_nextflow_dataset_withthetas_bird_reordered_wphase.csv"), row.names = FALSE)

write.csv(Phase1_wphase, "/Users/bergem/Desktop/git_repositories/Rett_analysis/RETT_p1_rev_final_nextflow_dataset_withthetas_bird_reordered.csv", row.names = FALSE)



  