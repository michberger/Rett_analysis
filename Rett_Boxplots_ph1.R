library(ggplot2)
library(tidyverse)
library(nlme)
library(lme4)
library(devtools)
library(patchwork)
library(lubridate)
library(viridis)
library(rstatix)
library(colorRamp2)
library(circlize)
library(grid)
library(ComplexHeatmap)
library(corrplot)
library(Hmisc)
library(janitor)
library(data.table)
library(lmerTest)
library(ggsci)



#Import the complete, compiled dataset Rett Phase 1 dataset.

Rett_Phase_1 <- read.csv("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/RETT_p1_rev_final_nextflow_dataset_withthetas_bird_reordered.csv")

#Fix a genotype assignment
Rett_Phase_1 <- Rett_Phase_1 %>% mutate(Gx = case_when(MouseID == "RE51304" ~ "WT",
                                                         TRUE ~ Gx)) 

#Change some variables to Dates and Factors.----
Rett_Phase_1$TestDate <- mdy(Rett_Phase_1$TestDate)
Rett_Phase_1$DOB <- mdy(Rett_Phase_1$DOB)
Rett_Phase_1$Cohort <- factor(Rett_Phase_1$Cohort)
Rett_Phase_1$AgeCat <- factor(Rett_Phase_1$AgeCat)
Rett_Phase_1$Gx <- factor(Rett_Phase_1$Gx, levels = c("WT", "Hemi"))

#PLOTTING----
#Set plotting theme defaults.
my_theme <- theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                  axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14),
                  title = element_text(size = 9),
                  legend.title = element_text(size=14), legend.text = element_text(size=12),
                  strip.text = element_text(size = 10), panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(), legend.position = "none")

colors <-  c("navyblue","firebrick4" )
fill <- c( "white", "grey90")

#Survival over time----
Initial_counts <- Rett_Phase_1 %>%
  filter(AgeCat==3) %>% 
  group_by(Gx) %>%
  summarise(initial_n = n())

Count_by_week <- Rett_Phase_1 %>% 
                  group_by(AgeCat, Gx) %>% 
                  summarise(n = n())
Count_by_week <- Count_by_week %>% 
        left_join(Initial_counts, by = "Gx") %>%
        mutate(percent_alive = (n / initial_n) * 100)

Count_by_week$Gx <- as.factor(Count_by_week$Gx)

survival <- ggplot(Count_by_week, aes(AgeCat, percent_alive, color=Gx, group = Gx))+
  geom_point(size=3)+
  geom_line()+
  scale_color_manual(values = colors )+
  ylim(0,100)+
  labs(x="Age Category (weeks)", y = "Percent survival", color = "Genotype")+
  theme_bw()+
  my_theme +
  theme(legend.position = c(0.2, 0.2))
print(survival)

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/Survival.png",
  plot = survival,
  width = 4,
  height = 3,
  dpi = 300)


#All Gait variables, Gx by age boxplots----
GaitCols <- colnames(Rett_Phase_1)    
GaitCols <- GaitCols[c(14:89)]

plot_list <- list()

for (var in GaitCols){
  plot <- ggplot(data = Rett_Phase_1, aes(y = .data[[var]], x=AgeCat, color = Gx, fill = Gx))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.2)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors) +
    labs(x="Age Cat (weeks)", fill = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}

gait_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/Gaitplots_All.pdf",
          gait_plots, width = 14, height = 10, units = "in", dpi = 300)


#All Morphometric variables----
MorphCols <- colnames(All_Rett_Data)    
MorphCols <- MorphCols[c(97:113)]

plot_list <- list()

for (var in MorphCols){
  plot <- ggplot(data = All_Rett_Data, aes_string(x="Timepoint", y=var, fill = "Tx"))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=c("white", "grey")) +
    #facet_wrap("Cohort", labeller = labeller(Cohort = c("A" = "Cohort A", "B" = "Cohort B")))+
    labs(x="Timepoint (weeks)", fill = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}

morpho_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("~/Desktop/R_Projects/Rett/Figures/morphoplots_bycohort.pdf", morpho_plots)
ggsave("~/Desktop/R_Projects/Rett/Figures/morphoplots_all.pdf", morpho_plots)

#All JABS features variables----
Features_20 <- Rett_Phase_1 %>% select(contains("bin_avg_20") | contains("bin_first_20") | contains("bin_sum_20") | contains("bin_last_20"))
Features_20 <- Features_20[, order(colnames(Features_20))] 
Feature20Cols <- colnames(Features_20) 
Features_5 <- Rett_Phase_1 %>% select(ends_with("bin_avg_5") | ends_with("bin_first_5") | ends_with("bin_sum_5") | ends_with("bin_last_5") )
Features_5 <- Features_5[, order(colnames(Features_5))] 
Feature5Cols <- colnames(Features_5)  
Features_55 <- Rett_Phase_1 %>% select(contains("bin_avg_55") | contains("bin_first_55") | contains("bin_sum_55") | contains("bin_last_55")) 
Features_55 <- Features_55[, order(colnames(Features_55))] 
Feature55Cols <- colnames(Features_55)

plot_list <- list()

for (var in Feature5Cols){
plot<-  
  ggplot(data = Rett_Phase_1, aes_string(x="AgeCat", y=var,  color = "Gx", fill = "Gx"))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
  scale_fill_manual(values=fill) +
  scale_color_manual(values = colors)+
  #facet_wrap("Gx") + 
  labs(x="Age Category (weeks)",  color = "Genotype", fill = "Genotype")+
  theme_bw()+
  my_theme
  
  plot_list[[var]] <- plot
  #print(plot)
}

feature_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2, top = NULL)
ggsave("/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1_rev/Figures/Feature5plots.pdf", 
      feature_plots, width = 14, height = 10, units = "in", dpi = 300)

#One variable at a time.----
Boxplot <- ggplot(data = Rett_Phase_1, aes(x=AgeCat, y=Amplitude_Tail_Tip.10,  color = Gx, fill = Gx))+
  geom_boxplot(outlier.shape = NA)+ #(outlier.size = 1)+
  #geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.3)+
  scale_fill_manual(values=fill) +
  scale_color_manual(values = colors)+
  #facet_wrap("Gx") + 
  labs(x="Age Category (weeks)", y = "Tail Tip Amplitude.10", color = "Genotype", fill = "Genotype")+
  theme_bw()+
  my_theme
print(Boxplot)

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1_rev/Figures/UnsupRear_time55_nodots.png",
  plot = Boxplot,
  width = 2.5,
  height = 2,
  dpi = 300)

#All F Boli variables----
FBoliCols <- colnames(All_Rett_Data)    
FBoliCols <- FBoliCols[c(210:212)] #double check these variable numbers

plot_list <- list()

for (var in FBoliCols){
  plot <- ggplot(data = Rett_Phase_1, aes_string(x="Timepoint", y=var, fill = "Tx"))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=c("white","grey" )) +
    #facet_wrap("Cohort", labeller = labeller(Cohort = c("A" = "Cohort A", "B" = "Cohort B")))+
    labs(x="Timepoint (weeks)", fill = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}


FB_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("~/Desktop/R_Projects/Rett/Figures/FB_plots_bycohort.pdf", FB_plots)
ggsave("~/Desktop/R_Projects/Rett/Figures/FB_plots_all.pdf", FB_plots)

#One variable at a time.----
Boxplot<-ggplot(data = Rett_Phase_1, aes(x=Timepoint, y=Rearing_unsupported_time_secs_bin_avg_55, color = Gx, fill = Gx))+ 
     geom_boxplot(outlier.size = 1)+  #outlier.shape = NA)+
     #geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.3)+
     scale_fill_manual(values=fill) +
     scale_color_manual(values=colors) +
     labs(x="Age Category (weeks)", y="Total Time (min)", title = "Unsupported Rearing", color = "Genotype", fill = "Genotype")+
     theme_bw()+
     my_theme
print(Boxplot)
  
#Save plot in standard size
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1/Figures/UnsuppRear55_nodots.png",
  plot = Boxplot,
  width = 2.5,
  height = 2,
  dpi = 300)

#Bird scoring boxplots----
BirdCols1 <- colnames(Rett_Phase_1)    
BirdCols1 <- BirdCols1[c(214:221)] #double check these variable numbers

plot_list <- list()

for (var in BirdCols){
  plot <- ggplot(data = All_Rett_Data, aes_string(x="Timepoint", y=var, fill = "Tx"))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=c("white","grey" )) +
    #facet_wrap("Cohort", labeller = labeller(Cohort = c("A" = "Cohort A", "B" = "Cohort B")))+
    labs(x="Timepoint (weeks)", fill = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}


Bird_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("~/Desktop/R_Projects/Rett/Figures/Bird_plots_bycohort.pdf", FB_plots)
ggsave("~/Desktop/R_Projects/Rett/Figures/Bird_plots_all.pdf", FB_plots)



# Plot mean and SD for each Bird Score variable by TestWeek and Genotype----
BirdCols <- colnames(Rett_Phase_1)    
BirdCols <- BirdCols[c(119:125)]

summary_data <- Rett_Phase_1 %>%
  select(Timepoint, Gx, all_of(BirdCols)) %>%
  pivot_longer(cols = all_of(BirdCols), 
               names_to = "Variable", 
               values_to = "Score") %>%
  group_by(Variable, Timepoint, Gx) %>%
  summarise(
    Mean = mean(Score, na.rm = TRUE),
    SD = sd(Score, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

#Add 0.2 to test week of treated group to make error bars more visible.
summary_data <- summary_data %>% 
                mutate(Timepoint = case_when(Gx == "Hemi" ~ Timepoint + 0.2,
                                                    TRUE ~ Timepoint))

# Create a plot for each variable
for(var in BirdCols) {
  # Filter data for the current variable
  plot_data <- summary_data %>%
    filter(Variable == var)

  plot_list <- list() 
  
  # Create the plots
 plot<- 
   ggplot(data = plot_data, aes(x = Timepoint, y = Mean, color = Gx, group = Gx)) +
    geom_line(size = 1) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                  width = 0.2, 
                  alpha = 0.7) +
    #facet_wrap(~ Gx, ncol = 2) +
    #scale_x_continuous(limits = c(3, 11), breaks = (3:10)) +
    labs(
      title = paste("Mean ±SD of", var, "by Test Week"),
      x = "Age Category (weeks)",
      #y = "Sum Bird Score",
      y = paste(var, "Score"),
      color = "Genotype"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold", size = 11),
      strip.background = element_rect(fill = "lightgray"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    scale_color_manual(values = colors)
    
 
 plot_list[[var]] <- plot
 print(plot)
}

#Create a combined plot with all variables
combined_plot <- ggplot(summary_data %>% filter(Variable != "Sum_Bird"), 
                        aes(x = Timepoint, y = Mean, color = Gx, group = Gx)) +
  geom_line(size = 0.5) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                width = 0.2, 
                alpha = 0.6) +
  scale_color_manual(values = colors)+
  facet_wrap(vars(Variable), nrow = 2)+
  labs(
    #title = "Behavioral Scores by Test Week",
    x = "Age Category (weeks)",
    y = "Score (Mean ± SD)",
    color = "Genotype") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.position = "none",
    legend.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 14),
    strip.background = element_rect(fill = "lightgray"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) 
print(combined_plot)

# Save the combined plot
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1/Figures/All_Bird_Vars_Combined_plot2.png",
  plot = combined_plot,
  width = 15.35,
  height = 4,
  dpi = 300
)

#Create and save a plot for one variable only
One_Bird <- ggplot(data = summary_data |> filter(Variable == "Sum_Bird"), 
        aes(x = Timepoint, y = Mean, color = Gx, group = Gx)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                  width = 0.2, 
                  alpha = 0.7) +
  scale_color_manual(values = colors)+
  scale_x_continuous(breaks = c(3,4,5,6,7,8,9,10)) +
  labs(
      #title = paste("Mean ±SD of", var, "by Test Week"),
      x = "Age Category (weeks)",
      y = "Sum Bird Score",
      color = "Genotype"
    ) +
  theme_bw() +
  my_theme
    
print(One_Bird)

# Save the single plot. Change name to match variable
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1/Figures/Sum_bird.png",
  plot = One_Bird,
  width = 4,
  height = 3,
  dpi = 300
)

#Bird consistency over time for each individual.----
All_Rett_Data %>% filter(Tx == "Hemi") %>% 
ggplot(aes(x=Timepoint, y=Sum_Bird, group = mID))+ 
  geom_line(aes(color = Tx),  show.legend = FALSE)+
  geom_point(aes(color = Tx), size =2, show.legend = FALSE)+
  scale_color_manual(values=c("steelblue")) +
  ylim(0,7)+
  labs(x="Timepoint (weeks)", y="Sum Bird Score", title = "Hemi Mice")+
  facet_wrap(vars(mID), nrow = 6, ncol = 4)+ 
  theme_bw()+
  my_theme

All_Rett_Data %>% filter(Tx == "WT") %>% 
  ggplot(aes(x=Timepoint, y=Sum_Bird, group = mID))+ 
  geom_line(aes(color = Tx),  show.legend = FALSE)+
  geom_point(aes(color = Tx), size =2, show.legend = FALSE)+
  scale_color_manual(values=c("black")) +
  ylim(0,7)+
  labs(x="Timepoint (weeks)", y="Sum Bird Score", title = "WT Mice")+
  facet_wrap(vars(mID), nrow = 6, ncol = 4)+ 
  theme_bw()+
  my_theme

#Hindlimb clasping vs ML variables----

GaitCols <- colnames(All_Rett_Data)    
GaitCols <- GaitCols[c(13:96)]

MorphCols <- colnames(All_Rett_Data)    
MorphCols <- MorphCols[c(97:113)]

FeatureCols <- colnames(All_Rett_Data)    
FeatureCols <- FeatureCols[c(114:209)]

All_Rett_Data$Hindlimb_Clasp <- factor(All_Rett_Data$Hindlimb_Clasp)

plot_list <- list()

for (var in MorphCols){       #Change the var in XX line based on group analyzed.
  plot <- All_Rett_Data %>% filter (Tx == "Hemi") %>% 
  ggplot(aes_string(x="Hindlimb_Clasp", y=var))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_jitter(width = 0.1, alpha=0.5)+
    labs(x="Hindlimb Clasping")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
} 

morphHC_plots <-gridExtra::marrangeGrob(plot_list, nrow=3, ncol=3)
ggsave("~/Desktop/R_Projects/Rett/Figures/MorphHC_plots.pdf", morphHC_plots)

#Binning graphs----

#Escape time
Escape <- All_Rett_Data %>% select(MouseID, Date, NetworkFilename, Tx, Timepoint, bin_avg_5.Escape_time_secs, bin_avg_20.Escape_time_secs, bin_avg_55.Escape_time_secs)

Escape_Long <- pivot_longer(Escape, cols = c(bin_avg_5.Escape_time_secs:bin_avg_55.Escape_time_secs), names_to = "Variable") %>% 
                mutate(Bin = case_when(Variable == "bin_avg_5.Escape_time_secs" ~ 5,
                                       Variable == "bin_avg_20.Escape_time_secs" ~ 20,
                                       TRUE ~ 55))

ggplot(data = Escape_Long, aes(x=Bin, y=value, colour = Tx, shape = MouseID))+ 
  geom_point(show.legend = FALSE)+
  geom_line(show.legend = FALSE)+
  #scale_shape_manual(values = 16)+
  labs(x="Behavior Bin (minutes)", y = "Escape Time (secs)", fill = "Genotype")+
  facet_wrap("Tx", labeller = labeller(Tx = c("WT" = "Wild Type (+/Y)", "Hemi" = "Hemizygous (-/Y)")))+
  scale_x_discrete(limits = c(5, 20, 55))+
  theme_bw()

#Freeze time
Freeze <- All_Rett_Data %>% select(MouseID, Date, NetworkFilename, Tx, Timepoint, bin_avg_5.Freeze_time_secs, bin_avg_20.Freeze_time_secs, bin_avg_55.Freeze_time_secs)

Freeze_Long <- pivot_longer(Freeze, cols = c(bin_avg_5.Freeze_time_secs:bin_avg_55.Freeze_time_secs), names_to = "Variable") %>% 
  mutate(Bin = case_when(Variable == "bin_avg_5.Freeze_time_secs" ~ 5,
                         Variable == "bin_avg_20.Freeze_time_secs" ~ 20,
                         TRUE ~ 55))

ggplot(data = Freeze_Long, aes(x=Bin, y=value, colour = Tx, shape = MouseID))+ 
  geom_point(show.legend = FALSE)+
  geom_line(show.legend = FALSE)+
  #scale_shape_manual(values = 16)+
  labs(x="Behavior Bin (minutes)", y = "Freeze Time (secs)", fill = "Genotype")+
  facet_wrap("Tx", labeller = labeller(Tx = c("WT" = "Wild Type (+/Y)", "Hemi" = "Hemizygous (-/Y)")))+
  scale_x_discrete(limits = c(5, 20, 55))+
  theme_bw()

#Locomotion time
Locomotion <- All_Rett_Data %>% select(MouseID, Date, NetworkFilename, Tx, Timepoint, bin_avg_5.Locomotion_distance_cm, bin_avg_20.Locomotion_distance_cm, bin_avg_55.Locomotion_distance_cm)

Locomotion_Long <- pivot_longer(Locomotion, cols = c(bin_avg_5.Locomotion_distance_cm:bin_avg_55.Locomotion_distance_cm), names_to = "Variable") %>% 
  mutate(Bin = case_when(Variable == "bin_avg_5.Locomotion_distance_cm" ~ 5,
                         Variable == "bin_avg_20.Locomotion_distance_cm" ~ 20,
                         TRUE ~ 55))

ggplot(data = Locomotion_Long, aes(x=Bin, y=value, colour = Tx, shape = MouseID))+ 
  geom_point(show.legend = FALSE)+
  geom_line(show.legend = FALSE)+
  #scale_shape_manual(values = 16)+
  labs(x="Behavior Bin (minutes)", y = "Locomotion Distance (cm)", fill = "Genotype")+
  facet_wrap("Tx", labeller = labeller(Tx = c("WT" = "Wild Type (+/Y)", "Hemi" = "Hemizygous (-/Y)")))+
  scale_x_discrete(limits = c(5,20,55))+
  theme_bw()

#Supported rearing time
Rear_supp <- All_Rett_Data %>% select(MouseID, Date, NetworkFilename, Tx, Timepoint, bin_avg_5.Rearing_supported_time_secs, bin_avg_20.Rearing_supported_time_secs, bin_avg_55.Rearing_supported_time_secs)

Rear_supp_Long <- pivot_longer(Rear_supp, cols = c(bin_avg_5.Rearing_supported_time_secs:bin_avg_55.Rearing_supported_time_secs), names_to = "Variable") %>% 
  mutate(Bin = case_when(Variable == "bin_avg_5.Rearing_supported_time_secs" ~ 5,
                         Variable == "bin_avg_20.Rearing_supported_time_secs" ~ 20,
                         TRUE ~ 55))

ggplot(data = Rear_supp_Long, aes(x=Bin, y=value, colour = Tx, shape = MouseID))+ 
  geom_point(show.legend = FALSE)+
  geom_line(show.legend = FALSE)+
  #scale_shape_manual(values = 16)+
  labs(x="Behavior Bin (minutes)", y = "Supported Rearing Time (sec)", fill = "Genotype")+
  facet_wrap("Tx", labeller = labeller(Tx = c("WT" = "Wild Type (+/Y)", "Hemi" = "Hemizygous (-/Y)")))+
  scale_x_discrete(limits = c(5,20,55))+
  theme_bw()

#Grooming
Grooming <- All_Rett_Data %>% select(MouseID, Date, NetworkFilename, Tx, Timepoint, bin_avg_5.grooming_time_secs, bin_avg_20.grooming_time_secs, bin_avg_55.grooming_time_secs)

Grooming_Long <- pivot_longer(Grooming, cols = c(bin_avg_5.grooming_time_secs:bin_avg_55.grooming_time_secs), names_to = "Variable") %>% 
  mutate(Bin = case_when(Variable == "bin_avg_5.grooming_time_secs" ~ 5,
                         Variable == "bin_avg_20.grooming_time_secs" ~ 20,
                         TRUE ~ 55))

ggplot(data = Grooming_Long, aes(x=Bin, y=value, colour = Tx, shape = MouseID))+ 
  geom_point(show.legend = FALSE)+
  geom_line(show.legend = FALSE)+
  #scale_shape_manual(values = 16)+
  labs(x="Behavior Bin (minutes)", y = "Grooming Time (sec)", fill = "Genotype")+
  facet_wrap("Tx", labeller = labeller(Tx = c("WT" = "Wild Type (+/Y)", "Hemi" = "Hemizygous (-/Y)")))+
  scale_x_discrete(limits = c(5,20,55))+
  theme_bw()

#Left turn distance
Left <- All_Rett_Data %>% select(MouseID, Date, NetworkFilename, Tx, Timepoint, bin_avg_5.Turn_left_distance_cm, bin_avg_20.Turn_left_distance_cm, bin_avg_55.Turn_left_distance_cm)

Left_Long <- pivot_longer(Left, cols = c(bin_avg_5.Turn_left_distance_cm:bin_avg_55.Turn_left_distance_cm), names_to = "Variable") %>% 
  mutate(Bin = case_when(Variable == "bin_avg_5.Turn_left_distance_cm" ~ 5,
                         Variable == "bin_avg_20.Turn_left_distance_cm" ~ 20,
                         TRUE ~ 55))

ggplot(data = Left_Long, aes(x=Bin, y=value, colour = Tx, shape = MouseID))+ 
  geom_point(show.legend = FALSE)+
  geom_line(show.legend = FALSE)+
  #scale_shape_manual(values = 16)+
  labs(x="Behavior Bin (minutes)", y = "Left Turning Distance (cm)", fill = "Genotype")+
  facet_wrap("Tx", labeller = labeller(Tx = c("WT" = "Wild Type (+/Y)", "Hemi" = "Hemizygous (-/Y)")))+
  scale_x_discrete(limits = c(5,20,55))+
  theme_bw()

#Left turn time
Left_time <- All_Rett_Data %>% select(MouseID, Date, NetworkFilename, Tx, Timepoint, bin_avg_5.Turn_left_time_secs, bin_avg_20.Turn_left_time_secs, bin_avg_55.Turn_left_time_secs)

Left_time_Long <- pivot_longer(Left_time, cols = c(bin_avg_5.Turn_left_time_secs:bin_avg_55.Turn_left_time_secs), names_to = "Variable") %>% 
  mutate(Bin = case_when(Variable == "bin_avg_5.Turn_left_time_secs" ~ 5,
                         Variable == "bin_avg_20.Turn_left_time_secs" ~ 20,
                         TRUE ~ 55))

ggplot(data = Left_time_Long, aes(x=Bin, y=value, colour = Tx, shape = MouseID))+ 
  geom_point(show.legend = FALSE)+
  geom_line(show.legend = FALSE)+
  #scale_shape_manual(values = 16)+
  labs(x="Behavior Bin (minutes)", y = "Left Turning Time (secs)", fill = "Genotype")+
  facet_wrap("Tx", labeller = labeller(Tx = c("WT" = "Wild Type (+/Y)", "Hemi" = "Hemizygous (-/Y)")))+
  scale_x_discrete(limits = c(5,20,55))+
  theme_bw()


#Some Repeated Measures ANOVAs

#Linear models with repeated or within-subjects design. This does not include interaction
analysis <-lme(Distance.Traveled ~ Tx + age_wks + Cohort, random = ~1|MouseID, data = All_Rett_Data)
summary(analysis)

analysis2 <-lme(Distance.Traveled ~ Tx + age_wks, random = ~1|MouseID, data = All_Rett_Data)
summary(analysis2)

analysis3 <-lme(Distance.Traveled ~ Tx * age_wks * Cohort, random = ~1|MouseID, data = All_Rett_Data)
summary(analysis3)


#Linear models with repeated or within-subjects design. This includes interaction
analysis2 <-lme(Weight_g ~ Treatment * Age_wks, random = ~1|Mouse_ID, data = weight2)
summary(analysis2)

anova(analysis3, analysis2)


#Linear models analysis ----

#This model does not include an interaction term. Change dependent variable as needed.
analysis1 <-lme(bin_avg_55.Locomotion_distance_cm ~ Tx + Timepoint, random = ~1|mID, data = All_Rett_Data, na.action = na.exclude)

#This model contains and interaction term.
analysis1 <-lme(bin_avg_55.Rearing_unsupported_time_secs ~ Tx * Timepoint, random = ~1|mID, data = All_Rett_Data, na.action = na.exclude)

summary(analysis1)
anova(analysis1)


#Gait models ----
gait_10 <- Rett_Phase_1 %>% select(mID, Date, Gx, Cohort, age_wks, Timepoint:Speed_Variance, ends_with(".10"))
colnames(gait_10) <- sub(".10.*", "", colnames(gait_10))
            
gait_15 <- Rett_Phase_1 %>% select(mID, Date, Gx, Cohort, age_wks, Timepoint:Speed_Variance, ends_with(".15"))
colnames(gait_15) <- sub(".15.*", "", colnames(gait_15))

gait_20 <- Rett_Phase_1 %>% select(mID, Date, Gx, Cohort, age_wks, Timepoint:Speed_Variance, ends_with(".20"))
colnames(gait_20) <- sub(".20.*", "", colnames(gait_20))

gait_25 <- Rett_Phase_1 %>% select(mID, Date, Gx, Cohort, age_wks, Timepoint:Speed_Variance, ends_with(".25"))
colnames(gait_25) <- sub(".25.*", "", colnames(gait_25))

gait_long <- rbind(gait_10, gait_15, gait_20, gait_25)

m1<- lmer(data = gait_long, Temporal_Symmetry ~ Gx * age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m1)
m2<- lmer(data = gait_long, Temporal_Symmetry ~ Gx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2)
anova(m1, m2) 

#Model 3 from Sheppard et al: Phenotype ~ Bodylength + Genotype + Age + Speed_Bin + RE----

m3_AV <- lmer(data = gait_long, Angular_Velocity ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_AV)
S_m3_AV <- anova(m3_AV) %>% mutate(model = "m3", Phenotype = "Angular Velocity")

m3_SP <- lmer(data = gait_long, Speed ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_SP)
S_m3_SP <- anova(m3_SP) %>% mutate(model = "m3", Phenotype = "Speed")

m3_LD <- lmer(data = gait_long, Limb_Duty ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_LD)
S_m3_LD <- anova(m3_LD) %>% mutate(model = "m3", Phenotype = "Limb Duty")

m3_StL <- lmer(data = gait_long, Step_Length ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_StL)
S_m3_StL <- anova(m3_StL) %>% mutate(model = "m3", Phenotype = "Step Length")

m3_StW <- lmer(data = gait_long, Step_Width ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_StW)
S_m3_StW <- anova(m3_StW) %>% mutate(model = "m3", Phenotype = "Step Width")

m3_SL <- lmer(data = gait_long, Stride_Length ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_SL)
S_m3_SL <- anova(m3_SL) %>% mutate(model = "m3", Phenotype = "Stride Length")

m3_TS <- lmer(data = gait_long, Temporal_Symmetry ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_TS)
S_m3_TS <- anova(m3_TS) %>% mutate(model = "m3", Phenotype = "Temporal Symmetry")

m3_ATB <- lmer(data = gait_long, Amplitude_Tail_Base ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_ATB)
S_m3_ATB <- anova(m3_ATB) %>% mutate(model = "m3", Phenotype = "Amp Tail Base")

m3_ATT <- lmer(data = gait_long, Amplitude_Tail_Tip ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_ATT)
S_m3_ATT <- anova(m3_ATT) %>% mutate(model = "m3", Phenotype = "Amp Tail Tip")

m3_AN <- lmer(data = gait_long, Amplitude_Nose ~ Gx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_AN)
S_m3_AN <- anova(m3_AN) %>% mutate(model = "m3", Phenotype = "Amp Nose")

m3_DT <- lmer(data = gait_long, Distance_Traveled ~ Tx + age_wks  + Body_Length + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m3_DT)
S_m3_DT <- anova(m3_DT) %>% mutate(model = "m3", Phenotype = "Distance Traveled")

#Bring all the summaries together, calculate adjusted p.
S_allm3 <- do.call(rbind, mget(ls(pattern = "S_m3_*"))) 
S_allm3 <- S_allm3 %>% mutate(q = round(p.adjust(S_allm3$`Pr(>F)`, method = "fdr"),8))%>% 
                        mutate(LOD = -log10(q))
S_allm3$effect <- rownames(S_allm3)

#Calculate eta squared.
Eta_allm3 <- as.data.frame(eta_squared(S_allm3))
Eta_allm3 <- Eta_allm3 %>% rename("effect" = "Parameter")

#Join all m3 results together
S_allm3<-left_join(S_allm3, Eta_allm3, by ="effect" )


#Model 1 from Sheppard et al: Phenotype ~ Bodylength + Genotype + Age + RE (only 20 & 25 bins)----
gait_long2 <- gait_long %>% filter(Speed_Bin == 20 | Speed_Bin == 25)

m1_AV <- lmer(data = gait_long2, Angular_Velocity ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_AV)
S_m1_AV <- anova(m1_AV) %>% mutate(model = "m1", Phenotype = "Angular Velocity")

m1_SP <- lmer(data = gait_long2, Speed ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_SP)
S_m1_SP <- anova(m1_SP) %>% mutate(model = "m1", Phenotype = "Avg Speed")

m1_LD <- lmer(data = gait_long2, Limb_Duty ~ Tx + age_wks  + Body_Length  + (1|mID),  na.action = na.exclude)
summary(m1_LD)
S_m1_LD <- anova(m1_LD) %>% mutate(model = "m1", Phenotype = "Limb_Duty")

m1_StL <- lmer(data = gait_long2, Step_Length ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_StL)
S_m1_StL <- anova(m1_StL) %>% mutate(model = "m1", Phenotype = "Step Length")

m1_StW <- lmer(data = gait_long2, Step_Width ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_StW)
S_m1_StW <- anova(m1_StW) %>% mutate(model = "m1", Phenotype = "Step Width")

m1_SL <- lmer(data = gait_long2, Stride_Length ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_SL)
S_m1_SL <- anova(m1_SL) %>% mutate(model = "m1", Phenotype = "Stride Length")

m1_TS <- lmer(data = gait_long2, Temporal_Symmetry ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_TS)
S_m1_TS <- anova(m1_TS) %>% mutate(model = "m1", Phenotype = "Temporal Symmetry")

m1_ATB <- lmer(data = gait_long2, Amplitude_Tail_Base ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_ATB)
S_m1_ATB <- anova(m1_ATB) %>% mutate(model = "m1", Phenotype = "Amp Tail Base")

m1_ATT <- lmer(data = gait_long2, Amplitude_Tail_Tip ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_ATT)
S_m1_ATT <- anova(m1_ATT) %>% mutate(model = "m1", Phenotype = "Amp Tail Tip")

m1_AN <- lmer(data = gait_long2, Amplitude_Nose ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_AN)
S_m1_AN <- anova(m1_AN) %>% mutate(model = "m1", Phenotype = "Amp Nose")

m1_DT <- lmer(data = gait_long2, Distance_Traveled ~ Tx + age_wks  + Body_Length + (1|mID),  na.action = na.exclude)
summary(m1_DT)
S_m1_DT <- anova(m1_DT) %>% mutate(model = "m1", Phenotype = "Distance Traveled")

#Bring all the summaries together, calculate adjusted p.
S_allm1 <- do.call(rbind, mget(ls(pattern = "S_m1_*"))) 
S_allm1 <- S_allm1 %>%   mutate(q = round(p.adjust(S_allm1$`Pr(>F)`, method = "fdr"),8)) %>% 
                        mutate(LOD = -log10(q))
S_allm1$effect <- rownames(S_allm1)

#Calculate eta squared
Eta_allm1 <- as.data.frame(eta_squared(S_allm1))
Eta_allm1 <- Eta_allm1 %>% rename("effect" = "Parameter")

#Bring all m1 results together
S_allm1<-left_join(S_allm1, Eta_allm1, by ="effect" )


#Model 2 from Sheppard et al: Phenotype ~ Genotype + Age + Speed Bin + RE (all data)----

m2_AV <- lmer(data = gait_long, Angular_Velocity ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_AV)
S_m2_AV <- anova(m2_AV) %>% mutate(model = "m2", Phenotype = "Angular Velocity")

m2_SP <- lmer(data = gait_long, Speed ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_SP)
S_m2_SP <- anova(m2_SP) %>% mutate(model = "m2", Phenotype = "Speed")

m2_LD <- lmer(data = gait_long, Limb_Duty ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_LD)
S_m2_LD <- anova(m2_LD) %>% mutate(model = "m2", Phenotype = "Limb Duty")

m2_StL <- lmer(data = gait_long, Step_Length ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_StL)
S_m2_StL <- anova(m2_StL) %>% mutate(model = "m2", Phenotype = "Step Length")

m2_StW <- lmer(data = gait_long, Step_Width ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_StW)
S_m2_StW <- anova(m2_StW) %>% mutate(model = "m2", Phenotype = "Step Width")

m2_SL <- lmer(data = gait_long, Stride_Length ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_SL)
S_m2_SL <- anova(m2_SL) %>% mutate(model = "m2", Phenotype = "Stride Length")

m2_TS <- lmer(data = gait_long, Temporal_Symmetry ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_TS)
S_m2_TS <- anova(m2_TS) %>% mutate(model = "m2", Phenotype = "Temporal Symmetry")

m2_ATB <- lmer(data = gait_long, Amplitude_Tail_Base ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_ATB)
S_m2_ATB <- anova(m2_ATB) %>% mutate(model = "m2", Phenotype = "Amp Tail Base")

m2_ATT <- lmer(data = gait_long, Amplitude_Tail_Tip ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_ATT)
S_m2_ATT <- anova(m2_ATT) %>% mutate(model = "m2", Phenotype = "Amp Tail Tip")

m2_AN <- lmer(data = gait_long, Amplitude_Nose ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_AN)
S_m2_AN <- anova(m2_AN) %>% mutate(model = "m2", Phenotype = "Amp Nose")

m2_DT <- lmer(data = gait_long, Distance_Traveled ~ Tx + age_wks  + Speed_Bin + (1|mID),  na.action = na.exclude)
summary(m2_DT)
S_m2_DT <- anova(m2_DT) %>% mutate(model = "m2", Phenotype = "Distance Traveled")

#Bring summaries together and calculate p adjusted
S_allm2 <- do.call(rbind, mget(ls(pattern = "S_m2_*")))
S_allm2 <- S_allm2 %>% mutate(q = round(p.adjust(S_allm2$`Pr(>F)`, method = "fdr"),8)) %>% 
                        mutate(LOD = -log10(q))
S_allm2$effect <- rownames(S_allm2)

#Calculate eta squared
Eta_allm2 <- as.data.frame(eta_squared(S_allm2))
Eta_allm2 <- Eta_allm2 %>% rename("effect" = "Parameter")

#Combine all m2 results together
S_allm2<-left_join(S_allm2, Eta_allm2, by ="effect" ) 

#Output all model results into one table.----


write_csv(do.call(rbind, mget(ls(pattern = "S_allm*"))), "/Users/bergem/Desktop/R_Projects/Rett/Data/Gait_models.csv")

#Extract variables and rows for heatmap
S_all_models <- read.csv("/Users/bergem/Desktop/R_Projects/Rett/Data/Gait_models.csv")

figure <- S_all_models %>% select(model, Phenotype, q, LOD, effect, Eta2_partial) %>% 
                          filter(grepl(".Tx", effect))

#Replace the "inf" values with a number
figure$LOD[is.infinite(figure$LOD)] <- 9.0


#Correlation plots-----


