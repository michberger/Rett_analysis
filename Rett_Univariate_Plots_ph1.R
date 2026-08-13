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



#1. Import the complete, compiled Rett Phase 1 dataset.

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
my_theme <- theme(axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8),
                  axis.title.x = element_text(size = 9), axis.title.y = element_text(size = 12),
                  title = element_text(size = 8),
                  legend.title = element_text(size=14), legend.text = element_text(size=12),
                  strip.text = element_text(size = 10), panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(), legend.position = "none")

colors <-  c("navyblue","firebrick4" )
fill <- c( "white", "grey90")

#2. Survival over time----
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


#3a. All Gait variables, Gx by age boxplots----

#Make a list of the gait variables.
GaitCols <- colnames(Rett_Phase_1)    
GaitCols <- GaitCols[c(14:89)]

plot_list <- list()

for (var in GaitCols){
  plot <- ggplot(data = Rett_Phase_1, aes(y = .data[[var]], x=AgeCat, color = Gx, fill = Gx))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.2)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors) +
    labs(x="Age Cat (weeks)", fill = "Genotype", color = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}

#Save plots in a 2x2 grid in a PDF doc.
gait_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/Gaitplots_All.pdf",
          gait_plots, width = 14, height = 10, units = "in", dpi = 300)


#3b. All Morphometric variables----

#Make a list of the morphometric variables.
MorphCols <- colnames(Rett_Phase_1)    
MorphCols <- MorphCols[c(90:103)]

plot_list <- list()

for (var in MorphCols){
  plot <- ggplot(data = Rett_Phase_1, aes(y = .data[[var]], x=AgeCat, color = Gx, fill = Gx))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.2)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors) +
    labs(x="Age Cat (weeks)", fill = "Genotype", color = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}

morpho_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/Morphoplots_All.pdf",
          morpho_plots, width = 14, height = 10, units = "in", dpi = 300)

#3c. All F Boli variables----
FBoliCols <- colnames(Rett_Phase_1)    
FBoliCols <- FBoliCols[c(104:106)] 

plot_list <- list()

for (var in FBoliCols){
  plot <- ggplot(data = Rett_Phase_1, aes(y = .data[[var]], x=AgeCat, color = Gx, fill = Gx))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.2)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors) +
    labs(x="Age Cat (weeks)", fill = "Genotype", color = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}

FB_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/FBplots_All.pdf",
          morpho_plots, width = 14, height = 10, units = "in", dpi = 300)


#3d. All JABS features variables----
#Break the JABS features into three groups by time bin for plotting.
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

#Adjust dataframe name below to plot data from different time bins.
for (var in Feature55Cols){
plot <- ggplot(data = Rett_Phase_1, aes(y = .data[[var]], x=AgeCat, color = Gx, fill = Gx))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.2)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors) +
    labs(x="Age Cat (weeks)", fill = "Genotype", color = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  #print(plot)
}

feature_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2, top = NULL)

#Adjust saved filename to match time bin.
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/JABS_55_plots_All.pdf",
          feature_plots, width = 14, height = 10, units = "in", dpi = 300)

#3e. Bird scoring boxplots----
BirdCols <- colnames(Rett_Phase_1)    
BirdCols <- BirdCols[c(108:114)] 

plot_list <- list()

for (var in BirdCols){
plot <- ggplot(data = Rett_Phase_1, aes(y = .data[[var]], x=AgeCat, color = Gx, fill = Gx))+ 
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.2)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors) +
    labs(x="Age Cat (weeks)", fill = "Genotype", color = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}


Bird_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/Birdplots_All.pdf",
          morpho_plots, width = 14, height = 10, units = "in", dpi = 300)


#4. Boxplot of one variable of interest at a time.----
#In the aes, change "y = " to the variable and adjust the y = label to the appropriate description.

Boxplot <- ggplot(data = Rett_Phase_1, aes(x=AgeCat, y=Rearing_unsupported_bout_behavior_bin_sum_55,  color = Gx, fill = Gx))+
  geom_boxplot(outlier.size = 1)+ #(outlier.shape = NA)+
  #geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.2)+
  scale_fill_manual(values=fill) +
  scale_color_manual(values = colors)+
  labs(x="Age Category (weeks)", 
        y = " ",
        title = "Unsupp. Rearing (bout count)", # adjust y or title labels
        color = "Genotype", fill = "Genotype")+
  theme_bw()+
  my_theme
print(Boxplot)

#Adjust the name and size of the plot as needed.
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/UnsupRear_bouts55_nodots.png",
  plot = Boxplot,
  width = 2.2,
  height = 2,
  dpi = 300)



#5a. Plot mean and SD for each Bird Score variable by TestWeek and Genotype----
#Compile all plots into a multipanel figure.
BirdCols <- colnames(Rett_Phase_1)    
BirdCols <- BirdCols[c(108:114)] 

summary_bird <- Rett_Phase_1 %>%
  select(AgeCat, Gx, all_of(BirdCols)) %>%
  pivot_longer(cols = all_of(BirdCols), 
               names_to = "Variable", 
               values_to = "Score") %>%
  group_by(Variable, AgeCat, Gx) %>%
  summarise(
    Mean = mean(Score, na.rm = TRUE),
    SD = sd(Score, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )
#Add 0.2 to age cat of Hemi group to make error bars not overlap.
# Need to make AgeCat back into numeric variable first.
summary_bird <- summary_bird %>% 
            mutate(AgeCat = as.numeric(as.character(AgeCat))) |> 
            mutate(AgeCat = case_when(Gx == "Hemi" ~ AgeCat + 0.2,
                                                TRUE ~ AgeCat))

# Create a plot for each variable
for(var in BirdCols) {
  # Filter data for the current variable
  plot_data <- summary_bird %>%
    filter(Variable == var)

  plot_list <- list() 
  
  # Create the plots
 plot<- 
   ggplot(data = plot_data, aes(x = AgeCat, y = Mean, color = Gx, group = Gx)) +
    geom_line(size = 1) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                  width = 0.2, 
                  alpha = 0.7) +
   scale_x_continuous(limits = c(2.5, 10.5), breaks = 3:10)+
   scale_color_manual(values = colors)+
   labs(
      x = "Age Category (weeks)",
      y = paste(var, "Score"),
      color = "Genotype"
    ) +
    theme_bw() +
    my_theme
    
 plot_list[[var]] <- plot
 print(plot)
}

#Create a combined plot with all variables
combined_plot <- ggplot(summary_bird %>% filter(Variable != "Sum_Bird"), 
                        aes(x = AgeCat, y = Mean, color = Gx, group = Gx)) +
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
  my_theme

print(combined_plot)

# Save the combined plot
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/All_Bird_Vars_Combined_plot.png",
  plot = combined_plot,
  width = 10,
  height = 6,
  dpi = 300
)

#5b. Create and save a Bird Score mean +/- SD plot for one variable only-----
One_Bird <- ggplot(data = summary_bird |> filter(Variable == "Sum_Bird"), 
              aes(x = AgeCat, y = Mean, color = Gx, group = Gx)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                  width = 0.2, 
                  alpha = 0.7) +
  scale_color_manual(values = colors)+
  scale_x_continuous(limits = c(2.5, 10.5), breaks = 3:10)+
  labs(
      x = "Age Category (weeks)",
      y = "Sum Bird Score (mean +/- SD)",
      color = "Genotype"
    ) +
  theme_bw() +
  my_theme
print(One_Bird)

# Save the single plot. Change name to match variable
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/Sum_bird.png",
  plot = One_Bird,
  width = 4,
  height = 3,
  dpi = 300
)

#6. Bird consistency over time for each individual.----
Rett_Phase_1 %>% filter(Gx == "Hemi") %>% 
ggplot(aes(x=AgeCat, y=Sum_Bird, group = MouseID, color = Gx))+ 
  geom_line(show.legend = FALSE)+
  geom_point(size =2, show.legend = FALSE)+
  scale_color_manual(values=c("firebrick4")) +
  scale_y_continuous(limits = c(0, 12), breaks = c(2,6,10))+
  labs(x="Timepoint (weeks)", y="Sum Bird Score", title = "Hemi Mice")+
  facet_wrap(vars(MouseID), nrow = 6, ncol = 4)+ 
  theme_bw()+
  my_theme

Rett_Phase_1 %>% filter(Gx == "WT") %>% 
  ggplot(aes(x=AgeCat, y=Sum_Bird, group = MouseID, color = Gx))+ 
  geom_line(show.legend = FALSE)+
  geom_point(size =2, show.legend = FALSE)+
  scale_color_manual(values=c("navy")) +
  scale_y_continuous(limits = c(0, 12), breaks = c(2,6,10))+
  labs(x="Timepoint (weeks)", y="Sum Bird Score", title = "WT Mice")+
  facet_wrap(vars(MouseID), nrow = 7, ncol = 4)+ 
  theme_bw()+
  my_theme



