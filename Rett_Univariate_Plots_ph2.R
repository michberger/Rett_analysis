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
library(ggsci)
library(lmerTest)



#Import the complete compiled dataset generated with cfinal_dataframe_QC_3.R with thetas if available

All_Rett_Data <- read.csv("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/RETT_p2_rev_final_nextflow_dataset_withthetas_bird_reordered.csv")



#PLOTTING----
my_theme <- theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                  axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 12),
                  title = element_text(size = 9),
                  legend.title = element_text(size=14), legend.text = element_text(size=12),
                  strip.text = element_text(size = 10), panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank())
colors <-  c("navyblue","firebrick4" )
fill <- c( "white", "grey80")
alphas <- c(0.4, 0.1)
shapes <- c(16, 1)
lines <- c("dashed", "solid")


#Change some variables to Dates and Factors.----
All_Rett_Data$TestDate <- mdy(All_Rett_Data$TestDate)
All_Rett_Data$DOB <- mdy(All_Rett_Data$DOB)
All_Rett_Data$DOD <- mdy(All_Rett_Data$DOD)
All_Rett_Data$Tx <- factor(All_Rett_Data$Tx, levels = c("Untreated", "Treated"))
All_Rett_Data$Gx <- factor(All_Rett_Data$Gx, levels = c("WT", "Hemi"))
All_Rett_Data$AgeCat <- factor(All_Rett_Data$AgeCat)
All_Rett_Data$Grp <- factor(All_Rett_Data$Grp)

print(colnames(All_Rett_Data))

#All Gait variables, Gx by age boxplots----
GaitCols <- colnames(All_Rett_Data)    
GaitCols <- GaitCols[c(15:90)]

plot_list <- list()

for (var in GaitCols){
  plot <- 
    ggplot(data = All_Rett_Data, aes(y = .data[[var]], x=AgeCat,  color = Gx, fill = Tx))+
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors)+
    facet_wrap("Gx") +
    labs(x="Age Category (weeks)",  color = "Genotype", fill = "Treatment")+
    guides(color = "none")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}

gait_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/gaitplots_all.pdf", gait_plots)

#All Gait variables, Line and ribbon plots----
plot_list <- list()

for (var in GaitCols){
  plot <- 
  ggplot(data = All_Rett_Data, aes(y = .data[[var]], x=AgeCat,  color = Gx, shape = Tx, group = Grp))+
    stat_summary(fun.data = mean_se, geom = "ribbon", 
                 aes(ymin = after_stat(ymin), ymax = after_stat(ymax), 
                     alpha = Tx), colour = NA, na.rm = TRUE)+   
    stat_summary(fun = mean, geom = "line", aes(linetype = Tx, color = Gx), linewidth = 1.1) +
    stat_summary(fun = mean, geom = "point",  size = 3) +
    scale_color_manual(values = colors) +
    scale_fill_manual(values = colors ) +
    scale_alpha_manual(values = alphas) +
    scale_shape_manual(values = shapes) +
    scale_x_discrete(breaks = seq(from=4, to=11, by=1))+
    guides(fill = "none", alpha = "none")+
    labs(x="Age Category (weeks)",  y=var, color = "Genotype", 
         shape = "Treatment",  linetype = "Treatment") +
    theme_bw()+
    my_theme
  

  plot_list[[var]] <- plot
  print(plot)
}


gait_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_2/Figures/gaitplots_ribbon_all.pdf", gait_plots)


#All Morphometric variables, Gx by age boxplots----
MorphCols <- colnames(All_Rett_Data)    
MorphCols <- MorphCols[c(91:104)]

plot_list <- list()

for (var in MorphCols){
  plot <- 
    ggplot(data = All_Rett_Data, aes(y = .data[[var]], x=AgeCat,  color = Gx, fill = Tx))+
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors)+
    facet_wrap("Gx") +
    labs(x="Age Category (weeks)",  color = "Genotype", fill = "Treatment")+
    guides(color = "none")+
    theme_bw()+
    my_theme

  plot_list[[var]] <- plot
  print(plot)
}

morpho_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/morphoplots_all.pdf", morpho_plots)

#All F Boli variables. Gx by age boxplots----
FBoliCols <- colnames(All_Rett_Data)    
FBoliCols <- FBoliCols[c(105:107)] #double check these variable numbers

plot_list <- list()

for (var in FBoliCols){
  plot <- 
    ggplot(data = All_Rett_Data, aes(y = .data[[var]], x=AgeCat,  color = Gx, fill = Tx))+
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors)+
    facet_wrap("Gx") +
    labs(x="Age Category (weeks)",  color = "Genotype", fill = "Treatment")+
    guides(color = "none")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}


FB_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/FB_plots_all.pdf", FB_plots)

#All JABS features variables, Gx by age boxplots----
Features_20 <- All_Rett_Data %>% dplyr::select(contains("bin_avg_20") | contains("bin_first_20") | contains("bin_sum_20") | contains("bin_last_20"))
Features_20 <- Features_20[, order(colnames(Features_20))] 
Feature20Cols <- colnames(Features_20) 
Features_5 <- All_Rett_Data %>% dplyr::select(ends_with("bin_avg_5") | ends_with("bin_first_5") | ends_with("bin_sum_5") | ends_with("bin_last_5") )
Features_5 <- Features_5[, order(colnames(Features_5))] 
Feature5Cols <- colnames(Features_5)  
Features_55 <- All_Rett_Data %>% dplyr::select(contains("bin_avg_55") | contains("bin_first_55") | contains("bin_sum_55") | contains("bin_last_55")) 
Features_55 <- Features_55[, order(colnames(Features_55))] 
Feature55Cols <- colnames(Features_55)

plot_list <- list()

for (var in Feature5Cols){
plot <- 
    ggplot(data = All_Rett_Data, aes(y = .data[[var]], x=AgeCat,  color = Gx, fill = Tx))+
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors)+
    facet_wrap("Gx") +
    labs(x="Age Category (weeks)",  color = "Genotype", fill = "Treatment")+
    guides(color = "none")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  #print(plot)
}

feature_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/Feature5plots.pdf", 
      feature_plots, width = 14, height = 10, units = "in", dpi = 300)


#One variable at a time, Gx by age boxplots.----
plot <- ggplot(data = All_Rett_Data, aes(y = Distance_Traveled, x=AgeCat, color = Gx, fill = Tx))+
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors)+
    facet_wrap("Gx") +
    labs(x="Age Category (weeks)",  color = "Genotype", fill = "Treatment")+
    guides(color = "none")+
    theme_bw()+
    my_theme
print(plot)

ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/Distance_traveled.png", plot, height = 4, width = 5)


#Bird scoring boxplots----
BirdCols <- colnames(All_Rett_Data)    
BirdCols <- BirdCols[c(109:115)] #double check these variable numbers

plot_list <- list()

for (var in BirdCols){
  plot <- 
    ggplot(data = All_Rett_Data, aes(y = .data[[var]], x=AgeCat,  color = Gx, fill = Tx))+
    geom_boxplot(outlier.shape = NA)+
    geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
    scale_fill_manual(values=fill) +
    scale_color_manual(values=colors)+
    facet_wrap("Gx") +
    labs(x="Age Category (weeks)",  color = "Genotype", fill = "Treatment")+
    guides(color = "none")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}

Bird_plots <-gridExtra::marrangeGrob(plot_list, nrow=2, ncol=2)
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/Feature5plots.pdf", 
      Bird_plots, width = 14, height = 10, units = "in", dpi = 300)


#Plots of mean sum Bird Score by week----

Bird_Summary <- All_Rett_Data %>% filter(!is.na(Sum_Bird)) %>% 
                                  group_by(AgeCat, Grp, Gx, Tx) %>% 
                  dplyr::summarise(MeanBird = mean(Sum_Bird), 
                                  SDBird = sd(Sum_Bird), 
                                  SEBird = sd(Sum_Bird)/sqrt(n()), 
                                  NBird = n()) |> 
                  mutate(AgeCat = as.numeric(as.character(AgeCat))) |> 
                  mutate(AgeCat = case_when(Tx == "Treated" ~ AgeCat + 0.2,
                                                             TRUE ~ AgeCat))

sum_bird <- ggplot(data = Bird_Summary, aes(x=AgeCat, y=MeanBird, group = Grp, colour = Gx, shape = Tx, linetype = Tx))+ 
  geom_line()+
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = MeanBird - SDBird, ymax = MeanBird + SDBird),
                  width = 0.2, alpha = 0.7) +
  scale_color_manual(values = colors)+
  scale_shape_manual(values = shapes)+
  facet_wrap("Gx")+
  scale_linetype_manual(values = lines)+
  scale_x_continuous(breaks = seq(3,11,1))+
  #scale_y_continuous(breaks = seq(0,12,2))+
  #geom_hline(yintercept = 12)+
  labs(x="Age Category (weeks)", y = "Total Bird Score", color = "Genotype", shape = "Treatment", linetype = "Treatment" )+
  theme_bw()+
  my_theme
print(sum_bird)
  
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/Sum_Bird.png",
  plot = sum_bird,
  width = 4.5,
  height = 2,
  dpi = 300)


# Plot mean and SD for each Bird Score variable by Age cat, Group (Tx), and Genotype----
BirdCols <- colnames(All_Rett_Data)    
BirdCols <- BirdCols[c(110:115)]

bird_summary_data <- All_Rett_Data %>%
  select(AgeCat, Grp, Gx, Tx, all_of(BirdCols)) %>%
  pivot_longer(cols = all_of(BirdCols), 
               names_to = "Variable", 
               values_to = "Score") %>%
  group_by(Variable, AgeCat, Tx, Gx) %>%
  summarise(
    Mean = mean(Score, na.rm = TRUE),
    SD = sd(Score, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )
#Add 0.2 to test week of treated group to make error bars more visible.
bird_summary_data <- bird_summary_data %>% 
                  mutate(AgeCat = as.numeric(as.character(AgeCat))) |> 
                  mutate(AgeCat = case_when(Tx == "Treated" ~ AgeCat + 0.2,
                                                             TRUE ~ AgeCat))
# Create a plot for each variable
for(var in BirdCols) {
  # Filter data for the current variable
  bird_summary_data <- bird_summary_data %>%
    filter(Variable == var)

  plot_list <- list() 
  
  # Create the plots
 plot<- ggplot(bird_summary_data, aes(x = AgeCat, y = Mean, color = Gx, shape = Tx, linetype = Tx, group = Tx)) +
    geom_line(size = 1) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                  width = 0.2, 
                  alpha = 0.7) +
    facet_wrap(facet_wrap("Gx")) +
    labs(
      title = paste("Mean ±SD of", var, "by Test Week"),
      x = "Test Week",
      y = paste(var, "Score"),
      color = "Genotype",
      shape = "Treatment",
      linetype = "Treatment"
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
    scale_color_manual(values = colors)+
    scale_shape_manual(values = shapes)+
    scale_linetype_manual(values = lines)
 
 plot_list[[var]] <- plot
 print(plot)
}
  # Save the plots
  ggsave(
    filename = paste0("/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_2/Figures", var, "_plot.png"),
    plot = plot,
    width = 4,
    height = 2,
    dpi = 300
  )
  
  print(paste("Plot saved for:", var))
#}

#Create a combined plot with all variables

combined_plot <- ggplot(summary_data %>% filter(Variable != "Sum_Bird"), 
                        aes(x = TestWeek, y = Mean, color = Gx, shape = Tx, linetype = Tx, group = Tx)) +
  geom_line(size = 0.5) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                width = 0.2, 
                alpha = 0.6) +
  scale_color_manual(values = colors)+
  scale_shape_manual(values = shapes)+
  scale_linetype_manual(values = lines)+
  facet_grid(Gx ~ Variable) +
  labs(
    title = "Behavioral Scores by Test Week",
    x = "Test Week",
    y = "Score (Mean ± SD)",
    color = "Genotype", shape = "Treatment", linetype = "Treatment"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 9),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 9),
    strip.background = element_rect(fill = "lightgray"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) 
print(combined_plot)

# Save the combined plot
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_2/Figures/All_Bird_Vars_Combined_plot.png",
  plot = combined_plot,
  width = 12,
  height = 14,
  dpi = 300
)


#OLD: Plot mean Individual Bird vars by week. Change dataframe name and variable in summarize line ----
WE_Summary <- All_Rett_Data %>%  mutate(Grp = interaction(Gx, Tx)) %>% 
                    filter(!is.na(Sum_Bird)) %>% group_by(TestWeek, Grp, Gx, Tx) %>% 
  dplyr::summarise(Mean = mean(Weight), SD = sd(Weight), SE = sd(Weight)/sqrt(n()), N = n())

#For plots, change dataframe and y variable label
weight <- ggplot(data = WE_Summary)+ 
  geom_pointrange(aes(x=TestWeek, y=Mean, colour = Gx, shape = Tx, ymin = Mean - SD, ymax = Mean + SD), size = 0.7) +
  geom_line(aes(x=TestWeek, y=Mean, group = Grp, color = Gx))+
  scale_color_manual(values = c("darkblue","darkred" ))+
  scale_shape_manual(values = c(16, 1))+
  scale_x_discrete(breaks = seq(3,11,1))+
  scale_y_continuous(breaks = seq(0,2,0.5))+
  geom_hline(yintercept = 2)+
  labs(x="Age Category (weeks)", color = "Genotype", shape = "Treatment", y = "Weight (g)" )+
  theme_bw()+
  my_theme

print(c(breathing, condition, gait, hindlimb_clasp, mobility, tremor))

#Plot of weight----
ggplot(data = WE_Summary)+ 
  geom_pointrange(aes(x=TestWeek, y=Mean, colour = Gx, shape = Tx, ymin = Mean - SD, ymax = Mean + SD), size = 0.7) +
  geom_line(aes(x=TestWeek, y=Mean, group = Grp, color = Gx))+
  scale_color_manual(values = c("darkblue","darkred" ))+
  scale_shape_manual(values = c(16, 1))+
  scale_x_discrete(breaks = seq(3,11,1))+
  #scale_y_continuous(breaks = seq(0,2,0.5))+
  #geom_hline(yintercept = 2)+
  labs(x="Age Category (weeks)", color = "Genotype", shape = "Treatment", y = "Weight (g)" )+
  theme_bw()+
  my_theme

#Boxplot of single variables.----
ggplot(data = All_Rett_Data, aes(x=as.factor(AgeCat), y=Rearing_unsupported_bout_behavior_bin_sum_55, color = Gx, fill = Tx))+ 
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.1), alpha=0.5)+
  scale_fill_manual(values=fill) +
  scale_color_manual(values = colors)+
  facet_wrap("Gx") + 
  #ylim(0, 600)+
  labs(x="Age Category (weeks)", y = "Total Unsupp Rearing Bouts", color = "Genotype", fill = "Treatment")+
  theme_bw()+
  my_theme


#Line and ribbon plot of single variables.----

ggplot(data = All_Rett_Data, aes(x=as.numeric(TestWeek), y=Tremor, 
                                 fill = Gx, color = Gx, shape = Tx, group = GxTx))+ 
  stat_summary(fun.data = mean_se, geom = "ribbon", 
               aes(ymin = after_stat(ymin), ymax = after_stat(ymax), 
                   alpha = Tx), colour = NA, na.rm = TRUE)+   #alpha = 0.3,
  stat_summary(fun = mean, geom = "line", aes(linetype = Tx, color = Gx), linewidth = 1.1) +
  stat_summary(fun = mean, geom = "point",  size = 3) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors ) +
  scale_alpha_manual(values = alphas) +
  scale_shape_manual(values = shapes) +
  scale_x_continuous(breaks = seq(from=4, to=11, by=1))+
  scale_y_continuous(breaks = seq(from=0, to=2, by=0.5))+
  geom_hline(yintercept = 2)+
  guides(fill = "none", alpha = "none")+
  labs(x="Age Category (weeks)",  y="Tremor", color = "Genotype", 
       shape = "Treatment",  linetype = "Treatment") +
  theme_bw()+
  my_theme

##Correlation matrix of all variables. Update for P2 data----
variables <- colnames(All_Rett_Data)

gait <- variables[c(13:96)]
morpho <- variables[c(97:113)]
JABS <- variables[c(114:209)]
fboli <- variables[c(210:212)]
bird <- variables[c(215:222)]

WT_corr <- correlation::correlation(All_Rett_Data |> filter(Tx == 'WT') |> 
                                      select(all_of(c(gait, morpho, JABS, fboli, bird))), method = "pearson") %>% 
  filter(Parameter1 %in% gait | Parameter1 %in% morpho) |> 
  filter(Parameter2 %in% JABS | Parameter2 %in% fboli | Parameter2 %in% bird) |>
  select(Parameter1, Parameter2, r, p) |> 
  rename(WTr = 'r', WTp = 'p')

ggplot(data = WT_corr, aes(x = Parameter1, y = Parameter2, fill = WTr))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1,1), space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed()


##Correlation of features with total Bird Score for each genotype group. Update for P2 data----
variables <- colnames(All_Rett_Data)
variables <- variables[c(13:212)]


corr_WT_bird <- correlation::correlation(All_Rett_Data |> filter(Tx == 'WT') |> 
                                           select(all_of(c(variables, "Sum_Bird"))), method = "pearson") |> 
  filter(Parameter2 == "Sum_Bird") |> select(Parameter1, r, p) |> 
  rename(Feature = 'Parameter1', WTr = 'r', WTp = 'p')

corr_Hemi_bird <- correlation::correlation(All_Rett_Data |> filter(Tx == 'Hemi') |> 
                                             select(all_of(c(variables, "Sum_Bird"))), method = "pearson") |> 
  filter(Parameter2 == "Sum_Bird") |> select(Parameter1, r, p) |> 
  rename(Feature = 'Parameter1', HEMIr = 'r', HEMIp = 'p')

df_cor_bird <- left_join(corr_Hemi_bird, corr_WT_bird, by = 'Feature') %>% as.data.frame()

#Extract variable list to be used as row names in the heatmap.
rownames(df_cor_bird) <- df_cor_bird$Feature
df_cor_bird <- df_cor_bird |> select(-Feature) 

#Plots r coefficient for significant correlations with age.
df_cor_bird <- df_cor_bird |> mutate(Hemi = if_else(HEMIp > 0.05, 0, HEMIr)) %>% 
  mutate(WT = if_else(WTp > 0.05, 0, WTr)) %>% 
  select(Hemi, WT)
col_fun <- colorRamp2(c(min(df_cor_bird, na.rm = TRUE),0,0,max(df_cor_bird, na.rm = TRUE)), c("#045a8d","#f7f7f7","#f7f7f7","#cb181d"))

ht.z <- ComplexHeatmap::Heatmap(t(as.matrix(df_cor_bird)), row_names_gp = gpar(fontsize = 10), row_names_side = "left", 
                                column_names_gp = gpar(fontsize = 8), column_names_side = "bottom", , column_title = "Significant Correlations with Bird Score (p<0.05)",
                                heatmap_legend_param = list(at = c(-1,0,1), title = "Pearson correlation", 
                                                            title_position = "leftcenter-rot", border = "black",
                                                            legend_height = unit(4, "cm"), labels_gp = gpar(fontsize = 14),
                                                            just = c("right", "top")),
                                col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE, border = TRUE,
                                cell_fun = function(j, i, x, y, width, height, fill) 
                                {grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = "grey"))})
ht.z 

gait <- variables[c(1:84)]
morpho <- variables[c(85:101)]
JABS <- variables[c(102:197)]
fboli <- variables[c(198:200)]

col_fun2 <- colorRamp2(c(1,2,3,4),c("#7570B3", '#ffcb69', "#D95F02", "#1B9E77"), transparency = 0)
my_features <- data.frame(Type = ifelse(variables %in% gait, 1, ifelse(variables %in% morpho, 2, ifelse(variables %in% JABS, 3, 4))))
rownames(my_features) <- variables
colnames(my_features) <- ""


ht.cluster <- ComplexHeatmap::Heatmap(t(as.matrix(my_features)),cluster_rows = FALSE, cluster_columns = FALSE,
                                      col = col_fun2, show_heatmap_legend = FALSE,column_names_gp = gpar(fontsize = 8),
                                      row_names_gp = gpar(fontsize = 10),row_names_side = "left")
ht.z %v% ht.cluster

my_features <- data.frame(Type = ifelse(features %in% gait, 1, ifelse(features %in% morpho, 2, ifelse(features %in% JABS, 3, 4))))
levels(my_features$Type) <- c('Gait', 'Morphometrics','JABS', 'F_Boli')

p <- ggplot(my_features, aes(x = Type, fill = factor(Type))) + 
  geom_bar() + 
  scale_fill_manual(values = c("#E7298A", "#7570B3", '#ffcb69', "#D95F02", "#1B9E77")) + 
  guides(fill = guide_legend(title = "Feature Type")) + 
  theme(legend.position = "top", legend.text = element_text(size = 12))


#Scatterplots of Bird Score vs ML metrics with significant correlations.
scattplot <- df_cor_bird %>% filter(Hemi != 0 | WT != 0)

scatlist <- rownames(scattplot)

plot_list <- list()

for (var in scatlist){
  plot <- ggplot(data = All_Rett_Data, aes_string(x="Sum_Bird", y=var, colour = "Tx"))+ 
    geom_point(position = position_jitterdodge(jitter.width = 0.1))+
    stat_smooth(method = "lm",formula = y ~ x, geom = "smooth")+
    scale_color_manual(values=c("steelblue","black"))+
    labs(x="Total Bird Score", y = var, color = "Genotype")+
    theme_bw()+
    my_theme
  
  plot_list[[var]] <- plot
  print(plot)
}


##Correlations of features with TestWeek for each genotype group. Update for P2 data ----

#Select variables to include in correlation matrix. Save the list of variable in a value list "features".
features <- colnames(All_Rett_Data)    
features <- features[-c(1:12, 213:222)]

#Run pearson correlations.

corr_WT <- correlation::correlation(All_Rett_Data |> filter(Tx == 'WT') |> 
                                      select(all_of(c(features, "age_wks"))), method = "pearson") |> 
  filter(Parameter2 == "age_wks") |> select(Parameter1, r, p) |> 
  rename(Feature = 'Parameter1', WTr = 'r', WTp = 'p')

corr_Hemi <- correlation::correlation(All_Rett_Data |> filter(Tx == 'Hemi') |> 
                                        select(all_of(c(features, "age_wks"))), method = "pearson") |> 
  filter(Parameter2 == "age_wks") |> select(Parameter1, r, p) |> 
  rename(Feature = 'Parameter1', HEMIr = 'r', HEMIp = 'p')

df_cor <- left_join(corr_Hemi, corr_WT, by = 'Feature') %>% as.data.frame()

#Extract variable list to be used as row names in the heatmap.
rownames(df_cor) <- df_cor$Feature
df_cor <- df_cor |> select(-Feature) 

#Use this code to plot r values of significant correlations. 
df_cor <- df_cor |>   mutate(Hemi = if_else(abs(HEMIp) >0.05, 0, HEMIr)) %>% 
  mutate(WT = if_else(abs(WTp) >0.05, 0, WTr )) %>% 
  select(Hemi, WT)
col_fun <- colorRamp2(c(min(df_cor, na.rm = TRUE),0,0,max(df_cor, na.rm = TRUE)), c("#045a8d","#f7f7f7","#f7f7f7","#cb181d"))

#Use this code to highlight correlations with p < 0.05 (or whatever you set it to)
#df_cor <- df_cor |>   mutate(Hemi = HEMIp) %>% 
#                      mutate(WT = WTp ) %>% 
#                  select(Hemi, WT)
#col_fun <- colorRamp2(c(min(df_cor, na.rm = TRUE),0.05, max(df_cor, na.rm = TRUE) ), c("darkgreen","#f7f7f7", "#f7f7f7"))


#Continue here. Modify Column title depending on option used above.
ht.z <- ComplexHeatmap::Heatmap(t(as.matrix(df_cor)), row_names_gp = gpar(fontsize = 10), row_names_side = "left", 
                                column_names_gp = gpar(fontsize = 8), column_names_side = "bottom", , column_title = "Significant Correlations with Age (p<0.05)",
                                heatmap_legend_param = list(at = c(-1,0,1), title = "Pearson correlation", 
                                                            title_position = "leftcenter-rot", border = "black",
                                                            legend_height = unit(4, "cm"), labels_gp = gpar(fontsize = 14),
                                                            just = c("right", "top")),
                                col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE, border = TRUE,
                                cell_fun = function(j, i, x, y, width, height, fill) 
                                {grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = "grey"))})
ht.z 

gait <- features[c(1:84)]
morpho <- features[c(85:101)]
JABS <- features[c(102:197)]
fboli <- features[c(198:200)]

col_fun2 <- colorRamp2(c(1,2,3,4),c("#7570B3", '#ffcb69', "#D95F02", "#1B9E77"), transparency = 0)
my_features <- data.frame(Type = ifelse(features %in% gait, 1, ifelse(features %in% morpho, 2, ifelse(features %in% JABS, 3, 4))))
rownames(my_features) <- features
colnames(my_features) <- ""


ht.cluster <- ComplexHeatmap::Heatmap(t(as.matrix(my_features)),cluster_rows = FALSE, cluster_columns = FALSE,
                                      col = col_fun2, show_heatmap_legend = FALSE,column_names_gp = gpar(fontsize = 8),
                                      row_names_gp = gpar(fontsize = 10),row_names_side = "left")
ht.z %v% ht.cluster

my_features <- data.frame(Type = ifelse(features %in% gait, 1, ifelse(features %in% morpho, 2, ifelse(features %in% JABS, 3, 4))))
levels(my_features$Type) <- c('Gait', 'Morphometrics','JABS', 'F_Boli')

p <- ggplot(my_features, aes(x = Type, fill = factor(Type))) + 
  geom_bar() + 
  scale_fill_manual(values = c("#E7298A", "#7570B3", '#ffcb69', "#D95F02", "#1B9E77")) + 
  guides(fill = guide_legend(title = "Feature Type")) + 
  theme(legend.position = "top", legend.text = element_text(size = 12))





#Survival over time----

Initial_counts <- All_Rett_Data %>%
  filter(TestWeek==5) %>% 
  group_by(GxTx) %>%
  summarise(initial_n = n())


Count_by_week <- All_Rett_Data %>% 
                    group_by(TestWeek, GxTx, Gx, Tx) %>% 
                    summarise(n = n())
Count_by_week <- Count_by_week %>% mutate(n = ifelse((GxTx=="WT.Treated" & TestWeek==4), 11, n)) %>% 
        left_join(Initial_counts, by = "GxTx") %>%
        mutate(percent_alive = (n / initial_n) * 100)

Count_by_week$GxTx <- as.factor(Count_by_week$GxTx)
Count_by_week$Gx <- as.factor(Count_by_week$Gx)
Count_by_week$Tx <- as.factor(Count_by_week$Tx)
#Count_by_week$TestWeek <- as.numeric(levels(Count_by_week$TestWeek))[Count_by_week$TestWeek]

survival <- ggplot(Count_by_week, aes(TestWeek, percent_alive, color=Gx, shape=Tx, linetype = Tx  ))+
  geom_point(size=2)+
  geom_line()+
  scale_color_manual(values = colors )+
  scale_shape_manual(values = shapes)+
  scale_linetype_manual(values = lines)+
  ylim(0,100)+
  scale_x_continuous(limits = c(4, 11), breaks = 4:11) +
  labs(x="Age Category (weeks)", y = "Percent survival", color = "Genotype", shape = "Treatment", linetype = "Treatment")+
  facet_wrap("Gx")+
  theme_bw()+
  my_theme
  
print(survival)

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_2/Figures/Survival.png",
  plot = survival,
  width = 3.5,
  height = 2,
  dpi = 300)



#Gait Models----
#For gait vars that are normally binned by speed, turn speed into a numeric variable to include in models.
gait_10 <- All_Rett_Data %>% select(MouseID, Gx, Tx, TestDate, TestAge_wks:Speed.Variance, ends_with(".10")) %>% 
  mutate(Speed.bin = 10, .after = TestWeek)
colnames(gait_10) <- sub(".10.*", "", colnames(gait_10))

gait_15 <- All_Rett_Data %>% select(MouseID, Gx, Tx, TestDate, TestAge_wks:Speed.Variance, ends_with(".15")) %>% 
  mutate(Speed.bin = 15, .after = TestWeek)
colnames(gait_15) <- sub(".15.*", "", colnames(gait_15))

gait_20 <- All_Rett_Data %>% select(MouseID, Gx, Tx, TestDate, TestAge_wks:Speed.Variance, ends_with(".20")) %>% 
  mutate(Speed.bin = 20, .after = TestWeek)
colnames(gait_20) <- sub(".20.*", "", colnames(gait_20))

gait_25 <- All_Rett_Data %>% select(MouseID, Gx, Tx, TestDate, TestAge_wks:Speed.Variance, ends_with(".25")) %>% 
  mutate(Speed.bin = 25, .after = TestWeek)
colnames(gait_25) <- sub(".25.*", "", colnames(gait_25))

gait_long <- rbind(gait_10, gait_15, gait_20, gait_25)


#Model 3 from Sheppard et al: Phenotype ~ Bodylength + Genotype + Age + Speed_Bin + RE

model5 <- lmer(data = gait_long, Amplitude.Tail.Tip ~ Gx * Tx * TestAge_wks  + Body.Length + Speed.bin + (1|MouseID),  na.action = na.exclude)
summary(model5)
anova(model5)

model6 <- lmer(data = gait_long, Amplitude.Tail.Tip ~ Gx  * TestAge_wks + Tx + Body.Length + Speed.bin + (1|MouseID),  na.action = na.exclude)
summary(model6)
anova(model6)

model7 <- lmer(data = gait_long, Amplitude.Tail.Tip ~ Gx  * Tx + TestAge_wks + Body.Length + Speed.bin + (1|MouseID),  na.action = na.exclude)
summary(model7)
anova(model7)

model8 <- lmer(data = gait_long, Amplitude.Tail.Tip ~ Gx + Tx + TestAge_wks  + Body.Length + Speed.bin + (1|MouseID),  na.action = na.exclude)
summary(model8)
anova(model8)

#Compare models
anova (model5, model6, model7, model8)


#For gait vars not binned by speed. Compare fit of full factor model with removed interaction terms. Look at AIC.
model1 <- lmer(data = All_Rett_Data, Speed ~ Gx * Tx * TestAge_wks  + Body.Length + (1|MouseID),  na.action = na.exclude)
summary(model1)
anova(model1)

model2 <- lmer(data = All_Rett_Data, Distance.Traveled ~ Gx * Tx + TestAge_wks  + Body.Length + (1|MouseID),  na.action = na.exclude)
summary(model2)
anova(model2)

model3 <- lmer(data = All_Rett_Data, Distance.Traveled ~ Gx * TestAge_wks + Tx  + Body.Length + (1|MouseID),  na.action = na.exclude)
summary(model3)
anova(model3)

model4 <- lmer(data = All_Rett_Data, Distance.Traveled ~ Gx + Tx + TestAge_wks  + Body.Length + (1|MouseID),  na.action = na.exclude)
summary(model4)
anova(model4)

#Nested model set looking at Gx*TX interaction
anova(model1, model2, model4)
#Nested model set looking at Gx*Age interaction
anova(model1, model3, model4)
#All models
anova(model1, model2, model3, model4)

SP <- lmer(data = All_Rett_Data, Speed ~ Gx * Tx + TestWeek  + Body.Length + (1|MouseID),  na.action = na.exclude)
summary(SP)
anova(SP)


#Other linear models----
model1 <- lmer(data = All_Rett_Data, theta1 ~ Gx * Tx * TestAge_wks + (1|MouseID),  na.action = na.exclude)
summary(model1)
anova(model1)

model2 <- lmer(data = All_Rett_Data, theta1 ~ Gx * Tx + TestAge_wks +  (1|MouseID),  na.action = na.exclude)
summary(model2)
anova(model2)

model3 <- lmer(data = All_Rett_Data, theta1 ~ Gx * TestAge_wks + Tx  + (1|MouseID),  na.action = na.exclude)
summary(model3)
anova(model3)

model4 <- lmer(data = All_Rett_Data, theta1 ~ Gx + Tx + TestAge_wks + (1|MouseID),  na.action = na.exclude)
summary(model4)
anova(model4)

#Compare models
anova (model1, model2, model3, model4)
