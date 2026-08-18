#This file runs linear mixed model analysis to determine differences between genotypes after accounting for
#repeated measures effects of age. 
#Models with gait variables also incorporate speed bin and body length.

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

#1. Import the complete, compiled Rett Phase 2 dataset.----

All_Rett_Data <- read.csv("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/RETT_p2_rev_final_nextflow_dataset_withthetas_bird_reordered.csv")

#Change some variables to Dates and Factors.----
All_Rett_Data$TestDate <- mdy(All_Rett_Data$TestDate)
All_Rett_Data$DOB <- mdy(All_Rett_Data$DOB)
All_Rett_Data$DOD <- mdy(All_Rett_Data$DOD)
All_Rett_Data$Tx <- factor(All_Rett_Data$Tx, levels = c("Untreated", "Treated"))
All_Rett_Data$Gx <- factor(All_Rett_Data$Gx, levels = c("WT", "Hemi"))
All_Rett_Data$AgeCat <- factor(All_Rett_Data$AgeCat)
All_Rett_Data$Grp <- factor(All_Rett_Data$Grp)

#Linear models with genotype, treatment, and age. Mouse is a repeated measure----
model1 <- lmer(data = All_Rett_Data, Freezing_time_secs_bin_sum_55 ~ Gx * Tx * TestAge_wks + (1|MouseID),  na.action = na.exclude)
summary(model1)
anova(model1)

#Check for appropriate fit of data
plot(model1)  # residuals vs fitted — check for no pattern, constant spread
qqnorm(resid(model1)); qqline(resid(model1))

#Check for overfitting
isSingular(model1)

#Compare fit of model with interaction to one with main effects only
model2 <- lmer(data = All_Rett_Data, Freezing_time_secs_bin_sum_55 ~ Gx + Tx + TestAge_wks + (1|MouseID),  na.action = na.exclude)
summary(model2)
anova(model2)

anova(model1, model2, REML = FALSE)


#Gait Models----
#For gait vars that are normally binned by speed, turn speed into a numeric variable to include in models.
gait_10 <- All_Rett_Data %>% select(MouseID, Gx, Tx, TestDate, TestAge_wks:Speed_Variance, ends_with(".10")) %>% 
  mutate(Speed.bin = 10, .after = AgeCat)
colnames(gait_10) <- sub(".10.*", "", colnames(gait_10))

gait_15 <- All_Rett_Data %>% select(MouseID, Gx, Tx, TestDate, TestAge_wks:Speed_Variance, ends_with(".15")) %>% 
  mutate(Speed.bin = 15, .after = AgeCat)
colnames(gait_15) <- sub(".15.*", "", colnames(gait_15))

gait_20 <- All_Rett_Data %>% select(MouseID, Gx, Tx, TestDate, TestAge_wks:Speed_Variance, ends_with(".20")) %>% 
  mutate(Speed.bin = 20, .after = AgeCat)
colnames(gait_20) <- sub(".20.*", "", colnames(gait_20))

gait_25 <- All_Rett_Data %>% select(MouseID, Gx, Tx, TestDate, TestAge_wks:Speed_Variance, ends_with(".25")) %>% 
  mutate(Speed.bin = 25, .after = AgeCat)
colnames(gait_25) <- sub(".25.*", "", colnames(gait_25))

gait_long <- rbind(gait_10, gait_15, gait_20, gait_25)


#Model 3 from Sheppard et al: Phenotype ~ Genotype * Tx * Age + Bodylength + Speed_Bin + RE

model3 <- lmer(data = gait_long, Amplitude_Tail_Tip ~ Gx * Tx * TestAge_wks  + Body_Length + Speed.bin + (1|MouseID),  na.action = na.exclude)
summary(model3)
anova(model3)

model4 <- lmer(data = gait_long, Amplitude_Tail_Tip ~ Gx + Tx + TestAge_wks  + Body_Length + Speed.bin + (1|MouseID),  na.action = na.exclude)
summary(model4)
anova(model4)

#Compare models
anova (model3, model4)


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


