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

#Import the complete, compiled Rett Phase 1 dataset.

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

#Set plotting theme defaults. -----
my_theme <- theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                  axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14),
                  title = element_text(size = 9),
                  legend.title = element_text(size=14), legend.text = element_text(size=12),
                  strip.text = element_text(size = 10), panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank())

colors <-  c("navyblue","firebrick4" )
fill <- c( "white", "grey90")


#Linear mixed effects model with interaction and repeated-measures design. -----
analysis <-lmer(Rearing_unsupported_bout_behavior_bin_sum_55 ~ Gx * AgeCat + (1|MouseID), data = Rett_Phase_1)
summary(analysis)
anova(analysis)

#Check for appropriate fit of data
plot(analysis)  # residuals vs fitted — check for no pattern, constant spread
qqnorm(resid(analysis)); qqline(resid(analysis))

#Check for overfitting
isSingular(analysis)

#Compare fit of model with interaction to one with main effects only
analysis_main <- lmer(Freeze_time_secs_bin_sum_55 ~ Gx + AgeCat + (1|MouseID), data = Rett_Phase_1, REML = FALSE)
summary(analysis_main)
anova(analysis_main)

anova(analysis_main, analysis, REML = FALSE)


#Gait models with body length and speed bin ----

#Make a long version of the gait data with a speed bin variable.
gait_10 <- Rett_Phase_1 %>% select(MouseID, TestDate, Gx, Cohort, TestAge_wks, AgeCat, 
                                    Distance_Traveled:Speed_Variance, ends_with(".10")) |> 
                            mutate(Speed_Bin = 10)
colnames(gait_10) <- sub(".10.*", "", colnames(gait_10))
            
gait_15 <- Rett_Phase_1 %>% select(MouseID, TestDate, Gx, Cohort, TestAge_wks, AgeCat, 
                                    Distance_Traveled:Speed_Variance, ends_with(".15")) |> 
                            mutate(Speed_Bin = 15)
colnames(gait_15) <- sub(".15.*", "", colnames(gait_15))

gait_20 <- Rett_Phase_1 %>% select(MouseID, TestDate, Gx, Cohort, TestAge_wks, AgeCat, 
                                    Distance_Traveled:Speed_Variance, ends_with(".20"))|> 
                            mutate(Speed_Bin = 20)
colnames(gait_20) <- sub(".20.*", "", colnames(gait_20))

gait_25 <- Rett_Phase_1 %>% select(MouseID, TestDate, Gx, Cohort, TestAge_wks, AgeCat, 
                                    Distance_Traveled:Speed_Variance, ends_with(".25"))|> 
                            mutate(Speed_Bin = 25)
colnames(gait_25) <- sub(".25.*", "", colnames(gait_25))

gait_long <- rbind(gait_10, gait_15, gait_20, gait_25)

#Linear mixed effects model with interaction and repeated-measures design.
m1<- lmer(data = gait_long, Stride_Length ~ Gx * AgeCat + Body_Length + Speed_Bin + (1|MouseID),  na.action = na.exclude)
summary(m1)
anova(m1)

#Check for appropriate fit of data
plot(m1)  # residuals vs fitted — check for no pattern, constant spread
qqnorm(resid(m1)); qqline(resid(m1))

#Check for overfitting
isSingular(m1)

#Linear mixed effects model with no interaction and repeated-measures design.
m2<- lmer(data = gait_long, Amplitude_Tail_Tip ~ Gx + AgeCat  + Body_Length + Speed_Bin + (1|MouseID),  na.action = na.exclude)
summary(m2)
anova(m2)

#Determine if model with or without interaction fits better
anova(m1, m2) 


######Keep the analyses below???######-----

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

