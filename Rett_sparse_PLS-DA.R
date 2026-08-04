#This code runs a sparse PCA and a sparse Partial Least Squares Discriminant Analysis (sPLS-DA) on Nextflow
#  output data.


library(ggplot2)
library(tidyverse)
library(pcaMethods)
library(recipes)
library(mixOmics)
library(colorRamp2)
library(ComplexHeatmap)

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


#Filter the dataframe to remove variables with too many NAs.----
  na_percent <- sapply(data, function(x) mean(is.na(x))) * 100
  
  # View NA percentages
  na_percent_df <- data.frame(Variable = names(na_percent), NA_Percent = na_percent)
  print(na_percent_df)
  
  #Filter out variables with more than 15% missing values
  threshold <- 15
  filtered_vars <- names(na_percent[na_percent <= threshold])
  removed_vars <- names(na_percent[na_percent > threshold])
  
  #Keep only the filtered variables
  df_filtered <- data %>% dplyr::select(all_of(filtered_vars))
  
  #Impute remaining NAs (e.g., with mean of each Gx/Sex group)
  df_filtered_imputed <- df_filtered %>% 
    #group_by(Grp) %>%
    group_by(Gx_cat2) %>% 
    mutate(across(where(is.numeric), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .))) %>% 
    ungroup()

  
  
print(colnames(df_filtered_imputed)) 


#Isolate metadata info and features. Change column locations to match your data.
  meta <- colnames(df_filtered_imputed)    
  meta <- meta[c(3:16, 407,408)]
  features <- colnames(df_filtered_imputed)    
  features <- features[c(17:106, 108:404, 406)]
  
  #Combine only metadata and features columns. 
  dt <- df_filtered_imputed |> dplyr::select(any_of(c(meta, features)))


#-----------------------------------------------------------
#Run Sparse PCA (Need X dataframe for sPLS-DA below)
  pca_recipe <- recipe(~ ., data = dt |> dplyr::select(all_of(features))) |> 
    step_nzv(all_predictors()) |> 
    step_normalize(all_predictors()) |> 
    step_pca(all_predictors(), threshold = 0.99) |> 
    prep()
  zero_var_features <- pca_recipe |> tidy(number = 1) |> pull(terms)
  
 #remove zero variance features
  remove_features <- c(zero_var_features)
  X <- dt |> dplyr::select(setdiff(features, remove_features))  
 X2 <- dt |> filter(Gx_cat2 =="Dlg4_cass/Cre_neg" | Gx_cat2 == "Dlg4_WT/Cre_neg") |> 
            dplyr::select(setdiff(features, remove_features))     

# If get an Error in `La.svd()`:
# error code 1 from Lapack routine 'dgesdd' 
#When running spca below, run this line first:
options(matprod = "internal")

  pca.results <- mixOmics::spca(X2, scale = TRUE, ncomp = 40) #this determines the number of PCs. look at scree to determine.
  dfpc <- pca.results$X%*%pca.results$loadings[[1]] |> 
            bind_cols(dt |> filter(Gx_cat2 =="Dlg4_cass/Cre_neg" | Gx_cat2 == "Dlg4_WT/Cre_neg") |> 
            dplyr::select(MouseID, Sex, Cohort, Gx_cat2, AgeCat)) |> 
            mutate(Gx = factor(Gx_cat2), Sex = factor(Sex), Cohort = factor(Cohort), AgeCat = factor(AgeCat))
              
  
  #Scree plot----
  #Extract the explained variance
  explained_var <- as.data.frame(pca.results[["prop_expl_var"]]) |> 
    rownames_to_column(var = "PC") |> 
    mutate(PC = str_remove(PC, "PC")) |> 
    mutate(PC = as.numeric(PC))  
    
  scree_plot <- ggplot(explained_var) +
    geom_line(aes(x= PC, y = cumsum(X), group = 1), color = "darkred", size = 1)+
    geom_point(aes(x= PC, y = cumsum(X), group = 1), color = "darkred", size = 2)+
    theme_minimal()+
    theme(legend.position="none")+
    labs(x = "principal component", y="proportion of explained variance", title = "Scree Plot from SPCA")+
    geom_hline(yintercept = 0.6, color = "lightblue", size = 1)+ #add a line to show how many PCs explain 60% of the variability
    annotate("text", y = 0.63, x = 25, label = ("60% variance"))+
    geom_hline(yintercept = 0.8, color = "mediumblue", size = 1)+ #add a line to show how many PCs explain 80% of the variability
    annotate("text", y = 0.83, x = 10, label = ("80% variance"))+
    geom_hline(yintercept = 0.9, color = "darkblue", size = 1)+ #add a line to show how many PCs explain 90% of the variability
    annotate("text", y = 0.93, x = 10, label = ("90% variance"))+
    scale_y_continuous(limits = c(0,1))+
    theme_minimal()+
    theme(legend.position="none")
  print(scree_plot)

#Save the scree plot. Adjust file path as needed.
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/DLG4/All_Data/Figures/scree_plot_SPCA_Hets.png", 
        plot = scree_plot, width = 7.5, height = 5, units = "in", dpi = 300)


#Scatter plot of PC1 v PC2. There is only one test date so no faceting by timepoint needed.
#Make one plot colored by sex, and another by strain. Adjust aesthetics as needed.
  p1 <- dfpc |> filter(Gx_cat2 != "Unknown") |> ggplot(aes(x = PC1, y = PC2)) + 
      geom_point(size = 2, aes(color = Cohort)) + # #,shape = Sex)
      #stat_ellipse(geom = "polygon", aes(color = Gx), alpha = 0) + 
      scale_color_manual(values = colors)+
      #scale_color_jama()+
      scale_shape_manual(values = shapes)+
      labs(x = paste0("PC1 (", round(pca.results$prop_expl_var$X[1], 2)*100, "%)"), 
            y = paste0("PC2 (", round(pca.results$prop_expl_var$X[2], 2)*100, "%)")) + 
      #facet_wrap(. ~ Timepoint, labeller = labeller(Timepoint = week_labels), nrow = 1) +  
      guides(color = guide_legend(title = "Cohort"), shape = guide_legend(title = "Sex"))+
    theme_bw()  +  
    theme(axis.text.x = element_text(size = 14), axis.text.y = element_text(size = 14), 
          axis.title.x = element_text(size = 15), axis.title.y = element_text(size = 15),  
          legend.text = element_text(size=14), legend.title = element_text(size=15), 
          panel.grid.major = element_blank(), panel.grid.minor = element_blank()) 
      
  p1
 
  #PCA Loadings
  pca_loadings <- pca.results$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") 
  p2 <- pca_loadings |>  filter(abs(PC1) > 0.03) %>% 
  ggplot(aes(x = Feature, y = PC1)) + 
    geom_bar(stat = "identity") + 
    theme_classic(base_size = 12) + 
    labs(x = "Feature", y = "PC1 Loading") + 
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
  p2

  p3 <- pca_loadings |>  filter(abs(PC2) > 0.03) %>% 
  ggplot(aes(x = Feature, y = PC2)) + 
    geom_bar(stat = "identity") + 
    theme_classic(base_size = 12) + 
    labs(x = "Feature", y = "PC2 Loading") + 
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
  p3

#--------------------------------------------------------
#Sparse PLS-DA on original variables. ------
 #Y <- dt |> pull(Grp) |> as.factor() #Grp is an interaction of two factors (e.g., Gx/Sex)
  Y <- dt |> pull(Gx_cat2) |> as.factor()
  Y2 <- dt |> filter(Gx_cat2 =="Dlg4_cass/Cre_neg" | Gx_cat2 == "Dlg4_WT/Cre_neg") |> 
    pull(Gx_cat2) |> as.factor()
  #Yshuff <- sample(Y, length(Y))

# Hyperparameter tuning for the sPLS-DA
#tune.splsda is essentially asking: "what is the minimum number of variables I need 
#to keep on each component to achieve optimal classification?" It's a guard against 
#overfitting that is especially critical when you have far more variables than samples.

#Original version. This does not allow for leaving one animal out (LOAO) in the validation. "loo" validation
#only leaves one observation out. Therefore, observations from one animal could end up in both the 
#training and testing sets when each animal is represented by multiple observations.
#This is not ideal, but the mixOmics package does not have a straight-forward mechanism for
#handling this situation (explored multiple options with Claude).

tune.splsda <- tune.splsda(X2, Y2, 
                          ncomp = 3,   #change this value until adding more comps does not improve BER
                          #validation = "loo", 
                          validation = "Mfold",
                          folds = 5, 
                          nrepeat = 50,
                          dist = "max.dist",
                          test.keepX = c(5, 10, 20, 30, 40, 50, 75, 100, 150, 200, 250),
                          progressBar = TRUE)
optimal.keepX <- tune.splsda$choice.keepX

plot(tune.splsda)
#--------------------------------------------------------
#run the sPLS-DA analysis with the tuned variables.
#res <- splsda(X, Y, ncomp = 2, keepX = optimal.keepX)
res <- splsda(X2, Y2, ncomp = 3, keepX = optimal.keepX)

dff <- res$X%*%res$loadings[[1]] |> bind_cols(dt |> filter(Gx_cat2 =="Dlg4_cass/Cre_neg" | Gx_cat2 == "Dlg4_WT/Cre_neg") |> 
                                  dplyr::select(MouseID, Sex, Gx_cat2, AgeCat)) |> 
        mutate(Gx = factor(Gx_cat2), Sex = factor(Sex), AgeCat = factor(AgeCat))

#-----------------------------------------------------------
#Run a cross-validation.

#perf() asks: does this model actually generalize, or is it just memorizing the training data?
#It does this through repeated cross-validation:

perf.res <- perf(res, 
                   #validation = "loo",
                   validation = "Mfold", 
                   folds = 5, 
                   nrepeat = 50,
                   #dist = "max.dist",
                   progressBar = TRUE)

#Plot the cross validation results.
# You're looking for:
#Low overall error rate — confirms the model classifies well on unseen data
#Error stabilizing or improving from comp 1 to comp N — confirms the number of components is the right choice
#Agreement across distance metrics — if all three are similar, your result is robust

plot(perf.res)

#----------------------------------------------------------------
#Extract performance metrics to report alongside the plot.

#Overall error rate and BER (balanced error rate) per component, per distance metric.
perf.res$error.rate$overall
perf.res$error.rate$BER

#Optimal number of components (minimizes error) per distance metric -
#use this to justify the ncomp chosen for the final model.
perf.res$choice.ncomp

#Per-class error rates - check whether the model is systematically worse
#at classifying one group (e.g. a minority class).
perf.res$error.rate.class

#Stability of selected features across CV folds/repeats, per component.
#A variable selected in most folds is more trustworthy than one selected rarely.
perf.res$features$stable

#AUC per component (optional, supplementary to error rate/BER).
auc.res <- auroc(res, roc.comp = 1)

#----------------------------------------------------------------

#Make plots of the PLS-DA results.-------
  #Scatter plot of LD1 v LD2 by week
age_labels <- c(`5` = "5 Weeks",`9` = "9 Weeks", `12` = "12 Weeks" )
  
p3 <- dff |> ggplot(aes(x = comp1, y = comp2)) + 
    geom_point(size = 2, aes(color = Gx, shape = Sex)) + 
    stat_ellipse(geom = "path", aes(color = Gx), alpha = 0.5, level = 0.95) + 
    scale_color_manual(values = c("#DF8F44FF", "#00A1D5FF"  ))+
    #scale_color_jama()+
    scale_shape_manual(values = shapes)+
    #scale_linetype_manual(values = c("solid", "dashed"))+
    labs(x = latex2exp::TeX("$LD_\\1$"), y = latex2exp::TeX("$LD_\\2$")) + 
    theme_bw() + 
    facet_wrap(. ~ AgeCat, labeller = labeller(AgeCat = age_labels), nrow = 1) + 
    #facet_grid(vars(Sex), vars(Timepoint), labeller = labeller(Timepoint = week_labels), scales = "free") +   
    theme(panel.grid.major = element_blank(), # Remove major grid lines
          panel.grid.minor = element_blank(),  # Remove minor grid lines
          axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), 
          axis.title.x = element_text(size = 14), strip.text = element_text(size = 14, face = "bold"),
          strip.background = element_rect(fill = "lightgray"),
          axis.title.y = element_text(size = 14), legend.text = element_text(size=10), 
          legend.position = "right", legend.title = element_text(size=12)) + 
    guides(color = guide_legend(title = "Genotype"),  shape = guide_legend(title = "Sex"))
  p3

#Output the dataframe with the component scores for each sample.
write.csv(
  dff, "/Volumes/vkumar/kumarlab-new/Michelle Berger/FRDA/Aged_cohort/sPLSDA_component_scores.csv")  

#Save the scatter plot of LD1 v LD2 by week with legend. Adjust file path as needed.
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/FRDA/Aged_cohort/Figures/sPLSDA_scatter_ellipse.png",
  plot = p3,
  width = 7.5,
  height = 4,
  dpi = 300
)  
 
  
 #Save all of the loading scores to a file
LDA_loadings <- res$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") 
write.csv(
  LDA_loadings, "/Volumes/vkumar/kumarlab-new/Michelle Berger/FRDA/Aged_cohort/sPLSDA_loading_scores_all.csv")

#Filter loading scores to keep only highest LD1 and LD2 scores
LDA_loadings_high <- res$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") |> 
                    filter(abs(comp1) > 0.02 | (abs(comp2) > 0.02))
LDA_loadings_high$Feature <- factor(LDA_loadings_high$Feature, levels = LDA_loadings_high$Feature)

 #Bar plots of PLS-DA Loading scores
p5 <- LDA_loadings_high |> ggplot(aes(x = Feature, y = comp1)) + 
    geom_bar(stat = "identity", color = 'black') + 
    theme_classic(base_size = 12) + 
    labs(x = "Feature", y = "LD1 Loading") + 
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7), 
          axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12))
p5

p6 <- LDA_loadings_high |> ggplot(aes(x = Feature, y = comp2)) + 
    geom_bar(stat = "identity", color = 'black') + 
    theme_classic(base_size = 12) + 
    labs(x = "Feature", y = "LD2 Loading") + 
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7), 
          axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12))
p6

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1/Figures/sPLSDA_loadingLD1.png",
  plot = p5,
  width = 10,
  height = 3,
  dpi = 300
)  

#Makes a heatmap of loading scores for LD1 and LD2 
LDA_long <- LDA_loadings_high %>%
  pivot_longer(cols = starts_with("comp"),
                 names_to = "Component") %>% 
  mutate(Component = case_when(Component == "comp1" ~ "LD1", 
                               Component == "comp2" ~ "LD2",
                                      TRUE ~ "LD3"),  
         Feature = factor(Feature, levels = LDA_loadings_high$Feature))

 p7<- ggplot(LDA_long |> filter(Component=="LD1" | Component == "LD2"),
                        aes(y = Component, x = Feature, fill = value)) +
    geom_tile() +
    scale_fill_gradient2(low = "#440154", mid = "white", high = "#21918c", midpoint = 0) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 6, angle = 90, hjust = 1, margin = margin(t = 5)),
          axis.title.y = element_blank(), axis.title.x = element_blank(),
          axis.text.y = element_text(size =10), legend.position = "right") +
    labs(fill = "Loading")
          #x = "Feature",
          #y = "Component",
 p7

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/DLG4/All_Data/Figures/sPLSDA_loading_heatmap_wlegend_2groups.png",
  plot = p7,
  width = 5,
  height = 10,
  dpi = 300)

