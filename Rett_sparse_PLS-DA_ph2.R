#This code runs a sparse PCA and a sparse Partial Least Squares Discriminant Analysis (sPLS-DA) on Nextflow
#  output data.


library(ggplot2)
library(tidyverse)
library(pcaMethods)
library(recipes)
library(mixOmics)
library(colorRamp2)
library(ComplexHeatmap)

#1. Import the complete, compiled Rett Phase 2 dataset.----

data <- read.csv("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/RETT_p2_rev_final_nextflow_dataset_withthetas_bird_reordered.csv")

#Change some variables to Dates and Factors.----
data$TestDate <- mdy(data$TestDate)
data$DOB <- mdy(data$DOB)
data$DOD <- mdy(data$DOD)
data$Tx <- factor(data$Tx, levels = c("Untreated", "Treated"))
data$Gx <- factor(data$Gx, levels = c("WT", "Hemi"))
data$AgeCat <- factor(data$AgeCat)
data$Grp <- factor(data$Grp)

#Set plotting theme defaults. -----
my_theme <- theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                  axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14),
                  title = element_text(size = 9),
                  legend.title = element_text(size=14), legend.text = element_text(size=12),
                  strip.text = element_text(size = 10), panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank())

colors <-  c("navyblue","firebrick4" )
fill <- c( "white", "grey80")
alphas <- c(0.4, 0.1)
shapes <- c(16, 1)
lines <- c("dashed", "solid")


#2. Filter the dataframe to remove variables with too many NAs.----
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
  
  #Impute remaining NAs (e.g., with mean of each GxTx group)
  df_filtered_imputed <- df_filtered %>% 
    group_by(Grp) %>%
    mutate(across(where(is.numeric), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .))) %>% 
    ungroup()

  
  
print(colnames(df_filtered_imputed)) 


#Isolate metadata info and features. Change column locations to match your data.
  meta <- colnames(df_filtered_imputed)    
  meta <- meta[c(3:12)]
  features <- colnames(df_filtered_imputed)    
  features <- features[c(13:102, 106, 114:380)] #Excluding fecal boli thetas and Bird score vars
  
  #Combine only metadata and features columns. 
  dt <- df_filtered_imputed |> dplyr::select(any_of(c(meta, features)))


#-----------------------------------------------------------
#3. Run Sparse PCA (Need X dataframe for sPLS-DA below)
  pca_recipe <- recipe(~ ., data = dt |> dplyr::select(all_of(features))) |> 
    step_nzv(all_predictors()) |> 
    step_normalize(all_predictors()) |> 
    step_pca(all_predictors(), threshold = 0.99) |> 
    prep()
  zero_var_features <- pca_recipe |> tidy(number = 1) |> pull(terms)
  
 #remove zero variance features
  remove_features <- c(zero_var_features)
  #X <- dt |> dplyr::select(setdiff(features, remove_features))
  X2 <- dt |> filter(Gx == "Hemi") |> dplyr::select(setdiff(features, remove_features))
    
#Run the sPCA. Set the number of retained components. Ideally, keep enough to account for ~90% of the variability
  pca.results <- mixOmics::spca(X2, scale = TRUE, ncomp = 40) #this determines the number of PCs. look at scree to determine.
 
#Extract the sPCA results and bind with metadata info.
  dfpc <- pca.results$X%*%pca.results$loadings[[1]] |> 
            bind_cols(dt |> filter(Gx == "Hemi")) |> 
            dplyr::select(MouseID, Gx, Tx, AgeCat, PC1:PC40) |> 
            mutate(Gx = factor(Gx), Tx = factor(Tx), 
                  AgeCat = factor(AgeCat))
              
  
#3a. Scree plot----
  #Extract the explained variance
  explained_var <- as.data.frame(pca.results[["prop_expl_var"]]) |> 
    rownames_to_column(var = "PC") |> 
    mutate(PC = str_remove(PC, "PC")) |> 
    mutate(PC = as.numeric(PC))  
  
  #Print the scree plot with reference lines for explained variance.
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
ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/scree_plot_SPCA_Hemi.png", 
        plot = scree_plot, width = 7.5, height = 5, units = "in", dpi = 300)

#3b. Scatter plots of PC from the sPCA analysis.----

#Scatter plot of PC1 v PC2. Adjust week labels to match data. These will be titles of facets.
  week_labels <- c(`11` = "Week 11",`4` = "Week 4", `5` = "Week 5", `6` = "Week 6", 
                  `7` = "Week 7", `8` = "Week 8", `9` = "Week 9", `10` = "Week 10" )

  p1 <- dfpc |> ggplot(aes(x = PC1, y = PC2)) + 
      geom_point(size = 2, aes(shape = Tx, color = Gx)) + 
      stat_ellipse(geom = "polygon", aes(linetype = Tx), alpha = 0) + 
      scale_color_manual(values = "firebrick4")+
      scale_linetype_manual(values = lines)+
      scale_shape_manual(values = shapes)+
      labs(x = paste0("PC1 (", round(pca.results$prop_expl_var$X[1], 2)*100, "%)"), 
            y = paste0("PC2 (", round(pca.results$prop_expl_var$X[2], 2)*100, "%)")) + 
      facet_wrap(. ~ AgeCat, labeller = labeller(AgeCat = week_labels), nrow = 1) +  
      guides(color = "none", shape = guide_legend(title = "Treatment"), linetype = guide_legend(title = "Treatment" ))+ 
    theme_bw()  +  
    theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), 
          axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14),  
          legend.text = element_text(size=12), legend.title = element_text(size=14), 
          panel.grid.major = element_blank(), panel.grid.minor = element_blank()) 
  p1
 
  #PCA loading bar plots filtered for loadings > abs(0.03).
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
#4. Sparse PLS-DA on original variables. ------
 #Y <- dt |> pull(Grp) |> as.factor() #Grp is an interaction of two factors (e.g., Gx/Sex)
  #Y <- dt |> pull(Gx) |> as.factor()
  Y2 <- dt |> filter(Gx == "Hemi") |> pull(Tx) |> as.factor()


# 4a. Hyperparameter tuning for the sPLS-DA
#tune.splsda is essentially asking: "what is the minimum number of variables I need 
#to keep on each component to achieve optimal classification?" It's a guard against 
#overfitting that is especially critical when you have far more variables than samples.

#Original version. This does not allow for leaving one animal out (LOAO) in the validation. "loo" validation
#only leaves one observation out. Therefore, observations from one animal could end up in both the 
#training and testing sets when each animal is represented by multiple observations.
#This is not ideal, but the mixOmics package does not have a straight-forward mechanism for
#handling this situation.

#tune.splsda <- tune.splsda(X, Y, 
#                          ncomp = 2,   #change this value until adding more comps does not improve BER
#                          #validation = "loo", 
#                          validation = "Mfold",
#                          folds = 5, 
#                          nrepeat = 50,
#                          dist = "max.dist",
#                          test.keepX = c(5, 10, 20, 30, 40, 50, 75, 100, 150, 200, 250),
#                          progressBar = TRUE)


#optimal.keepX <- tune.splsda$choice.keepX
#plot(tune.splsda)

#Updated version: mixOmics has no built-in grouped/blocked-fold option for tune.splsda. 
#So we implement LOAO tuning manually: each fold holds out all rows for one animal. Tuning is
#done sequentially per component (same strategy tune.splsda itself uses), so this is actually
#faster than the original Mfold/nrepeat=50 approach: n_animals x length(test.keepX) x ncomp
#fits total, vs (folds x nrepeat) x length(test.keepX) x ncomp for the repeated Mfold version,
#with no repeats needed since LOAO folds aren't random.

#Extract mouseID values
animal <- dt |> filter(Gx == "Hemi") |> pull(MouseID) |> as.factor()

#Balanced Error Rate: average, across classes, of the misclassification rate within that class.
ber <- function(truth, pred) {
  mean(sapply(levels(truth), function(cls) {
    in_class <- truth == cls
    mean(pred[in_class] != truth[in_class])
  }))
}

#Set up a function for Leave One Animal Out parameter tuning.
tune.splsda.loao <- function(X, Y, animal, ncomp, test.keepX, dist = "max.dist") {
  #Y <- droplevels(as.factor(Y)) #Y2 was filtered to 2 of Gx_cat2's 5 levels, but as.factor()
                                #on an already-factor column keeps the unused levels, which
                                #breaks BER (0-count classes) and the model fit -- drop them here.
  chosen.keepX <- integer(0)
  ber.by.comp <- vector("list", ncomp)
  for (comp in seq_len(ncomp)) {
    ber.by.k <- setNames(numeric(length(test.keepX)), test.keepX)
    for (k in test.keepX) {
      keepX.vec <- c(chosen.keepX, k)
      preds <- rep(NA_character_, length(Y))
      for (a in levels(animal)) {
        test.idx <- animal == a
        train.idx <- !test.idx
        model <- splsda(X[train.idx, , drop = FALSE], Y[train.idx],
                        ncomp = comp, keepX = keepX.vec)
        pred <- predict(model, X[test.idx, , drop = FALSE], dist = dist)
        preds[test.idx] <- pred$class[[dist]][, comp]
      }
      ber.by.k[as.character(k)] <- ber(Y, factor(preds, levels = levels(Y)))
    }
    best.k <- as.integer(names(ber.by.k)[which.min(ber.by.k)])
    chosen.keepX <- c(chosen.keepX, best.k)
    ber.by.comp[[comp]] <- ber.by.k
    cat("comp", comp, "- best keepX:", best.k, "(BER =", round(min(ber.by.k), 4), ")\n")
  }
  names(chosen.keepX) <- paste0("comp", seq_len(ncomp))
  list(choice.keepX = chosen.keepX, error.rate = ber.by.comp)
}

#Run the hyperparameter tuning to find the number of retained components that give the lowest error rate.
tune.splsda <- tune.splsda.loao(X2, Y2, animal,
                          ncomp = 2,   #change this value until adding more comps does not improve BER
                          dist = "max.dist",
                          test.keepX = c(5, 10, 20, 30, 40, 50, 75, 100, 150, 200, 250)
                            )
optimal.keepX <- tune.splsda$choice.keepX

#Plot BER vs keepX per component (replaces plot(tune.splsda), which expects a native tune.splsda object)
ber.plot.df <- bind_rows(lapply(seq_along(tune.splsda$error.rate), function(i) {
  tibble(comp = paste0("comp", i), keepX = as.integer(names(tune.splsda$error.rate[[i]])),
        BER = tune.splsda$error.rate[[i]])
}))
ggplot(ber.plot.df, aes(x = keepX, y = BER, color = comp)) +
  geom_line() + geom_point() +
  labs(title = "LOAO-tuned BER by component", x = "Number of variables (keepX)", y = "Balanced Error Rate") +
  theme_bw()
#--------------------------------------------------------
#4b. run the sPLS-DA analysis with the tuned variables.
res <- splsda(X2, Y2, ncomp = 2, keepX = optimal.keepX)


dff <- res$X%*%res$loadings[[1]] |> bind_cols(dt |> filter(Gx == "Hemi") |>
                    dplyr::select(MouseID, Gx, Tx, AgeCat)) |> 
        mutate(Gx = factor(Gx), Tx = factor(Tx), AgeCat = factor(AgeCat))

#-----------------------------------------------------------
#4c. Run a cross-validation.

#Original - LOO 
#perf() asks: does this model actually generalize, or is it just memorizing the training data?
#It does this through repeated cross-validation:

#perf.res <- perf(res, 
#                   #validation = "loo",
#                   validation = "Mfold", 
#                   folds = 5, 
#                   nrepeat = 50,
#                  #dist = "max.dist",
#                   progressBar = TRUE)

#Plot the cross validation results.
# You're looking for:
#Low overall error rate — confirms the model classifies well on unseen data
#Error stabilizing or improving from comp 1 to comp N — confirms the number of components is the right choice
#Agreement across distance metrics — if all three are similar, your result is robust

#plot(perf.res)

#Updated - LOAO
#perf() asks: does this model actually generalize, or is it just memorizing the training data?
#It does this through repeated cross-validation. Like tune.splsda, perf()'s validation = "Mfold"/
#"loo" has no grouped-fold option, so it has the same LOAO leakage problem (an animal's samples
#can land in both train and test). So we validate the final model the same manual way we tuned it: 
# one fold per animal. Unlike tuning, keepX/ncomp are already fixed, so this is a single pass -- 
# n_animals model fits total, not n_animals x keepX x ncomp.

#One-vs-rest AUC via the Mann-Whitney/Wilcoxon rank-sum formula (equivalent to pROC::auc,
#verified against it) -- avoids adding a dependency just for AUC.
auc_one_vs_rest <- function(truth, cls, score) {
  labels01 <- as.numeric(truth == cls)
  n1 <- sum(labels01 == 1); n0 <- sum(labels01 == 0)
  r <- rank(score)
  (sum(r[labels01 == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

perf.loao <- function(X, Y, animal, ncomp, keepX, dists = c("max.dist", "centroids.dist", "mahalanobis.dist")) {
  Y <- droplevels(as.factor(Y))
  preds <- setNames(lapply(dists, function(d) {
    matrix(NA_character_, nrow = length(Y), ncol = ncomp, dimnames = list(NULL, paste0("comp", seq_len(ncomp))))
  }), dists)
  
  #Raw continuous prediction scores per class/component, held out one animal at a time.
  #These feed the LOAO AUC below -- unlike predicted class, they don't depend on `dist`.
  scores <- array(NA_real_, dim = c(length(Y), nlevels(Y), ncomp),
                  dimnames = list(NULL, levels(Y), paste0("comp", seq_len(ncomp))))
  selected <- vector("list", ncomp)
  for (a in levels(animal)) {
    test.idx <- animal == a
    train.idx <- !test.idx
    model <- splsda(X[train.idx, , drop = FALSE], Y[train.idx], ncomp = ncomp, keepX = keepX)
    pred <- predict(model, X[test.idx, , drop = FALSE], dist = dists)
    for (d in dists) preds[[d]][test.idx, ] <- pred$class[[d]]
    scores[test.idx, , ] <- pred$predict
    for (comp in seq_len(ncomp)) {
      loadings <- model$loadings$X[, comp]
      selected[[comp]] <- c(selected[[comp]], names(loadings)[loadings != 0])
    }
  }
  overall <- sapply(dists, function(d) sapply(seq_len(ncomp), function(comp) mean(preds[[d]][, comp] != Y)))
  BER <- sapply(dists, function(d) sapply(seq_len(ncomp), function(comp) ber(Y, factor(preds[[d]][, comp], levels = levels(Y)))))
  rownames(overall) <- rownames(BER) <- paste0("comp", seq_len(ncomp))
  class.error <- sapply(dists, function(d) {
    final <- factor(preds[[d]][, ncomp], levels = levels(Y))
    sapply(levels(Y), function(cls) mean(final[Y == cls] != Y[Y == cls]))
  })
  #Macro-average (mean across classes) one-vs-rest AUC per component. For a 2-class outcome
  #this is symmetric -- both classes give the same value.
  auc <- sapply(seq_len(ncomp), function(comp) {
    mean(sapply(levels(Y), function(cls) auc_one_vs_rest(Y, cls, scores[, cls, comp])))
  })
  names(auc) <- paste0("comp", seq_len(ncomp))
  stable <- lapply(selected, function(s) sort(table(s) / nlevels(animal), decreasing = TRUE))
  names(stable) <- paste0("comp", seq_len(ncomp))
  list(error.rate = list(overall = overall, BER = BER), error.rate.class = class.error,
      auc = auc, features.stable = stable, predictions = preds, scores = scores)
}

#Adjust the ncomp value to match the number of retained components decided on during the
#hyperparameter tuning above.
perf.res <- perf.loao(X2, Y2, animal, ncomp = 2, keepX = optimal.keepX)

#Plot the cross validation results.
# You're looking for:
#Low overall error rate — confirms the model classifies well on unseen data
#Error stabilizing or improving from comp 1 to comp N — confirms the number of components is the right choice
#Agreement across distance metrics — if all three are similar, your result is robust

perf.plot.df <- bind_rows(lapply(colnames(perf.res$error.rate$BER), function(d) {
  tibble(comp = rownames(perf.res$error.rate$BER), dist = d,
        overall = perf.res$error.rate$overall[, d], BER = perf.res$error.rate$BER[, d])
})) |> mutate(comp = factor(comp, levels = paste0("comp", seq_len(nrow(perf.res$error.rate$BER)))))

ggplot(perf.plot.df, aes(x = comp, y = BER, color = dist, group = dist)) +
  geom_line() + geom_point() +
  labs(title = "LOAO-validated BER of final model, by component", x = "Component", y = "Balanced Error Rate") +
  theme_bw()


#----------------------------------------------------------------
#5. Extract performance metrics to report alongside the plot.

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

#6. Make plots of the PLS-DA results.-------
  #Scatter plot of Comp1 v Comp2 by week
week_labels <- c(`11` = "Week 11",`4` = "Week 4", `5` = "Week 5", `6` = "Week 6", 
                  `7` = "Week 7", `8` = "Week 8", `9` = "Week 9", `10` = "Week 10" )
  
p3 <- dff |> ggplot(aes(x = comp1, y = comp2)) + 
    geom_point(size = 1, aes(shape = Tx, color = Gx)) + 
    stat_ellipse(geom = "path", aes(linetype = Tx, color = Gx), alpha = 0.5, level = 0.95) + 
    scale_color_manual(values = "firebrick4")+
    scale_linetype_manual(values = lines)+
    scale_shape_manual(values = shapes)+
    labs(x = latex2exp::TeX("$Comp_\\1$"), y = latex2exp::TeX("$Comp_\\2$")) + 
    theme_bw() + 
    facet_wrap(. ~ AgeCat, labeller = labeller(AgeCat = week_labels), nrow = 1) + 
    theme(panel.grid.major = element_blank(), # Remove major grid lines
          panel.grid.minor = element_blank(),  # Remove minor grid lines
          axis.text.x = element_text(size = 9), axis.text.y = element_text(size = 10), 
          axis.title.x = element_text(size = 12), strip.text = element_text(size = 10, face = "bold"),
          strip.background = element_rect(fill = "lightgray"),
          axis.title.y = element_text(size = 12), legend.text = element_text(size=10), 
          legend.position = "none", legend.title = element_text(size=12)) + 
    guides(color = "none", shape = guide_legend(title = "Treatment"), linetype = guide_legend(title = "Treatment"))
  p3


#Save the scatter plot of Comp1 v Comp2 by week with legend. Adjust file path as needed.
ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/Figures/sPLSDA_scatter_1row_hemi.png",
  plot = p3,
  width = 7.5,
  height = 2,
  dpi = 300)


#Save the dataframe with the component scores for each sample.
write.csv(
  dff, "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/sPLSDA_component_scores.csv")  

  
  
 #Save all of the loading scores to a file
PLSDA_loadings <- res$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") 
write.csv(
  PLSDA_loadings, "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/sPLSDA_loading_scores_all.csv")

#7. Filter loading scores to keep only highest Comp1 and Comp2 scores----
PLSDA_loadings_high <- res$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") |> 
                    filter(abs(comp1) > 0.02 | (abs(comp2) > 0.02))
PLSDA_loadings_high$Feature <- factor(PLSDA_loadings_high$Feature, levels = PLSDA_loadings_high$Feature)

 #Bar plots of PLS-DA Loading scores
p5 <- PLSDA_loadings_high |> ggplot(aes(x = Feature, y = comp1)) + 
    geom_bar(stat = "identity", color = 'black') + 
    theme_classic(base_size = 12) + 
    labs(x = "Feature", y = "Comp1 Loading") + 
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7), 
          axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12))
p5

p6 <- PLSDA_loadings_high |> ggplot(aes(x = Feature, y = comp2)) + 
    geom_bar(stat = "identity", color = 'black') + 
    theme_classic(base_size = 12) + 
    labs(x = "Feature", y = "Comp2 Loading") + 
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7), 
          axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12))
p6

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/sPLSDA_loadingLD1.png",
  plot = p5,
  width = 10,
  height = 3,
  dpi = 300
)  

#8. Makes a heatmap of loading scores for Comp1 and Comp2 ----
PLSDA_long <- PLSDA_loadings_high %>%
  pivot_longer(cols = starts_with("comp"),
                 names_to = "Component") %>% 
  mutate(Component = case_when(Component == "comp1" ~ "Comp1", 
                               Component == "comp2" ~ "Comp2"),  
         Feature = factor(Feature, levels = PLSDA_loadings_high$Feature))

 p7<- ggplot(PLSDA_long |> filter(Component=="Comp1"),  # | Component == "Comp2"),
                        aes(x = Component, y = Feature, fill = value)) +
    geom_tile() +
    scale_fill_gradient2(low = "#440154", mid = "white", high = "#21918c", midpoint = 0) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 9, angle = 90, hjust = 0.5),
          axis.title.y = element_blank(), axis.title.x = element_blank(),
          axis.text.y = element_text(size =6, margin = margin(t = 5)), legend.position = "right") +
    labs(fill = "Loading")
          #x = "Feature",
          #y = "Component",
 p7

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/sPLSDA_loading_heatmap_wlegend_vert.png",
  plot = p7,
  width = 4,
  height = 4,
  dpi = 300)

