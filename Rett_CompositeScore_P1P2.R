#Apply phase 1 Composite Index model to phase 2 data
#https://jacksonlaboratory.atlassian.net/browse/RETT-203

libs <- c('dplyr', 'ggplot2', 'readr', 'mixOmics', 'tidymodels', 'glmmLasso', 'mboost', 'circlize', 'ComplexHeatmap', 'janitor', 'cvms')
sapply(libs, require, character.only = TRUE)

setwd("/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis")
#source("/Volumes/vkumar/kumarlab-new/Michelle Berger/R_Projects/Functions.R")
#source("/Volumes/vkumar/kumarlab-new/Michelle Berger/R_Projects/Rett_utils.R")

#Create model on Phase 1 data
#Adapted from Scripts/rett_main_v2.R
data <- read_csv("/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1_rev/RETT_p1_rev_final_nextflow_dataset_withthetas_bird_reordered.csv") |> 
  dplyr::select(!c(X)) #inconsitent column names
#qc <- read_csv("Phase_1/Data/qc_all.csv")
data <- data |> mutate(mID = as.factor(MouseID)) |>  #rename(MouseID = mID)
  rename(Asymptote = theta1, Slope = theta2, Displacement = theta3) |> 
  mutate(Gx = case_when(mID %in% 'RE51304' ~ 'WT', TRUE ~ Gx))
mIDs <- unique(data$MouseID)
Gxs <- unique(data$Gx)

print(colnames(data))

gait <- colnames(data)[15:90]
engineered <- colnames(data)[91:104]
jabs <- colnames(data)[c(116:176, 178:421)] #remove freezing_distance_cm_threshold_bin_sum_5 since it's missing in Phase 2 data
fboli <- colnames(data)[105:107]
bird <- colnames(data)[109:115]
features <- c(gait, engineered, jabs, fboli) 

na_features <- which(apply(data, 2, function(x) sum(is.na(x))) > 0) |> names() |> setdiff(c('Weight', 'Sum_Bird'))
zero_var_features <- which(apply(data[, features], 2, function(x) sd(x)) < 1e-16) |> names()
remove_features <- c(na_features, zero_var_features)
features <- setdiff(features, remove_features)
#features <- setdiff(features, c('Body_Length', 'Speed'))
data <- data |> dplyr::select(!all_of(remove_features))
data <- data |> rename_with(make_clean_names, .cols = all_of(features))
features <- make_clean_names(features)

#Modeling the Bird Score by boosting different base-learners: Implementing LOOCV (leave one animal out cross-validation)
require(mboost)
data <- data.frame(data) 
#data$Sum_Bird <- factor(data$Sum_Bird, ordered = TRUE)
mod1 <- mboost((paste(paste("Sum_Bird ~ ", paste(features, collapse = " + "), sep = ""))) |> 
  as.formula(), data = data, family = Laplace(), baselearner = 'bols', 
  control = boost_control(mstop = 5000)) #ols base learner #if Sum_Bird is ordered, use PropOdds() family, 
      #otherwise use Gaussian(link = 'identity') or Laplace(), use Binomial() for Genotype
      #Remove brandom(mID) + when building a model to apply to Phase 2 data, since mID will be different

#Modeling the Genotype by boosting different base-learners: Implementing LOOCV (leave one animal out cross-validation)
data <- data |> mutate(GxN = ifelse(Gx == 'WT', 0, 1) |> as.factor())
mod2 <- mboost((paste(paste("GxN ~ ", paste(features, collapse = " + "), sep = ""))) |> 
  as.formula(), data = data, family = Binomial(), baselearner = 'bols', control = boost_control(mstop = 5000))

#mod below can be mod1 or mod2
mod <- mod1
coef <- lapply(coef(mod), function(x) x[[2]]) |> unlist() 
names(coef) <- gsub('bols|[()&]', '', names(coef))
coef <- coef[-1]
dftmp_coef <- data.frame(Feature = names(coef), Coefficient = coef) 
df_coef <- data.frame(Feature = features)
df_coef <- df_coef |> left_join(dftmp_coef, by = 'Feature')
df_coef$Coefficient[df_coef$Coefficient %in% NA] <- 0
df_coef2 <- df_coef |> filter(abs(Coefficient) > 0.05) 
df_coef2$Feature <- factor(df_coef2$Feature, levels = df_coef2$Feature)
df_coef2 <- df_coef2 |> mutate(Coefficient = round(Coefficient, 2))

#Plots the coefficient scores.
ggplot(df_coef2, aes(x = Feature, y = Coefficient)) + 
  geom_bar(stat = "identity") + 
  theme_classic() + 
  labs(x = "Feature", y = latex2exp::TeX("Coefficient, $\\theta$")) + 
  theme(axis.text.x = element_text(size = 8, angle = 90, hjust = 1, vjust = 0.5, margin = margin(t = 10)),
        axis.title.y = element_text(size = 12, hjust = 0.9),
        axis.title.x = element_blank()) + 
  ggbreak::scale_y_break(c(-7, -93), scales = 1) + 
  ggbreak::scale_y_break(c(7, 11), scales = 1)

ggsave("Phase_1_rev/Figures/Phase1rev_CompositeScore_featureCoefficients.png", width = 7.5, height = 5, dpi = 300)

#Plots the composite score densities for each genotype
X <- data |> dplyr::select(all_of(features)) |> as.matrix()
dftmp_old <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(data |> 
              dplyr::select(mID, Gx, AgeCat, Sum_Bird))
ggplot(dftmp_old, aes(x = score, color = Gx)) + #, color = Tx)) + 
  geom_density(lwd = 0.9) + 
  #ggsci::scale_color_jama(name = "Tx") + 
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  #scale_linetype_manual(values = c("solid", "longdash"))+
  labs(x = "Composite Index", y = "Density")+ #, title = "Phase 1") + 
  theme_bw() + 
  theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14),
        legend.text = element_text(size = 14), legend.title = element_text(size = 8), 
         panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        legend.position = c(0.9, 0.9))+
  guides(color=guide_legend(title="")) + 
  expand_limits(y = 0)+
  xlim(-2,6)
  #ggtitle("Phase 1 Untreated - training data")

ggsave("/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1_rev/Figures/P1rev_TrainingData_CS_density_byGx.png", 
    width = 2.5, height = 2, dpi = 300)

#Make a plot that has mean +/- SD bird and composite scores
means_dftmp <- dftmp_old %>%
  dplyr::select(AgeCat, Gx, score, Sum_Bird) %>%
  tidyr::pivot_longer(cols = c(score, Sum_Bird), 
               names_to = "Variable", 
               values_to = "Score") %>%
  group_by(Variable, AgeCat, Gx) %>%
  summarise(
    Mean = mean(Score, na.rm = TRUE),
    SD = sd(Score, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

type_labeller <- as_labeller(c("Sum_Bird" = "Bird Score", "score" = "Composite Score"))

ggplot(means_dftmp, aes(x = AgeCat, y = Mean, color = Gx, group = Gx)) +
    geom_line(size = 0.8) +
    geom_point(size = 1) +
    geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), 
                  width = 0.2, 
                  alpha = 0.7) +
    facet_wrap(vars(Variable), labeller = type_labeller) +
    scale_color_manual(values = c("firebrick4", "navyblue" ))+
    theme_bw(base_size = 14)+  
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold", size = 10),
          legend.position = "right", 
          axis.title.x = element_text(size = 10), axis.title.y = element_text(size = 10),
          axis.text.x = element_text(size = 9), axis.text.y = element_text(size = 9),
          legend.text = element_text(size = 7), legend.title = element_text(size = 8) )+
    labs(
      x = "Age Category (weeks)",
      y = "Mean +/- SD",
      color = "Genotype") 

ggsave("Phase_1_rev/Figures/Phase1_Composite_Bird_byweek.png", width = 4.5, height = 2, dpi = 300)

#Phase 1 confusion matrix----
# Build results dataframe
dfres_mod2 <- data.frame(
  gx       = data$GxN,                                        # actual, factor 0/1
  gx_pred  = as.numeric(predict(mod2, type = "response")))     # predicted probability

# Evaluate
eval_metrics_mod2 <- cvms::evaluate(
  data            = dfres_mod2,
  target_col      = "gx",
  prediction_cols = "gx_pred",
  type            = "binomial"
)

# Plot confusion matrix
cvms::plot_confusion_matrix(
  eval_metrics_mod2,
  add_sums             = TRUE,
  add_normalized       = TRUE,
  add_row_percentages  = FALSE,
  add_col_percentages  = FALSE,
  palette              = "Oranges",
  sums_settings        = sum_tile_settings(
    label                    = "Total",
    tile_border_color        = "gray",
    tile_border_size         = 0.4,
    tile_border_linetype     = "solid",
    tc_tile_border_color     = "gray",
    tc_tile_border_size      = 0.6,
    tc_tile_border_linetype  = "solid"
  ),
  tile_border_color    = "gray",
  tile_border_size     = 0.4,
  tile_border_linetype = "solid"
) +
  theme_minimal(base_size = 14) +
  labs(x = "True Genotype", y = "Predicted Genotype")

ggsave("/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_1_rev/Figures/Phase1rev_ConfusionMatrix.png", 
              width = 3.5, height = 2, dpi = 300)


#Apply model developed with Phase 1 data to Phase 2 data------
data2 <- read_csv("/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/Phase_2_rev/RETT_p2_rev_final_nextflow_dataset_withthetas_bird_reordered.csv") |> 
  rename("asymptote" = theta1, "slope" = theta2, "displacement" = theta3)

# Clean feature names in data2 to match training data
data2 <- data2 |> rename_with(make_clean_names)

# Replace 'sum' with 'avg' in features containing '_time_secs' suffix
#data2 <- data2 |> rename_with(~ gsub("sum_(.+)_time_secs", "avg_\\1_time_secs", .x), .cols = contains("_time_secs"))

# Check which features are missing in data2
data2_cols <- colnames(data2)
missing_features <- setdiff(features, data2_cols)
available_features <- intersect(features, data2_cols)

cat("Missing features in data2:", length(missing_features), "\n")
if(length(missing_features) > 0) {
  print(missing_features)
}

cat("\nAvailable features:", length(available_features), "out of", length(features), "\n")

#Predict Sum_Bird for Phase 2 data (using only available features)
data2 <- data2 |> dplyr::select(all_of(available_features), mouse_id, age_cat, gx, tx, sum_bird) #select only available features and necessary columns for evaluation

#Identifies variables with a few NAs in data2 and imputes them with the mean from the training data (data).
v <- variable.names(mod1)
train_means <- colMeans(data[, v], na.rm = TRUE)   # `data` = your cleaned Phase 1 training frame

for (col in v) {
  na_idx <- is.na(data2[[col]])
  if (any(na_idx)) data2[[col]][na_idx] <- train_means[[col]]
}

# now both paths work and agree
data2$sum_bird_pred <- predict(mod1, newdata = data.frame(data2[, v]), type = "response")

data2$sum_bird_pred <- predict(mod1, 
                               newdata = data.frame(data2[, available_features]), 
                               type = "response")

dfres <- data2 |> dplyr::select(mouse_id, age_cat, sum_bird, sum_bird_pred, gx, tx) |> mutate(gxtx = paste(gx, tx, sep = "_"))

eval_metrics <- cvms::evaluate(
  data = dfres,
  target_col = "sum_bird",
  prediction_cols = "sum_bird_pred",
  type = "gaussian"
)

ggplot(dfres, aes(x = sum_bird_pred, color = gxtx)) + 
  geom_density(lwd = 1.1) + 
  ggsci::scale_color_jama(name = "Genotype_Tx") + 
  labs(x = "Predicted Bird Score", y = "Density") + 
  theme_classic(base_size = 14) + 
  guides(color=guide_legend(title="Genotype_Tx")) + 
  expand_limits(y = 0)
ggsave("Phase_2/Figures/Phase2_BirdScore_density_byGenotypeTx.pdf", width = 13.4, height = 7.3)
ggsave("Phase_2/Figures/Phase2_BirdScore_density_byGenotypeTx.png", width = 6.23, height = 4)


dfres_phase1 <- dftmp_old |> rename(mouse_id = mID, sum_bird = Sum_Bird, test_week = AgeCat, gx = Gx, sum_bird_pred = score) |> 
  mutate(tx = 'Control', gxtx = paste0(gx, "_Control"))
dfres_phase1 <- dfres_phase1 |> mutate(Phase = 'Phase1')
dfres <- dfres |> mutate(Phase = 'Phase2')
dfres_all <- bind_rows(dfres_phase1, dfres)

# Get Phase 1 gxtx groups and assign JAMA colors
phase1_groups <- dfres_all |> filter(Phase == "Phase1") |> pull(gxtx) |> unique() |> sort()
jama_colors <- ggsci::pal_jama()(length(phase1_groups))
names(jama_colors) <- phase1_groups

# Get all gxtx groups from both phases
all_groups <- dfres_all |> pull(gxtx) |> unique() |> sort()
phase2_only_groups <- setdiff(all_groups, phase1_groups)

# Assign colors for Phase 2-only groups (using remaining JAMA colors or gray)
if(length(phase2_only_groups) > 0) {
  remaining_jama <- ggsci::pal_jama()(length(all_groups))
  phase2_colors <- remaining_jama[(length(phase1_groups) + 1):length(all_groups)]
  names(phase2_colors) <- phase2_only_groups
  color_scale <- c(jama_colors, phase2_colors)
} else {
  color_scale <- jama_colors
}

# Create plot with fixed Phase 1 colors
dfres_all |>
  ggplot(aes(x = sum_bird_pred, color = gxtx, linetype = Phase)) +
  geom_density(aes(alpha = Phase, size = Phase)) +
  scale_alpha_manual(values = c("Phase1" = 1, "Phase2" = 0.5)) +
  scale_size_manual(values = c("Phase1" = 1.2, "Phase2" = 0.6)) +
  scale_linetype_manual(values = c("Phase1" = "solid", "Phase2" = "dashed")) +
  scale_color_manual(values = color_scale, name = "Genotype_Tx") +
  labs(x = "Composite Score", y = "Density") +
  theme_classic(base_size = 14) +
  guides(color = guide_legend(title = "Genotype_Tx")) +
  expand_limits(y = 0)
ggsave("Phase12_BirdScore_density_byGenotypeTx.png", width = 6.23, height = 4)


#Composite score captures Phase 1 genotype differences
#Does it also capture Phase 2 genotype differences?

#Change treatment labels before figure
dfres_all$tx <- replace(dfres_all$tx, dfres_all$tx == "Control", "Untreated")
dfres_all$tx <- replace(dfres_all$tx, dfres_all$tx == "Test", "Treated")

p1_train<-dfres_all |> filter(Phase == "Phase1") |> filter(tx == "Untreated") |>
  ggplot(aes(x = sum_bird_pred, color = gx)) +
  geom_density(lwd = 0.8) +
  #ggsci::scale_color_jama(name = "Genotype") +
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  labs(x = "Composite Index", y = "Density") +
  #theme_classic(base_size = 14) +
  theme_bw()+
  #guides(color=guide_legend(title="Genotype")) +
  theme(title = element_text(size = 12), axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), 
          axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14), 
          legend.position = "none", panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank() ) +
  xlim(-2,6)+
  #expand_limits(y = 0) + 
  ggtitle("Phase 1 Untreated")

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/P1_training_density.png",
  plot = p1_train,
  width = 3,
  height = 2,
  dpi = 300
)  

p2_test <- dfres_all |> filter(Phase == "Phase2") |> filter(tx == "Untreated") |>
  ggplot(aes(x = sum_bird_pred, color = gx)) +
  geom_density(lwd = 0.8) +
  #ggsci::scale_color_jama(name = "Genotype") +
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  labs(x = "Composite Index", y = "Density") +
  #theme_classic(base_size = 14) +
  theme_bw()+
  #guides(color=guide_legend(title="Genotype")) +
  theme(title = element_text(size = 12), axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), 
          axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14), 
          legend.position = "none", panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank() ) +
  xlim(-2,6)+
  #expand_limits(y = 0) + 
  ggtitle("Phase 2 Untreated")

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/P2_testing_density.png",
  plot = p2_test,
  width = 3,
  height = 2,
  dpi = 300)

dfres_all |> filter(Phase == "Phase2") |> filter(tx == "Treated") |>
  ggplot(aes(x = sum_bird_pred, color = gx)) +
  geom_density(lwd = 1.1) +
  #ggsci::scale_color_jama(name = "Genotype") +
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  labs(x = "Composite Index", y = "Density") +
  theme_classic(base_size = 14) +
  guides(color=guide_legend(title="Genotype")) +
  #expand_limits(y = 0) + 
  xlim(-2,6)+
  ggtitle("Phase 2 Treated")

p2_all<- dfres_all |> filter(Phase == "Phase2") |> 
  ggplot(aes(x = sum_bird_pred, color = gx, linetype = tx)) +
  geom_density(lwd = 0.8) +
  #ggsci::scale_color_jama(name = "Genotype") +
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  scale_linetype_manual(values = c("longdash","solid" ))+
  labs(x = "Composite Index", y = "Density") +
  theme_bw() +
  guides(color = guide_legend(title = "Genotype", order = 1),
         linetype = guide_legend(title = "Treatment", order = 2))+
  theme(title = element_text(size = 12), axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), 
          axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14), 
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position = "none") +
  #expand_limits(y = 0) 
  xlim(-2,6)+
  ggtitle("Phase 2, Treated and Untreated")

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/Michelle Berger/Rett Project Docs/R_Analysis/P2_all_density.png",
  plot = p2_all,
  width = 4.5,
  height = 3,
  dpi = 300)

dfres_all |>
  ggplot(aes(x = sum_bird_pred, color = gx, linetype = tx)) +
  geom_density(aes(alpha = Phase, size = Phase)) +
  scale_alpha_manual(values = c("Phase1" = 1, "Phase2" = 0.5)) +
  scale_size_manual(values = c("Phase1" = 1.2, "Phase2" = 0.6)) +
  ggsci::scale_color_jama(name = "Genotype") +
  labs(x = "Composite Score", y = "Density") +
  theme_classic(base_size = 14) +
  guides(
    alpha = guide_legend(title = "Phase", order = 1),
    size = guide_legend(title = "Phase", order = 1),
    color = guide_legend(title = "Genotype", order = 2),
    linetype = guide_legend(title = "Treatment", order = 3)
  ) +
  expand_limits(y = 0) 



ggsave("Phase12_BirdScore_density_byGenotype_Tx.png", width = 6.23, height = 4)
ggsave("Phase12_BirdScore_density_byGenotype_Tx.pdf", width = 7.7, height = 5.5)

# Predict TxN for Phase 2 data (using only available features)
data2 <- data2 |> mutate(TxN = ifelse(gx == 'WT', 0, 1) |> as.factor())
data2$TxN_pred <- predict(mod2, newdata = data.frame(data2), type = "class")

sum(as.numeric(data2$TxN_pred) == as.numeric(data2$TxN))/nrow(data2) #Overall Accuracy

data2 <- data2 |> mutate(gx_pred = ifelse(TxN_pred == 0, 'WT', 'Hemi'))

dfres <- data2 |> dplyr::select(mouse_id, test_week, gx, gx_pred, TxN, TxN_pred, tx) |> mutate(gxtx = paste(gx, tx, sep = "_"))

# Calculate accuracy by treatment group
accuracy_by_tx <- dfres |> group_by(tx) |> summarise(n = n(), correct = sum(gx == gx_pred), accuracy = correct/n)

print(accuracy_by_tx)

# Compute classification metrics
eval_metrics <- cvms::evaluate(
  data = dfres,
  target_col = "gx",
  prediction_cols = "gx_pred",
  type = "binomial"
)

eval_metrics |> print(width = Inf)

# Plot confusion matrix
eval_metrics <- cvms::evaluate(
  data = dfres |> dplyr::filter(tx == "Control"), #make this Control or Test
  target_col = "gx",
  prediction_cols = "gx_pred",
  type = "binomial"
)

cvms::plot_confusion_matrix(eval_metrics, add_sums = TRUE, 
                            add_normalized = TRUE, add_row_percentages = FALSE,
                            add_col_percentages = FALSE, palette = "Oranges",
                            sums_settings = sum_tile_settings(
                                                    label = "Total", 
                                                    tile_border_color = "gray",
                                                    tile_border_size  = 0.4,
                                                    tile_border_linetype = "solid", 
                                                    tc_tile_border_color = "gray",
                                                    tc_tile_border_size  = 0.6,
                                                    tc_tile_border_linetype = "solid"),
                            tile_border_color = "gray",
                            tile_border_size = 0.4,
                            tile_border_linetype = "solid") + 
  theme_minimal(base_size = 14) + 
  labs(x = 'True Genotype', y = 'Predicted Genotype')

ggsave("Phase2_confusion_matrix_TxCtrl.png", width = 5, height = 5)


