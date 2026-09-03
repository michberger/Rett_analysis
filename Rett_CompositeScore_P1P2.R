#This code develops the Composite Score model for the Rett phenotype by using the manual Bird Score or the
#genotype category as dependent variables and all of the machine learning metrics as independent variables.
#Once the model has been developed with phase one (Rett vs WT) data, it is applied to the new group of mice in 
#Phase 2 to illustrate the effect of the treatment.

libs <- c('dplyr', 'ggplot2', 'readr', 'mixOmics', 'mboost', 
          'circlize', 'ComplexHeatmap', 'janitor', 'cvms')
sapply(libs, require, character.only = TRUE)

setwd("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis")

#Create model with Phase 1 data ----

#Import the raw data file.
data <- read_csv("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/RETT_p1_rev_final_nextflow_dataset_withthetas_bird_reordered.csv")

data <- data |> mutate(mID = as.factor(MouseID)) |>  #rename(MouseID = mID)
  rename(Asymptote = theta1, Slope = theta2, Displacement = theta3) |> 
  mutate(Gx = case_when(mID %in% 'RE51304' ~ 'WT', TRUE ~ Gx))
mIDs <- unique(data$MouseID)
Gxs <- unique(data$Gx)

print(colnames(data))

gait <- colnames(data)[14:89]
morphometrics <- colnames(data)[90:103]
jabs <- colnames(data)[c(115:175, 177:420)] #remove freezing_distance_cm_threshold_bin_sum_5 since it's missing in Phase 2 data
fboli <- colnames(data)[104:106]
bird <- colnames(data)[108:114]
weight <- colnames(data)[107]

features <- c(gait, morphometrics, jabs, weight) #for now, not including fboli vars.

#Remove features with NA or zero variance in the data
na_features <- which(apply(data, 2, function(x) sum(is.na(x))) > 0) |> names() |> setdiff(c('Weight', 'Sum_Bird'))
zero_var_features <- which(apply(data[, features], 2, function(x) sd(x)) < 1e-16) |> names()
remove_features <- c(na_features, zero_var_features)
features <- setdiff(features, remove_features)
data <- data |> dplyr::select(!all_of(remove_features))
data <- data |> rename_with(make_clean_names, .cols = all_of(features))
features <- make_clean_names(features)

#Modeling the Bird Score and the Genotype by boosting different base-learners, with mstop
#(the boosting stopping iteration, i.e. mboost's regularization/complexity parameter) tuned
#via Leave-One-Animal-Out (LOAO) cross-validation, instead of a fixed, untuned mstop = 5000.
#Each mouse is assessed at multiple timepoints, so pooling rows without grouping by animal
#is pseudoreplication: a plain k-fold CV could put a mouse's other timepoints in the training fold 
#while testing on it, inflating apparent performance.
#LOAO folds keep every row from one mouse together in either the training or held-out side.
#if Sum_Bird is ordered, use PropOdds() family, otherwise Gaussian(link='identity') or Laplace()
#for Sum_Bird, and Binomial() for Genotype.
#Remove brandom(mID) + from the formulas below when building a model to apply to Phase 2 data,
#since mID will be different.
require(mboost)
data <- data.frame(data)
data <- data |> mutate(GxN = ifelse(Gx == 'WT', 0, 1) |> as.factor())

#cvrisk needs the LOAO fold matrix to have exactly as many rows as the model actually
#used to fit -- mboost's default na.action drops rows with any NA among the formula's
#variables, so Sum_Bird/GxN/feature NAs (not otherwise removed by the column-level NA
#filtering above) would silently shrink the model below nrow(data). Drop those rows up
#front, once, so mod1 and mod2 are fit on (and cross-validated on) the identical row set.
model_vars <- c('Sum_Bird', 'GxN', features)
complete_idx <- complete.cases(data[, model_vars])
cat(sum(!complete_idx), "of", nrow(data), "rows dropped for missing Sum_Bird/GxN/feature values before modeling\n")
data <- data[complete_idx, ]
animal <- droplevels(data$mID)

form1 <- as.formula(paste("Sum_Bird ~", paste(features, collapse = " + ")))
form2 <- as.formula(paste("GxN ~", paste(features, collapse = " + ")))

#Each unit of max_mstop is a full boosting iteration (a scan over all 400+ candidate base-learners) 
#that has to be repeated for every one of the ~48 LOAO folds,
#so cvrisk's cost scales directly with this ceiling. 1000 is a starting point -- if the CV
#risk plot below doesn't show a minimum before the right edge, raise it and rerun.
max_mstop <- 1000

#LOAO fold matrix for cvrisk: one column per animal, weight 0 for that animal's rows
#(held out for testing that fold), weight 1 for every other row (training).
loao_folds <- sapply(levels(animal), function(a) as.numeric(animal != a))

#papply defaults to parallel::mclapply, which forks the R process -- not supported in
#Positron/RStudio (or on Windows). A PSOCK cluster parallelizes work across the ~48 LOAO
#animals across separate processes instead. Used by every parallel step below (cv_mod1
#tuning, mod2 BER tuning, and mod1's LOAO predictions).
#
#ensure_cluster() (re)creates `cl` only if it doesn't exist yet or has gone stale -- e.g.
#if you run these sections out of file order (rerunning an earlier block after a later
#block already called stopCluster(cl)), a bare `cl <- makePSOCKcluster(...)` line would
#get skipped/reused-when-dead and throw "invalid connection" on the next clusterExport.
#Call this immediately before any clusterExport/parLapply step instead of assuming `cl`
#is already live.
ensure_cluster <- function(n_cores) {
  alive <- exists('cl', envir = .GlobalEnv) && inherits(get('cl', envir = .GlobalEnv), 'cluster') &&
    !inherits(try(parallel::clusterCall(get('cl', envir = .GlobalEnv), function() TRUE), silent = TRUE), 'try-error')
  if (!alive) {
    cl <<- parallel::makePSOCKcluster(n_cores)
    parallel::clusterEvalQ(cl, library(mboost))
  }
  invisible(cl)
}

n_cores <- max(1, min(parallel::detectCores() - 1, ncol(loao_folds)))
ensure_cluster(n_cores)
cv_papply <- function(X, FUN, ...) parallel::parLapply(cl, X, FUN, ...)

#Fit once out to max_mstop; cvrisk walks the existing boosting path per fold rather than
#refitting per candidate mstop, so this single call tunes the stopping iteration via LOAO.
mod1_path <- mboost(form1, data = data, family = Laplace(), baselearner = 'bols',
                     control = boost_control(mstop = max_mstop, nu = 0.1))
cv_mod1 <- cvrisk(mod1_path, folds = loao_folds, grid = 1:max_mstop, papply = cv_papply)
mstop1 <- mstop(cv_mod1)
plot(cv_mod1); abline(v = mstop1, col = 'red', lty = 2) #check the minimum isn't at the grid edge

#mod2's LOAO negative-log-likelihood curve has no interior minimum even out to
#max_mstop = 4000 (still slowly declining, never turns back up) -- a symptom of
#(near-)separation, plausible with 400+ correlated features on ~48 animals: predicted
#probabilities can be pushed arbitrarily close to 0/1 for already-correct cases, so
#likelihood keeps improving with no real floor. Misclassification-type error is bounded
#and typically does show a genuine turn, so tune mstop2 on LOAO balanced error rate (BER)
#instead of likelihood.
max_mstop2 <- 2000
mod2_path <- mboost(form2, data = data, family = Binomial(), baselearner = 'bols',
                     control = boost_control(mstop = max_mstop2, nu = 0.1))

ber <- function(truth, pred) {
  mean(sapply(levels(truth), function(cls) {
    in_class <- truth == cls
    mean(pred[in_class] != truth[in_class])
  }))
}

#The one mboost fit per held-out animal is the expensive part -- run those in parallel
#across the cluster instead of one at a time. Each worker also predicts class AND
#response across the whole ber_grid by subsetting its own fitted path via `[` (cheap, no
#refitting), so the response-type predictions needed later for the final confusion matrix
#come out of this same pass and mod2 never needs to be refit a third time.
ber_grid <- seq(20, max_mstop2, by = 20)
ensure_cluster(n_cores)
parallel::clusterExport(cl, varlist = c('form2', 'data', 'animal', 'ber_grid', 'max_mstop2'), envir = environment())

fold_results2 <- parallel::parLapply(cl, levels(animal), function(a) {
  idx <- which(animal == a)
  fold_mod <- mboost(form2, data = data[-idx, ], family = Binomial(), baselearner = 'bols',
                      control = boost_control(mstop = max_mstop2, nu = 0.1))
  class_mat <- matrix(NA_character_, nrow = length(idx), ncol = length(ber_grid))
  resp_mat  <- matrix(NA_real_,      nrow = length(idx), ncol = length(ber_grid))
  for (j in seq_along(ber_grid)) {
    sub_mod <- fold_mod[ber_grid[j]]
    class_mat[, j] <- as.character(predict(sub_mod, newdata = data[idx, ], type = 'class'))
    resp_mat[, j]  <- as.numeric(predict(sub_mod, newdata = data[idx, ], type = 'response'))
  }
  list(idx = idx, class_mat = class_mat, resp_mat = resp_mat)
})

#BER must be computed once per mstop candidate over ALL animals' pooled held-out
#predictions (not per animal separately) -- a single animal's fold has a constant true
#class, so a per-animal BER would divide by zero for the class that never appears there.
preds_grid <- matrix(NA_character_, nrow = nrow(data), ncol = length(ber_grid), dimnames = list(NULL, ber_grid))
resp_grid  <- matrix(NA_real_,      nrow = nrow(data), ncol = length(ber_grid), dimnames = list(NULL, ber_grid))
for (res in fold_results2) {
  preds_grid[res$idx, ] <- res$class_mat
  resp_grid[res$idx, ]  <- res$resp_mat
}

ber_curve <- apply(preds_grid, 2, function(p) ber(data$GxN, factor(p, levels = levels(data$GxN))))
mstop2 <- as.integer(names(which.min(ber_curve)))
plot(ber_grid, ber_curve, type = 'l', xlab = 'Number of boosting iterations',
     ylab = 'LOAO bal. error rate (pooled across animals)', main = 'mod2: LOAO BER by mstop')
abline(v = mstop2, col = 'red', lty = 2) #this one should actually turn, unlike the likelihood curve
#-----------------------------------------------------------------

#Final Phase 1 models: fit on all Phase 1 data, at the LOAO-tuned mstop. ----
# These (not the per-animal refits) are the models used later to apply the composite score to Phase 2.
mod1 <- mod1_path[mstop1]
mod2 <- mod2_path[mstop2]

#mod2's LOAO predictions were already computed above for every grid point -- pull out the
#column at the chosen mstop2 rather than refitting again.
data$gxn_pred_loao <- resp_grid[, as.character(mstop2)]

#Leave-one-animal-out predictions for mod1: refit with each animal held out in turn, ----
# at the already-tuned mstop1, in parallel across the same cluster.
ensure_cluster(n_cores)
parallel::clusterExport(cl, varlist = c('form1', 'mstop1', 'data', 'animal'), envir = environment())
fold_results1 <- parallel::parLapply(cl, levels(animal), function(a) {
  idx <- which(animal == a)
  fold_mod <- mboost(form1, data = data[-idx, ], family = Laplace(), baselearner = 'bols',
                      control = boost_control(mstop = mstop1, nu = 0.1))
  list(idx = idx, pred = as.numeric(predict(fold_mod, newdata = data[idx, ], type = 'response')))
})
data$sum_bird_pred_loao <- rep(NA_real_, nrow(data))
for (res in fold_results1) data$sum_bird_pred_loao[res$idx] <- res$pred

try(parallel::stopCluster(cl), silent = TRUE) #tolerate an already-dead cluster if this section reruns

#LOAO performance for the Bird Score model (mod1): honest RMSE/correlation, since this
#model previously had no cross-validated performance metric reported at all.
cat("Phase 1 LOAO RMSE (Sum_Bird):", round(sqrt(mean((data$Sum_Bird - data$sum_bird_pred_loao)^2)), 3),
    " | LOAO correlation:", round(cor(data$Sum_Bird, data$sum_bird_pred_loao), 3), "\n")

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
  ggbreak::scale_y_break(c(-10, -60), scales = 1) + 
  ggbreak::scale_y_break(c(10, 60), scales = 1)

ggsave("Phase_1_rev/Figures/Phase1rev_CompositeScore_featureCoefficients_update.png", width = 7.5, height = 5, dpi = 300)

#Plots the composite score densities for each genotype
X <- data |> dplyr::select(all_of(features)) |> as.matrix()
dftmp_old <- data.frame(score = X %*% df_coef$Coefficient) |> bind_cols(data |> 
              dplyr::select(mID, Gx, AgeCat, Sum_Bird))
ggplot(dftmp_old, aes(x = score, color = Gx)) + #, color = Tx)) + 
  geom_density(lwd = 0.9) + 
  scale_color_manual(values = c("firebrick4", "navyblue"))+
  labs(x = "Composite Score", y = "Density")+ #, title = "Phase 1") + 
  theme_bw() + 
  theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14),
        legend.text = element_text(size = 10), legend.title = element_text(size = 12), 
         panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "none")+ #c(0.8, 0.75))+
  guides(color=guide_legend(title="Genotype")) + 
  expand_limits(y = 0)+
  xlim(-2,6)
  #ggtitle("Phase 1 Untreated - training data")

ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/P1rev_TrainingData_CS_density_byGx_nolegend.png", 
    width = 3, height = 2.5, dpi = 300)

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
          legend.position = "none", 
          axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14),
          axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
          legend.text = element_text(size = 10), legend.title = element_text(size = 12) )+
    labs(
      x = "Age Category (weeks)",
      y = "Mean +/- SD",
      color = "Genotype") 

ggsave("Phase_1_rev/Figures/Phase1_Composite_Bird_byweek_nolegend.png", width = 4.5, height = 2.5, dpi = 300)

#Phase 1 confusion matrix for mod2 (Leave-One-Animal-Out, not in-sample)----
# Build results dataframe from LOAO-held-out predictions (data$gxn_pred_loao), not
# predict(mod2) on its own training data -- the latter would just report training accuracy.
dfres_mod2 <- data.frame(
  gx       = data$GxN,                # actual, factor 0/1
  gx_pred  = data$gxn_pred_loao)       # LOAO out-of-fold predicted probability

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
  theme_minimal(base_size = 12) +
  labs(x = "True Genotype", y = "Predicted Genotype")

ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_1_rev/Figures/Phase1rev_ConfusionMatrix_LOAO.png",
              width = 4, height = 4, dpi = 300)

#------------------------------------------------------------------------------
#Apply model developed with Phase 1 data to Phase 2 data------
data2 <- read_csv("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase_2_rev/RETT_p2_rev_final_nextflow_dataset_withthetas_bird_reordered.csv") |> 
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
  geom_density(lwd = 1.0) + 
  ggsci::scale_color_jama(name = "Genotype_Tx") + 
  labs(x = "Predicted Bird Score", y = "Density") + 
  theme_classic(base_size = 14) + 
  guides(color=guide_legend(title="Genotype_Tx")) + 
  expand_limits(y = 0)
ggsave("Phase_2/Figures/Phase2_BirdScore_density_byGenotypeTx.pdf", width = 13.4, height = 7.3)
ggsave("Phase_2/Figures/Phase2_BirdScore_density_byGenotypeTx.png", width = 6.23, height = 4)


dfres_phase1 <- dftmp_old |> rename(mouse_id = mID, sum_bird = Sum_Bird, test_week = AgeCat, gx = Gx, sum_bird_pred = score) |> 
  mutate(tx = 'Untreated', gxtx = paste0(gx, "_Untreated"))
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
#dfres_all$tx <- replace(dfres_all$tx, dfres_all$tx == "Control", "Untreated")
#dfres_all$tx <- replace(dfres_all$tx, dfres_all$tx == "Test", "Treated")

p1_train<-dfres_all |> filter(Phase == "Phase1") |> filter(tx == "Untreated") |>
  ggplot(aes(x = sum_bird_pred, color = gx)) +
  geom_density(lwd = 0.8) +
  #ggsci::scale_color_jama(name = "Genotype") +
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  labs(x = "Composite Score", y = "Density") +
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
print(p1_train)

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/P1_training_density.png",
  plot = p1_train,
  width = 2.5,
  height = 2,
  dpi = 300
)  

p2_test <- dfres_all |> filter(Phase == "Phase2") |> filter(tx == "Untreated") |>
  ggplot(aes(x = sum_bird_pred, color = gx)) +
  geom_density(lwd = 0.8) +
  #ggsci::scale_color_jama(name = "Genotype") +
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  labs(x = "Composite Score", y = "Density") +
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
print(p2_test)

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/P2_testing_density.png",
  plot = p2_test,
  width = 2.5,
  height = 2,
  dpi = 300)

p2_treat <- dfres_all |> filter(Phase == "Phase2") |> filter(tx == "Treated") |>
  ggplot(aes(x = sum_bird_pred, color = gx)) +
  geom_density(lwd = 1.1) +
  #ggsci::scale_color_jama(name = "Genotype") +
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  labs(x = "Composite Score", y = "Density") +
  theme_classic(base_size = 14) +
  guides(color=guide_legend(title="Genotype")) +
  #expand_limits(y = 0) + 
  xlim(-2,6)+
  ggtitle("Phase 2 Treated")
print(p2_treat)

p2_all<- dfres_all |> filter(Phase == "Phase2") |> 
  ggplot(aes(x = sum_bird_pred, color = gx, linetype = tx)) +
  geom_density(lwd = 0.8) +
  #ggsci::scale_color_jama(name = "Genotype") +
  scale_color_manual(values = c("firebrick4", "navyblue" ))+
  scale_linetype_manual(values = c("dashed","solid" ))+
  labs(x = "Composite Score", y = "Density") +
  theme_bw() +
  guides(color = guide_legend(title = "Genotype", order = 1),
         linetype = guide_legend(title = "Treatment", order = 2))+
  theme(title = element_text(size = 12), axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), 
          axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14), 
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position = "right") +
  #expand_limits(y = 0) 
  xlim(-2,6)+
  ggtitle("Phase 2, Treated and Untreated")
print(p2_all)

ggsave(
  filename = "/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/P2_all_density.png",
  plot = p2_all,
  width = 5,
  height = 4,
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

# Predict GxN for Phase 2 data (using only available features)
data2 <- data2 |> mutate(TxN = ifelse(gx == 'WT', 0, 1) |> as.factor())
data2$TxN_pred <- predict(mod2, newdata = data.frame(data2), type = "class")

sum(as.numeric(data2$TxN_pred) == as.numeric(data2$TxN))/nrow(data2) #Overall Accuracy

data2 <- data2 |> mutate(gx_pred = ifelse(TxN_pred == 0, 'WT', 'Hemi'))

dfres <- data2 |> dplyr::select(mouse_id, age_cat, gx, gx_pred, TxN, TxN_pred, tx) |> mutate(gxtx = paste(gx, tx, sep = "_"))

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
  data = dfres |> dplyr::filter(tx == "Untreated"), #make this Untreated or Treated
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
  theme_minimal(base_size = 12) + 
  labs(x = 'True Genotype', y = 'Predicted Genotype', title = 'Untreated P2 mice')

ggsave("/Volumes/vkumar/kumarlab-new/MichelleBerger/Rett_Project_Docs/R_Analysis/Phase2_confusion_matrix_TxUntreat.png", width = 4, height = 4)


