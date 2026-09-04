#This file runs linear mixed model analysis to determine differences between genotypes after accounting for
#repeated measures effects of age. 
#Models with gait variables also incorporate speed bin and body length.

library(ggplot2)
library(tidyverse)
library(nlme)
library(lme4)
library(lubridate)
library(lmerTest)
library(ggsci)
#Set the working directory to repo location before running "here"
setwd("/Users/bergem/Desktop/git_repositories/Rett_analysis")
library(here)

#1. Import the complete, compiled Rett Phase 1 dataset.----

Rett_Phase_1 <- read.csv(here("RETT_p1_rev_final_nextflow_dataset_withthetas_bird_reordered.csv"))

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


#2. Linear mixed effects model with interaction and repeated-measures design. -----
analysis <-lmer(Body_Length ~ Gx * AgeCat + (1|MouseID), data = Rett_Phase_1)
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


#3. Gait models with body length and speed bin ----

#Make a long version of the gait data with a speed bin variable.
gait_10 <- Rett_Phase_1 %>% dplyr::select(MouseID, TestDate, Gx, Cohort, TestAge_wks, AgeCat, 
                                    Distance_Traveled:Speed_Variance, ends_with(".10")) |> 
                            mutate(Speed_Bin = 10)
colnames(gait_10) <- sub(".10.*", "", colnames(gait_10))
            
gait_15 <- Rett_Phase_1 %>% dplyr::select(MouseID, TestDate, Gx, Cohort, TestAge_wks, AgeCat, 
                                    Distance_Traveled:Speed_Variance, ends_with(".15")) |> 
                            mutate(Speed_Bin = 15)
colnames(gait_15) <- sub(".15.*", "", colnames(gait_15))

gait_20 <- Rett_Phase_1 %>% dplyr::select(MouseID, TestDate, Gx, Cohort, TestAge_wks, AgeCat, 
                                    Distance_Traveled:Speed_Variance, ends_with(".20"))|> 
                            mutate(Speed_Bin = 20)
colnames(gait_20) <- sub(".20.*", "", colnames(gait_20))

gait_25 <- Rett_Phase_1 %>% dplyr::select(MouseID, TestDate, Gx, Cohort, TestAge_wks, AgeCat, 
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


#4. Genotype difference at each age: simple effects from the interaction model. -----
# The models in section 2 and 3 report one omnibus F test for Gx and one for the
# Gx:AgeCat interaction. Neither answers "at which ages do the genotypes differ?".
# This section answers that question with estimated marginal means.
#
# Two packages give the same answer here. emmeans is the primary tool, because it
# supplies Satterthwaite or Kenward-Roger denominator degrees of freedom for lmer
# models. marginaleffects (section 4d) returns identical estimates and standard
# errors, but its df argument fails on lmerMod in version 0.30.0, so it falls back
# to z tests. With roughly 48 observations per week, the t reference distribution
# is the safer choice.

library(emmeans)
library(marginaleffects)

# Read the p-value from anova(), not from summary(). The summary() table gives
# treatment-contrast coefficients against week 3, which are not per-week tests.
emm_options(lmerTest.limit = 5000, pbkrtest.limit = 5000)

#4a. Helper: genotype contrast within each age category. ----
# model      an lmer fit whose fixed effects include Gx * AgeCat
# phenotype  label carried into the output table
# df_method  "kenward-roger" (default, better for small samples) or "satterthwaite"
gx_by_age <- function(model, phenotype, df_method = "kenward-roger") {

  emm <- emmeans(model, ~ Gx | AgeCat, lmer.df = df_method)

  # revpairwise gives Hemi - WT, so a negative estimate means Hemi is lower.
  # adjust = "none" keeps the raw p-values. Section 4c applies FDR explicitly,
  # so the correction layer stays visible instead of hidden in this call.
  out <- contrast(emm, method = "revpairwise", adjust = "none") |>
         summary(infer = c(TRUE, TRUE)) |>
         as.data.frame()

  # Omnibus tests from the same fit, one value per feature. These describe the
  # whole row of the heatmap rather than a single age.
  #   p_age     does the feature change with age, pooling genotypes
  #   eta2_age  how much of the variance age accounts for. Partial eta squared,
  #             computed from the F statistic and its two df. Worth having,
  #             because p_age is smaller than 1e-10 for nearly every feature in
  #             growing mice, so it separates them poorly.
  #   p_int     does the genotype gap change with age
  av <- anova(model)
  p_of <- function(rows) {
    if (length(rows) == 1) av[rows, "Pr(>F)"] else NA_real_
  }
  age_row <- grep("^AgeCat$", rownames(av))
  int_row <- grep("^Gx:AgeCat$|^AgeCat:Gx$", rownames(av))
  p_age <- p_of(age_row)
  p_int <- p_of(int_row)
  eta2_age <- if (length(age_row) == 1) {
    with(av[age_row, ], (`F value` * NumDF) / (`F value` * NumDF + DenDF))
  } else NA_real_

  out |>
    mutate(Phenotype = phenotype,
           df_method = df_method,
           p_age = p_age,
           eta2_age = eta2_age,
           p_interaction = p_int,
           # BH across the 8 age categories within this phenotype
           p_fdr_age = p.adjust(p.value, method = "fdr")) |>
    rename(p_raw = p.value) |>
    relocate(Phenotype, AgeCat)
}

#4b. Helper: does the genotype gap widen with age? ----
# Rett phenotypes are progressive, so the change in the gap matters as much as the
# gap itself. This compares the Hemi - WT difference at each age against the
# difference at the earliest age (week 3), a difference of differences.
gap_vs_baseline <- function(model, phenotype, df_method = "kenward-roger") {
  emmeans(model, ~ Gx * AgeCat, lmer.df = df_method) |>
    contrast(interaction = c(Gx = "revpairwise", AgeCat = "trt.vs.ctrl"),
             adjust = "none") |>
    summary(infer = c(TRUE, TRUE)) |>
    as.data.frame() |>
    mutate(Phenotype = phenotype,
           p_fdr = p.adjust(p.value, method = "fdr")) |>
    relocate(Phenotype)
}

#4c. Run over the gait phenotypes. ----
# Speed_Bin enters linearly and does not interact with Gx, so emmeans holds it at
# its mean (17.5) and the genotype contrast is unchanged by that choice.
# Body_Length is kept as a covariate to match Sheppard et al. Note that body
# length itself differs by genotype (section 2), so these contrasts are genotype
# differences in gait at a common body length, not total genotype differences.

# Speed and Distance_Traveled are deliberately absent. Both are session-level
# measures, identical across the four speed bins, so fitting them on gait_long
# repeats every session four times. That shrinks their standard errors and
# inflates their degrees of freedom. Section 5 fits them on the wide data.
gait_phenotypes <- c("Angular_Velocity", "Limb_Duty", "Step_Length",
                     "Step_Width", "Stride_Length", "Temporal_Symmetry",
                     "Amplitude_Tail_Base", "Amplitude_Tail_Tip",
                     "Amplitude_Nose")

gait_phenotypes <- intersect(gait_phenotypes, colnames(gait_long)) #gait_long created in section 3.

fit_gait <- function(pheno, data = gait_long) {
  f <- reformulate(c("Gx * AgeCat", "Body_Length", "Speed_Bin", "(1|MouseID)"),
                   response = pheno)
  lmer(f, data = data, na.action = na.exclude)
}

gait_fits <- setNames(lapply(gait_phenotypes, fit_gait), gait_phenotypes)

# Per-age genotype contrasts for every phenotype, followed by a second FDR layer
# across every phenotype and age together.
# Kept as ONE pipeline on purpose. Splitting it into two statements that both
# assign to S_by_age is not idempotent: re-running only the imap_dfr line in an
# interactive session drops q_global, and the plot in section 4e then fails.
S_by_age <- imap_dfr(gait_fits, ~ gx_by_age(.x, .y)) |>
  mutate(q_global = p.adjust(p_raw, method = "fdr"),
         LOD = -log10(q_global)) |>
  as_tibble()

# Progression: gap at each age against the gap at week 3
S_gap <- imap_dfr(gait_fits, ~ gap_vs_baseline(.x, .y)) |> as_tibble()

print(S_by_age, n = 40)
print(S_gap, n = 40)

#4d. Cross-check with marginaleffects. ----
# avg_comparisons averages the Hemi - WT contrast over the observed covariate
# distribution, while emmeans evaluates it at covariate means. The two agree here
# because no covariate interacts with Gx. The p-values differ slightly, because
# marginaleffects uses z and emmeans uses t.
options(marginaleffects_safe = FALSE)  # only fixed-effect uncertainty is used

S_by_age_me <- imap_dfr(gait_fits, function(m, pheno) {
  avg_comparisons(m, variables = "Gx", by = "AgeCat") |>
    as.data.frame() |>
    transmute(Phenotype = pheno, AgeCat, estimate, std.error, p_raw = p.value)
})

# Agreement check. Use relative differences, because the phenotypes are on very
# different scales. Distance_Traveled has standard errors near 1000, so an
# absolute gap of 0.3 there is agreement, not disagreement. The residual
# difference is numerical: marginaleffects differentiates the prediction
# function numerically, while emmeans builds the contrast matrix analytically.
compare_pkgs <- S_by_age |>
  dplyr::select(Phenotype, AgeCat, est_emm = estimate, se_emm = SE) |>
  left_join(S_by_age_me |> dplyr::select(Phenotype, AgeCat,
                                  est_me = estimate, se_me = std.error),
            by = c("Phenotype", "AgeCat")) |>
  mutate(rel_est = abs(est_emm - est_me) / pmax(abs(est_emm), 1e-8),
         rel_se  = abs(se_emm  - se_me)  / se_emm)
cat("Max relative estimate difference:", max(compare_pkgs$rel_est), "\n")
cat("Max relative SE difference:      ", max(compare_pkgs$rel_se), "\n")
# Verified on the 2025 Phase 1 data: estimates agree to 9e-15, standard errors
# to 0.22%. A failure here means the two packages target different quantities,
# most likely because a covariate was given an interaction with Gx.
stopifnot(max(compare_pkgs$rel_est) < 1e-6,
          max(compare_pkgs$rel_se)  < 1e-2)

#4e. Plot the genotype gap against age. ----
plot_gap <- function(dat, sig_col = "q_global", alpha = 0.05) {

  if (!sig_col %in% colnames(dat)) {
    stop("Column '", sig_col, "' is missing from the input. Re-run the whole ",
         "S_by_age pipeline in section 4c, not just the imap_dfr line.",
         call. = FALSE)
  }

  dat |>
    mutate(AgeCat = as.numeric(as.character(AgeCat)),
           Significant = .data[[sig_col]] < alpha) |>
    ggplot(aes(x = AgeCat, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15) +
    geom_point(aes(fill = Significant), shape = 21, size = 2.6) +
    scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "firebrick4")) +
    scale_x_continuous(breaks = 3:10) +
    facet_wrap(~ Phenotype, scales = "free_y") +
    labs(x = "Age (weeks)", y = "Hemi - WT difference (95% CI)",
         fill = paste0(sig_col, " < ", alpha)) +
    theme_bw() + my_theme
}

p_gap <- plot_gap(S_by_age)
print(p_gap)

# Save the tables and the figure. Results/ is not in the repository, so
# create it on first use rather than failing on a missing directory.
dir.create(here("Results"), showWarnings = FALSE)
write_csv(S_by_age, here("Results", "Gait_Gx_by_age_contrasts.csv"))
write_csv(S_gap,    here("Results", "Gait_Gx_gap_vs_week3.csv"))
ggsave(here("Results", "Gait_Gx_by_age.pdf"), p_gap, width = 12, height = 8)

#5. Feature-by-age heatmap of the genotype effect. -----
# One row per feature, one column per age category, cell = the FDR-adjusted
# p-value for the Hemi - WT contrast at that age (p_fdr_age from section 4a).
# Rows carry no names. Feature type is shown by colour and by row blocks, and
# anno_mark() labels only the strongest few features per type.

library(ComplexHeatmap)
library(circlize)

#5-config. Which features carry a text label. ----
# Edit this list to hand-pick the labelled rows. Entries must match the data
# column names exactly. Two forms, and they can be mixed in one vector:
#
#   unnamed   "Speed"                          label from pretty_feature()
#   named     "Speed" = "Open-field speed"     label is whatever you write
#
# Set FEATURES_TO_LABEL <- NULL to let the figure pick the strongest n_label
# features per type instead, which is what it did before.
#
# An entry that cannot be labelled raises a warning naming it and the reason,
# so a typo or a feature removed by the screen in 5b does not pass unnoticed.
FEATURES_TO_LABEL <- c(
  # Gait
  "Step_Width" = "Step Width",
  "Stride_Length" = "Stride Length",
  "Amplitude_Tail_Tip"  = "Tail Tip Amplitude",
  "Amplitude_Nose" = "Nose Amplitude",
  "Limb_Duty" = "Limb Duty",
  # Open field
  "Speed" = "Speed",
  "Distance_Traveled" = "Total Distance",
  "In_Periphery_time_secs_bin_sum_55" = "Time in Periphery",
  "In_Corner_time_secs_bin_sum_55" = "Time in Corners",
  # Morphometry
  
  # JABS
  "Freezing_time_secs_bin_sum_55" = "Behavioral Absence Time",
  "Escape_bout_behavior_bin_sum_55" = "Escape Bouts",
  "grooming_time_secs_bin_sum_55" = "Grooming Time",
  "Rearing_supported_bout_behavior_bin_sum_55" = "Supported Rearing Time",
  "Rearing_unsupported_bout_behavior_bin_sum_55" = "Unsupported Rearing Time"


)

#5a. Feature registry. ----
# Two model families, and the split between them matters.
#
#   "binned"  a genuinely speed-binned gait measure. It lives in gait_long, one
#             row per mouse x session x speed bin, and takes Body_Length and
#             Speed_Bin as covariates.
#   "session" one value per mouse x session. It lives in the wide Rett_Phase_1.
#
# Do not fit a session-level measure on gait_long. Speed, Distance_Traveled and
# Speed_Variance are constant across the four speed bins, so stacking them
# repeats every session four times. That shrinks the standard errors and
# inflates the degrees of freedom. Section 4c is restricted to binned measures
# for the same reason.

cn <- colnames(Rett_Phase_1)

# The 18 gait stems that really are speed-binned, read off the column names
# rather than typed by hand, so a new data file cannot silently change the set.
gait_stems <- unique(sub("[.](10|15|20|25)$", "",
                         cn[grepl("[.](10|15|20|25)$", cn)]))

bird_items <- c("Hindlimb_Clasp", "Condition", "Tremor",
                "Breathing", "Mobility", "Gait", "Sum_Bird") #Add Sum_Bird?

morphometry <- c(grep("^(aABC|dAC|dB)_", cn, value = TRUE),
                 "mean_rearpaw", "median_rearpaw")

# JABS: 17 behaviours x 6 metrics x 3 time windows = 306 columns. Two filters
# keep the panel readable. They are declared before the type vectors below,
# because the open-field group draws on them too.
#   Window: one of the three, otherwise every behaviour appears three times.
#   Metric: the six metrics are strongly redundant. Total time and bout count
#           carry most of the signal. Widen JABS_METRICS to see the rest, at the
#           cost of a JABS block that dwarfs every other feature type.
JABS_WINDOW  <- 55   # minutes; the full open-field session. Also 5 or 20.
JABS_METRICS <- c("time_secs", "bout_behavior")
# All six:  c("time_secs", "bout_behavior", "avg_bout_length",
#             "distance_cm_threshold", "latency_first_prediction",
#             "latency_last_prediction")

# Select JABS columns for named behaviours, honouring the window and metric
# filters. Use this instead of a bare grep on the behaviour name. A bare
# grep("^In_Periphery", cn) returns all 18 columns for that behaviour, across
# every window and metric, which both bloats the panel and collides with the
# main JABS set below.
jabs_cols <- function(behaviours = NULL) {
  pat <- paste0("^(", paste(behaviours %||% ".*", collapse = "|"), ")",
                "_(", paste(JABS_METRICS, collapse = "|"), ")",
                "_bin_(sum|avg|first|last)_", JABS_WINDOW, "$")
  grep(pat, cn, value = TRUE)
}

# Behaviours to read as open-field measures rather than JABS behaviours. They
# are removed from the JABS group, so each feature is claimed exactly once.
OPEN_FIELD_BEHAVIOURS <- c("In_Periphery", "In_Corner")

open_field <- c("Distance_Traveled", "Speed", "Speed_Variance",
                jabs_cols(OPEN_FIELD_BEHAVIOURS))

jabs <- setdiff(jabs_cols(), jabs_cols(OPEN_FIELD_BEHAVIOURS))

feature_registry <- bind_rows(
  tibble(feature = gait_stems,  type = "Gait", family = "binned"),
  tibble(feature = open_field,  type = "Open field",      family = "session"),
  tibble(feature = morphometry, type = "Morphometry",     family = "session"),
  tibble(feature = jabs,        type = "JABS behaviour",  family = "session")
) |>
  mutate(type = factor(type, levels = c("Gait", "Open field",
                                        "Morphometry",
                                        "JABS behaviour")))

# Every feature must be claimed by exactly one type. If two type vectors select
# the same column, that feature is fitted twice, pivot_wider then reports
# "values are not uniquely identified", and the heatmap fails with
# "Length of row_split should be same as nrow of matrix". Keep the first claim
# and say which features moved, rather than failing 200 lines later.
dupes <- feature_registry$feature[duplicated(feature_registry$feature)]
if (length(dupes)) {
  cat("Claimed by more than one type, keeping the first:\n")
  print(feature_registry |> filter(feature %in% dupes) |> arrange(feature))
  feature_registry <- feature_registry |> distinct(feature, .keep_all = TRUE)
}
stopifnot(!any(duplicated(feature_registry$feature)))

#5b. Screen out features that cannot support the model. ----
# A feature needs data in every Gx x AgeCat cell, or emmeans returns NA for the
# empty weeks and the heatmap row breaks up. Some JABS latencies are missing in
# more than two thirds of sessions, because the behaviour never occurred.
MIN_PER_CELL <- 3

screen_feature <- function(feature, family) {
  dat <- if (family == "binned") gait_long else Rett_Phase_1
  v <- dat[[feature]]
  if (is.null(v))       return("absent from the data")
  if (!is.numeric(v))   return("not numeric")
  ok <- !is.na(v)
  if (length(unique(v[ok])) < 3) return("fewer than 3 distinct values")
  cells <- table(dat$Gx[ok], dat$AgeCat[ok])
  if (any(cells < MIN_PER_CELL))
    return(sprintf("a Gx x AgeCat cell has n < %d", MIN_PER_CELL))
  NA_character_
}

feature_registry <- feature_registry |>
  mutate(drop_reason = map2_chr(feature, family, screen_feature))

dropped <- feature_registry |> filter(!is.na(drop_reason))
cat("Features kept:   ", sum(is.na(feature_registry$drop_reason)), "\n")
cat("Features dropped:", nrow(dropped), "\n")
if (nrow(dropped)) print(count(dropped, type, drop_reason), n = 30)

feature_use <- feature_registry |> filter(is.na(drop_reason))

#5c. Fit every feature and collect the per-age contrasts. ----
# gx_by_age() from section 4a does the work, so the heatmap and the tables in
# section 4 come from exactly the same estimator.

fit_feature <- function(feature, family) {
  if (family == "binned") {
    lmer(reformulate(c("Gx * AgeCat", "Body_Length", "Speed_Bin", "(1|MouseID)"),
                     response = feature),
         data = gait_long, na.action = na.exclude)
  } else {
    lmer(reformulate(c("Gx * AgeCat", "(1|MouseID)"), response = feature),
         data = Rett_Phase_1, na.action = na.exclude)
  }
}

# A singular fit means the by-animal variance collapsed to zero. The contrast is
# still computed, so keep the result and flag it rather than dropping the row.
# lme4 reports "boundary (singular) fit" as a MESSAGE, not a warning, so a
# handler for warnings alone misses it and the note leaks to the console.
one_feature <- function(feature, family, type) {
  notes <- character(0)
  collect <- function(c) {
    notes <<- c(notes, conditionMessage(c))
    invokeRestart(if (inherits(c, "warning")) "muffleWarning" else "muffleMessage")
  }
  res <- withCallingHandlers(
    tryCatch({
      m <- fit_feature(feature, family)
      gx_by_age(m, feature) |> mutate(type = type, family = family)
    }, error = function(e) NULL),
    warning = collect, message = collect)
  if (is.null(res)) return(NULL)
  res |> mutate(singular = any(grepl("singular|failed to converge", notes)))
}

cat("Fitting", nrow(feature_use), "features. This takes a minute.\n")
S_features <- pmap_dfr(list(feature_use$feature, feature_use$family,
                            as.character(feature_use$type)),
                       one_feature) |> as_tibble()

failed <- setdiff(feature_use$feature, unique(S_features$Phenotype))
if (length(failed)) cat("Model failed for:", paste(failed, collapse = ", "), "\n")
cat("Singular fits:",
    n_distinct(S_features$Phenotype[S_features$singular]), "features\n")

#5d. Build the matrix. ----
# The cell value is -log10(p_fdr_age). That is a monotone transform of
# p_fdr_age, so the ranking is unchanged, but the colour scale becomes readable:
# on the raw p scale almost every informative cell sits within 0.05 of zero.
#
#   value = "lod"         -log10(p_fdr_age). Shows where an effect exists.
#   value = "signed_lod"  the same, signed by the direction of Hemi - WT.
#                         Shows where an effect exists AND which way it goes.
# "lod" answers the question as asked. "signed_lod" is usually the more useful
# figure, because significance without direction cannot be read biologically.

pretty_feature <- function(x) {
  y <- sub("_bin_(sum|avg|first|last)_(5|20|55)$", "", x)
  y <- sub("_latency_first_prediction$", " latency, first", y)
  y <- sub("_latency_last_prediction$",  " latency, last",  y)
  y <- sub("_avg_bout_length$",          " bout length",    y)
  y <- sub("_bout_behavior$",            " bout count",     y)
  y <- sub("_distance_cm_threshold$",    " distance",       y)
  y <- sub("_time_secs$",                " time",           y)
  gsub("_", " ", y)
}

# Turn a FEATURES_TO_LABEL spec into a feature/label table. Handles an unnamed
# vector, a fully named one, and a mixture: an entry with no name takes its
# label from pretty_feature().
resolve_labels <- function(spec) {
  if (is.null(spec) || !length(spec)) return(NULL)
  nm <- names(spec)
  if (is.null(nm)) nm <- rep("", length(spec))
  feature <- ifelse(nm == "", unname(spec), nm)
  label   <- ifelse(nm == "", pretty_feature(unname(spec)), unname(spec))
  tibble(feature = feature, label = label) |> distinct(feature, .keep_all = TRUE)
}

build_matrix <- function(dat, value = c("lod", "signed_lod")) {
  value <- match.arg(value)
  dat <- dat |>
    mutate(cell = if (value == "signed_lod") {
             -log10(p_fdr_age) * sign(estimate)
           } else {
             -log10(p_fdr_age)
           })
  # Fail here, with the offending names, rather than letting pivot_wider make
  # list-columns and the heatmap fail later on a row-count mismatch.
  dup <- dat |> count(Phenotype, AgeCat) |> filter(n > 1)
  if (nrow(dup)) {
    stop("These features appear more than once per age: ",
         paste(unique(dup$Phenotype), collapse = ", "),
         ". Check that no two feature types select the same column.",
         call. = FALSE)
  }

  wide <- dat |>
    dplyr::select(Phenotype, AgeCat, cell) |>
    pivot_wider(names_from = AgeCat, values_from = cell) |>
    arrange(match(Phenotype, feature_use$feature))
  m <- as.matrix(wide[, -1])
  rownames(m) <- wide$Phenotype
  # Order the age columns numerically. Sorting them as text puts 10 before 3.
  m[, order(as.numeric(colnames(m))), drop = FALSE]
}

#5e. The heatmap. ----
# Choices that keep it quiet:
#  1. Columns are never clustered. Age is ordered, so reordering it destroys the
#     one axis the reader needs to follow.
#  2. Rows carry no names. 100+ labels is the main source of clutter.
#  3. Non-significant cells are near-white, so the eye sees only the signal.
#  4. Cell borders are drawn only when the matrix is small enough to take them.
#  5. anno_mark() labels a few rows per type, chosen by smallest p_fdr_age.

# Keyed off the factor levels, not off hard-coded type names. Renaming a type
# or dropping one then cannot break the annotation with
# "cannot map colors to some of the levels".
type_palette <- c("#1F4E79", "#2E7D5B", "#B8860B", "#7B3294", "#C0504D",
                  "#4F6228", "#984EA3", "#666666")
type_colours <- setNames(
  type_palette[seq_along(levels(feature_registry$type))],
  levels(feature_registry$type))
stopifnot(!any(is.na(type_colours)))

# cap  the colour scale saturates here, in -log10 units. Without it a single
#      extreme feature sets the scale and everything else reads as pale. The
#      Bird score reaches p = 4e-40, so an uncapped scale wastes 34 of its 40
#      units on one row. Cells beyond the cap keep their value in the table and
#      simply take the end colour.
feature_heatmap <- function(dat,
                            value    = c("lod", "signed_lod"),
                            cap      = 10,     # -log10 p, i.e. p = 1e-10
                            n_label  = 2,      # rows labelled per feature type
                            alpha    = 0.05,
                            features_to_label = FEATURES_TO_LABEL,
                            show_row_titles = FALSE,
                            show_all_names = FALSE,   # TRUE: every row gets its own name instead of anno_mark on a few
                            age_column = c("main", "eta2", "interaction", "none"),
                            age_cap = NULL,
                            cell_width = NULL,
                            legend_side = "right",
                            newpage = TRUE) {
  # cell_width   mm per age column, or NULL to fit the page.
  # legend_side  "right" places the legends beside the age column. They need
  #              roughly 2.5 inches of width of their own, so the page must be
  #              wide enough or the heatmap body is squeezed into a strip. Use
  #              "bottom" to keep a narrow page.
  # age_column  A single extra column on the right, on its own colour scale and
  #             with its own legend. It is not a Hemi - WT contrast, so putting
  #             it on the cells' diverging scale would misread as one.
  #               "main"         -log10 p for the AgeCat term
  #               "eta2"         partial eta squared for AgeCat (effect size)
  #               "interaction"  -log10 p for Gx:AgeCat
  #               "none"         omit the column
  # age_cap     Saturation point for that column. NULL takes the observed
  #             maximum, which matters because p_age reaches 1e-33 here while
  #             the contrast cells cap at 1e-10. Sharing one cap would paint
  #             the whole age column solid.
  # newpage  FALSE draws onto the page that is already open. Needed when writing
  #          to a pdf() device, which opens with a page started: the default
  #          grid.newpage() inside draw() would then leave page 1 blank.
  # show_row_titles  Off by default. The colour strip and the "Feature type"
  #                  legend already name every block, so the titles repeated
  #                  the same information a third time and used left margin
  #                  that the feature labels need. Set TRUE to bring them back.

  value      <- match.arg(value)
  age_column <- match.arg(age_column)
  m <- build_matrix(dat, value)

  # Index straight off the matrix row names, so row_type is the same length as
  # the matrix by construction. Building it from a separate distinct() and
  # trusting the two to line up is what produced the row_split length error.
  row_type <- factor(dat$type[match(rownames(m), dat$Phenotype)],
                     levels = levels(feature_registry$type))
  stopifnot(length(row_type) == nrow(m), !any(is.na(row_type)))

  sig_line <- -log10(alpha)

  # Everything below the significance line gets ONE flat colour. A gradient
  # there draws the eye to differences among non-significant cells, which is
  # exactly the noise this figure should suppress.
  flat <- "grey96"

  if (value == "signed_lod") {
    col_fun <- colorRamp2(
      c(-cap, -sig_line - 1e-6, -sig_line, 0, sig_line, sig_line + 1e-6, cap),
      c("#08519C", "#C6DBEF", flat, flat, flat, "#FCBBA1", "#A50F15"))
    legend_title <- "Hemi - WT\nFDR p and direction"
    at     <- c(-cap, -sig_line, 0, sig_line, cap)
    labels <- c("lower, 1e-10", "lower, 0.05", "n.s.",
                "higher, 0.05", "higher, 1e-10")
  } else {
    col_fun <- colorRamp2(c(0, sig_line, sig_line + 1e-6, cap),
                          c(flat, flat, "#FCBBA1", "#67000D"))
    legend_title <- "FDR p per feature,\nacross ages"
    at     <- c(0, sig_line, 4, 7, cap)
    labels <- c("n.s.", "0.05", "1e-04", "1e-07", "<1e-10")
  }

  # Which rows get a text label, and what each label says. Skipped entirely
  # in show_all_names mode: every row already gets its own name via
  # show_row_names on the Heatmap() itself, so anno_mark() would be redundant.
  if (show_all_names) {
    left_anno <- rowAnnotation(
      Type = row_type,
      col  = list(Type = type_colours),
      show_annotation_name = FALSE,
      simple_anno_size = unit(3, "mm"),
      annotation_legend_param = list(Type = list(title = "Feature type")))
  } else {
    lab <- resolve_labels(features_to_label)

    if (is.null(lab)) {
      # Automatic mode: the strongest n_label features in each type.
      auto <- dat |>
        group_by(type, Phenotype) |>
        summarise(best = min(p_fdr_age), .groups = "drop_last") |>
        slice_min(best, n = n_label, with_ties = FALSE) |>
        ungroup() |> pull(Phenotype)
      lab <- tibble(feature = auto, label = pretty_feature(auto))
    } else {
      # A hand-picked name that never reaches the figure is almost always a typo,
      # or a feature the screen in 5b removed. Report it with the reason. Dropping
      # it in silence would leave the figure quietly missing a label you asked for.
      absent <- setdiff(lab$feature, rownames(m))
      if (length(absent)) {
        # Four different reasons, and they call for different fixes. Reporting a
        # feature you deselected in 5a as "no such column" would send you looking
        # for a typo that is not there.
        reason_for <- function(f) {
          hit <- feature_registry[feature_registry$feature == f, ]
          if (nrow(hit)) {
            if (!is.na(hit$drop_reason[1])) return(hit$drop_reason[1])
            return("fitted, but absent from this panel")
          }
          if (f %in% colnames(Rett_Phase_1) || f %in% colnames(gait_long))
            return("a data column, but no feature type in 5a selects it")
          "no such column in the data, check the spelling"
        }
        warning("FEATURES_TO_LABEL: ", length(absent),
                " entry(s) could not be labelled:\n",
                paste0("  ", absent, " -> ", vapply(absent, reason_for, ""),
                       collapse = "\n"), call. = FALSE)
      }
      lab <- lab |> filter(feature %in% rownames(m))
    }

    # anno_mark() wants its rows in matrix order.
    idx <- match(lab$feature, rownames(m))
    ord <- order(idx)
    idx <- idx[ord]
    lab <- lab[ord, ]

    # Both row annotations sit on the left. rowAnnotation() lays its annotations
    # out in argument order, running away from the heatmap, so "mark" first puts
    # the text labels on the outside and keeps the type strip against the cells.
    # anno_mark() needs side = "left" as well, or its link lines point the wrong
    # way and the text collides with the heatmap body.
    anno_args <- list(
      Type = row_type,
      col  = list(Type = type_colours),
      show_annotation_name = FALSE,
      simple_anno_size = unit(3, "mm"),
      annotation_legend_param = list(Type = list(title = "Feature type")))

    if (length(idx)) {
      # which = "row" is required here. rowAnnotation() normally infers it, but
      # the annotation is built before rowAnnotation() sees it, so it cannot.
      anno_args <- c(list(mark = anno_mark(at = idx,
                                           labels = lab$label,
                                           which = "row",
                                           side = "left",
                                           labels_gp = gpar(fontsize = 8),
                                           link_width = unit(6, "mm"))),
                     anno_args)
    }
    left_anno <- do.call(rowAnnotation, anno_args)
  }

  ht <- Heatmap(
    m,
    name            = legend_title,
    col             = col_fun,
    na_col          = "grey85",

    cluster_columns = FALSE,          # age is ordered: never reorder it
    show_column_names = TRUE,
    column_names_rot  = 0,
    column_names_centered = TRUE,
    column_names_gp   = gpar(fontsize = 10),
    column_title      = "Age (weeks)",
    column_title_side = "bottom",
    column_title_gp   = gpar(fontsize = 12),

    cluster_rows      = TRUE,
    show_row_dend     = FALSE,
    show_row_names    = show_all_names,   # FALSE: colour and blocks carry the identity
    row_labels        = pretty_feature(rownames(m)),
    row_names_gp      = gpar(fontsize = 8),
    # "right" only actually draws if this heatmap sits on the right edge of the
    # full, possibly-concatenated heatmap list. When age_column != "none" the
    # age column is appended to the right of this one, so this heatmap is no
    # longer on that edge and ComplexHeatmap silently drops the names instead
    # of erroring. "left" is the edge this heatmap always occupies, age column
    # or not, so it is the choice that reliably shows the names.
    row_names_side    = "left",
    row_split         = row_type,
    cluster_row_slices = FALSE,
    # character(0) is Heatmap()'s own default and makes each slice take its
    # title from the row_split level. NULL suppresses the titles. Passing them
    # the wrong way round silently loses the block labels.
    row_title         = if (show_row_titles) character(0) else NULL,
    row_title_rot     = 0,
    row_title_gp      = gpar(fontsize = 10),
    row_gap           = unit(2, "mm"),

    rect_gp = if (nrow(m) <= 60) gpar(col = "white", lwd = 0.5) else gpar(col = NA),
    border  = TRUE,
    border_gp = gpar(col = "grey60", lwd = 0.6),

    # cell_width NULL lets ComplexHeatmap fit the body to the page, which is
    # what a narrow page needs. Give it a number (mm per column) only when you
    # want the cells at a fixed size regardless of page width.
    width = if (is.null(cell_width)) NULL else unit(ncol(m) * cell_width, "mm"),

    left_annotation = left_anno,
    right_annotation = NULL,

    heatmap_legend_param = list(
      at = at, labels = labels,
      title_gp = gpar(fontsize = 9, fontface = "plain"),
      labels_gp = gpar(fontsize = 8),
      legend_height = unit(3, "cm"))
  )

  # The age column is a second, one-column Heatmap concatenated with "+".
  # ht keeps control of row order and row_split, and this column follows it, so
  # cluster_rows must stay FALSE here.
  ht_list <- ht

  if (age_column != "none") {
    spec <- switch(age_column,
      main        = list(col = "p_age",         lab = "Age",
                         title = "Age main effect\n-log10 p", lod = TRUE),
      eta2        = list(col = "eta2_age",      lab = "Age",
                         title = "Age main effect\npartial eta squared", lod = FALSE),
      interaction = list(col = "p_interaction", lab = "Gx x Age",
                         title = "Gx x Age interaction\n-log10 p", lod = TRUE))

    # The age terms come from gx_by_age(). A table built before those columns
    # existed has none of them, and dat[["p_age"]] is then NULL, which fails
    # inside log10() as "non-numeric argument to mathematical function". Say
    # what to do instead of leaving that to be decoded.
    if (!spec$col %in% names(dat)) {
      # Rebuilding the table is not enough on its own. gx_by_age() is what adds
      # these columns, and it is defined in section 4a, so a session holding the
      # old function will rebuild the table without them however many times 5c
      # is run. Check the loaded function and say which part to re-run.
      fun_is_old <- !any(grepl("p_age", deparse(body(gx_by_age)), fixed = TRUE))
      stop("Column '", spec$col, "' is missing, so age_column = \"", age_column,
           "\" cannot be drawn.\n",
           if (fun_is_old)
             paste0("  gx_by_age() in this session is the older version, ",
                    "without the age terms.\n",
                    "  Re-run section 4a to redefine it, THEN section 5c to ",
                    "rebuild S_features.\n")
           else
             paste0("  gx_by_age() is current, so S_features is the stale part.\n",
                    "  Re-run section 5c to rebuild it.\n"),
           "  Or pass age_column = \"none\" to draw without the age column.",
           call. = FALSE)
    }

    v <- dat[[spec$col]][match(rownames(m), dat$Phenotype)]
    if (!is.numeric(v)) {
      stop("Column '", spec$col, "' is not numeric.", call. = FALSE)
    }
    if (spec$lod) v <- -log10(v)
    am <- matrix(v, ncol = 1, dimnames = list(rownames(m), spec$lab))

    # Saturate at the 95th percentile, not the maximum. -log10(p_age) spans
    # 0.3 to 108 across these features, so scaling to the maximum leaves every
    # other row nearly white. Values above the cap take the end colour.
    top <- if (is.null(age_cap)) {
      unname(quantile(am, 0.95, na.rm = TRUE))
    } else age_cap
    if (!is.finite(top) || top <= 0) top <- 1
    if (spec$lod) top <- max(top, sig_line * 2)

    if (spec$lod) {
      # Grey below the significance line, then a single-hue ramp. Deliberately
      # not red or blue: this column carries no direction, and reusing the
      # diverging hues would invite reading it as a Hemi - WT contrast.
      age_fun <- colorRamp2(c(0, sig_line, sig_line + 1e-6, top),
                            c(flat, flat, "#EFEDF5", "#c10479"))
      age_at     <- c(0, sig_line, top)
      age_labels <- c("n.s.", "0.05",
                      paste0("<", format(signif(10^-top, 1))))
    } else {
      age_fun    <- colorRamp2(c(0, top), c(flat, "#c10479"))
      age_at     <- c(0, top)
      age_labels <- c("0", format(signif(top, 2)))
    }

    ht_list <- ht + Heatmap(
      am,
      name   = spec$title,
      col    = age_fun,
      na_col = "grey85",
      cluster_rows      = FALSE,     # row order comes from ht
      cluster_columns   = FALSE,
      show_row_names    = FALSE,
      show_column_names = TRUE,
      column_names_rot  = 0,
      column_names_centered = TRUE,
      column_names_gp   = gpar(fontsize = 9),
      width  = unit(6, "mm"),
      rect_gp = gpar(col = NA),
      border = TRUE,
      border_gp = gpar(col = "grey60", lwd = 0.6),
      heatmap_legend_param = list(
        at = age_at, labels = age_labels,
        title_gp = gpar(fontsize = 9, fontface = "plain"),
        labels_gp = gpar(fontsize = 8),
        legend_height = unit(2, "cm")))
  }

  draw(ht_list, merge_legend = TRUE, newpage = newpage,
       heatmap_legend_side = legend_side, annotation_legend_side = legend_side)
  invisible(m)
}

# The figure as asked: cells are p_fdr_age
feature_heatmap(S_features, value = "lod")

# The same panel signed by direction. Recommended for the manuscript.
feature_heatmap(S_features, value = "signed_lod")

# Same panel, but every row carries its own name instead of a hand-picked few.
# Needs a much taller AND wider page (row-name text needs its own horizontal
# room, or ComplexHeatmap silently draws it at zero width), so this is really
# meant for the PDF export in 5f: on-screen it only looks right if your plot
# pane is at least as wide/tall as that PDF.
feature_heatmap(S_features, value = "signed_lod", show_all_names = TRUE,
                legend_side = "bottom")

#5f. Save. ----
# Repeated from section 4e, so section 5 can be run on its own.
dir.create(here("Results"), showWarnings = FALSE)
write_csv(S_features, here("Results", "Feature_Gx_by_age_contrasts.csv"))

# Write the figure to one page.
#
# The plain idiom leaves a blank first page:
#     pdf(file); feature_heatmap(...); dev.off()      # 2 pages, first empty
# pdf() opens the device with a page already started, and draw() then calls
# grid.newpage(), which moves to a second page. newpage = FALSE suppresses that
# call, so the content lands on page 1.
#
# Do not reach for grid.grabExpr() here. It records the drawing on a default
# 7x7 null device, and replaying that grob on a 7x9 page gives a layout computed
# for the wrong size: the row titles disappear and the anno_mark labels drift
# out of their row blocks. ComplexHeatmap measures text against the live device,
# so the device must already be the right size when draw() runs.
save_heatmap <- function(file, ..., width = 5, height = 10) {
  pdf(file, width = width, height = height)
  on.exit(dev.off(), add = TRUE)
  feature_heatmap(..., newpage = FALSE)
  invisible(file)
}

save_heatmap(here("Results", "Feature_Gx_by_age_heatmap.pdf"),
             S_features, value = "lod")

save_heatmap(here("Results", "Feature_Gx_by_age_heatmap_signed_age.pdf"),
             S_features, value = "signed_lod")

# The all-names version needs one text row per feature to stay legible, so the
# page height scales with how many features survived the screen in 5b rather
# than using the fixed height above. It also needs a much wider page than the
# default 5in: the row-name text competes for horizontal space with the type
# strip, the age column and the legends, and at 5in ComplexHeatmap silently
# gives the text zero width instead of erroring, so the names simply vanish.
# legend_side = "bottom" frees up more of that width for the labels.
save_heatmap(here("Results", "Feature_Gx_by_age_heatmap_signed_age_all_names.pdf"),
             S_features, value = "signed_lod", show_all_names = TRUE,
             legend_side = "bottom",
             width  = 6.5,
             height = max(10, nrow(feature_use) * 0.12))

######Keep the analyses below???######-----

#Model 3 from Sheppard et al: Phenotype ~ Bodylength + Genotype + Age + Speed_Bin + RE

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


#Model 1 from Sheppard et al: Phenotype ~ Bodylength + Genotype + Age + RE (only 20 & 25 bins)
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


#Model 2 from Sheppard et al: Phenotype ~ Genotype + Age + Speed Bin + RE (all data)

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

#Output all model results into one table.


write_csv(do.call(rbind, mget(ls(pattern = "S_allm*"))), "/Users/bergem/Desktop/R_Projects/Rett/Data/Gait_models.csv")

#Extract variables and rows for heatmap
S_all_models <- read.csv("/Users/bergem/Desktop/R_Projects/Rett/Data/Gait_models.csv")

figure <- S_all_models %>% select(model, Phenotype, q, LOD, effect, Eta2_partial) %>% 
                          filter(grepl(".Tx", effect))

#Replace the "inf" values with a number
figure$LOD[is.infinite(figure$LOD)] <- 9.0

