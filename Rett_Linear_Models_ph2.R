#This file runs linear mixed model analysis to determine differences between genotypes after accounting for
#repeated measures effects of age. 
#Models with gait variables also incorporate speed bin and body length.

library(tidyverse)
library(lme4)
library(lubridate)
library(circlize)
library(grid)
library(ComplexHeatmap)
library(lmerTest)
library(emmeans)

#Set the working directory to repo location before running "here"
setwd("/Users/bergem/Desktop/git_repositories/Rett_analysis")
library(here)

#1. Import the complete, compiled Rett Phase 2 dataset.----

All_Rett_Data <- read.csv(here("RETT_p2_rev_final_nextflow_dataset_withthetas_bird_reordered.csv"))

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
model1 <- lmer(data = All_Rett_Data, Speed ~ Gx * Tx * TestAge_wks  + Body_Length + (1|MouseID),  na.action = na.exclude)
summary(model1)
anova(model1)

model2 <- lmer(data = All_Rett_Data, Distance_Traveled ~ Gx * Tx + TestAge_wks  + Body_Length + (1|MouseID),  na.action = na.exclude)
summary(model2)
anova(model2)

model3 <- lmer(data = All_Rett_Data, Distance_Traveled ~ Gx * TestAge_wks + Tx  + Body_Length + (1|MouseID),  na.action = na.exclude)
summary(model3)
anova(model3)

model4 <- lmer(data = All_Rett_Data, Distance_Traveled ~ Gx + Tx + TestAge_wks  + Body_Length + (1|MouseID),  na.action = na.exclude)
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

#4. Treatment difference at each age, within each genotype: simple effects----
#   from the interaction model.
# Mirrors section 4/5 of Rett_Linear_Models_ph1.R, but the contrast of
# interest is Tx (Treated - Untreated) rather than Gx, and it is asked
# separately within each genotype rather than pooling them.
#
# A single Gx * Tx * AgeCat model would answer this too, by slicing emmeans on
# Gx. It is not used here because the three-way cells run thin (Hemi x
# Treated x AgeCat has as few as n = 4), and because two independent Tx *
# AgeCat fits are what naturally produce two independent heatmaps (WT, Hemi)
# rather than one that has to be split after the fact.

emm_options(lmerTest.limit = 5000, pbkrtest.limit = 5000)

GX_LEVELS <- levels(All_Rett_Data$Gx)   # c("WT", "Hemi")

#4a. Helper: treatment contrast within each age category. ----
# model      an lmer fit whose fixed effects include Tx * AgeCat
# phenotype  label carried into the output table
# df_method  "kenward-roger" (default, better for small samples) or "satterthwaite"
tx_by_age <- function(model, phenotype, df_method = "kenward-roger") {

  emm <- emmeans(model, ~ Tx | AgeCat, lmer.df = df_method)

  # Tx levels are c("Untreated", "Treated"), so revpairwise gives
  # Treated - Untreated: a positive estimate means treatment raised the
  # value. adjust = "none" keeps the raw p-values; FDR is applied explicitly
  # below, and again globally in section 5c.
  out <- contrast(emm, method = "revpairwise", adjust = "none") |>
         summary(infer = c(TRUE, TRUE)) |>
         as.data.frame()

  # Omnibus tests from the same fit, one value per feature x genotype.
  #   p_age          does the feature change with age, pooling treatment
  #   eta2_age       partial eta squared for AgeCat
  #   p_interaction  does the treatment gap change with age (Tx:AgeCat)
  av <- anova(model)
  p_of <- function(rows) {
    if (length(rows) == 1) av[rows, "Pr(>F)"] else NA_real_
  }
  age_row <- grep("^AgeCat$", rownames(av))
  int_row <- grep("^Tx:AgeCat$|^AgeCat:Tx$", rownames(av))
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
           # BH across the age categories within this phenotype x genotype
           p_fdr_age = p.adjust(p.value, method = "fdr")) |>
    rename(p_raw = p.value) |>
    relocate(Phenotype, AgeCat)
}

#5. Feature-by-age heatmaps of the treatment effect, within each genotype. ----
# Same layout as Rett_Linear_Models_ph1.R section 5, run twice: once on the WT
# rows, once on the Hemi rows, giving two independent heatmaps. One row per
# feature, one column per age category, cell = the FDR-adjusted p-value for
# the Treated - Untreated contrast at that age (p_fdr_age from tx_by_age()).

library(ComplexHeatmap)
library(circlize)

#5-config. Which features carry a text label. ----
# Same feature names as Rett_Linear_Models_ph1.R's FEATURES_TO_LABEL: both
# phases come from the same nextflow pipeline and share these column names.
# Set to NULL to let the figure pick the strongest n_label features per type
# automatically instead.
FEATURES_TO_LABEL <- c(
  # Gait
  "Amplitude_Tail_Tip"  = "Tail Tip Amplitude",
  "Amplitude_Nose" = "Nose Amplitude",
  "Limb_Duty" = "Limb Duty",
  # Open field
  "Speed" = "Speed",
  "Distance_Traveled" = "Total Distance",
  "In_Periphery_time_secs_bin_sum_55" = "Time in Periphery",
  "In_Corner_time_secs_bin_sum_55" = "Time in Corners",
  # JABS
  "Freezing_time_secs_bin_sum_55" = "Behavioral Arrest Time",
  "Escape_bout_behavior_bin_sum_55" = "Escape Bouts",
  "grooming_time_secs_bin_sum_55" = "Grooming Time",
  "Rearing_supported_bout_behavior_bin_sum_55" = "Supported Rearing Time",
  "Rearing_unsupported_bout_behavior_bin_sum_55" = "Unsupported Rearing Time",
  "Wall_facing_bout_behavior_bin_sum_55" = "Wall Facing Bouts"
)

#5a. Feature registry. ----
# Same two model families as ph1:
#   "binned"  a speed-binned gait measure. Lives in gait_long (one row per
#             mouse x session x speed bin), and takes Body_Length and
#             Speed.bin as covariates.
#   "session" one value per mouse x session. Lives in the wide All_Rett_Data.

cn <- colnames(All_Rett_Data)

# The speed-binned gait stems, read off the column names rather than typed by
# hand, so a new data file cannot silently change the set.
gait_stems <- unique(sub("[.](10|15|20|25)$", "",
                         cn[grepl("[.](10|15|20|25)$", cn)]))

morphometry <- c(grep("^(aABC|dAC|dB)_", cn, value = TRUE),
                 "mean_rearpaw", "median_rearpaw")

# JABS: as in ph1, restricted to one time window and the two most informative
# metrics, or the panel would be dominated by a single feature type.
JABS_WINDOW  <- 55   # minutes; the full open-field session. Also 5 or 20.
JABS_METRICS <- c("time_secs", "bout_behavior")

jabs_cols <- function(behaviours = NULL) {
  pat <- paste0("^(", paste(behaviours %||% ".*", collapse = "|"), ")",
                "_(", paste(JABS_METRICS, collapse = "|"), ")",
                "_bin_(sum|avg|first|last)_", JABS_WINDOW, "$")
  grep(pat, cn, value = TRUE)
}

# Read as open-field measures rather than JABS behaviours, so each feature is
# claimed exactly once.
OPEN_FIELD_BEHAVIOURS <- c("In_Periphery", "In_Corner")

open_field <- c("Distance_Traveled", "Speed", "Speed_Variance",
                jabs_cols(OPEN_FIELD_BEHAVIOURS))

jabs <- setdiff(jabs_cols(), jabs_cols(OPEN_FIELD_BEHAVIOURS))

feature_registry <- bind_rows(
  tibble(feature = gait_stems,  type = "Gait",           family = "binned"),
  tibble(feature = open_field,  type = "Open field",     family = "session"),
  tibble(feature = morphometry, type = "Morphometry",    family = "session"),
  tibble(feature = jabs,        type = "JABS behaviour",  family = "session")
) |>
  mutate(type = factor(type, levels = c("Gait", "Open field",
                                        "Morphometry", "JABS behaviour")))

# Every feature must be claimed by exactly one type, for the same reason as
# ph1: a double claim fits the feature twice and breaks the heatmap's
# row_split downstream.
dupes <- feature_registry$feature[duplicated(feature_registry$feature)]
if (length(dupes)) {
  cat("Claimed by more than one type, keeping the first:\n")
  print(feature_registry |> filter(feature %in% dupes) |> arrange(feature))
  feature_registry <- feature_registry |> distinct(feature, .keep_all = TRUE)
}
stopifnot(!any(duplicated(feature_registry$feature)))

#5b. Screen out features that cannot support the model, per genotype. ----
# A feature needs data in every Tx x AgeCat cell WITHIN a genotype, or emmeans
# returns NA for the empty cells and the heatmap row breaks up. Screened
# separately for WT and Hemi: Hemi x Treated is the smallest group throughout,
# so a feature can clear the bar in WT and not in Hemi.
MIN_PER_CELL <- 3

screen_feature <- function(feature, family, gx_level) {
  dat <- if (family == "binned") gait_long else All_Rett_Data
  dat <- dat[dat$Gx == gx_level, ]
  v <- dat[[feature]]
  if (is.null(v))       return("absent from the data")
  if (!is.numeric(v))   return("not numeric")
  ok <- !is.na(v)
  if (length(unique(v[ok])) < 3) return("fewer than 3 distinct values")
  cells <- table(dat$Tx[ok], dat$AgeCat[ok])
  if (any(cells < MIN_PER_CELL))
    return(sprintf("a Tx x AgeCat cell has n < %d", MIN_PER_CELL))
  NA_character_
}

feature_use_by_gx <- setNames(lapply(GX_LEVELS, function(gx) {
  reg <- feature_registry |>
    mutate(drop_reason = map2_chr(feature, family,
                                  ~ screen_feature(.x, .y, gx)))
  dropped <- reg |> filter(!is.na(drop_reason))
  cat(gx, "- features kept:   ", sum(is.na(reg$drop_reason)), "\n")
  cat(gx, "- features dropped:", nrow(dropped), "\n")
  if (nrow(dropped)) print(count(dropped, type, drop_reason), n = 30)
  reg |> filter(is.na(drop_reason))
}), GX_LEVELS)

#5c. Fit every feature, within each genotype, and collect the per-age
#    contrasts. ----
# tx_by_age() from section 4a does the work, so the heatmap comes from exactly
# the same estimator for both genotypes.

fit_feature <- function(feature, family, gx_level) {
  if (family == "binned") {
    lmer(reformulate(c("Tx * AgeCat", "Body_Length", "Speed.bin", "(1|MouseID)"),
                     response = feature),
         data = gait_long[gait_long$Gx == gx_level, ], na.action = na.exclude)
  } else {
    lmer(reformulate(c("Tx * AgeCat", "(1|MouseID)"), response = feature),
         data = All_Rett_Data[All_Rett_Data$Gx == gx_level, ],
         na.action = na.exclude)
  }
}

# A singular fit means the by-animal variance collapsed to zero. The contrast
# is still computed, so keep the result and flag it rather than dropping the
# row. lme4 reports "boundary (singular) fit" as a MESSAGE, not a warning, so
# a handler for warnings alone misses it.
one_feature <- function(feature, family, type, gx_level) {
  notes <- character(0)
  collect <- function(c) {
    notes <<- c(notes, conditionMessage(c))
    invokeRestart(if (inherits(c, "warning")) "muffleWarning" else "muffleMessage")
  }
  res <- withCallingHandlers(
    tryCatch({
      m <- fit_feature(feature, family, gx_level)
      tx_by_age(m, feature) |> mutate(type = type, family = family)
    }, error = function(e) NULL),
    warning = collect, message = collect)
  if (is.null(res)) return(NULL)
  res |> mutate(singular = any(grepl("singular|failed to converge", notes)))
}

S_features_by_gx <- setNames(lapply(GX_LEVELS, function(gx) {
  feature_use <- feature_use_by_gx[[gx]]
  cat("Fitting", nrow(feature_use), "features for", gx, ". This takes a minute.\n")
  out <- pmap_dfr(list(feature_use$feature, feature_use$family,
                       as.character(feature_use$type)),
                  ~ one_feature(..1, ..2, ..3, gx)) |> as_tibble()
  failed <- setdiff(feature_use$feature, unique(out$Phenotype))
  if (length(failed)) cat("Model failed for (", gx, "):",
                          paste(failed, collapse = ", "), "\n")
  cat("Singular fits (", gx, "):",
      n_distinct(out$Phenotype[out$singular]), "features\n")
  out
}), GX_LEVELS)

S_features_WT   <- S_features_by_gx$WT
S_features_Hemi <- S_features_by_gx$Hemi

#5d. Build the matrix. ----
# The cell value is -log10(p_fdr_age), optionally signed by the direction of
# Treated - Untreated. See ph1 section 5d for the rationale.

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

# Turn a FEATURES_TO_LABEL spec into a feature/label table, same as ph1.
resolve_labels <- function(spec) {
  if (is.null(spec) || !length(spec)) return(NULL)
  nm <- names(spec)
  if (is.null(nm)) nm <- rep("", length(spec))
  feature <- ifelse(nm == "", unname(spec), nm)
  label   <- ifelse(nm == "", pretty_feature(unname(spec)), unname(spec))
  tibble(feature = feature, label = label) |> distinct(feature, .keep_all = TRUE)
}

# feature_order is the feature_use$feature vector for the genotype being
# drawn (5b/5c), passed explicitly because WT and Hemi can keep different
# features after screening, unlike ph1's single, shared feature_use.
build_matrix <- function(dat, value = c("lod", "signed_lod"), feature_order) {
  value <- match.arg(value)
  dat <- dat |>
    mutate(cell = if (value == "signed_lod") {
             -log10(p_fdr_age) * sign(estimate)
           } else {
             -log10(p_fdr_age)
           })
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
    arrange(match(Phenotype, feature_order))
  m <- as.matrix(wide[, -1])
  rownames(m) <- wide$Phenotype
  # Order the age columns numerically. Sorting them as text puts 10 before 4.
  m[, order(as.numeric(colnames(m))), drop = FALSE]
}

#5e. The heatmap. ----
# Same design choices as Rett_Linear_Models_ph1.R section 5e (columns never
# clustered, rows carry no names, non-significant cells near-white, borders
# only when the matrix is small, anno_mark labels a few rows per type). The
# contrast is Treated - Untreated rather than Hemi - WT, and the function
# takes gx_level and feature_order so it can be called once per genotype.

type_palette <- c("#1F4E79", "#2E7D5B", "#B8860B", "#7B3294", "#C0504D",
                  "#4F6228", "#984EA3", "#666666")
type_colours <- setNames(
  type_palette[seq_along(levels(feature_registry$type))],
  levels(feature_registry$type))
stopifnot(!any(is.na(type_colours)))

feature_heatmap_tx <- function(dat,
                               gx_level,
                               feature_order,
                               value    = c("lod", "signed_lod"),
                               cap      = 10,     # -log10 p, i.e. p = 1e-10
                               n_label  = 2,      # rows labelled per feature type
                               alpha    = 0.05,
                               features_to_label = FEATURES_TO_LABEL,
                               show_row_titles = FALSE,
                               show_all_names = FALSE,
                               age_column = c("main", "eta2", "interaction", "none"),
                               age_cap = NULL,
                               cell_width = NULL,
                               legend_side = "right",
                               show_heatmap_legend = TRUE,
                               show_annotation_legend = TRUE,
                               newpage = TRUE) {
  # gx_level       "WT" or "Hemi". Only used to label the age axis, so the two
  #                heatmaps this is called on cannot be mixed up by eye.
  # feature_order  feature_use_by_gx[[gx_level]]$feature, so rows come out in
  #                a stable order instead of whatever pivot_wider returns.
  # show_heatmap_legend, show_annotation_legend
  #                Set FALSE to draw the panel with no legend at all. Used by
  #                combined_heatmap_tx() (5g) to suppress the Hemi panel's
  #                legend so the WT panel's stands in for both, since the two
  #                panels share one colour scale.
  # Every other argument matches feature_heatmap() in ph1: cap, n_label,
  # age_column ("main" = AgeCat main effect, "eta2" = its effect size,
  # "interaction" = Tx:AgeCat, "none" = omit), age_cap, cell_width,
  # legend_side, newpage, show_row_titles, show_all_names.

  value      <- match.arg(value)
  age_column <- match.arg(age_column)
  m <- build_matrix(dat, value, feature_order)

  row_type <- factor(dat$type[match(rownames(m), dat$Phenotype)],
                     levels = levels(feature_registry$type))
  stopifnot(length(row_type) == nrow(m), !any(is.na(row_type)))

  sig_line <- -log10(alpha)
  flat <- "grey96"

  if (value == "signed_lod") {
    col_fun <- colorRamp2(
      c(-cap, -sig_line - 1e-6, -sig_line, 0, sig_line, sig_line + 1e-6, cap),
      c("#08519C", "#C6DBEF", flat, flat, flat, "#FCBBA1", "#A50F15"))
    legend_title <- "Treated - Untreated\nFDR p and direction"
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
      auto <- dat |>
        group_by(type, Phenotype) |>
        summarise(best = min(p_fdr_age), .groups = "drop_last") |>
        slice_min(best, n = n_label, with_ties = FALSE) |>
        ungroup() |> pull(Phenotype)
      lab <- tibble(feature = auto, label = pretty_feature(auto))
    } else {
      absent <- setdiff(lab$feature, rownames(m))
      if (length(absent)) {
        reason_for <- function(f) {
          hit <- feature_registry[feature_registry$feature == f, ]
          if (nrow(hit)) {
            if (!f %in% feature_order) return("dropped by the screen for this genotype")
            return("fitted, but absent from this panel")
          }
          if (f %in% colnames(All_Rett_Data) || f %in% colnames(gait_long))
            return("a data column, but no feature type in 5a selects it")
          "no such column in the data, check the spelling"
        }
        warning("FEATURES_TO_LABEL (", gx_level, "): ", length(absent),
                " entry(s) could not be labelled:\n",
                paste0("  ", absent, " -> ", vapply(absent, reason_for, ""),
                       collapse = "\n"), call. = FALSE)
      }
      lab <- lab |> filter(feature %in% rownames(m))
    }

    idx <- match(lab$feature, rownames(m))
    ord <- order(idx)
    idx <- idx[ord]
    lab <- lab[ord, ]

    anno_args <- list(
      Type = row_type,
      col  = list(Type = type_colours),
      show_annotation_name = FALSE,
      simple_anno_size = unit(3, "mm"),
      annotation_legend_param = list(Type = list(title = "Feature type")))

    if (length(idx)) {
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
    column_title      = paste0("Age (weeks) - ", gx_level),
    column_title_side = "bottom",
    column_title_gp   = gpar(fontsize = 12),

    cluster_rows      = TRUE,
    show_row_dend     = FALSE,
    show_row_names    = show_all_names,
    row_labels        = pretty_feature(rownames(m)),
    row_names_gp      = gpar(fontsize = 8),
    row_names_side    = "left",
    row_split         = row_type,
    cluster_row_slices = FALSE,
    row_title         = if (show_row_titles) character(0) else NULL,
    row_title_rot     = 0,
    row_title_gp      = gpar(fontsize = 10),
    row_gap           = unit(2, "mm"),

    rect_gp = if (nrow(m) <= 60) gpar(col = "white", lwd = 0.5) else gpar(col = NA),
    border  = TRUE,
    border_gp = gpar(col = "grey60", lwd = 0.6),

    width = if (is.null(cell_width)) NULL else unit(ncol(m) * cell_width, "mm"),

    left_annotation = left_anno,
    right_annotation = NULL,

    heatmap_legend_param = list(
      at = at, labels = labels,
      title_gp = gpar(fontsize = 9, fontface = "plain"),
      labels_gp = gpar(fontsize = 8),
      legend_height = unit(3, "cm"))
  )

  ht_list <- ht

  if (age_column != "none") {
    spec <- switch(age_column,
      main        = list(col = "p_age",         lab = "Age",
                         title = "Age main effect\n-log10 p", lod = TRUE),
      eta2        = list(col = "eta2_age",      lab = "Age",
                         title = "Age main effect\npartial eta squared", lod = FALSE),
      interaction = list(col = "p_interaction", lab = "Tx x Age",
                         title = "Tx x Age interaction\n-log10 p", lod = TRUE))

    if (!spec$col %in% names(dat)) {
      fun_is_old <- !any(grepl("p_age", deparse(body(tx_by_age)), fixed = TRUE))
      stop("Column '", spec$col, "' is missing, so age_column = \"", age_column,
           "\" cannot be drawn.\n",
           if (fun_is_old)
             paste0("  tx_by_age() in this session is the older version, ",
                    "without the age terms.\n",
                    "  Re-run section 4a to redefine it, THEN section 5c to ",
                    "rebuild S_features_by_gx.\n")
           else
             paste0("  tx_by_age() is current, so S_features_by_gx is the ",
                    "stale part.\n  Re-run section 5c to rebuild it.\n"),
           "  Or pass age_column = \"none\" to draw without the age column.",
           call. = FALSE)
    }

    v <- dat[[spec$col]][match(rownames(m), dat$Phenotype)]
    if (!is.numeric(v)) {
      stop("Column '", spec$col, "' is not numeric.", call. = FALSE)
    }
    if (spec$lod) v <- -log10(v)
    am <- matrix(v, ncol = 1, dimnames = list(rownames(m), spec$lab))

    top <- if (is.null(age_cap)) {
      unname(quantile(am, 0.95, na.rm = TRUE))
    } else age_cap
    if (!is.finite(top) || top <= 0) top <- 1
    if (spec$lod) top <- max(top, sig_line * 2)

    if (spec$lod) {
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
       heatmap_legend_side = legend_side, annotation_legend_side = legend_side,
       show_heatmap_legend = show_heatmap_legend,
       show_annotation_legend = show_annotation_legend)
  invisible(m)
}

# The figure as asked: cells are p_fdr_age, one heatmap per genotype.
feature_heatmap_tx(S_features_WT,   "WT",   feature_use_by_gx$WT$feature,   value = "lod")
feature_heatmap_tx(S_features_Hemi, "Hemi", feature_use_by_gx$Hemi$feature, value = "lod")

# The same panels signed by direction. Recommended for the manuscript.
feature_heatmap_tx(S_features_WT,   "WT",   feature_use_by_gx$WT$feature,   value = "signed_lod")
feature_heatmap_tx(S_features_Hemi, "Hemi", feature_use_by_gx$Hemi$feature, value = "signed_lod")

#5g. Combined figure: WT and Hemi side by side on one page, one legend. ----
# draw() places a HeatmapList inside whatever viewport is already active when
# newpage = FALSE, so two independent feature_heatmap_tx() calls can be routed
# into the two cells of a 1x2 grid.layout() and land side by side on one page.
#
# The Hemi panel keeps its legend, on its own right edge (the outer edge of
# the whole figure); the WT panel's is suppressed via
# show_heatmap_legend/show_annotation_legend = FALSE (5e), so only one copy
# is drawn. That is only a correct "shared" legend because both panels are
# forced onto the same colour scale: the cell legend already matches (cap and
# alpha are the same for both by default), but the age-column legend does NOT
# by default, because 5e's age_cap is each panel's own 95th percentile. This
# function overrides age_cap with one value taken across both genotypes
# together, so the single legend drawn is accurate for both.
#
# The two columns are NOT equal width. Hemi's legend has to live inside
# Hemi's column, so if both columns were the same width, Hemi's heatmap body
# would render narrower than WT's for no scientific reason. Hemi's column is
# widened by legend_width so the two heatmap BODIES come out the same size,
# which makes the whole figure (body + legend) wider than a legend-free panel
# of the same body size.
combined_heatmap_tx <- function(value = "signed_lod",
                                cap = 10,
                                alpha = 0.05,
                                n_label = 2,
                                features_to_label = FEATURES_TO_LABEL,
                                age_column = c("main", "eta2", "interaction", "none"),
                                age_cap = NULL,
                                legend_width = unit(1.4, "inches"),
                                newpage = TRUE) {
  age_column <- match.arg(age_column)

  if (is.null(age_cap) && age_column %in% c("main", "interaction", "eta2")) {
    col <- switch(age_column, main = "p_age", interaction = "p_interaction",
                 eta2 = "eta2_age")
    v <- c(S_features_WT[[col]], S_features_Hemi[[col]])
    age_cap <- if (age_column == "eta2") max(v, na.rm = TRUE) else
      max(-log10(v), na.rm = TRUE)
  }

  if (newpage) grid.newpage()

  # Resolved to absolute inches, not left as a "null + fixed" compound unit:
  # grid.layout() does not credit the "null" share correctly when one column
  # is a plain null and the other is null-plus-a-fixed-amount, which collapsed
  # the Hemi column to roughly legend_width alone. Reading the device's actual
  # width here (before any viewport is pushed, so "npc" is the full page) and
  # doing the arithmetic in plain inches avoids relying on that compound unit.
  page_width_in <- convertWidth(unit(1, "npc"), "inches", valueOnly = TRUE)
  legend_in <- convertWidth(legend_width, "inches", valueOnly = TRUE)
  body_in <- (page_width_in - legend_in) / 2
  pushViewport(viewport(layout = grid.layout(
    1, 2, widths = unit(c(body_in, body_in + legend_in), "inches"))))

  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  feature_heatmap_tx(S_features_WT, "WT", feature_use_by_gx$WT$feature,
                     value = value, cap = cap, alpha = alpha, n_label = n_label,
                     features_to_label = features_to_label,
                     age_column = age_column, age_cap = age_cap,
                     newpage = FALSE,
                     show_heatmap_legend = FALSE, show_annotation_legend = FALSE)
  popViewport()

  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
  feature_heatmap_tx(S_features_Hemi, "Hemi", feature_use_by_gx$Hemi$feature,
                     value = value, cap = cap, alpha = alpha, n_label = n_label,
                     features_to_label = features_to_label,
                     age_column = age_column, age_cap = age_cap,
                     newpage = FALSE)
  popViewport()

  popViewport()
  invisible(NULL)
}

combined_heatmap_tx()

#5f. Save. ----
dir.create(here("Results"), showWarnings = FALSE)
write_csv(S_features_WT,   here("Results", "Feature_Tx_by_age_contrasts_WT.csv"))
write_csv(S_features_Hemi, here("Results", "Feature_Tx_by_age_contrasts_Hemi.csv"))

# Same pdf() / newpage = FALSE idiom as ph1's save_heatmap(), so the figure
# lands on page 1 instead of leaving a blank first page.
save_heatmap_tx <- function(file, ..., width = 5, height = 10) {
  pdf(file, width = width, height = height)
  on.exit(dev.off(), add = TRUE)
  feature_heatmap_tx(..., newpage = FALSE)
  invisible(file)
}

save_heatmap_tx(here("Results", "Feature_Tx_by_age_heatmap_WT.pdf"),
                S_features_WT, "WT", feature_use_by_gx$WT$feature, value = "lod")
save_heatmap_tx(here("Results", "Feature_Tx_by_age_heatmap_Hemi.pdf"),
                S_features_Hemi, "Hemi", feature_use_by_gx$Hemi$feature, value = "lod")

save_heatmap_tx(here("Results", "Feature_Tx_by_age_heatmap_WT_signed_age.pdf"),
                S_features_WT, "WT", feature_use_by_gx$WT$feature, value = "signed_lod")
save_heatmap_tx(here("Results", "Feature_Tx_by_age_heatmap_Hemi_signed_age.pdf"),
                S_features_Hemi, "Hemi", feature_use_by_gx$Hemi$feature, value = "signed_lod")

# Combined WT + Hemi panel, one shared legend (5g). Width covers two
# same-size heatmap bodies (as in the single-genotype pages above) plus one
# legend's worth of width on the Hemi side.
pdf(here("Results", "Feature_Tx_by_age_heatmap_combined_signed_age.pdf"),
    width = 10, height = 10)
combined_heatmap_tx(value = "signed_lod", newpage = FALSE)
dev.off()


