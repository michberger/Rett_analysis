# Rett_analysis
Code for boxplots, linear models, sPLS-DA and composite index analysis for the Rett project.

## Rett Univariate Plots (Rett_Univariate_Plots_ph1.R)
1. Imports the final Phase 1 dataset. 
2. Creates a plot of survival by genotype
3. Makes boxplots of all gait, morphometric, fecal boli, and JABS variables. These plots are compiled into PDF documents and saved. Having figures for all variables makes it possible to get a qualitative sense of the structure of the data.
4. There is also a section for making a boxplot of one variable at a time. This is used for making individual plots for presentations or manuscripts. The formatting of the figure can be customized.
5. Plots of the Bird Scoring variables individually and compiled into a multi-panel plot. These plots contain the mean +/- SD of each Bird Score item for each test week.
6. Plots the Bird score for each individual over time for each genotype group. This is a qc plot that helped pick out the mouse that was mislabeled.

## Linear Models (Rett_Linear_Models_ph1.R)
This code runs linear mixed effects models on individual variables to determine effects of genotype and age with mouse ID as a random effect to account for the repeated measures.

1. Imports the final Phase 1 dataset.
2. Runs linear mixed effects model including interactions. Checks for normality and singularity of the model fit. Also compares fit of the full model with one without an interaction term.
3. Runs a similar analysis as above but includes body length and speed factors for the gait metrics. First creates one long data file turning "speed bin" into a variable.

## sparse PCA and PLS-DA analysis (Rett_sparse_PLS-DA.R)
This code runs a sparse PCA and a sparse Partial Least Squares Discriminant Analysis (sPLS-DA) on Nextflow output data from Phase 1 data.

1. Imports the final Phase 1 dataset.
2. Removes variables that have > 15% NAs. For other variables, the NAs are imputed with the mean of each genotype.
3. Runs sparse PCA analysis. This is an unsupervised method that helps assess desireable or undesirable external variables (e.g. cohort, age, sex, genotype) that may be contributing to variability in the dataset. This step is not mandatory for the PLS-DA analysis.
4. Runs sparse PLS-DA analysis. This analysis extracts underlying dimensions in the data that separate the genotype groups.\
    4a. Hyperparameter tuning to determines how many components to retain for the lowest error rate. The "Original Verion" uses Leave-one-out cross validation, but this leaves videos from one mouse in both the test and training groups when mice are tested multiple times. The "Updated Version" implements manual Leave-one-animal-out tuning to prevent the leakage between training and testing datasets.\
    4b. Runs the sPLS-DA with the best tuned parameters.\
    4c. Runs a cross validation to determine if model generalizes through repeated cross-validation tests. Again, the original version uses LOO CV. THe updated version manually generates a LOAO loop.
5. Extracts performance metrics such as overall and balanced error rate, AUC, and stability of features.
6. Plots scores of each mouse for Comp1 and Comp2 by test week. Saves plots, component scores, and loading scores.
7. Filters loading scores to keep only those variables with highest loading. This makes bar plots of loading scores less cluttered.
8. Using the dataframe with only high loading scores created above, this section makes a heatmap of loading scores on the original variables for each component.

## Composite score models for phase 1 and 2 (Rett_CompositeScore_P1P2.R).
This code needs to be reviewed carefully, but it is designed to model the Bird Score or the Genotype category using the machine-learning variables. These are generalized linear models with boosting (mboost) and include manual loops for LOAO cross validation.

Once the model is developed on the phase 1 data, it is applied to the new cohort in phase 2. The "untreated" mice serve as a replicate cohort for the phase 1 mice to validate the performance of the data. The "treated" mice demonstrate the shift in the composite score as a result of the treatment.