# Load libraries
library("phyloseq")
library("ggplot2")      # graphics
library("readxl")       # necessary to import the data from Excel file
library("dplyr")        # filter and reformat data frames
library("tibble")       # Needed for converting column to row names
library(reshape2)
library("plyr"); packageVersion("plyr")
library(cowplot)
library(ggpattern)
library(ggthemes)
library(ggpubr)
library(ggrepel)
library(tidyverse)
library(vegan)
# helper to standardise contig names
fix_contig <- function(x) str_replace_all(x, "\\.", "_")
#####################################################################################################
specific_richness <- estimate_richness(ceiling(otu_table(PEARL)), measures = c("Observed", "Shannon"))
# Remove rows with "Blank_1.RPKM" and "Blank_2.RPKM"
specific_richness <- specific_richness %>%
  filter(!rownames(specific_richness) %in% c("Blank_1.RPKM", "Blank_2.RPKM"))
rownames(specific_richness)
# Add SampleID column
specific_richness$SampleID <- rownames(specific_richness)
samples_df$SampleID  <- rownames(samples_df)
samples_df_richness <- merge(samples_df,specific_richness, by = "SampleID")
samples_df_richness$Observed <-as.numeric(samples_df_richness$Observed)
# Define the desired order of months
time_order <- c("T1", "T2", "T3", "B", "W1", "W3", "M4", "M8", "M12", "M16", "M20", "M24")
# Reorder the levels of the "Months" factor variable
samples_df_richness$Months <- factor(samples_df_richness$Months, levels = time_order)
# Reshape the data for faceting multiple metrics
samples_df_richness_long <- melt(samples_df_richness, id.vars = c("SampleID", "Months", "Pair", "Type"),
                                 measure.vars = c("Observed", "Shannon"), variable.name = "Metric")
fig2A<- ggplot(samples_df_richness_long, aes(x = factor(Months), y = value)) +
  geom_boxplot(aes(fill = Type),outlier=FALSE,outlier.shape = NA) +
  geom_jitter(aes(color = Pair), width = 0.2) +
  labs(title = "Alpha_Diversity")+
  facet_grid(Metric ~ Type, scales = "free")+
  geom_line(aes(color = Pair, group = Pair), alpha = 0.7, 
            position = position_dodge(width = 0))+
  geom_smooth(aes(group = Type),colour='black', span=0.25, method="loess")+
  labs(title = "AlphaDiversity", x = "Months", y = "Alpha-Diversity Metric")+
  theme_minimal()+
  theme(
    axis.text.x = element_text(size = 20, angle = 45, hjust = 0.5),  # Adjust x-axis label style
    axis.text.y = element_text(size = 20),
    axis.title.x = element_text(size = 24),
    axis.title.y = element_text(size = 24),
    legend.title = element_blank(),
    strip.text = element_text(size = 12),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  ) 
#######################################################################################
#New figure 2A based on the recent model
library(emmeans)
library(dplyr)

# Infant observed richness
baby_observed_ci <- as.data.frame(
  emmeans(
    model_obs_baby,
    ~ Months,
    type = "response"
  )
) %>%
  transmute(
    Type = "Baby",
    Months = as.character(Months),
    Metric = "Observed",
    Estimate = response,
    CI_lower = asymp.LCL,
    CI_upper = asymp.UCL
  )

# Infant Shannon diversity
baby_shannon_ci <- as.data.frame(
  emmeans(
    model_shannon_baby,
    ~ Months,
    lmer.df = "satterthwaite"
  )
) %>%
  transmute(
    Type = "Baby",
    Months = as.character(Months),
    Metric = "Shannon",
    Estimate = emmean,
    CI_lower = lower.CL,
    CI_upper = upper.CL
  )

# Maternal observed richness
mother_observed_ci <- as.data.frame(
  emmeans(
    model_obs_mother,
    ~ Months,
    type = "response"
  )
) %>%
  transmute(
    Type = "Mother",
    Months = as.character(Months),
    Metric = "Observed",
    Estimate = response,
    CI_lower = asymp.LCL,
    CI_upper = asymp.UCL
  )

# Maternal Shannon diversity
mother_shannon_ci <- as.data.frame(
  emmeans(
    model_shannon_mother,
    ~ Months,
    lmer.df = "satterthwaite"
  )
) %>%
  transmute(
    Type = "Mother",
    Months = as.character(Months),
    Metric = "Shannon",
    Estimate = emmean,
    CI_lower = lower.CL,
    CI_upper = upper.CL
  )

# Combine all estimates
alpha_emm_ci <- bind_rows(
  baby_observed_ci,
  baby_shannon_ci,
  mother_observed_ci,
  mother_shannon_ci
) %>%
  mutate(
    Months = factor(Months, levels = time_order),
    Metric = factor(
      Metric,
      levels = c("Observed", "Shannon")
    ),
    Type = factor(
      Type,
      levels = c("Baby", "Mother")
    )
  )

samples_df_richness_long <- samples_df_richness_long %>%
  mutate(
    Months = factor(
      as.character(Months),
      levels = time_order
    )
  )

###############################################################################
# SAMPLE NUMBERS FOR EACH FACET AND TIME POINT
###############################################################################

alpha_sample_labels <- samples_df_richness_long %>%
  dplyr::filter(!is.na(value)) %>%
  dplyr::group_by(
    Type,
    Metric,
    Months
  ) %>%
  dplyr::summarise(
    N_samples = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Label = paste0("n=", N_samples)
  )

alpha_sample_labels


fig3A2 <- ggplot2::ggplot(
  samples_df_richness_long,
  ggplot2::aes(
    x = Months,
    y = value
  )
) +
  
  # Longitudinal trajectories
  ggplot2::geom_line(
    ggplot2::aes(
      group = Pair,
      colour = Pair
    ),
    linewidth = 0.35,
    alpha = 0.45,
    na.rm = TRUE
  ) +
  
  # Individual observations
  ggplot2::geom_point(
    ggplot2::aes(
      colour = Pair
    ),
    position = ggplot2::position_jitter(
      width = 0.07,
      height = 0,
      seed = 123
    ),
    size = 1.3,
    alpha = 0.75
  ) +
  
  # Model-estimated 95% confidence intervals
  ggplot2::geom_errorbar(
    data = alpha_emm_ci,
    ggplot2::aes(
      x = Months,
      ymin = CI_lower,
      ymax = CI_upper
    ),
    inherit.aes = FALSE,
    width = 0.10,
    linewidth = 0.5,
    colour = "black"
  ) +
  
  # Model-estimated marginal means
  ggplot2::geom_point(
    data = alpha_emm_ci,
    ggplot2::aes(
      x = Months,
      y = Estimate
    ),
    inherit.aes = FALSE,
    shape = 18,
    size = 2.4,
    colour = "black"
  ) +
  
  # Sample number at the top of each facet
  ggplot2::geom_text(
    data = alpha_sample_labels,
    ggplot2::aes(
      x = Months,
      y = Inf,
      label = Label
    ),
    inherit.aes = FALSE,
    vjust = 1.3,
    size = 2.5,
    colour = "black"
  ) +
  
  ggplot2::facet_grid(
    Metric ~ Type,
    scales = "free"
  ) +
  
  # Leave space above the observations for sample numbers
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(0.05, 0.15)
    )
  ) +
  
  # Use this if pair_colors is a named vector:
  ggplot2::scale_colour_manual(
    values = pair_colors,
    guide = "none"
  ) +
  
  ggplot2::labs(
    title = "Alpha diversity",
    x = "Time point",
    y = "Alpha-diversity metric"
  ) +
  
  ggplot2::theme_classic(
    base_size = 8
  ) +
  
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    
    axis.text.x = ggplot2::element_text(
      size = 7,
      angle = 45,
      hjust = 1
    ),
    
    axis.text.y = ggplot2::element_text(size = 7),
    
    axis.title.x = ggplot2::element_text(size = 8),
    axis.title.y = ggplot2::element_text(size = 8),
    
    strip.text = ggplot2::element_text(
      size = 8,
      face = "bold"
    ),
    
    plot.title = ggplot2::element_text(
      size = 9,
      face = "bold",
      hjust = 0.5
    ),
    
    legend.position = "none"
  )

print(fig3A2)




#########################################################################################
#ASSOCIATED STATISTICS
###############Alpha diversity GLMM and LMM as the data is not in complete blocks,longitudinal and skewed. Repeated measures test wont work (Friedmann)################################
samples_df_richness$Months <- factor(samples_df_richness$Months, levels = time_order)
samples_df_richness$Pair   <- factor(samples_df_richness$Pair)
samples_df_richness$Type   <- factor(samples_df_richness$Type)  # Baby / Mother

########################################################################################
################################################################################
# INFANT ALPHA DIVERSITY:
# DELIVERY-ADJUSTED MIXED MODELS AND COMPLETE STATISTICS
################################################################################

# Required packages:
# glmmTMB, lmerTest, lme4, car, emmeans, DHARMa,
# dplyr, tibble, readr

required_packages <- c(
  "glmmTMB",
  "lmerTest",
  "lme4",
  "car",
  "emmeans",
  "DHARMa",
  "dplyr",
  "tibble",
  "readr"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Install these packages first: ",
    paste(missing_packages, collapse = ", ")
  )
}


################################################################################
# PREPARE INFANT DATA
################################################################################

infant_month_order <- c(
  "W3",
  "M4",
  "M8",
  "M12",
  "M16",
  "M20",
  "M24"
)

# Prefer the original richness table if it is available.
# Otherwise use the existing baby_data object.

if (exists("samples_df_richness")) {
  
  infant_source_data <- samples_df_richness |>
    dplyr::filter(.data$Type == "Baby")
  
} else if (exists("baby_data")) {
  
  infant_source_data <- baby_data
  
} else {
  
  stop(
    "Neither samples_df_richness nor baby_data exists. ",
    "Load the alpha-diversity data first."
  )
}

baby_delivery_data <- infant_source_data |>
  dplyr::mutate(
    Months = factor(
      trimws(as.character(.data$Months)),
      levels = infant_month_order
    ),
    
    Pair = factor(.data$Pair),
    
    Delivery_raw = trimws(
      as.character(.data$Delivery)
    ),
    
    Delivery_binary = dplyr::case_when(
      .data$Delivery_raw == "Normal delivery" ~
        "Vaginal",
      
      .data$Delivery_raw %in% c(
        "C- Section",
        "Emergency C- Section"
      ) ~
        "C-section",
      
      TRUE ~
        NA_character_
    ),
    
    Delivery_binary = factor(
      .data$Delivery_binary,
      levels = c(
        "Vaginal",
        "C-section"
      )
    )
  ) |>
  dplyr::filter(
    !is.na(.data$Months),
    !is.na(.data$Pair),
    !is.na(.data$Delivery_binary)
  ) |>
  droplevels()


################################################################################
# VERIFY DELIVERY CLASSIFICATION
################################################################################

delivery_sample_check <- baby_delivery_data |>
  dplyr::count(
    .data$Delivery_raw,
    .data$Delivery_binary,
    name = "N_samples"
  )

delivery_infant_check <- baby_delivery_data |>
  dplyr::distinct(
    .data$Pair,
    .data$Delivery_binary
  ) |>
  dplyr::count(
    .data$Delivery_binary,
    name = "N_infants"
  )

delivery_sample_check
delivery_infant_check


################################################################################
# CREATE OUTCOME-SPECIFIC MODEL DATA
################################################################################

observed_data_baby <- baby_delivery_data |>
  dplyr::filter(
    !is.na(.data$Observed)
  ) |>
  droplevels()

shannon_data_baby <- baby_delivery_data |>
  dplyr::filter(
    !is.na(.data$Shannon)
  ) |>
  droplevels()


################################################################################
# SAMPLE AVAILABILITY BY MONTH
################################################################################

observed_month_counts <- observed_data_baby |>
  dplyr::group_by(
    .data$Months,
    .drop = FALSE
  ) |>
  dplyr::summarise(
    N_samples = dplyr::n(),
    N_infants = dplyr::n_distinct(.data$Pair),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    Month = as.character(.data$Months)
  ) |>
  dplyr::select(
    .data$Month,
    .data$N_samples,
    .data$N_infants
  )

shannon_month_counts <- shannon_data_baby |>
  dplyr::group_by(
    .data$Months,
    .drop = FALSE
  ) |>
  dplyr::summarise(
    N_samples = dplyr::n(),
    N_infants = dplyr::n_distinct(.data$Pair),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    Month = as.character(.data$Months)
  ) |>
  dplyr::select(
    .data$Month,
    .data$N_samples,
    .data$N_infants
  )

observed_month_counts
shannon_month_counts


################################################################################
# FIT DELIVERY-ADJUSTED MIXED MODELS
################################################################################

model_obs_baby <- glmmTMB::glmmTMB(
  Observed ~ Months +
    Delivery_binary +
    (1 | Pair),
  family = glmmTMB::nbinom2(
    link = "log"
  ),
  data = observed_data_baby
)

model_shannon_baby <- lmerTest::lmer(
  Shannon ~ Months +
    Delivery_binary +
    (1 | Pair),
  data = shannon_data_baby,
  REML = TRUE
)

summary(model_obs_baby)
summary(model_shannon_baby)


################################################################################
# TYPE III OMNIBUS TESTS
################################################################################

observed_type3_raw <- car::Anova(
  model_obs_baby,
  type = "III"
) |>
  as.data.frame() |>
  tibble::rownames_to_column(
    var = "Term"
  )

shannon_type3_raw <- stats::anova(
  model_shannon_baby,
  type = 3,
  ddf = "Satterthwaite"
) |>
  as.data.frame() |>
  tibble::rownames_to_column(
    var = "Term"
  )

observed_omnibus_section <- observed_type3_raw |>
  dplyr::filter(
    .data$Term %in% c(
      "Months",
      "Delivery_binary"
    )
  ) |>
  dplyr::transmute(
    Section = "Type III omnibus test",
    Outcome = "Observed vOTU richness",
    Term_or_contrast = .data$Term,
    Scale = "Model term",
    Statistic = as.numeric(.data[["Chisq"]]),
    Statistic_type = "Type III Wald chi-square",
    Numerator_df = as.numeric(.data[["Df"]]),
    Denominator_df = NA_real_,
    P_unadjusted = as.numeric(
      .data[["Pr(>Chisq)"]]
    ),
    P_adjusted = NA_real_,
    Adjustment_method =
      "Not applicable to the omnibus test",
    Notes = paste(
      "The term has multiple coefficients;",
      "therefore, it does not have one effect estimate."
    )
  )

shannon_omnibus_section <- shannon_type3_raw |>
  dplyr::filter(
    .data$Term %in% c(
      "Months",
      "Delivery_binary"
    )
  ) |>
  dplyr::transmute(
    Section = "Type III omnibus test",
    Outcome = "Shannon diversity",
    Term_or_contrast = .data$Term,
    Scale = "Model term",
    Statistic = as.numeric(
      .data[["F value"]]
    ),
    Statistic_type =
      "Type III F-test with Satterthwaite degrees of freedom",
    Numerator_df = as.numeric(
      .data[["NumDF"]]
    ),
    Denominator_df = as.numeric(
      .data[["DenDF"]]
    ),
    P_unadjusted = as.numeric(
      .data[["Pr(>F)"]]
    ),
    P_adjusted = NA_real_,
    Adjustment_method =
      "Not applicable to the omnibus test",
    Notes = paste(
      "The term has multiple coefficients;",
      "therefore, it does not have one effect estimate."
    )
  )


################################################################################
# FIXED-EFFECT COEFFICIENTS
################################################################################

wald_multiplier <- stats::qnorm(0.975)

observed_fixed_raw <- summary(
  model_obs_baby
)$coefficients$cond |>
  as.data.frame() |>
  tibble::rownames_to_column(
    var = "Term"
  )

observed_fixed_section <- observed_fixed_raw |>
  dplyr::transmute(
    Section = "Fixed-effect coefficient",
    Outcome = "Observed vOTU richness",
    Term_or_contrast = .data$Term,
    Scale = "Log expected count",
    Estimate = as.numeric(
      .data[["Estimate"]]
    ),
    SE = as.numeric(
      .data[["Std. Error"]]
    ),
    CI_lower_unadjusted =
      .data[["Estimate"]] -
      wald_multiplier *
      .data[["Std. Error"]],
    CI_upper_unadjusted =
      .data[["Estimate"]] +
      wald_multiplier *
      .data[["Std. Error"]],
    Response_estimate =
      exp(.data[["Estimate"]]),
    Response_CI_lower_unadjusted =
      exp(
        .data[["Estimate"]] -
          wald_multiplier *
          .data[["Std. Error"]]
      ),
    Response_CI_upper_unadjusted =
      exp(
        .data[["Estimate"]] +
          wald_multiplier *
          .data[["Std. Error"]]
      ),
    Statistic = as.numeric(
      .data[["z value"]]
    ),
    Statistic_type = "Wald z-test",
    Numerator_df = 1,
    Denominator_df = Inf,
    P_unadjusted = as.numeric(
      .data[["Pr(>|z|)"]]
    ),
    P_adjusted = NA_real_,
    Adjustment_method =
      "No multiple-comparison adjustment",
    Notes = paste(
      "Exponentiated estimates are expected-count ratios;",
      "W3 and vaginal delivery are the reference levels."
    )
  )

shannon_fixed_raw <- summary(
  model_shannon_baby
)$coefficients |>
  as.data.frame() |>
  tibble::rownames_to_column(
    var = "Term"
  )

shannon_fixed_section <- shannon_fixed_raw |>
  dplyr::transmute(
    Section = "Fixed-effect coefficient",
    Outcome = "Shannon diversity",
    Term_or_contrast = .data$Term,
    Scale = "Shannon diversity units",
    Estimate = as.numeric(
      .data[["Estimate"]]
    ),
    SE = as.numeric(
      .data[["Std. Error"]]
    ),
    CI_lower_unadjusted =
      .data[["Estimate"]] -
      wald_multiplier *
      .data[["Std. Error"]],
    CI_upper_unadjusted =
      .data[["Estimate"]] +
      wald_multiplier *
      .data[["Std. Error"]],
    Statistic = as.numeric(
      .data[["t value"]]
    ),
    Statistic_type =
      "t-test with Satterthwaite degrees of freedom",
    Numerator_df = 1,
    Denominator_df = as.numeric(
      .data[["df"]]
    ),
    P_unadjusted = as.numeric(
      .data[["Pr(>|t|)"]]
    ),
    P_adjusted = NA_real_,
    Adjustment_method =
      "No multiple-comparison adjustment",
    Notes = paste(
      "W3 and vaginal delivery are",
      "the reference levels."
    )
  )


################################################################################
# RANDOM-EFFECT AND MODEL INFORMATION
################################################################################

observed_varcorr <- lme4::VarCorr(
  model_obs_baby
)

shannon_varcorr <- lme4::VarCorr(
  model_shannon_baby
)

observed_pair_variance <- as.numeric(
  observed_varcorr$cond$Pair[1, 1]
)

observed_pair_SD <- attr(
  observed_varcorr$cond$Pair,
  "stddev"
)[1]

shannon_pair_variance <- as.numeric(
  shannon_varcorr$Pair[1, 1]
)

shannon_pair_SD <- attr(
  shannon_varcorr$Pair,
  "stddev"
)[1]

shannon_residual_SD <- stats::sigma(
  model_shannon_baby
)

shannon_residual_variance <-
  shannon_residual_SD^2

model_information_section <- tibble::tibble(
  Section = "Model information",
  
  Outcome = c(
    "Observed vOTU richness",
    "Shannon diversity"
  ),
  
  Term_or_contrast = "Overall model",
  
  AIC = c(
    stats::AIC(model_obs_baby),
    stats::AIC(model_shannon_baby)
  ),
  
  BIC = c(
    stats::BIC(model_obs_baby),
    stats::BIC(model_shannon_baby)
  ),
  
  Log_likelihood = c(
    as.numeric(stats::logLik(model_obs_baby)),
    as.numeric(stats::logLik(model_shannon_baby))
  ),
  
  Deviance = c(
    stats::deviance(model_obs_baby),
    stats::deviance(model_shannon_baby)
  ),
  
  Residual_df = c(
    stats::df.residual(model_obs_baby),
    stats::df.residual(model_shannon_baby)
  ),
  
  Notes = c(
    paste(
      "Negative-binomial NB2 mixed model;",
      "delivery was included as a fixed effect",
      "and Pair as a random intercept."
    ),
    paste(
      "Gaussian linear mixed model;",
      "delivery was included as a fixed effect",
      "and Pair as a random intercept."
    )
  )
)


################################################################################
# FOR REPORTING SAMPLE-AVAILABILITY METRICS
################################################################################

observed_sample_section <- observed_month_counts |>
  dplyr::transmute(
    Section = "Sample availability",
    Outcome = "Observed vOTU richness",
    Term_or_contrast = paste0(
      "Month ",
      .data$Month
    ),
    Level_1 = .data$Month,
    N_samples_level_1 = .data$N_samples,
    N_infants_level_1 = .data$N_infants,
    Notes =
      "Numbers available for this outcome at this month."
  )

shannon_sample_section <- shannon_month_counts |>
  dplyr::transmute(
    Section = "Sample availability",
    Outcome = "Shannon diversity",
    Term_or_contrast = paste0(
      "Month ",
      .data$Month
    ),
    Level_1 = .data$Month,
    N_samples_level_1 = .data$N_samples,
    N_infants_level_1 = .data$N_infants,
    Notes =
      "Numbers available for this outcome at this month."
  )


################################################################################
# ESTIMATED MARGINAL MEANS
################################################################################

# These means are adjusted for delivery mode.

observed_emm_grid <- emmeans::emmeans(
  model_obs_baby,
  specs = ~ Months
)

shannon_emm_grid <- emmeans::emmeans(
  model_shannon_baby,
  specs = ~ Months
)

observed_emm_raw <- summary(
  observed_emm_grid,
  type = "response",
  infer = c(TRUE, FALSE)
) |>
  as.data.frame()

shannon_emm_raw <- summary(
  shannon_emm_grid,
  infer = c(TRUE, FALSE)
) |>
  as.data.frame()

observed_means_section <- observed_emm_raw |>
  dplyr::transmute(
    Section = "Predicted marginal mean",
    Outcome = "Observed vOTU richness",
    Term_or_contrast = paste0(
      "Month ",
      as.character(.data$Months)
    ),
    Level_1 = as.character(.data$Months),
    Scale = "Expected vOTU count",
    Estimate = as.numeric(.data$response),
    SE = as.numeric(.data$SE),
    CI_lower_unadjusted = as.numeric(
      .data[["asymp.LCL"]]
    ),
    CI_upper_unadjusted = as.numeric(
      .data[["asymp.UCL"]]
    ),
    Notes =
      "Estimated marginal mean adjusted for delivery mode."
  ) |>
  dplyr::left_join(
    observed_month_counts |>
      dplyr::rename(
        Level_1 = .data$Month,
        N_samples_level_1 = .data$N_samples,
        N_infants_level_1 = .data$N_infants
      ),
    by = "Level_1"
  )

shannon_means_section <- shannon_emm_raw |>
  dplyr::transmute(
    Section = "Predicted marginal mean",
    Outcome = "Shannon diversity",
    Term_or_contrast = paste0(
      "Month ",
      as.character(.data$Months)
    ),
    Level_1 = as.character(.data$Months),
    Scale = "Shannon diversity units",
    Estimate = as.numeric(.data$emmean),
    SE = as.numeric(.data$SE),
    CI_lower_unadjusted = as.numeric(
      .data[["lower.CL"]]
    ),
    CI_upper_unadjusted = as.numeric(
      .data[["upper.CL"]]
    ),
    Denominator_df = as.numeric(.data$df),
    Notes =
      "Estimated marginal mean adjusted for delivery mode."
  ) |>
  dplyr::left_join(
    shannon_month_counts |>
      dplyr::rename(
        Level_1 = .data$Month,
        N_samples_level_1 = .data$N_samples,
        N_infants_level_1 = .data$N_infants
      ),
    by = "Level_1"
  )


################################################################################
# HELPER FOR STANDARDISING EMMEANS CONTRAST OUTPUT
################################################################################

standardise_contrast_summary <- function(
    contrast_summary
) {
  
  contrast_data <- as.data.frame(
    contrast_summary
  )
  
  lower_column <- intersect(
    c("asymp.LCL", "lower.CL"),
    names(contrast_data)
  )[1]
  
  upper_column <- intersect(
    c("asymp.UCL", "upper.CL"),
    names(contrast_data)
  )[1]
  
  statistic_column <- intersect(
    c("z.ratio", "t.ratio"),
    names(contrast_data)
  )[1]
  
  if (
    is.na(lower_column) ||
    is.na(upper_column) ||
    is.na(statistic_column)
  ) {
    stop(
      "Could not identify the confidence-interval ",
      "or test-statistic columns in emmeans output."
    )
  }
  
  tibble::tibble(
    Contrast = as.character(
      contrast_data$contrast
    ),
    
    Estimate = as.numeric(
      contrast_data$estimate
    ),
    
    SE = as.numeric(
      contrast_data$SE
    ),
    
    Denominator_df = as.numeric(
      contrast_data$df
    ),
    
    CI_lower = as.numeric(
      contrast_data[[lower_column]]
    ),
    
    CI_upper = as.numeric(
      contrast_data[[upper_column]]
    ),
    
    Statistic = as.numeric(
      contrast_data[[statistic_column]]
    ),
    
    P_value = as.numeric(
      contrast_data$p.value
    )
  )
}


################################################################################
# ALL PAIRWISE MONTH COMPARISONS
################################################################################

# revpairwise gives later month minus earlier month,
# for example M4 - W3.

observed_pairwise_grid <- emmeans::contrast(
  observed_emm_grid,
  method = "revpairwise"
)

shannon_pairwise_grid <- emmeans::contrast(
  shannon_emm_grid,
  method = "revpairwise"
)

# Unadjusted results

observed_pairwise_unadjusted <-
  standardise_contrast_summary(
    summary(
      observed_pairwise_grid,
      infer = c(TRUE, TRUE),
      adjust = "none"
    )
  )

shannon_pairwise_unadjusted <-
  standardise_contrast_summary(
    summary(
      shannon_pairwise_grid,
      infer = c(TRUE, TRUE),
      adjust = "none"
    )
  )

# Tukey-adjusted results.
# Adjustment is across all 21 comparisons among seven months.

observed_pairwise_adjusted <-
  standardise_contrast_summary(
    summary(
      observed_pairwise_grid,
      infer = c(TRUE, TRUE),
      adjust = "tukey"
    )
  )

shannon_pairwise_adjusted <-
  standardise_contrast_summary(
    summary(
      shannon_pairwise_grid,
      infer = c(TRUE, TRUE),
      adjust = "tukey"
    )
  )


################################################################################
# HELPER FOR SPLITTING CONTRAST NAMES
################################################################################

split_contrast_levels <- function(
    contrast_names
) {
  
  contrast_parts <- strsplit(
    contrast_names,
    split = " - ",
    fixed = TRUE
  )
  
  tibble::tibble(
    Level_1 = vapply(
      contrast_parts,
      function(x) x[1],
      character(1)
    ),
    
    Level_2 = vapply(
      contrast_parts,
      function(x) x[2],
      character(1)
    )
  )
}


################################################################################
# HELPER FOR ADDING SAMPLE NUMBERS TO CONTRASTS
################################################################################

add_contrast_sample_counts <- function(
    contrast_table,
    model_data,
    month_counts
) {
  
  level_1_counts <- month_counts |>
    dplyr::rename(
      Level_1 = .data$Month,
      N_samples_level_1 = .data$N_samples,
      N_infants_level_1 = .data$N_infants
    )
  
  level_2_counts <- month_counts |>
    dplyr::rename(
      Level_2 = .data$Month,
      N_samples_level_2 = .data$N_samples,
      N_infants_level_2 = .data$N_infants
    )
  
  contrast_table <- contrast_table |>
    dplyr::left_join(
      level_1_counts,
      by = "Level_1"
    ) |>
    dplyr::left_join(
      level_2_counts,
      by = "Level_2"
    )
  
  contrast_table$N_infants_with_both <-
    mapply(
      FUN = function(first_month, second_month) {
        
        model_data |>
          dplyr::distinct(
            .data$Pair,
            .data$Months
          ) |>
          dplyr::mutate(
            Month = as.character(.data$Months)
          ) |>
          dplyr::filter(
            .data$Month %in% c(
              first_month,
              second_month
            )
          ) |>
          dplyr::count(
            .data$Pair,
            name = "N_months"
          ) |>
          dplyr::summarise(
            N = sum(.data$N_months == 2),
            .groups = "drop"
          ) |>
          dplyr::pull("N")
      },
      
      contrast_table$Level_1,
      contrast_table$Level_2
    )
  
  contrast_table
}


################################################################################
# OBSERVED-RICHNESS PAIRWISE TABLE
################################################################################

observed_contrast_levels <- split_contrast_levels(
  observed_pairwise_unadjusted$Contrast
)

observed_pairwise_section <-
  observed_pairwise_unadjusted |>
  dplyr::rename(
    Term_or_contrast = .data$Contrast,
    CI_lower_unadjusted = .data$CI_lower,
    CI_upper_unadjusted = .data$CI_upper,
    P_unadjusted = .data$P_value
  ) |>
  dplyr::left_join(
    observed_pairwise_adjusted |>
      dplyr::transmute(
        Term_or_contrast = .data$Contrast,
        CI_lower_adjusted = .data$CI_lower,
        CI_upper_adjusted = .data$CI_upper,
        P_adjusted = .data$P_value
      ),
    by = "Term_or_contrast"
  ) |>
  dplyr::bind_cols(
    observed_contrast_levels
  ) |>
  dplyr::mutate(
    Section = "Pairwise month contrast",
    Outcome = "Observed vOTU richness",
    Scale = "Log expected-count ratio",
    Response_estimate = exp(.data$Estimate),
    Response_CI_lower_unadjusted =
      exp(.data$CI_lower_unadjusted),
    Response_CI_upper_unadjusted =
      exp(.data$CI_upper_unadjusted),
    Response_CI_lower_adjusted =
      exp(.data$CI_lower_adjusted),
    Response_CI_upper_adjusted =
      exp(.data$CI_upper_adjusted),
    Statistic_type = "Wald z-test",
    Numerator_df = 1,
    Adjustment_method = paste(
      "Tukey adjustment across all 21",
      "pairwise comparisons among seven months"
    ),
    Notes = paste(
      "Response_estimate is the expected-richness ratio;",
      "values above 1 indicate higher richness",
      "at Level_1 than Level_2."
    )
  ) |>
  add_contrast_sample_counts(
    model_data = observed_data_baby,
    month_counts = observed_month_counts
  )


################################################################################
# SHANNON-DIVERSITY PAIRWISE TABLE
################################################################################

shannon_contrast_levels <- split_contrast_levels(
  shannon_pairwise_unadjusted$Contrast
)

shannon_pairwise_section <-
  shannon_pairwise_unadjusted |>
  dplyr::rename(
    Term_or_contrast = .data$Contrast,
    CI_lower_unadjusted = .data$CI_lower,
    CI_upper_unadjusted = .data$CI_upper,
    P_unadjusted = .data$P_value
  ) |>
  dplyr::left_join(
    shannon_pairwise_adjusted |>
      dplyr::transmute(
        Term_or_contrast = .data$Contrast,
        CI_lower_adjusted = .data$CI_lower,
        CI_upper_adjusted = .data$CI_upper,
        P_adjusted = .data$P_value
      ),
    by = "Term_or_contrast"
  ) |>
  dplyr::bind_cols(
    shannon_contrast_levels
  ) |>
  dplyr::mutate(
    Section = "Pairwise month contrast",
    Outcome = "Shannon diversity",
    Scale = "Difference in Shannon diversity",
    Statistic_type =
      "t-test with Satterthwaite degrees of freedom",
    Numerator_df = 1,
    Adjustment_method = paste(
      "Tukey adjustment across all 21",
      "pairwise comparisons among seven months"
    ),
    Notes = paste(
      "Positive estimates indicate higher Shannon diversity",
      "at Level_1 than Level_2."
    )
  ) |>
  add_contrast_sample_counts(
    model_data = shannon_data_baby,
    month_counts = shannon_month_counts
  )


################################################################################
# OBSERVED-RICHNESS DIAGNOSTICS
################################################################################

set.seed(123)

observed_simulated_residuals <-
  DHARMa::simulateResiduals(
    fittedModel = model_obs_baby,
    n = 1000,
    plot = FALSE
  )

observed_uniformity_test <-
  DHARMa::testUniformity(
    observed_simulated_residuals
  )

observed_dispersion_test <-
  DHARMa::testDispersion(
    observed_simulated_residuals
  )

observed_zero_inflation_test <-
  DHARMa::testZeroInflation(
    observed_simulated_residuals
  )

observed_outlier_test <-
  DHARMa::testOutliers(
    observed_simulated_residuals
  )

extract_test_statistic <- function(
    test_object
) {
  
  if (!is.null(test_object$statistic)) {
    return(
      as.numeric(test_object$statistic[1])
    )
  }
  
  if (!is.null(test_object$estimate)) {
    return(
      as.numeric(test_object$estimate[1])
    )
  }
  
  NA_real_
}

extract_test_p <- function(
    test_object
) {
  
  if (!is.null(test_object$p.value)) {
    return(
      as.numeric(test_object$p.value[1])
    )
  }
  
  NA_real_
}

observed_diagnostics_section <- tibble::tibble(
  Section = "Model diagnostic",
  Outcome = "Observed vOTU richness",
  
  Term_or_contrast = c(
    "DHARMa residual uniformity",
    "DHARMa dispersion",
    "DHARMa zero inflation",
    "DHARMa outliers",
    "Positive-definite Hessian",
    "Optimizer convergence code"
  ),
  
  Statistic = c(
    extract_test_statistic(
      observed_uniformity_test
    ),
    extract_test_statistic(
      observed_dispersion_test
    ),
    extract_test_statistic(
      observed_zero_inflation_test
    ),
    extract_test_statistic(
      observed_outlier_test
    ),
    as.numeric(
      isTRUE(model_obs_baby$sdr$pdHess)
    ),
    as.numeric(
      model_obs_baby$fit$convergence
    )
  ),
  
  P_unadjusted = c(
    extract_test_p(
      observed_uniformity_test
    ),
    extract_test_p(
      observed_dispersion_test
    ),
    extract_test_p(
      observed_zero_inflation_test
    ),
    extract_test_p(
      observed_outlier_test
    ),
    NA_real_,
    NA_real_
  ),
  
  Notes = c(
    "A large p-value provides no evidence of non-uniform residuals.",
    "A large p-value provides no evidence of residual over- or underdispersion.",
    "A large p-value provides no evidence of excess zeros.",
    "A large p-value provides no evidence of an unusual outlier frequency.",
    "A value of 1 indicates a positive-definite Hessian.",
    "A value of 0 indicates normal optimizer convergence."
  )
)


################################################################################
# SHANNON-DIVERSITY DIAGNOSTICS
################################################################################

shannon_standardised_residuals <-
  stats::residuals(model_shannon_baby) /
  stats::sigma(model_shannon_baby)

shannon_shapiro_test <- stats::shapiro.test(
  shannon_standardised_residuals
)

shannon_singular_fit <- lme4::isSingular(
  model_shannon_baby,
  tol = 1e-4
)

shannon_convergence_message <-
  model_shannon_baby@optinfo$conv$lme4$messages

if (is.null(shannon_convergence_message)) {
  shannon_convergence_note <-
    "No convergence warning was returned."
} else {
  shannon_convergence_note <- paste(
    shannon_convergence_message,
    collapse = "; "
  )
}

shannon_diagnostics_section <- tibble::tibble(
  Section = "Model diagnostic",
  Outcome = "Shannon diversity",
  
  Term_or_contrast = c(
    "Shapiro-Wilk residual normality",
    "Singular fit",
    "Maximum absolute standardised residual",
    "Convergence warning"
  ),
  
  Statistic = c(
    as.numeric(
      shannon_shapiro_test$statistic
    ),
    as.numeric(shannon_singular_fit),
    max(
      abs(shannon_standardised_residuals),
      na.rm = TRUE
    ),
    as.numeric(
      !is.null(shannon_convergence_message)
    )
  ),
  
  P_unadjusted = c(
    as.numeric(shannon_shapiro_test$p.value),
    NA_real_,
    NA_real_,
    NA_real_
  ),
  
  Notes = c(
    "A large p-value provides no evidence against normally distributed residuals.",
    "A value of 0 indicates that the model was not singular.",
    "Values larger than approximately 3 may indicate an influential observation.",
    shannon_convergence_note
  )
)


################################################################################
# COMBINE EVERYTHING INTO ONE TABLE
################################################################################

infant_alpha_statistics <- dplyr::bind_rows(
  model_information_section,
  observed_sample_section,
  shannon_sample_section,
  observed_omnibus_section,
  shannon_omnibus_section,
  observed_fixed_section,
  shannon_fixed_section,
  observed_means_section,
  shannon_means_section,
  observed_pairwise_section,
  shannon_pairwise_section,
  observed_diagnostics_section,
  shannon_diagnostics_section
) |>
  dplyr::mutate(
    Model_formula = dplyr::case_when(
      .data$Outcome == "Observed vOTU richness" ~
        paste(
          "Observed ~ Months + Delivery_binary",
          "+ (1 | Pair)"
        ),
      
      .data$Outcome == "Shannon diversity" ~
        paste(
          "Shannon ~ Months + Delivery_binary",
          "+ (1 | Pair)"
        ),
      
      TRUE ~
        NA_character_
    ),
    
    Model_distribution = dplyr::case_when(
      .data$Outcome == "Observed vOTU richness" ~
        "Negative binomial NB2 with log link",
      
      .data$Outcome == "Shannon diversity" ~
        "Gaussian with identity link",
      
      TRUE ~
        NA_character_
    ),
    
    N_model_observations = dplyr::case_when(
      .data$Outcome == "Observed vOTU richness" ~
        nrow(observed_data_baby),
      
      .data$Outcome == "Shannon diversity" ~
        nrow(shannon_data_baby),
      
      TRUE ~
        NA_integer_
    ),
    
    N_model_infants = dplyr::case_when(
      .data$Outcome == "Observed vOTU richness" ~
        dplyr::n_distinct(
          observed_data_baby$Pair
        ),
      
      .data$Outcome == "Shannon diversity" ~
        dplyr::n_distinct(
          shannon_data_baby$Pair
        ),
      
      TRUE ~
        NA_integer_
    ),
    
    Pair_random_intercept_variance =
      dplyr::case_when(
        .data$Outcome ==
          "Observed vOTU richness" ~
          observed_pair_variance,
        
        .data$Outcome ==
          "Shannon diversity" ~
          shannon_pair_variance,
        
        TRUE ~
          NA_real_
      ),
    
    Pair_random_intercept_SD =
      dplyr::case_when(
        .data$Outcome ==
          "Observed vOTU richness" ~
          observed_pair_SD,
        
        .data$Outcome ==
          "Shannon diversity" ~
          shannon_pair_SD,
        
        TRUE ~
          NA_real_
      ),
    
    Residual_variance =
      dplyr::case_when(
        .data$Outcome ==
          "Shannon diversity" ~
          shannon_residual_variance,
        
        TRUE ~
          NA_real_
      ),
    
    Residual_SD =
      dplyr::case_when(
        .data$Outcome ==
          "Shannon diversity" ~
          shannon_residual_SD,
        
        TRUE ~
          NA_real_
      ),
    
    Dispersion_parameter =
      dplyr::case_when(
        .data$Outcome ==
          "Observed vOTU richness" ~
          stats::sigma(model_obs_baby),
        
        TRUE ~
          NA_real_
      ),
    
    Month_reference = "W3",
    Delivery_reference = "Vaginal"
  ) |>
  dplyr::select(
    dplyr::any_of(
      c(
        "Section",
        "Outcome",
        "Term_or_contrast",
        "Level_1",
        "Level_2",
        "Scale",
        "Estimate",
        "SE",
        "CI_lower_unadjusted",
        "CI_upper_unadjusted",
        "CI_lower_adjusted",
        "CI_upper_adjusted",
        "Response_estimate",
        "Response_CI_lower_unadjusted",
        "Response_CI_upper_unadjusted",
        "Response_CI_lower_adjusted",
        "Response_CI_upper_adjusted",
        "Statistic",
        "Statistic_type",
        "Numerator_df",
        "Denominator_df",
        "P_unadjusted",
        "P_adjusted",
        "Adjustment_method",
        "N_samples_level_1",
        "N_infants_level_1",
        "N_samples_level_2",
        "N_infants_level_2",
        "N_infants_with_both",
        "N_model_observations",
        "N_model_infants",
        "Pair_random_intercept_variance",
        "Pair_random_intercept_SD",
        "Residual_variance",
        "Residual_SD",
        "Dispersion_parameter",
        "AIC",
        "BIC",
        "Log_likelihood",
        "Deviance",
        "Residual_df",
        "Model_formula",
        "Model_distribution",
        "Month_reference",
        "Delivery_reference",
        "Notes"
      )
    )
  )
################################################################################
# EXPORT COMPLETE TABLES
################################################################################

readr::write_tsv(
  infant_alpha_statistics,
  "infant_alpha_diversity_delivery_adjusted_complete_statistics.tsv",
  na = ""
)





###############################################################################
###############################################################################
# MATERNAL ALPHA-DIVERSITY STATISTICS TABLE- OVERALL
###############################################################################

obs_mother_type3 <- car::Anova(
  model_obs_mother,
  type = "III"
)

shannon_mother_type3 <- stats::anova(
  model_shannon_mother,
  type = 3,
  ddf = "Satterthwaite"
)

obs_mother_vc <- VarCorr(model_obs_mother)
shannon_mother_vc <- VarCorr(model_shannon_mother)

maternal_alpha_statistics <- tibble::tibble(
  Population = "Mother",
  
  Outcome = c(
    "Observed vOTU richness",
    "Shannon diversity"
  ),
  
  Model = c(
    "Negative-binomial GLMM",
    "Linear LMM"
  ),
  
  Formula = c(
    "Observed ~ Months + (1 | Pair)",
    "Shannon ~ Months + (1 | Pair)"
  ),
  
  Test = c(
    "Type III Wald chi-square",
    "Type III F-test with Satterthwaite df"
  ),
  
  Test_statistic = c(
    as.numeric(
      obs_mother_type3["Months", "Chisq"]
    ),
    as.numeric(
      shannon_mother_type3["Months", "F value"]
    )
  ),
  
  Numerator_df = c(
    as.numeric(
      obs_mother_type3["Months", "Df"]
    ),
    as.numeric(
      shannon_mother_type3["Months", "NumDF"]
    )
  ),
  
  Denominator_df = c(
    NA_real_,
    as.numeric(
      shannon_mother_type3["Months", "DenDF"]
    )
  ),
  
  P_value = c(
    as.numeric(
      obs_mother_type3["Months", "Pr(>Chisq)"]
    ),
    as.numeric(
      shannon_mother_type3["Months", "Pr(>F)"]
    )
  ),
  
  N_observations = c(
    nobs(model_obs_mother),
    nobs(model_shannon_mother)
  ),
  
  N_mothers = dplyr::n_distinct(
    mother_data$Pair
  ),
  
  Pair_random_intercept_variance = c(
    as.numeric(
      obs_mother_vc$cond$Pair[1, 1]
    ),
    as.numeric(
      shannon_mother_vc$Pair[1, 1]
    )
  ),
  
  Residual_variance = c(
    NA_real_,
    sigma(model_shannon_mother)^2
  ),
  
  Dispersion_parameter = c(
    summary(model_obs_mother)$sigma,
    NA_real_
  ),
  
  Notes = "Overall time-point effect; no multiple-comparison adjustment applies."
)

print(
  maternal_alpha_statistics,
  width = Inf
)

readr::write_tsv(
  maternal_alpha_statistics,
  "maternal_alpha_diversity_statistics.tsv"
)

############################################PERMANOVA AND BETA DISPERSION##########################
#Betadiversity dispersion test
dispersion_test_baby <- betadisper(dist_matrix_baby, metadata_baby$Months)#Line 320
set.seed(123)
permutest(dispersion_test_baby,permutations = permute::how(nperm = 999, blocks = metadata_baby$Pair))
tukey_disp <- TukeyHSD(dispersion_test_baby)
print(tukey_disp)
dispersion_test_mother <- betadisper(dist_matrix_mother, metadata_mother$Months)
set.seed(123)
permutest(dispersion_test_mother,permutations = permute::how(nperm = 999, blocks = metadata_mother$Pair))
tukey_disp <- TukeyHSD(dispersion_test_mother)
print(tukey_disp)
########### permanova#####
# Run PERMANOVA with Months as the grouping factor for baby
set.seed(123)
adonis_result_baby <- adonis2(dist_matrix_baby ~ Months, data = metadata_baby, permutations = 999,strata = metadata_baby$Pair)
print(adonis_result_baby)
library(pairwiseAdonis)
set.seed(123)
pairwise_result <- pairwise.adonis2(dist_matrix_baby ~ Months, data = metadata_baby, nperm = 999,strata ="Pair")
print(pairwise_result)
#For p.value adjustment FDR corrections Extract all pairwise results (excluding $parent_call and $p.adjusted)
results_list <- pairwise_result[!names(pairwise_result) %in% c("parent_call", "p.adjusted")]
# Extract p-values and comparisons
pair_names <- names(results_list)
pvals <- sapply(results_list, function(x) x["Model", "Pr(>F)"])
#Apply FDR correction
pvals_fdr <- p.adjust(pvals, method = "fdr")
#Combine into a data frame
pairwise_df <- data.frame(
  Comparison = pair_names,
  p.value = pvals,
  p.adjusted = pvals_fdr,
  row.names = NULL
)
# View result
print(pairwise_df)

library(dplyr)
library(purrr)
library(tibble)

# Identify the pairwise result elements
result_names <- names(pairwise_result)
result_names <- result_names[grepl("_vs_", result_names)]

pairwise_full_table <- map_dfr(
  result_names,
  function(comparison) {
    
    # PERMANOVA table for this comparison
    result_table <- as.data.frame(
      pairwise_result[[comparison]]
    )
    
    # First row contains the month effect
    result_row <- result_table[1, , drop = FALSE]
    
    # Obtain the two compared months
    compared_months <- strsplit(
      comparison,
      "_vs_",
      fixed = TRUE
    )[[1]]
    
    month_1 <- compared_months[1]
    month_2 <- compared_months[2]
    
    comparison_metadata <- metadata_baby %>%
      filter(as.character(Months) %in% compared_months)
    
    # Number of infants sampled at both months
    n_infants_with_both <- comparison_metadata %>%
      distinct(Pair, Months) %>%
      dplyr::count(Pair, name = "N_months") %>%
      dplyr::summarise(
        N = sum(N_months == 2)
      ) %>%
      pull(N)
    
    tibble(
      Comparison = paste(month_1, "vs", month_2),
      
      Month_1 = month_1,
      Month_2 = month_2,
      
      N_samples_month_1 =
        sum(as.character(comparison_metadata$Months) == month_1),
      
      N_samples_month_2 =
        sum(as.character(comparison_metadata$Months) == month_2),
      
      N_infants_month_1 =
        n_distinct(
          comparison_metadata$Pair[
            as.character(comparison_metadata$Months) == month_1
          ]
        ),
      
      N_infants_month_2 =
        n_distinct(
          comparison_metadata$Pair[
            as.character(comparison_metadata$Months) == month_2
          ]
        ),
      
      N_infants_with_both = n_infants_with_both,
      
      Df = as.numeric(result_row$Df),
      Sum_of_squares = as.numeric(result_row$SumOfSqs),
      R2 = as.numeric(result_row$R2),
      Pseudo_F = as.numeric(result_row$F),
      P_raw = as.numeric(result_row$`Pr(>F)`)
    )
  }
) %>%
  mutate(
    P_FDR = p.adjust(P_raw, method = "BH"),
    FDR_significant = P_FDR < 0.05
  )

pairwise_full_table
write.table(
  pairwise_full_table,
  "Supplementary_Fig3_infant_pairwise_PERMANOVA.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

################################################################
# Run PERMANOVA with Months as the grouping factor for Mothers
set.seed(123)
adonis_result_mother <- adonis2(dist_matrix_mother ~ Months, data = metadata_mother, permutations = 999,strata = metadata_mother$Pair)
print(adonis_result_mother)
set.seed(123)
pairwise_result_mother <- pairwise.adonis2(dist_matrix_mother ~ Months, data = metadata_mother, nperm = 999,strata ="Pair")
print(pairwise_result_mother)#

#For p.value adjustment FDR corrections Extract all pairwise results (excluding $parent_call and $p.adjusted)
results_list <- pairwise_result_mother[!names(pairwise_result_mother) %in% c("parent_call", "p.adjusted")]
# Extract p-values and comparisons
pair_names <- names(results_list)
pvals <- sapply(results_list, function(x) x["Model", "Pr(>F)"])
#Apply FDR correction
pvals_fdr <- p.adjust(pvals, method = "fdr")
#Combine into a data frame
pairwise_df <- data.frame(
  Comparison = pair_names,
  p.value = pvals,
  p.adjusted = pvals_fdr,
  row.names = NULL
)
# View result
print(pairwise_df)

library(dplyr)
library(purrr)
library(tibble)

# Identify the pairwise result elements
result_names <- names(pairwise_result_mother)
result_names <- result_names[grepl("_vs_", result_names)]

pairwise_full_table <- map_dfr(
  result_names,
  function(comparison) {
    
    # PERMANOVA table for this comparison
    result_table <- as.data.frame(
      pairwise_result_mother[[comparison]]
    )
    
    # First row contains the month effect
    result_row <- result_table[1, , drop = FALSE]
    
    # Obtain the two compared months
    compared_months <- strsplit(
      comparison,
      "_vs_",
      fixed = TRUE
    )[[1]]
    
    month_1 <- compared_months[1]
    month_2 <- compared_months[2]
    
    comparison_metadata <- metadata_mother %>%
      filter(as.character(Months) %in% compared_months)
    
    # Number of infants sampled at both months
    n_mother_with_both <- comparison_metadata %>%
      distinct(Pair, Months) %>%
      dplyr::count(Pair, name = "N_months") %>%
      dplyr::summarise(
        N = sum(N_months == 2)
      ) %>%
      pull(N)
    
    tibble(
      Comparison = paste(month_1, "vs", month_2),
      
      Month_1 = month_1,
      Month_2 = month_2,
      
      N_samples_month_1 =
        sum(as.character(comparison_metadata$Months) == month_1),
      
      N_samples_month_2 =
        sum(as.character(comparison_metadata$Months) == month_2),
      
      N_mother_month_1 =
        n_distinct(
          comparison_metadata$Pair[
            as.character(comparison_metadata$Months) == month_1
          ]
        ),
      
      N_mother_month_2 =
        n_distinct(
          comparison_metadata$Pair[
            as.character(comparison_metadata$Months) == month_2
          ]
        ),
      
      N_mother_with_both = n_mother_with_both,
      
      Df = as.numeric(result_row$Df),
      Sum_of_squares = as.numeric(result_row$SumOfSqs),
      R2 = as.numeric(result_row$R2),
      Pseudo_F = as.numeric(result_row$F),
      P_raw = as.numeric(result_row$`Pr(>F)`)
    )
  }
) %>%
  mutate(
    P_FDR = p.adjust(P_raw, method = "BH"),
    FDR_significant = P_FDR < 0.05
  )

pairwise_full_table
write.table(
  pairwise_full_table,
  "Supplementary_Fig3_mother_pairwise_PERMANOVA.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

##############################
library(viridis)
library(dplyr)
library(ggplot2)
library(vegan)
library(pairwiseAdonis)
virome_changes <-  subset_samples(PEARL)
virome_changes <- prune_samples(sample_sums(virome_changes) > 0, virome_changes)
# PLOTS 1. Ensure `Type` includes both Baby and Mother
Type_levels <- unique(virome_changes@sam_data$Type)  # Get actual Type values
Type_levels <- c("Baby", "Mother")  # Set explicit levels to force inclusion

# Ensure `Type` is a factor with correct levels
virome_changes@sam_data$Type <- factor(virome_changes@sam_data$Type, levels = Type_levels)

# Perform NMDS ordination on the full dataset (NOT a subset)
ordination_nmds <- ordinate(virome_changes, method = "NMDS", distance = "bray")


# Fixed Color Palette for `Type` (Baby vs. Mother)
type_colors <- c("Baby" = "red1", "Mother" = "cyan4")  

# Define fixed shapes for each Month (ensuring they all have valid shapes)
month_shapes <- c("T1" = 15, "T2" = 16, "T3" = 17, "B" = 18, "W1" = 8, "W3" = 9, 
                  "M4" = 21, "M8" = 22, "M12" = 23, "M16" = 24, "M20" = 25, "M24" = 7)  

# Ensure Both Baby & Mother Appear in the Ellipse
fig2B <- plot_ordination(virome_changes, ordination_nmds, color = "Pair", shape = "Months") + 
  geom_point(aes(fill = Type, shape = Months, color = Pair), size = 3, alpha = 0.7) +  
  scale_shape_manual(values = month_shapes) +  # Assign valid shapes
  geom_point(size = 3) +                           
  
  # Fix Ellipse for Both Baby & Mother
  stat_ellipse(aes(group = Type, fill = Type), 
               geom = "polygon", 
               alpha = 0.25, 
               color = "black", linetype = "dashed",  # Dashed black outline for ellipses
               type = "t", 
               level = 0.95) +  
  
  # Use Color Scale for Baby & Mother
  scale_fill_manual(values = type_colors, name = "Type") +  
  
  # Restore Pair Legend
  scale_color_manual(values = c(
    "A" = "red",  
    "B" = "#377EB8",  
    "C" = "#4DAF4A",  
    "D" = "#984EA3",  
    "E" = "#FF7F00",  
    "F" = "#FFFF33",  
    "G" = "darkblue",
    "H" = "#ff1493",  
    "I" = "#F781BF",  
    "J" = "blue",  
    "K" = "red4",
    "L" = "green",
    "M" = "magenta",
    "N" = "cyan",
    "O" = "steelblue4"
  ), name = "Pair ID") +
  
  # Merge Shape and Color for Months in One Legend
  guides(
    color = guide_legend(title = "Pair ID"),
    fill = guide_legend(title = "Type"),  # Merge shape & color for Type (Baby vs. Mother)
    shape = guide_legend(title = "Months") # Shapes for Months
    # Separate legend for Pairs
  ) +
  
  # 🏷️ Improve Layout
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 20, angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 20),
    axis.title.x = element_text(size = 24),
    axis.title.y = element_text(size = 24),
    legend.title = element_text(size = 15, face = "bold"),
    legend.text = element_text(size = 14),
    plot.title = element_text(size = 0, face = "bold", hjust = 0.5)
  )

# Print the plot
print(fig2B)
############################################################################################
library(phyloseq)
library(ggplot2)
library(viridis)
library(ggnewscale)
library(tidyr)
library(dplyr)
library(magrittr)
## ── patidyr## ── palettes & shapes ────────────────────────────────────────────────────────
month_levels   <- c("M4","M8","M12","M16","M20","M24")#W3 has just 2 samples and ignored
purple_palette <- setNames(
  colorRampPalette(c("steelblue","mediumpurple","orchid4"))(length(month_levels)),
  month_levels
)
month_shapes <- c("M4"=8,"M8"=22,"M12"=23,"M16"=24,"M20"=25,"M24"=20)  # circle reused
pair_colors <- c(
  "A"="red","B"="#377EB8","C"="#4DAF4A","D"="#984EA3","E"="#FF7F00",
  "F"="#FFFF33","G"="darkblue","H"="black","I"="#F781BF","J"="blue",
  "K"="red4","L"="green","M"="magenta","N"="cyan","O"="steelblue4"
)

## ── subset Baby samples & ordination ─────────────────────────────────────────
baby <- PEARL %>%
  subset_samples(Type == "Baby") %>%
  prune_samples(sample_sums(.) > 0, .) %>%
  subset_samples(Months %in% month_levels)

sample_data(baby)$Months <- factor(sample_data(baby)$Months, levels = month_levels)


## add variable stroke thickness (only M24 is thick)
sample_data(baby)$MonthStroke <- ifelse(sample_data(baby)$Months == "M24", 1.4, 0.7)
ord_nmds <- ordinate(baby, method = "NMDS", distance = "bray")

## ── plot ─────────────────────────────────────────────────────────────────────
fig2C <- plot_ordination(baby, ord_nmds, shape = "Months") +
  
  ## points
  geom_point(
    aes(fill = Pair, colour = Pair, stroke = MonthStroke),
    size = 3.2
  ) +
  scale_colour_manual(values = pair_colors, name = "Pair ID") +      # Pair legend
  scale_fill_manual(values = pair_colors, guide = "none") +       # hide fill legend
  scale_shape_manual(values = month_shapes, name = "Months") +
  
  ## second colour scale for ellipses
  new_scale_colour() +
  stat_ellipse(
    aes(group = Months, colour = Months),
    geom = "path", linetype = "solid", size = 1, level = .95
  ) +
  scale_colour_manual(values = purple_palette, name = "Months") +     # show ellipse legend
  
  ## override Months legend to show dashed line + thick stroke for M24
  guides(
    shape = guide_legend(
      title = "Months",
      override.aes = list(
        shape = unname(month_shapes),
        colour = purple_palette,
        fill = "white",
        size = 3
      ),
      order = 1
    ),
    colour = guide_legend(   # ellipse color line
      title = "Months",
      override.aes = list(
        linetype = "solid",
        size = 1.5
      ),
      order = 1
    )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.title   = element_text(size = 12),
    plot.title   = element_text(size = 12, face = "bold", hjust = .5),
    legend.title = element_text(size = 12, face = "bold")
  )

print(fig2C)

###############################################################################
# Mothers – Beta-diversity over time #T1 has just 2 samples so not used
###############################################################################
library(phyloseq)
library(ggplot2)
library(viridis)
library(ggnewscale)

## 1 ─ palettes & shapes -------------------------------------------------------
month_levels   <- c("T2","T3","B","W1","W3","M4")#T1 had 2 samples ignored
purple_palette <- setNames(
  colorRampPalette(c("steelblue","mediumpurple","orchid4"))(length(month_levels)),
  month_levels
)

## re-use circle for M4 but thicken its outline
month_shapes  <- c("T2"=21,"T3"=22,"B"=23,"W1"=24,"W3"=25,"M4"=8)
month_stroke  <- c("T2"=.6,"T3"=.6,"B"=.6,"W1"=.6,"W3"=.6,"M4"=1.2)

pair_colors <- c(
  "A"="red","B"="#377EB8","C"="#4DAF4A","D"="#984EA3","E"="#FF7F00",
  "F"="#FFFF33","G"="darkblue","H"="black","I"="#F781BF","J"="blue",
  "K"="red4","L"="green","M"="magenta","N"="cyan","O"="steelblue4"
)

## 2 ─ subset Mother samples & ordination -------------------------------------
library(magrittr)   # or just load dplyr/phyloseq which re-export %>%
moms <- PEARL %>%                               # start with the full object
  subset_samples(Type == "Mother") %>%          # keep mothers only
  prune_samples(sample_sums(.) > 0, .) %>%      # drop empty libraries
  subset_samples(Months %in% month_levels & Months != "T1")  # filter months
sample_data(moms)$Months <- factor(sample_data(moms)$Months, levels = month_levels)



## attach the variable outline width
sample_data(moms)$MonthStroke <- month_stroke[ sample_data(moms)$Months ]
ord_nmds_mother <- ordinate(moms, method = "NMDS", distance = "bray")
## 3 ─ plot -------------------------------------------------------------------
fig2D <- plot_ordination(moms, ord_nmds_mother, shape = "Months") +
  # points: fill/shape = Months, outline colour = Pair, stroke varies
  geom_point(
    aes(fill = Pair, colour = Pair, stroke = MonthStroke),
    size = 3.2, alpha = .83
  ) +
  scale_colour_manual(values = pair_colors, name = "Pair ID") +   # Pair legend
  scale_fill_manual(values = pair_colors, guide = "none") +    # hide fill legend
  scale_shape_manual(values = month_shapes,  name = "Months") +   # shape legend
  
  # new colour scale for ellipses so they don't inherit Pair colours
  new_scale_colour() +
  stat_ellipse(
    aes(group = Months, colour = Months),
    geom     = "path",
    linetype = "solid",
    size     = 1,
    level    = .95
  ) +
  scale_colour_manual(values = purple_palette, guide = "none") +  # no extra legend
  
  # customise the Months legend to show dashed line + correct stroke widths
  ## override Months legend to show dashed line + thick stroke for M24
  guides(
    shape = guide_legend(
      title = "Months",
      override.aes = list(
        shape = unname(month_shapes),
        colour = purple_palette,
        fill = "white",
        size = 3
      ),
      order = 1
    ),
    colour = guide_legend(   # ellipse color line
      title = "Months",
      override.aes = list(
        linetype = "solid",
        size = 1.5
      ),
      order = 1
    )
    ## Pair ID legend (order 2) comes from scale_colour_manual above
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.title   = element_text(size = 18),
    plot.title   = element_text(size = 18, face = "bold", hjust = .5),
    legend.title = element_text(size = 16, face = "bold")
  )

print(fig2D)

#############################################################################################
PEARL_baby <- subset_samples(PEARL, Type == "Baby" & !Months =="W3") # Just 2 samples in W3
PEARL_baby <- prune_samples(sample_sums(PEARL_baby) > 0, PEARL_baby)
PEARL_baby <- prune_taxa(taxa_sums(PEARL_baby) > 0, PEARL_baby)
dist_matrix_baby <- phyloseq::distance(PEARL_baby, method = "bray")
# Extract metadata
metadata_baby <- as(sample_data(PEARL_baby), "data.frame")
# Ensure row names match the distance matrix
valid_samples <- rownames(as.matrix(dist_matrix_baby))
metadata_baby <- metadata_baby[valid_samples, , drop = FALSE]
# Check metadata structure
print(dim(metadata_baby))
#Betadispersion Baby
dispersion_test_baby <- betadisper(dist_matrix_baby, metadata_baby$Months) 
#Order months chronologically
disp_df <- data.frame(
  Distance = dispersion_test_baby$distances,
  Month = dispersion_test_baby$group
  )
month_levels <- c("M4", "M8", "M12", "M16", "M20", "M24")
disp_df$Month <- factor(disp_df$Month, levels = month_levels)

fig2E <- ggplot(disp_df, aes(x = Month, y = Distance)) +
geom_boxplot(fill = "red1", color = "black", alpha = 0.7) +
geom_jitter(width = 0.2, alpha = 0.5) +
theme_minimal(base_size = 14) +
  labs(
    title = "Beta Diversity Dispersion Across Months (Baby Samples)",
    x = "Month",
    y = "Distance to spatial median (Bray-Curtis)"
    )
#############################################################################################
PEARL_mother <- subset_samples(PEARL, Type == "Mother" & !Months=="T1") # T1 has just 2 samples 
# Remove empty samples (no reads)
PEARL_mother <- prune_samples(sample_sums(PEARL_mother) > 0, PEARL_mother)
# Remove taxa that are completely absent
PEARL_mother <- prune_taxa(taxa_sums(PEARL_mother) > 0, PEARL_mother)
# Compute Bray-Curtis distance matrix
dist_matrix_mother <- phyloseq::distance(PEARL_mother, method = "bray")
# Extract metadata
metadata_mother <- as(sample_data(PEARL_mother), "data.frame")
# Ensure row names match the distance matrix
valid_samples_mother <- rownames(as.matrix(dist_matrix_mother))
metadata_mother <- metadata_mother[valid_samples_mother, , drop = FALSE]
# Check metadata structure
print(dim(metadata_mother))
#Order months chronologically
month_levels <- c( "T2", "T3", "B", "W1", "W3", "M4")
dispersion_test_mother <- betadisper(dist_matrix_mother, metadata_mother$Months)
# Visualize dispersion differences using a boxplot
dispersion_df <- data.frame(
  DistanceToCentroid = dispersion_test_mother$distances,
  Month = dispersion_test_mother$group
)

dispersion_df$Month <- factor(dispersion_test_mother$group, levels = month_levels)
fig2F<- ggplot(dispersion_df, aes(x = Month, y = DistanceToCentroid)) +
  geom_boxplot(fill = "cyan4", alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.4, color = "black") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_text(face = "bold")
) +
  labs(
   title = "Beta Diversity Dispersion (PERMDISP) - Mothers",
   x = "Month",
   y = "Distance to spatial median (Bray-Curtis)"
  )



###############################################################################################################################################

#######################################################################################################
library(viridis)
library(phyloseq)
otu_long <- psmelt(PEARL)
# Verify structure
print(head(otu_long))

bubble_data <- otu_long %>%
  group_by(OTU, Months, GN_Realm, Pair, Type) %>%
  summarise_at(vars(Abundance), list(~sum(., na.rm = TRUE))) %>%
  ungroup()
########################################################SUPPLEMENTARY FIG -4 EARLY HOSTS###############
library(dplyr)
library(ggplot2)
library(viridis)
library(stringr)

# -----------------------------
# SETTINGS
# -----------------------------
early_months <- c("W3","M4")
month_order  <- c("T1","T2","T3","B","W1","W3","M4","M8","M12","M16","M20","M24")

# -----------------------------
# HOST MAP read_excel("~/V1_Minor revised_Supplementary_tables_revised.xlsx", sheet = "S2-Taxonomy")
# -----------------------------
recent_UHGV_ammended_taxonomy <- read_excel("~/V1_Minor revised_Supplementary_tables_revised.xlsx", sheet = "S2-Taxonomy")

host_map <- as.data.frame(recent_UHGV_ammended_taxonomy) %>%
  mutate(
    vOTU = genome_id,
    Host_Label = coalesce(Final_Host_Family, ICTV_Broad_Host_Domain)#For figure purpose used genus level info, where not available MAG derived genus level info used, and if thats not available, ICTV broad host is used.
  ) %>%
  select(vOTU, Host_Label)

# -----------------------------
# INFANT W3/M4 RECORDS WITH HOSTS
# -----------------------------
inf_early <- bubble_data %>%
  filter(Type == "Baby", Abundance > 0, Months %in% early_months) %>%
  left_join(host_map, by = c("OTU" = "vOTU")) %>%
  filter(!is.na(Host_Label),
         !str_detect(tolower(Host_Label), "unclassified"),
         !str_detect(tolower(Host_Label), "not available")) %>%
  mutate(
    Months = factor(trimws(Months), levels = month_order),
    Host_Label = str_to_sentence(Host_Label)  # sentence case
  ) %>%
  select(Pair, Months, OTU, Host_Label) %>%
  distinct()

# -----------------------------
# UNIQUE vOTUs PER HOST × MONTH
# -----------------------------
host_counts <- inf_early %>%
  group_by(Host_Label, Months) %>%
  summarise_at(vars(OTU), ~ n_distinct(.)) %>%
  rename_at(vars(OTU), ~ "unique_vOTUs") %>%
  ungroup()

# Order hosts by total across W3+M4
host_order <- host_counts %>%
  group_by(Host_Label) %>%
  summarise_at(vars(unique_vOTUs), ~ sum(.)) %>%
  arrange(desc(unique_vOTUs)) %>%
  pull(Host_Label)

plot_df <- host_counts %>%
  mutate(
    Months = factor(as.character(Months), levels = early_months),
    Host_Label = factor(Host_Label, levels = host_order)
  )

# -----------------------------
# HEATMAP
# -----------------------------
ggplot(plot_df, aes(x = Months, y = Host_Label, fill = unique_vOTUs)) +
  geom_tile(color = "grey85") +
  scale_fill_viridis_c(name = "Unique vOTUs") +
  labs(
    title = "Infant virome hosts at early timepoints (W3 & M4)",
    x = "Month", y = "Predicted host"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(face = "italic")  # italic labels
  )

###################To put in paper, how many early vOTUs and how many hosts ?
library(dplyr)
library(stringr)

# -----------------------------
# SETTINGS
# -----------------------------
early_months <- c("W3","M4")
month_order  <- c("T1","T2","T3","B","W1","W3","M4","M8","M12","M16","M20","M24")

# -----------------------------
# HOST MAP (ensure 1 row per vOTU)
# -----------------------------

host_map <- as.data.frame(recent_UHGV_ammended_taxonomy) %>%
  mutate(
    vOTU       = genome_id,
    Host_Label = coalesce(Final_Host_Family, ICTV_Broad_Host_Domain)#Iphop family level prediction is most reliable, where iphop prediction not available Broad host domain is used
  ) %>%
  select(vOTU, Host_Label) %>%
  distinct(vOTU, .keep_all = TRUE)

# -----------------------------
# 1) ALL INFANT vOTUs AT W3/M4 (NO HOST FILTER)
# -----------------------------
early_votus_all <- bubble_data %>%
  filter(Type == "Baby", Abundance > 0, Months %in% early_months) %>%
  select(Pair, Months, OTU) %>%
  distinct() %>%
  mutate(Months = factor(Months, levels = month_order))

# overall unique vOTUs across W3+M4
votu_totals_overall <- early_votus_all %>%
  summarise_at(vars(OTU), ~ n_distinct(.)) %>%
  rename_at(vars(OTU), ~ "total_unique_vOTUs")

# per-month unique vOTUs
votu_per_month <- early_votus_all %>%
  group_by(Months) %>%
  summarise_at(vars(OTU), ~ n_distinct(.)) %>%
  rename_at(vars(OTU), ~ "unique_vOTUs") %>%
  ungroup()

print(votu_totals_overall)
print(votu_per_month)

# -----------------------------
# 2) HOST COUNTS (ONLY AMONG KNOWN/VALID HOSTS)
# -----------------------------
early_with_hosts <- early_votus_all %>%
  left_join(host_map, by = c("OTU" = "vOTU")) %>%
  mutate(
    Host_Label_clean = Host_Label %>%
      str_replace_all("_", " ") %>%
      str_to_sentence()
  )
#########################

# overall unique hosts across W3+M4 (exclude unknowns/unclassified)
host_totals_overall <- early_with_hosts %>%
  filter(!is.na(Host_Label_clean),
         !str_detect(tolower(Host_Label_clean), "unclassified"),
         !str_detect(tolower(Host_Label_clean), "not available"),
         Host_Label_clean != "") %>%
  summarise_at(vars(Host_Label_clean), ~ n_distinct(.)) %>%
  rename_at(vars(Host_Label_clean), ~ "total_unique_hosts")

# per-month unique hosts (same exclusions)
host_per_month <- early_with_hosts %>%
  filter(!is.na(Host_Label_clean),
         !str_detect(tolower(Host_Label_clean), "unclassified"),
         !str_detect(tolower(Host_Label_clean), "not available"),
         Host_Label_clean != "") %>%
  group_by(Months) %>%
  summarise_at(vars(Host_Label_clean), ~ n_distinct(.)) %>%
  rename_at(vars(Host_Label_clean), ~ "unique_hosts") %>%
  ungroup()

print(host_totals_overall)
print(host_per_month)
###########################Supplementary Fig 5- Bracken Abundance ###############
# ── libraries ───────────────────────────────────────────────
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(grDevices)     # for palette.colors()
})

# ── parameters ──────────────────────────────────────────────
top_N   <- 50                    # show 50 most abundant genera
infile  <- file.choose()               # interactively pick all_bracken_long_unified.tsv
out_png <- "genus_stacked_unified.png" # output plot file

# ── 1. read table & add Genus column ────────────────────────
long <- read_tsv(infile, show_col_types = FALSE) %>%
  mutate(
    new_est_reads = as.numeric(gsub(",", "", New_est_reads)),   # ensure numeric
    Genus         = str_extract(TaxName, "^[A-Za-z0-9_]+")      # first token
  ) %>%
  filter(!is.na(Genus))         # <-- remove rows where genus extraction failed

# 1. Create unified_frac: per-sample share of all classified reads
long <- long %>%
  group_by(Sample) %>%
  mutate(unified_frac = New_est_reads / sum(New_est_reads,na.rm=TRUE)) %>%
  ungroup()

# ── 2. aggregate unified fractions to genus per sample ─────
genus <- long %>% 
  group_by(Sample, Genus) %>% 
  summarise_at(
    vars(unified_frac),          # columns to summarise
    ~ sum(., na.rm = TRUE)       # summarising function
  ) %>% 
  ungroup()                      # equivalent to `.groups = "drop"`

# ── 3. keep TOP N genera; others → "Other" ──────────────────
top_genera <- genus %>% 
  group_by(Genus) %>% 
  summarise_at(                     # <─ superseded but still available
    vars(unified_frac),             # column(s) to summarise
    ~ mean(., na.rm = TRUE)         # summary function
  ) %>% 
  mutate(meanFrac = unified_frac) %>%   # give the new column a friendly name
  arrange(desc(meanFrac)) %>% 
  slice_head(n = top_N) %>%            # keep the first `top_N` genera
  pull(Genus)                           # return just the Genus vector

summarise_atgenus <- genus %>% 
  mutate(
    Genus = ifelse(Genus %in% top_genera, Genus, "Other")  # collapse low-abundance genera
  ) %>% 
  group_by(Sample, Genus) %>% 
  summarise_at(                       # ← superseded but still supported
    vars(unified_frac),               # column(s) to reduce
    ~ sum(., na.rm = TRUE)            # summary function
  ) %>% 
  mutate(Frac = unified_frac) %>%     # give the result a clearer name
  ungroup()                           # equivalent to .groups = "drop"


# ── AFTER genus aggregation, BEFORE choosing palette ─────────
# label each sample as "Baby" (contains "BM") or "Mother"
genus <- summarise_atgenus %>%
  mutate(
    SampleType = ifelse(
      grepl("B(?:M|W|Birth)", Sample, ignore.case = TRUE),  # BM, BW, or BBirth
      "Baby",
      "Mother"
    )
  )

# ensure samples stay grouped by type in the x-axis order you have
genus <- genus %>%
  arrange(SampleType, Sample)
genus$Genus <- factor(genus$Genus)

# ── 4. distinct colour palette (base R “Polychrome 36”) ─────
core_genera <- setdiff(levels(genus$Genus), "Other")
pal_core    <- if (length(core_genera) <= 36) {
  palette.colors(length(core_genera), palette = "Polychrome 36")
} else {
  colorRampPalette(palette.colors(36, "Polychrome 36"))(length(core_genera))
}
names(pal_core) <- core_genera
pal <- c(pal_core, Other = "grey70")   
# ensure legend ordered by overall abundance
level_order <- genus %>% 
  group_by(Genus) %>% 
  summarise_at(vars(Frac), sum) %>% 
  arrange(desc(Frac)) %>% 
  pull(Genus)

genus$Genus <- factor(genus$Genus, levels = level_order)
# ── 5. plot ─────────────────────────────────────────────────
# ── plot with faceting by SampleType ─────────────────────────
p <- ggplot(genus, aes(Sample, Frac, fill = Genus)) +
  geom_col(width = 1, colour = "black", size = 0.25) +
  scale_fill_manual(values = pal, name = "Genus") +
  scale_y_continuous(labels = scales::percent) +
  facet_wrap(~SampleType, ncol = 1, scales = "free_x") +       # <<< facet here
  labs(y = "Relative abundance (%)",
       x = NULL,
       title = paste("Top", top_N,
                     "genera in Baby vs Mother samples (Bracken, 100 % stacked)")) +
  theme_bw() +
  theme(axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust = 1),
        strip.text.x = element_text(face = "bold"),
        legend.position = "right")

ggsave("genus_stacked_faceted.png", p, width = 12, height = 8, dpi = 300)
cat("Plot saved → genus_stacked_faceted.png\n")
###################SUPPLEMENTARY FIG -6 ###############################################
library(dplyr)
library(ggplot2)
library(stringr)

# Month ordering
month_order <- c( "W3", "M4", "M8", "M12", "M16", "M20", "M24")
#W3_baby_samples <- pers_df_all_with_type %>% filter(HostType=="Baby", Months =="W3")
# Prepare persistent vOTUs from pers_df_all given in Fig4.R
baby_df <- bubble_data %>%
  filter(Abundance > 0, Type == "Baby") %>%
  distinct(Pair, OTU, Months)

# Add taxonomy
recent_UHGV_ammended_taxonomy<-read.csv(file.choose(),header=TRUE)#Supplementary table 2



tax_data <- as.data.frame(recent_UHGV_ammended_taxonomy)
#tax_data$contig_fix <- tax_data$vOTU
baby_df$contig_fix <- fix_contig(baby_df$OTU)

baby_df <- baby_df %>%
  left_join(tax_data,
            by = c("contig_fix"="genome_id")) %>%
  mutate(
    Host_Genus_final  = coalesce(Final_Host_Genus, ICTV_Broad_Host_Domain)
    #Host_Phylum_final = coalesce(Host_Phylum, ICTV_Broad_Host_Domain)
  ) %>%
  filter(!is.na(Family_Cluster_id), !is.na(Months)) %>%
  mutate(Months = factor(trimws(Months), levels = month_order))

library(dplyr)
library(ggplot2)
library(stringr)

# ---First detection month per Family_Cluster_id ---
cluster_summary <- baby_df %>%
  group_by(Family_Cluster_id) %>%
  summarise_at(
    vars(Months),
    ~ levels(.)[min(as.numeric(.))]
  ) %>%
  ungroup()
names(cluster_summary)[2] <- "first_month"

# --Host lookup ---
host_lookup <- baby_df %>%
  group_by(Family_Cluster_id) %>%
  summarise_at(
    vars(Host_Genus_final),
    ~ paste0(unique(na.omit(.)), collapse = ", ")
  ) %>%
  ungroup()
names(host_lookup)[2] <- "host_families"

# --- Join + collapse bare "Cluster###" into one group ---
cluster_summary <- cluster_summary %>%
  left_join(host_lookup, by = "Family_Cluster_id") %>%
  mutate(
    first_month = factor(first_month, levels = month_order),
    Display_ID = ifelse(
      str_detect(Family_Cluster_id, "^Cluster\\d+$"),
      "Other Clusters",
      as.character(Family_Cluster_id)
    ),
    Count = 1
  ) %>%
  # Collapse rows so "Other Clusters" counts as one per month
  group_by(first_month, Display_ID) %>%
  summarise_at(vars(Count), sum) %>%
  ungroup()

# Total counts per month (for labels above bars)
month_totals <- cluster_summary %>%
  group_by(first_month) %>%
  summarise_at(vars(Count), sum) %>%
  ungroup() %>%
  mutate(Total = Count)

# --- Plot ---
ggplot(cluster_summary, aes(x = first_month, y = Count)) +
  geom_col(color = "black", fill = "gray90") +
  geom_text(
    aes(label = Display_ID),
    position = position_stack(vjust = 0.5),
    size = 2.7,
    check_overlap = TRUE
  ) +
  geom_text(
    data = month_totals,
    aes(x = first_month, y = Total, label = Total),
    vjust = -0.35,
    size = 4,
    inherit.aes = FALSE
  ) +
  scale_x_discrete(drop = FALSE) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Month-wise Colonization of Persistent vOTU Clusters (Grouped)",
    x = "First Detection Month",
    y = "Number of vOTU Clusters"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )
##################better aesthetic##########
library(dplyr)
library(ggplot2)
library(stringr)

suppressWarnings({ library(ggrepel) })

# First detection month per Family_Cluster_id
first_appear <- baby_df %>%
  mutate(Months = factor(Months, levels = month_order)) %>%
  filter(!is.na(Family_Cluster_id), !is.na(Months)) %>%
  group_by(Family_Cluster_id) %>%
  summarise_at(
    vars(Months),
    ~ levels(.)[min(as.numeric(.))]
  ) %>%
  mutate(first_month = Months) %>%
  ungroup()%>%
  mutate(first_month = factor(first_month, levels = month_order))

# Collapse plain "Cluster###" (no parentheses) into "Other Clusters"; keep everything else
first_appear <- first_appear %>%
  mutate(Display_ID = ifelse(str_detect(Family_Cluster_id, "^Cluster\\d+$"),
                             "Other Clusters", as.character(Family_Cluster_id)))

# Split labels: we will *list* only the named/annotated ones; count "Other Clusters"
labels_df <- first_appear %>%
  filter(Display_ID != "Other Clusters")

other_counts <- first_appear %>%
  filter(Display_ID == "Other Clusters") %>%
  dplyr::count(first_month, name = "other_n")

# For each month, give each label a simple vertical rank so they don’t overlap
labels_ranked <- labels_df %>%
  arrange(first_month, Display_ID) %>%
  group_by(first_month) %>%
  mutate(rank = row_number()) %>%
  ungroup()

# Per-month totals to print above the month
month_totals <- first_appear %>%
  count(first_month, name = "Total")

# Plot: a clean first-appearance “timeline”
p <- ggplot() +
  # light baseline row so months read like a strip
  geom_hline(yintercept = 0, color = "grey90") +
  # dots for each first appearance (equal spacing by rank; no proportional heights)
  geom_point(
    data = labels_ranked,
    aes(x = first_month, y = rank),
    size = 1.8, alpha = 0.9
  ) +
  # labels for named families/annotated clusters
  { if (requireNamespace("ggrepel", quietly = TRUE))
    geom_text_repel(
      data = labels_ranked,
      aes(x = first_month, y = rank, label = Display_ID),
      size = 3, min.segment.length = 0.1, max.overlaps = 50, box.padding = 0.2, seed = 1
    ) else
      geom_text(
        data = labels_ranked,
        aes(x = first_month, y = rank, label = Display_ID),
        size = 3, vjust = -0.2, check_overlap = TRUE
      )
  } +
  # add a small “+n other” note if there were plain Cluster### that month
  geom_text(
    data = other_counts,
    aes(x = first_month, y = 0.5, label = paste0("+", other_n, " other")),
    size = 3.2, color = "grey20"
  ) +
  # total counts above each month
  geom_text(
    data = month_totals,
    aes(x = first_month, y = max(labels_ranked$rank %||% 0) + 1.5, label = Total),
    size = 4.2
  ) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "First Month of Detection for vOTU Families / Annotated Clusters",
    x = "First Detection Month",
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title.position = "plot"
  )

print(p)
###################SUPPLEMENTARY8######################################################
library(dplyr)
library(ggplot2)
library(patchwork)

# Add delivery mode
samples_df_richness_long <- samples_df_richness_long %>%
  mutate(Delivery = ifelse(Pair %in% c("A","D","E","N"), "C-section", "Vaginal"))

# --- Mothers ---
mother_months <- c("T1","T2","T3","B","W1","W3","M4")
inf_div_mom <- samples_df_richness_long %>%
  filter(Type == "Mother", Metric == "Observed") %>%
  mutate(Months = factor(Months, levels = mother_months))

A <- ggplot(inf_div_mom, aes(x = Months, y = value, fill = Delivery, color = Delivery)) +
  geom_boxplot(outlier.shape = NA, width = 0.7, position = position_dodge(width = 0.8), alpha = 0.6) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, jitter.height = 0,
                                             dodge.width = 0.8), size = 1.8, alpha = 0.9) +
  scale_fill_manual(values = c("C-section" = "#E41A1C", "Vaginal" = "#377EB8")) +
  scale_color_manual(values = c("C-section" = "#E41A1C", "Vaginal" = "#377EB8")) +
  labs(title = "Mothers: virome alpha diversity by delivery mode",
       x = "Month", y = "Observed vOTU richness", fill = "Delivery", color = "Delivery") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

# --- Babies ---
baby_months <- c("W3","M4","M8","M12","M16","M20","M24")
inf_div_baby <- samples_df_richness_long %>%
  filter(Type == "Baby", Metric == "Observed") %>%
  mutate(Months = factor(Months, levels = baby_months))

B <- ggplot(inf_div_baby, aes(x = Months, y = value, fill = Delivery, color = Delivery)) +
  geom_boxplot(outlier.shape = NA, width = 0.7, position = position_dodge(width = 0.8), alpha = 0.6) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, jitter.height = 0,
                                             dodge.width = 0.8), size = 1.8, alpha = 0.9) +
  scale_fill_manual(values = c("C-section" = "#E41A1C", "Vaginal" = "#377EB8")) +
  scale_color_manual(values = c("C-section" = "#E41A1C", "Vaginal" = "#377EB8")) +
  labs(title = "Infants: virome alpha diversity by delivery mode",
       x = "Month", y = "Observed vOTU richness", fill = "Delivery", color = "Delivery") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

# Combine
deliverymode_combined <- A | B + plot_layout(nrow = 1)
deliverymode_combined
############################################################################################
##################Supplementary-7 Baby–mother within the same pair share more similar viromes than random baby–mother across different pairs##############

library(phyloseq)
library(vegan)
library(dplyr)
library(tibble)
library(tidyr)

# Get binary OTU matrix
otu_bin <- otu_table(PEARL)
#otu_bin[otu_bin > 0] <- 1

# Remove empty samples (columns with all 0s)
non_empty_samples <- colSums(otu_bin) > 0
otu_bin_filtered <- otu_bin[, non_empty_samples]

# # Compute binary Sørensen dissimilarity (Bray-Curtis on presence/absence)
diss <- vegdist(t(otu_bin_filtered), method = "bray")  # this is binary Sørensen

# Convert to data frame and add SampleID
meta <- data.frame(sample_data(PEARL))
meta$SampleID <- rownames(meta)

# Filter metadata to include only samples used in dissimilarity matrix
meta_filtered <- meta %>% filter(SampleID %in% colnames(otu_bin_filtered))
# Convert Converts the square dissimilarity matrix to long-form dataframe
diss_df <- as.matrix(diss) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Sample1") %>%
  pivot_longer(-Sample1, names_to = "Sample2", values_to = "Dissimilarity") %>% #Columns: Sample1, Sample2, Dissimilarity.
  filter(Sample1 < Sample2)#Sample1 < Sample2 ensures each pair is listed once (upper triangle only).

# Add metadata for both samples
diss_df <- diss_df %>%
  left_join(meta %>% select(Sample1 = SampleID, Type1 = Type, Pair1 = Pair), by = "Sample1") %>% #Joins metadata (Type and Pair) for both samples in the dissimilarity pair.
  left_join(meta %>% select(Sample2 = SampleID, Type2 = Type, Pair2 = Pair), by = "Sample2") %>%
  filter(Type1 != Type2) %>%  # Only Baby-Mother comparisons #Ensures that only Baby vs. Mother comparisons are retained, Discards Baby-Baby or Mother-Mother sample comparisons.
  mutate(Relationship = ifelse(Pair1 == Pair2, "Within_Pair", "Between_Pair")) #Ensures both samples are from the same pair (same baby–mother duo,within_pair) else, between_pair

# Statistical test
wilcox.test(Dissimilarity ~ Relationship, data = diss_df)#W = 790322, p-value = 0.002131Sorensons and W = 813397, p-value = 4.867e-05 bray-curtis

###### Sample balancing####Still significany p-val
set.seed(42)

# Subsample 332 rows randomly from Between_Pair to match Within_Pair
between_subsample <- diss_df %>% 
  filter(Relationship == "Between_Pair") %>% 
  sample_n(200)

within_subset <- diss_df %>% 
  filter(Relationship == "Within_Pair")

balanced_df <- bind_rows(within_subset, between_subsample)

# Re-run Wilcoxon on balanced data
wilcox.test(Dissimilarity ~ Relationship, data = balanced_df)

library(ggplot2)
library(dplyr)

# Make sure Similarity is present
diss_df <- diss_df %>%
  mutate(Similarity = 1 - Dissimilarity)

effect_sizes <- diss_df %>%
  group_by(Relationship) %>%
  summarise(
    median_sim = median(Similarity),
    IQR_sim = IQR(Similarity),
    mean_sim = mean(Similarity)
  )

effect_sizes

# A tibble: 2 × 4
#Relationship median_sim IQR_sim mean_sim
#<chr>             <dbl>   <dbl>    <dbl>
#  1 Between_Pair   0.000622 0.00445  0.00868
#2 Within_Pair    0.00113  0.0146   0.0291 

###Plot 

ggplot(diss_df, aes(x = Relationship, y = Similarity, fill = Relationship)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  stat_summary(fun = mean, geom = "point", size = 2, color = "black") +
  scale_y_log10() +
  scale_fill_manual(values = c("Within_Pair" = "#1b9e77", "Between_Pair" = "#d95f02")) +
  theme_classic(base_size = 14) +
  ylab("Bray–Curtis similarity (log scale)") +
  xlab("")



###########################Fig3_FULL PANEL
library(ggplot2)
library(patchwork)
library(grid)

###############################################################################
# HELPER FUNCTIONS
###############################################################################

# Remove "n =" from sample-size labels while retaining the number
remove_n_prefix <- function(plot_object) {
  
  for (i in seq_along(plot_object$layers)) {
    
    current_layer <- plot_object$layers[[i]]
    
    if (
      inherits(current_layer$geom, "GeomText") ||
      inherits(current_layer$geom, "GeomLabel")
    ) {
      
      layer_data <- current_layer$data
      
      if (is.data.frame(layer_data)) {
        
        possible_label_columns <- c(
          "Label",
          "label",
          "Sample_label",
          "N_label"
        )
        
        label_columns <- intersect(
          possible_label_columns,
          names(layer_data)
        )
        
        for (label_column in label_columns) {
          
          layer_data[[label_column]] <- sub(
            "^n\\s*=\\s*",
            "",
            as.character(layer_data[[label_column]])
          )
        }
        
        plot_object$layers[[i]]$data <- layer_data
        plot_object$layers[[i]]$aes_params$size <- 2.2
      }
    }
  }
  
  plot_object
}


# Reduce point size in NMDS panels
reduce_nmds_point_size <- function(
    plot_object,
    point_size = 1.25,
    point_stroke = 0.25
) {
  
  for (i in seq_along(plot_object$layers)) {
    
    if (
      inherits(
        plot_object$layers[[i]]$geom,
        "GeomPoint"
      )
    ) {
      
      plot_object$layers[[i]]$aes_params$size <-
        point_size
      
      plot_object$layers[[i]]$aes_params$stroke <-
        point_stroke
    }
  }
  
  plot_object
}


###############################################################################
# PANEL A: ALPHA DIVERSITY
###############################################################################

fig3A_panel <- remove_n_prefix(fig3A2) +
  theme_minimal(base_size = 7) +
  theme(
    # Light grid consistent with the other panels
    panel.grid.major = element_line(
      colour = "grey88",
      linewidth = 0.25
    ),
    
    panel.grid.minor = element_blank(),
    
    plot.title = element_text(
      size = 8,
      face = "bold",
      hjust = 0.5
    ),
    
    strip.text = element_text(
      size = 6.5,
      face = "bold"
    ),
    
    axis.title = element_text(size = 6.5),
    
    axis.text.x = element_text(
      size = 5.3,
      angle = 45,
      hjust = 1
    ),
    
    axis.text.y = element_text(size = 5.3),
    
    legend.position = "none",
    
    plot.margin = margin(
      t = 3,
      r = 3,
      b = 3,
      l = 3
    )
  )


###############################################################################
# COMMON NMDS FORMATTING
###############################################################################

nmds_theme <- theme_minimal(base_size = 7) +
  theme(
    panel.grid.major = element_line(
      colour = "grey88",
      linewidth = 0.25
    ),
    
    panel.grid.minor = element_blank(),
    
    axis.title = element_text(size = 6.5),
    
    axis.text = element_text(size = 5.5),
    
    plot.title = element_text(
      size = 8,
      face = "bold",
      hjust = 0.5
    ),
    
    plot.margin = margin(
      t = 3,
      r = 3,
      b = 3,
      l = 3
    )
  )


###############################################################################
# PANEL B: KEEP THE MONTH AND PAIR ID LEGENDS
###############################################################################

fig2B_panel <- reduce_nmds_point_size(
  fig2B,
  point_size = 1.25,
  point_stroke = 0.25
) +
  nmds_theme +
  guides(
    shape = guide_legend(
      title = "Month",
      nrow = 2,
      byrow = TRUE,
      order = 1,
      override.aes = list(size = 2.2)
    ),
    
    colour = guide_legend(
      title = "Pair ID",
      nrow = 2,
      byrow = TRUE,
      order = 2,
      override.aes = list(size = 2.2)
    ),
    
    # Remove any additional fill legend
    fill = "none"
  ) +
  theme(
    legend.position = "bottom",
    
    legend.title = element_text(
      size = 6.5,
      face = "bold"
    ),
    
    legend.text = element_text(size = 5.5),
    
    legend.key.size = grid::unit(
      0.3,
      "cm"
    ),
    
    legend.spacing.x = grid::unit(
      0.07,
      "cm"
    ),
    
    legend.spacing.y = grid::unit(
      0.02,
      "cm"
    ),
    
    legend.margin = margin(
      t = 1,
      r = 1,
      b = 1,
      l = 1
    )
  )


###############################################################################
# PANELS C AND D: NMDS WITHOUT ADDITIONAL LEGENDS
###############################################################################

fig2C_panel <- reduce_nmds_point_size(
  fig2C,
  point_size = 1.25,
  point_stroke = 0.25
) +
  nmds_theme +
  theme(
    legend.position = "none"
  )


fig2D_panel <- reduce_nmds_point_size(
  fig2D,
  point_size = 1.25,
  point_stroke = 0.25
) +
  nmds_theme +
  theme(
    legend.position = "none"
  )


###############################################################################
# PANELS E AND F: BETA DISPERSION
###############################################################################

dispersion_theme <- theme_minimal(base_size = 7) +
  theme(
    panel.grid.major = element_line(
      colour = "grey88",
      linewidth = 0.25
    ),
    
    panel.grid.minor = element_blank(),
    
    plot.title = element_text(
      size = 8,
      face = "bold",
      hjust = 0.5
    ),
    
    axis.title.x = element_text(
      size = 6.5,
      face = "bold"
    ),
    
    axis.title.y = element_text(size = 6),
    
    axis.text.x = element_text(size = 5.5),
    
    axis.text.y = element_text(size = 5.5),
    
    legend.position = "none",
    
    plot.margin = margin(
      t = 3,
      r = 3,
      b = 3,
      l = 4
    )
  )


fig2E_panel <- fig2E +
  labs(
    title = "Infant beta dispersion",
    x = "Month",
    y = "Distance to spatial median"
  ) +
  dispersion_theme


fig2F_panel <- fig2F +
  labs(
    title = "Maternal beta dispersion",
    x = "Month",
    y = "Distance to spatial median"
  ) +
  dispersion_theme


###############################################################################
# COMBINE THE SIX PANELS
###############################################################################

# G is a dedicated area for the two collected legends
figure_design <- "
AB
CD
EF
GG
"

Fig3_final <- (
  fig3A_panel +
    fig2B_panel +
    fig2C_panel +
    fig2D_panel +
    fig2E_panel +
    fig2F_panel +
    guide_area()
) +
  plot_layout(
    design = figure_design,
    guides = "collect",
    
    # Slightly more space for the alpha-diversity panel
    widths = c(1.08, 0.92),
    
    # Final row is reserved for the legends
    heights = c(1.05, 1, 1, 0.42)
  ) +
  plot_annotation(
    tag_levels = "A",
    
    theme = theme(
      plot.tag = element_text(
        size = 9,
        face = "bold"
      ),
      
      # Keeps E and F away from their y-axis titles
      plot.tag.position = c(
        0.01,
        0.99
      )
    )
  )


###############################################################################
# DISPLAY AND SAVE
###############################################################################

print(Fig3_final)

ggsave(
  filename = "Fig3_final_revised.pdf",
  plot = Fig3_final,
  width = 6,
  height = 8.6,
  units = "in",
  device = cairo_pdf
)

ggsave(
  filename = "Fig3_final_revised.png",
  plot = Fig3_final,
  width = 8.1,
  height = 8.6,
  units = "in",
  dpi = 400
)
#####################Sorensons_check



otu <- as(otu_table(PEARL), "matrix")
 if (taxa_are_rows(PEARL)) otu <- t(otu)
 # Align sample metadata with abundance matrix
   meta <- as(sample_data(PEARL), "data.frame")
 meta <- meta[rownames(otu), , drop = FALSE]
 stopifnot(
  +   identical(rownames(otu), rownames(meta)),
  +   all(c("Pair", "Type", "Months") %in% colnames(meta)),
  +   !anyNA(meta[, c("Pair", "Type", "Months")]),
  +   all(rowSums(otu) > 0)
  + )
 meta$Pair   <- factor(meta$Pair)
 meta$Type   <- factor(meta$Type)
 meta$Months <- factor(meta$Months)
 # Bray-Curtis: abundance-based
   dist_bray_check <- vegdist(otu, method = "bray")
 # Sorensen: presence/absence-based
   dist_sorensen <- vegdist(otu, method = "bray", binary = TRUE)
 # Matched overall model
   set.seed(123)
 bray_check <- adonis2(
  +   dist_bray_check ~ Pair + Type + Months,
  +   data = meta,
  +   permutations = 999,
  +   by = "terms"
  + )
 set.seed(123)
 sorensen_check <- adonis2(
  +   dist_sorensen ~ Pair + Type + Months,
  +   data = meta,
  +   permutations = 999,
  +   by = "terms"
  + )
 cat("\nBRAY-CURTIS\n")

BRAY-CURTIS
 print(bray_check)
 
 
 
  library(vegan)
 library(permute)
 perm <- how(nperm = 999, blocks = meta$Pair)
 set.seed(123)
 bray_blocked <- adonis2(
+   dist_bray_check ~ Pair + Type + Months,
+   data = meta,
+   permutations = perm,
+   by = "terms"
+ )
 set.seed(123)
 sorensen_blocked <- adonis2(
+   dist_sorensen ~ Pair + Type + Months,
+   data = meta,
+   permutations = perm,
+   by = "terms"
+ )
 cat("\nBRAY-CURTIS — within-pair permutations\n")