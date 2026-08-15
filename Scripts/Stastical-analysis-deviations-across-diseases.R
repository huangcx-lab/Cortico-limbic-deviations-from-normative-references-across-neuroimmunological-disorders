# =====================================================================
# 1. Environment setup and package loading
# =====================================================================
rm(list = ls())


library(effectsize)
library(MatchIt)
library(dplyr)
library(openxlsx)


input_file <- "D:/input_folder/data.csv"
output_dir <- "D:/output_folder"

min_group_n <- 3


results_dir <- file.path(output_dir, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# =====================================================================
# 2. Data loading and preparation
# =====================================================================
cat("Loading data, please wait...\n")
data <- read.csv(
  input_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c("Diagnosis", "Age", "Sex", "Site_ZZZ")
missing_columns <- setdiff(required_columns, colnames(data))

if (length(missing_columns) > 0) {
  stop(
    "Missing required variables in the input data: ",
    paste(missing_columns, collapse = ", ")
  )
}

ae_subtypes <- c("LGI1", "NMDA", "GAD65", "GABA", "CASPR2")
ae_data <- data[data$Diagnosis %in% ae_subtypes, , drop = FALSE]

if (nrow(ae_data) > 0) {
  ae_data$Diagnosis <- "AE"
  data <- rbind(data, ae_data)
}


data$Age <- suppressWarnings(as.numeric(data$Age))
data$Sex <- as.factor(data$Sex)
data$Site_ZZZ <- as.factor(data$Site_ZZZ)
data$Diagnosis <- as.factor(data$Diagnosis)


disease_groups <- c(
  "MS",
  "AQP4Pos_NMOSD",
  "MOGAD",
  "AE",
  "LGI1",
  "NMDA"
)


brain_region_order <- c(
  "Hippocampus_L",
  "Hippocampus_R",
  "Amygdala_L",
  "Amygdala_R",
  "Accumbens_L",
  "Accumbens_R",
  "Anteriorcingulate_L",
  "Anteriorcingulate_R",
  "Posteriorcingulate_L",
  "Posteriorcingulate_R",
  "Entorhinal_L",
  "Entorhinal_R",
  "Orbitofrontal_L",
  "Orbitofrontal_R"
)


features_detected <- grep("^Quant_", colnames(data), value = TRUE)

if (length(features_detected) == 0) {
  stop("No feature variables beginning with 'Quant_' were identified.")
}


feature_region_names <- sub("^Quant_", "", features_detected)
feature_order_index <- match(
  tolower(feature_region_names),
  tolower(brain_region_order)
)


extra_feature_index <- which(is.na(feature_order_index))
if (length(extra_feature_index) > 0) {
  feature_order_index[extra_feature_index] <-
    length(brain_region_order) + seq_along(extra_feature_index)
}

features <- features_detected[order(feature_order_index)]


missing_brain_regions <- brain_region_order[
  !(tolower(brain_region_order) %in% tolower(feature_region_names))
]

if (length(missing_brain_regions) > 0) {
  warning(
    "The following predefined brain regions were not found in the data: ",
    paste(missing_brain_regions, collapse = ", ")
  )
}

cat(sprintf("Successfully identified %d feature variables.\n", length(features)))
cat("Feature output order:\n")
cat(paste(features, collapse = " -> "), "\n")

# Convert feature variables to numeric
for (feature_name in features) {
  data[[feature_name]] <- suppressWarnings(as.numeric(data[[feature_name]]))
}

# =====================================================================
# 3. Helper functions
# =====================================================================

# Define FDR significance-star labels
get_stars <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  return("")
}

# Safely extract effect-size estimates and confidence intervals
extract_effect_value <- function(effect_object, column_name) {
  if (is.null(effect_object) || !(column_name %in% colnames(effect_object))) {
    return(NA_real_)
  }

  value <- suppressWarnings(as.numeric(effect_object[[column_name]][1]))
  if (length(value) == 0 || !is.finite(value)) return(NA_real_)
  value
}


# =====================================================================
# 4. Core statistical analysis
# =====================================================================
all_results_list <- list()
skipped_results_list <- list()
row_idx <- 1
skip_idx <- 1

for (i_feature in features) {
  cat(sprintf("\n>>> Processing feature: %s\n", i_feature))


  for (disease in disease_groups) {

    data_disease <- data %>%
      filter(
        Diagnosis == disease,
        !is.na(Age),
        is.finite(Age)
      )

    if (nrow(data_disease) < min_group_n) {
      skipped_results_list[[skip_idx]] <- data.frame(
        feature = i_feature,
        disease = disease,
        reason = "Insufficient disease-group sample size with valid age data",
        stringsAsFactors = FALSE
      )
      skip_idx <- skip_idx + 1
      next
    }

    min_age <- min(data_disease$Age, na.rm = TRUE)
    max_age <- max(data_disease$Age, na.rm = TRUE)


    tem_data1 <- data %>%
      filter(
        Diagnosis %in% c("HC", disease),
        !is.na(Diagnosis),
        !is.na(Age),
        is.finite(Age),
        Age >= min_age,
        Age <= max_age,
        !is.na(Sex),
        !is.na(Site_ZZZ),
        is.finite(.data[[i_feature]])
      ) %>%
      mutate(
        Diagnosis = factor(as.character(Diagnosis), levels = c("HC", disease)),
        Sex = droplevels(as.factor(Sex)),
        Site_ZZZ = droplevels(as.factor(Site_ZZZ))
      )

    n_hc_before <- sum(tem_data1$Diagnosis == "HC")
    n_disease_before <- sum(tem_data1$Diagnosis == disease)

    if (n_hc_before < min_group_n || n_disease_before < min_group_n) {
      skipped_results_list[[skip_idx]] <- data.frame(
        feature = i_feature,
        disease = disease,
        reason = "Insufficient HC or disease-group sample size before matching",
        stringsAsFactors = FALSE
      )
      skip_idx <- skip_idx + 1
      next
    }

    match_object <- tryCatch(
      {
        matchit(
          Diagnosis ~ Age + Sex + Site_ZZZ,
          data = tem_data1,
          method = "nearest",
          ratio = 1,
          replace = FALSE
        )
      },
      error = function(e) {
        message(
          sprintf(
            "Matching failed: feature=%s, disease=%s; reason=%s",
            i_feature,
            disease,
            e$message
          )
        )
        NULL
      }
    )

    if (is.null(match_object)) {
      skipped_results_list[[skip_idx]] <- data.frame(
        feature = i_feature,
        disease = disease,
        reason = "MatchIt matching failed",
        stringsAsFactors = FALSE
      )
      skip_idx <- skip_idx + 1
      next
    }

    tem_matched <- tryCatch(
      match_data(match_object, data = tem_data1, drop.unmatched = TRUE),
      error = function(e) NULL
    )

    if (is.null(tem_matched) || nrow(tem_matched) == 0) {
      skipped_results_list[[skip_idx]] <- data.frame(
        feature = i_feature,
        disease = disease,
        reason = "No usable samples after matching",
        stringsAsFactors = FALSE
      )
      skip_idx <- skip_idx + 1
      next
    }


    G_Disease <- tem_matched[[i_feature]][tem_matched$Diagnosis == disease]
    G_HC <- tem_matched[[i_feature]][tem_matched$Diagnosis == "HC"]

    G_Disease <- G_Disease[is.finite(G_Disease)]
    G_HC <- G_HC[is.finite(G_HC)]

    N_Disease <- length(G_Disease)
    N_HC <- length(G_HC)

    if (N_Disease < min_group_n || N_HC < min_group_n) {
      skipped_results_list[[skip_idx]] <- data.frame(
        feature = i_feature,
        disease = disease,
        reason = "Insufficient HC or disease-group sample size after matching",
        stringsAsFactors = FALSE
      )
      skip_idx <- skip_idx + 1
      next
    }


    # Perform a two-sided Mann-Whitney U test
    tem_wilcox <- tryCatch(
      suppressWarnings(
        wilcox.test(
          x = G_Disease,
          y = G_HC,
          alternative = "two.sided",
          paired = FALSE,
          exact = NULL,
          correct = TRUE
        )
      ),
      error = function(e) NULL
    )

    if (is.null(tem_wilcox)) {
      skipped_results_list[[skip_idx]] <- data.frame(
        feature = i_feature,
        disease = disease,
        reason = "Mann-Whitney U test failed",
        stringsAsFactors = FALSE
      )
      skip_idx <- skip_idx + 1
      next
    }


    # Estimate rank-biserial correlation with a 95% confidence interval
    tem_rb <- tryCatch(
      suppressWarnings(
        rank_biserial(
          x = G_Disease,
          y = G_HC,
          paired = FALSE,
          ci = 0.95
        )
      ),
      error = function(e) NULL
    )

    rb_value <- extract_effect_value(tem_rb, "r_rank_biserial")
    rb_ci_low <- extract_effect_value(tem_rb, "CI_low")
    rb_ci_high <- extract_effect_value(tem_rb, "CI_high")


    mann_whitney_u <- unname(as.numeric(tem_wilcox$statistic))

    # Calculate descriptive statistics
    disease_q <- quantile(G_Disease, probs = c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)
    hc_q <- quantile(G_HC, probs = c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)

    # Store statistics for the current feature-disease comparison
    res_row <- data.frame(
      feature = i_feature,
      disease = disease,

      N_HC_before_matching = n_hc_before,
      N_Disease_before_matching = n_disease_before,
      N_HC_matched = N_HC,
      N_Disease_matched = N_Disease,

      HC_Q1 = hc_q[1],
      HC_Median = hc_q[2],
      HC_Q3 = hc_q[3],

      Disease_Q1 = disease_q[1],
      Disease_Median = disease_q[2],
      Disease_Q3 = disease_q[3],

      Median_Difference_Disease_minus_HC = disease_q[2] - hc_q[2],

      Mann_Whitney_U_Disease_vs_HC = mann_whitney_u,
      pvalue_raw = tem_wilcox$p.value,

      rank_biserial = rb_value,
      rank_biserial_CI_low = rb_ci_low,
      rank_biserial_CI_high = rb_ci_high,

      effect_direction = ifelse(
        is.na(rb_value),
        NA_character_,
        ifelse(
          rb_value > 0,
          "Disease > HC",
          ifelse(rb_value < 0, "Disease < HC", "No directional dominance")
        )
      ),

      test_method = "Two-sided Mann-Whitney U test",
      effect_size_method = "Rank-biserial correlation",
      stringsAsFactors = FALSE
    )

    all_results_list[[row_idx]] <- res_row
    row_idx <- row_idx + 1
  }

}

# =====================================================================
# 5. Multiple-comparison correction (FDR) and result export
# =====================================================================
if (length(all_results_list) == 0) {
  stop("No valid statistical results were generated. Please check the data, variable names, and matching criteria.")
}

final_df <- bind_rows(all_results_list)

# Apply FDR correction within each disease group across all included Quant_ features
final_df <- final_df %>%
  group_by(disease) %>%
  mutate(
    p_FDR_Mann_Whitney = p.adjust(pvalue_raw, method = "fdr"),
    sig_FDR_Mann_Whitney = vapply(
      p_FDR_Mann_Whitney,
      get_stars,
      character(1)
    )
  ) %>%
  ungroup() %>%
  relocate(
    p_FDR_Mann_Whitney,
    sig_FDR_Mann_Whitney,
    .after = pvalue_raw
  ) %>%

  mutate(
    disease = factor(disease, levels = disease_groups),
    feature = factor(feature, levels = features)
  ) %>%
  arrange(disease, feature) %>%
  mutate(
    disease = as.character(disease),
    feature = as.character(feature)
  )


result_excel_file <- file.path(
  results_dir,
  "Mann_Whitney_Rank_Biserial_FDR.xlsx"
)


if (length(skipped_results_list) > 0) {
  skipped_df <- bind_rows(skipped_results_list) %>%
    mutate(
      disease = factor(disease, levels = disease_groups),
      feature = factor(feature, levels = features)
    ) %>%
    arrange(disease, feature) %>%
    mutate(
      disease = as.character(disease),
      feature = as.character(feature)
    )
} else {
  skipped_df <- data.frame(
    feature = character(0),
    disease = character(0),
    reason = character(0),
    stringsAsFactors = FALSE
  )
}

wb <- createWorkbook()

header_style <- createStyle(
  fontColour = "#FFFFFF",
  fgFill = "#4F81BD",
  textDecoration = "bold",
  halign = "center",
  valign = "center",
  border = "Bottom"
)

addWorksheet(wb, "Main_results")
writeData(
  wb,
  sheet = "Main_results",
  x = final_df,
  headerStyle = header_style,
  withFilter = TRUE,
  keepNA = FALSE
)
freezePane(wb, "Main_results", firstRow = TRUE)
setColWidths(wb, "Main_results", cols = 1:ncol(final_df), widths = "auto")

addWorksheet(wb, "Skipped_analyses")
writeData(
  wb,
  sheet = "Skipped_analyses",
  x = skipped_df,
  headerStyle = header_style,
  withFilter = TRUE,
  keepNA = FALSE
)
freezePane(wb, "Skipped_analyses", firstRow = TRUE)
setColWidths(wb, "Skipped_analyses", cols = 1:ncol(skipped_df), widths = "auto")

saveWorkbook(
  wb,
  file = result_excel_file,
  overwrite = TRUE
)

cat("\n\nAnalysis complete!\n")
