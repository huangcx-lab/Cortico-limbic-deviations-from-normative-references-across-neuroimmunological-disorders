# Load required packages
library(tidyverse)
library(openxlsx)
library(patchwork)

# Set working and output directories
output_path <- "D:/output_folder"
setwd(output_path)

# Create output folders
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Load data
data <- read.csv(
  "D:/input_folder/data.csv",
  stringsAsFactors = FALSE
)


cat("Number of rows in the original data:", nrow(data), "\n")
cat("Number of columns in the original data:", ncol(data), "\n")

# Define brain-region list
brain_regions <- c(
  "Quant_lh_Hippocampus", "Quant_rh_Hippocampus",
  "Quant_lh_Amygdala", "Quant_rh_Amygdala",
  "Quant_lh_Accumbens", "Quant_rh_Accumbens",
  "Quant_lh_Anteriorcingulate", "Quant_rh_Anteriorcingulate",
  "Quant_lh_Posteriorcingulate", "Quant_rh_Posteriorcingulate",
  "Quant_lh_Entorhinal", "Quant_rh_Entorhinal",
  "Quant_lh_Orbitofrontal", "Quant_rh_Orbitofrontal"
)

# Define simplified brain-region names
brain_regions_simple <- c(
  "Hippocampus_L", "Hippocampus_R", "Amygdala_L", "Amygdala_R", 
  "Accumbens_L", "Accumbens_R", "Anteriorcingulate_L", "Anteriorcingulate_R",
  "Posteriorcingulate_L", "Posteriorcingulate_R", "Entorhinal_L", "Entorhinal_R",
  "Orbitofrontal_L", "Orbitofrontal_R"
)

# Define clinical scales
all_scales <- c("MOCA", "SDMT", "CVLT", "BVMT", "PASAT", "EDSS", "CASE")

# Define disease groups available for each scale
scale_diseases <- list(
  "MOCA" = c("MS", "AQP4Pos_NMOSD", "MOGAD","NMDA", "LGI1", "GAD65"),
  "SDMT" = c("MS", "AQP4Pos_NMOSD"),
  "CVLT" = c("MS", "AQP4Pos_NMOSD"),
  "BVMT" = c("MS", "AQP4Pos_NMOSD"),
  "PASAT" = c("MS", "AQP4Pos_NMOSD"),
  "EDSS" = c("MS", "AQP4Pos_NMOSD", "MOGAD"),
  "CASE" = c("NMDA", "LGI1", "GAD65")
)

all_diseases <- unique(unlist(scale_diseases))

data_filtered <- data %>%
  filter(Diagnosis %in% all_diseases) %>%
  mutate(
    across(all_of(all_scales), ~ ifelse(. %in% c("", "NA", "N/A", NA), NA, as.numeric(as.character(.)))),
    across(all_of(brain_regions), as.numeric)
  )

sample_counts_list <- list()
for (scale in all_scales) {
  scale_counts <- data_filtered %>%
    filter(Diagnosis %in% scale_diseases[[scale]]) %>%
    group_by(Diagnosis) %>%
    summarise(
      n = n(),
      n_valid = sum(!is.na(.data[[scale]]))
    ) %>%
    mutate(Scale = scale)
  sample_counts_list[[scale]] <- scale_counts
}
sample_counts_all <- bind_rows(sample_counts_list)
print("Sample counts by disease group:")
print(sample_counts_all)

# Normality testing and correlation analysis with disease-scale-specific FDR correction
# Method selection: use Pearson correlation when both the scale and brain-region variables are normally distributed;
# otherwise, use Spearman correlation if either variable is non-normal or normality cannot be assessed.
safe_shapiro_test <- function(x) {
  x <- x[is.finite(x)]
  n_x <- length(x)
  
  if (n_x < 3) {
    return(list(
      p_value = NA_real_,
      normality = "Not testable (n < 3)",
      is_normal = NA
    ))
  }
  
  if (n_x > 5000) {
    return(list(
      p_value = NA_real_,
      normality = "Not testable (n > 5000)",
      is_normal = NA
    ))
  }
  
  if (length(unique(x)) < 2 || isTRUE(all.equal(sd(x), 0))) {
    return(list(
      p_value = NA_real_,
      normality = "Not testable (constant variable)",
      is_normal = NA
    ))
  }
  
  shapiro_result <- tryCatch(
    shapiro.test(x),
    error = function(e) NULL
  )
  
  if (is.null(shapiro_result)) {
    return(list(
      p_value = NA_real_,
      normality = "Not testable",
      is_normal = NA
    ))
  }
  
  is_normal <- shapiro_result$p.value >= 0.05
  
  return(list(
    p_value = shapiro_result$p.value,
    normality = ifelse(is_normal, "Normally distributed", "Not normally distributed"),
    is_normal = is_normal
  ))
}

perform_correlation_by_scale <- function() {
  all_results <- data.frame()
  
  for (scale_name in all_scales) {
    diseases_for_scale <- scale_diseases[[scale_name]]
    
    for (disease in diseases_for_scale) {
      disease_data <- data_filtered %>%
        filter(Diagnosis == disease)
      
      scale_results <- data.frame()
      
      for (i in seq_along(brain_regions)) {
        region <- brain_regions[i]
        region_simple <- brain_regions_simple[i]
        
        cols_needed <- c(scale_name, region)
        missing_cols <- setdiff(cols_needed, names(disease_data))
        if (length(missing_cols) > 0) {
          cat(paste("Warning: missing columns in", disease, ":", paste(missing_cols, collapse = ", "), "\n"))
          next
        }
        
        temp_data <- disease_data[, cols_needed]
        complete_data <- na.omit(temp_data)
        n_complete <- nrow(complete_data)
        
        if (n_complete >= 5) {
          scale_values <- complete_data[[scale_name]]
          region_values <- complete_data[[region]]
          
          scale_normality <- safe_shapiro_test(scale_values)
          region_normality <- safe_shapiro_test(region_values)
          
          both_normal <- isTRUE(scale_normality$is_normal) &&
            isTRUE(region_normality$is_normal)
          correlation_method <- ifelse(both_normal, "Pearson", "Spearman")
          
          temp_result <- tryCatch({
            cor_result <- if (correlation_method == "Pearson") {
              cor.test(
                x = scale_values,
                y = region_values,
                method = "pearson"
              )
            } else {
              cor.test(
                x = scale_values,
                y = region_values,
                method = "spearman",
                exact = FALSE
              )
            }
            
            data.frame(
              Disease = disease,
              Scale = scale_name,
              BrainRegion = region,
              BrainRegionSimple = region_simple,
              n = n_complete,
              Scale_Shapiro_P = scale_normality$p_value,
              Scale_Normality = scale_normality$normality,
              BrainRegion_Shapiro_P = region_normality$p_value,
              BrainRegion_Normality = region_normality$normality,
              Both_Variables_Normal = ifelse(
                both_normal,
                "Yes",
                ifelse(
                  is.na(scale_normality$is_normal) || is.na(region_normality$is_normal),
                  "Cannot be fully assessed",
                  "No"
                )
              ),
              Correlation_Method = correlation_method,
              r_value = unname(cor_result$estimate),
              p_value = cor_result$p.value,
              stringsAsFactors = FALSE
            )
          }, error = function(e) {
            cat(paste("Error in", disease, "-", scale_name, "-", region, ":", e$message, "\n"))
            data.frame(
              Disease = disease,
              Scale = scale_name,
              BrainRegion = region,
              BrainRegionSimple = region_simple,
              n = n_complete,
              Scale_Shapiro_P = scale_normality$p_value,
              Scale_Normality = scale_normality$normality,
              BrainRegion_Shapiro_P = region_normality$p_value,
              BrainRegion_Normality = region_normality$normality,
              Both_Variables_Normal = ifelse(
                both_normal,
                "Yes",
                ifelse(
                  is.na(scale_normality$is_normal) || is.na(region_normality$is_normal),
                  "Cannot be fully assessed",
                  "No"
                )
              ),
              Correlation_Method = correlation_method,
              r_value = NA_real_,
              p_value = NA_real_,
              stringsAsFactors = FALSE
            )
          })
        } else {
          temp_result <- data.frame(
            Disease = disease,
            Scale = scale_name,
            BrainRegion = region,
            BrainRegionSimple = region_simple,
            n = n_complete,
            Scale_Shapiro_P = NA_real_,
            Scale_Normality = "Insufficient sample size (n < 5)",
            BrainRegion_Shapiro_P = NA_real_,
            BrainRegion_Normality = "Insufficient sample size (n < 5)",
            Both_Variables_Normal = "Cannot be assessed",
            Correlation_Method = NA_character_,
            r_value = NA_real_,
            p_value = NA_real_,
            stringsAsFactors = FALSE
          )
        }
        scale_results <- rbind(scale_results, temp_result)
      }
      
      scale_results$p_adj <- p.adjust(scale_results$p_value, method = "fdr")
      all_results <- rbind(all_results, scale_results)
    }
  }
  return(all_results)
}

# Correlation analysis
cat("\nStarting correlation analysis with normality-based Pearson/Spearman selection and disease-scale-specific FDR correction...\n")
all_results <- perform_correlation_by_scale()

# Separate results by scale
results_by_scale <- list()
for (scale in all_scales) {
  results_by_scale[[scale]] <- all_results %>% filter(Scale == scale)
  cat(paste0(scale, " correlation analysis completed: "), nrow(results_by_scale[[scale]]), " correlations tested\n")
}

# Add significance markers
add_significance_stars <- function(p_adj) {
  stars <- rep("", length(p_adj))
  stars[!is.na(p_adj) & p_adj < 0.05] <- "*"
  stars[!is.na(p_adj) & p_adj < 0.01] <- "**"
  stars[!is.na(p_adj) & p_adj < 0.001] <- "***"
  return(stars)
}

# Create display text
create_display_text <- function(results) {
  results$r_text <- ifelse(is.na(results$r_value), "NA", sprintf("%.2f", results$r_value))
  results$sig_text <- results$significance
  return(results)
}

# Add significance markers for each scale
for (scale in all_scales) {
  if (nrow(results_by_scale[[scale]]) > 0) {
    results_by_scale[[scale]]$significance <- add_significance_stars(results_by_scale[[scale]]$p_adj)
    results_by_scale[[scale]] <- create_display_text(results_by_scale[[scale]])
  }
}

# Heatmap plotting for a single scale
create_ggplot_heatmap <- function(results_df, title, scale_name) {
  disease_order <- scale_diseases[[scale_name]]
  diseases_in_data <- unique(results_df$Disease)
  disease_order <- disease_order[disease_order %in% diseases_in_data]
  
  results_df$Disease <- factor(results_df$Disease, levels = rev(disease_order))
  results_df$BrainRegionSimple <- factor(results_df$BrainRegionSimple, levels = brain_regions_simple)
  
  p <- ggplot(results_df, aes(x = BrainRegionSimple, y = Disease, fill = r_value)) +
    geom_tile(color = "black", linewidth = 0.5) +
    geom_text(aes(label = r_text), size = 5, color = "black", fontface = "plain", vjust = 0.3) +
    geom_text(aes(label = sig_text), size = 6, color = "black", fontface = "plain", vjust = 1.6) +
    scale_fill_gradient2(
      low = "blue", mid = "white", high = "red",
      midpoint = 0, na.value = "grey90",
      limits = c(-1, 1),
      name = "Correlation (r / ρ)"
    ) +
    labs(
      title = title,
      x = "Brain Regions",
      y = "Disease Groups",
      caption = paste("*FDR q < 0.05, **FDR q < 0.01, ***FDR q < 0.001\n",
                      "Scale:", scale_name,
                      "\nPearson if both variables are normal; otherwise Spearman",
                      "\nCorrection: FDR corrected for 14 tests per disease per scale")
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
      axis.text.y = element_text(face = "bold"),
      axis.title = element_text(face = "bold", size = 14),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      plot.caption = element_text(hjust = 0, size = 8, color = "gray40"),
      panel.grid = element_blank()
    ) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0))
  
  return(p)
}

# Create heatmaps for each scale
cat("\nGenerating heatmaps...\n")
heatmaps <- list()
for (scale in all_scales) {
  scale_title <- switch(scale,
                        "MOCA" = "Correlation: MOCA Score with Brain Region Centile Scores",
                        "EDSS" = "Correlation: EDSS Score with Brain Region Centile Scores",
                        "CASE" = "Correlation: CASE Score with Brain Region Centile Scores",
                        "SDMT" = "Correlation: SDMT Score with Brain Region Centile Scores",
                        "CVLT" = "Correlation: CVLT Score with Brain Region Centile Scores",
                        "BVMT" = "Correlation: BVMT Score with Brain Region Centile Scores",
                        "PASAT" = "Correlation: PASAT Score with Brain Region Centile Scores",
                        paste("Correlation:", scale, "Score with Brain Region Centile Scores"))
  if (nrow(results_by_scale[[scale]]) > 0) {
    heatmaps[[scale]] <- create_ggplot_heatmap(results_by_scale[[scale]], scale_title, scale)
  } else {
    cat(paste("Warning:", scale, "has no valid data\n"))
  }
}

# Save individual heatmaps
save_heatmap <- function(heatmap_plot, filename_base) {
  width_inches <- 14
  height_inches <- 8
  png_path <- file.path("figures", paste0(filename_base, ".png"))
  tiff_path <- file.path("figures", paste0(filename_base, ".tiff"))
  pdf_path <- file.path("figures", paste0(filename_base, ".pdf"))
  
  png(png_path, width = width_inches * 300, height = height_inches * 300, res = 300)
  print(heatmap_plot)
  dev.off()
  cat("PNG saved to:", png_path, "\n")
  
  tiff(tiff_path, width = width_inches * 300, height = height_inches * 300, 
       res = 300, compression = "lzw")
  print(heatmap_plot)
  dev.off()
  cat("TIFF saved to:", tiff_path, "\n")
  
  pdf(pdf_path, width = width_inches, height = height_inches)
  print(heatmap_plot)
  dev.off()
  cat("PDF saved to:", pdf_path, "\n")
}

# Save individual heatmaps
cat("\nSaving heatmap files...\n")
for (scale in all_scales) {
  if (!is.null(heatmaps[[scale]])) {
    save_heatmap(heatmaps[[scale]], paste0(scale, "_Correlation_Heatmap_DiseaseScale_Corrected"))
  }
}

# Save the combined heatmap
save_combined_heatmap <- function(heatmap_plot, filename_base, width_inches = 14, height_inches = 24) {
  png_path <- file.path("figures", paste0(filename_base, ".png"))
  tiff_path <- file.path("figures", paste0(filename_base, ".tiff"))
  pdf_path <- file.path("figures", paste0(filename_base, ".pdf"))
  
  png(png_path, width = width_inches * 300, height = height_inches * 300, res = 300)
  print(heatmap_plot)
  dev.off()
  cat("PNG saved to:", png_path, "\n")
  
  tiff(tiff_path, width = width_inches * 300, height = height_inches * 300, 
       res = 300, compression = "lzw")
  print(heatmap_plot)
  dev.off()
  cat("TIFF saved to:", tiff_path, "\n")
  
  pdf(pdf_path, width = width_inches, height = height_inches)
  print(heatmap_plot)
  dev.off()
  cat("PDF saved to:", pdf_path, "\n")
}


cat("\nCreating a combined heatmap for all significant results...\n")

# Combine disease-scale combinations with at least one significant result
combined_data <- data.frame()
for (scale in all_scales) {
  if (nrow(results_by_scale[[scale]]) > 0) {
    # Identify diseases with at least one significant brain-region association after FDR correction
    sig_diseases <- results_by_scale[[scale]] %>%
      group_by(Disease) %>%
      filter(any(p_adj < 0.05, na.rm = TRUE)) %>%
      pull(Disease) %>%
      unique()
    
    if (length(sig_diseases) > 0) {
      # Retain all 14 brain-region results for these diseases
      scale_data <- results_by_scale[[scale]] %>%
        filter(Disease %in% sig_diseases) %>%
        mutate(Disease_Scale = paste0(Disease, " (", Scale, ")"))
      
      combined_data <- bind_rows(combined_data, scale_data)
    }
  }
}

if (nrow(combined_data) == 0) {
  cat("No significant results were found; the combined heatmap will not be generated.\n")
} else {
  # Build the y-axis order using the predefined scale and disease order
  y_order <- c()
  for (scale in all_scales) {
    diseases_for_scale <- scale_diseases[[scale]]
    for (disease in diseases_for_scale) {
      combo <- paste0(disease, " (", scale, ")")
      if (combo %in% combined_data$Disease_Scale) {
        y_order <- c(y_order, combo)
      }
    }
  }
  
  # Set factor levels so the displayed y-axis follows the intended top-to-bottom order
  combined_data$Disease_Scale <- factor(combined_data$Disease_Scale, levels = rev(y_order))
  combined_data$BrainRegionSimple <- factor(combined_data$BrainRegionSimple, levels = brain_regions_simple)
  
  # Create the combined heatmap
  p_combined <- ggplot(combined_data, aes(x = BrainRegionSimple, y = Disease_Scale, fill = r_value)) +
    geom_tile(color = "black", linewidth = 0.2) +
    geom_text(aes(label = r_text), size = 4, color = "black", fontface = "plain", vjust = 0.3) +
    geom_text(aes(label = sig_text), size = 5, color = "black", fontface = "plain", vjust = 1.6) +
    scale_fill_gradient2(
      low = "blue", mid = "white", high = "red",
      midpoint = 0, na.value = "grey90",
      limits = c(-1, 1),
      name = "Correlation (r / ρ)"
    ) +
    labs(
      title = "Significant Correlations Across All Scales",
      x = "Brain Regions",
      y = "Disease Group (Scale)",
      caption = "*FDR q < 0.05, **FDR q < 0.01, ***FDR q < 0.001\nPearson if both variables are normal; otherwise Spearman\nCorrection: FDR corrected for 14 tests per disease per scale"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
      axis.text.y = element_text(face = "bold"),
      axis.title = element_text(face = "bold", size = 14),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      plot.caption = element_text(hjust = 0, size = 8, color = "gray40"),
      panel.grid = element_blank()
    ) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0))
  
  # Calculate figure height using a fixed height per row
  row_height_inches <- 0.6
  n_rows <- length(unique(combined_data$Disease_Scale))
  total_height <- n_rows * row_height_inches
  
  # Save the combined heatmap
  save_combined_heatmap(
    p_combined,
    "Combined_All_Scales_Significant_Only_Merged",
    height_inches = total_height
  )
  
  cat("Combined heatmap saved: rows =", n_rows, ", height =", total_height, "inches\n")
}


# Save results to Excel
cat("\nSaving results to Excel file...\n")
wb <- createWorkbook()

# Calculate sample counts
addWorksheet(wb, "Sample_Counts")
writeData(wb, "Sample_Counts", sample_counts_all, startCol = 1, startRow = 1)
writeData(wb, "Sample_Counts", 
          data.frame(Note = "Sample counts: n = total sample size; n_valid = number of non-missing observations for the scale. The actual paired sample size for each brain-region correlation is reported in the n column of the detailed results."), 
          startCol = 1, startRow = nrow(sample_counts_all) + 3)

# Description of the correlation method, FDR correction, and scale-specific disease groups
correction_method <- data.frame(
  Description = c(
    "Method: Correlation analysis.",
    "Correlation-method selection: Shapiro-Wilk normality tests were applied to both variables within each disease-scale-brain-region combination.",
    "1. Pearson correlation was used when both Shapiro-Wilk tests had p >= 0.05.",
    "2. Spearman correlation was used when either variable had p < 0.05 or normality could not be assessed.",
    "3. For each disease and scale, correlations were computed across 14 brain regions.",
    "4. FDR correction was performed separately for the 14 brain-region tests within each disease-scale combination.",
    "5. Disease groups included for each scale:",
    "   - MOCA: MS, AQP4Pos_NMOSD, MOGAD, NMDA, LGI1, GAD65",
    "   - EDSS: MS, AQP4Pos_NMOSD, MOGAD",
    "   - CASE: NMDA, LGI1, GAD65",
    "   - SDMT: MS, AQP4Pos_NMOSD",
    "   - CVLT: MS, AQP4Pos_NMOSD",
    "   - BVMT: MS, AQP4Pos_NMOSD",
    "   - PASAT: MS, AQP4Pos_NMOSD",
    "6. Each FDR correction included 14 brain-region tests.",
    "7. Significance threshold: FDR q < 0.05."
  )
)
addWorksheet(wb, "Correction_Method")
writeData(wb, "Correction_Method", correction_method, startCol = 1, startRow = 1)

# Add detailed results for each scale
for (scale in all_scales) {
  if (nrow(results_by_scale[[scale]]) > 0) {
    # Create significance labels before formatting p-values to preserve numeric comparisons
    df_temp <- results_by_scale[[scale]] %>%
      mutate(
        significance_note = case_when(
          p_adj < 0.001 ~ "*** (FDR q < 0.001)",
          p_adj < 0.01  ~ "** (FDR q < 0.01)",
          p_adj < 0.05  ~ "* (FDR q < 0.05)",
          is.na(p_adj)  ~ "NA",
          TRUE          ~ "Not significant"
        ),
        r_value = round(r_value, 3),
        Scale_Shapiro_P = format.pval(Scale_Shapiro_P, digits = 3, eps = 0.001),
        BrainRegion_Shapiro_P = format.pval(BrainRegion_Shapiro_P, digits = 3, eps = 0.001),
        p_value = format.pval(p_value, digits = 3, eps = 0.001),
        p_adj = format.pval(p_adj, digits = 3, eps = 0.001)
      )
    
    scale_formatted <- df_temp %>%
      dplyr::select(dplyr::any_of(c(
        "Disease", "BrainRegionSimple", "Scale", "n",
        "Scale_Shapiro_P", "Scale_Normality",
        "BrainRegion_Shapiro_P", "BrainRegion_Normality",
        "Both_Variables_Normal", "Correlation_Method",
        "r_value", "p_value", "p_adj", "significance_note"
      )))
    
    worksheet_name <- paste0(scale, "_Correlation_Results")
    addWorksheet(wb, worksheet_name)
    writeData(wb, worksheet_name,
              data.frame(Title = paste0(scale, " correlation analysis with normality-based Pearson/Spearman selection and disease-scale-specific FDR correction")),
              startCol = 1, startRow = 1)
    writeData(wb, worksheet_name,
              data.frame(Note = "Pearson correlation was used when both variables were normally distributed; otherwise Spearman correlation was used. FDR correction was applied across 14 brain-region tests within each disease-scale combination."),
              startCol = 1, startRow = 2)
    writeData(wb, worksheet_name, scale_formatted, startCol = 1, startRow = 4)
  }
}

excel_path <- file.path("results", "Correlation_Results_AllScales_DiseaseScale_Corrected.xlsx")
saveWorkbook(wb, excel_path, overwrite = TRUE)
cat("Excel results saved to:", excel_path, "\n")
