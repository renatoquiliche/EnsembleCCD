# =========================================================
# 1. Setup and Library Loading
# =========================================================
library(devtools)
library(CIM)
library(tools) 
library(dplyr) 
library(tidyr) 
library(writexl)
library(doParallel) # For parallel processing
library(foreach)    # For the parallel loop

setwd("G:/My Drive/pre_final/SCMExperiments/CIMExp")
source("CIM_Visualizer.R")

input_dir <- "../bootstrap_samples"
output_dir <- "/CIMExp/CIM_bootstrap_results"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# =========================================================
# 2. Define the Master Structure 
# =========================================================
message("Loading Master Template to define wave structure...")
master_df <- read.csv("train_data_CIM.csv")
master_clean <- master_df[, !tolower(names(master_df)) %in% c("country", "x", "year", "period")]

sep_char <- "_"
master_cols <- names(master_clean)

# Safely extract time suffixes
suffixes <- sapply(strsplit(master_cols, sep_char), tail, 1)
master_times <- sort(unique(suffixes[grepl("[0-9]", suffixes)])) 

first_time_cols <- master_cols[grep(paste0(sep_char, master_times[1], "$"), master_cols)]
master_bases <- gsub(paste0(sep_char, master_times[1], "$"), "", first_time_cols)

# Build the Master column order and Wave Indices
master_sorted_cols <- c()
master_wave_indices <- list()
current_idx <- 1
num_vars <- length(master_bases)

for (t in master_times) {
  period_cols <- paste0(master_bases, sep_char, t)
  master_sorted_cols <- c(master_sorted_cols, period_cols)
  wave_name <- paste0("w", which(master_times == t))
  master_wave_indices[[wave_name]] <- seq(current_idx, length.out = num_vars)
  current_idx <- current_idx + num_vars
}

message("Master wave structure established!")

# =========================================================
# 3. Setup Parallel Cluster
# =========================================================
# Define how many threads to use. Start with 4 to test RAM, max out at 10.
num_workers <- 10 
cl <- makeCluster(num_workers)
registerDoParallel(cl)

message(sprintf("Parallel cluster started with %d workers.", num_workers))

# =========================================================
# 4. Main Parallel Loop Over Samples
# =========================================================
start_index <- 1
end_index <- 10  # Test with a small batch first

message(sprintf("Starting batch run from sample %03d to %03d...", start_index, end_index))

# Note the change to foreach() %dopar%. 
# We must pass the required packages into the worker environments.
foreach(i = start_index:end_index, 
        .packages = c("dplyr", "tidyr", "writexl", "CIM", "tools"),
        .errorhandling = 'pass') %dopar% {
          
          sample_num <- sprintf("%03d", i)
          file_name <- paste0("sample_", sample_num, ".csv")
          file_path <- file.path(input_dir, file_name)
          
          if (!file.exists(file_path)) {
            return(paste("Skipped:", file_name, "- file not found"))
          }
          
          df <- read.csv(file_path)
          
          # --- Robust Case-Insensitive Column Detection ---
          country_col <- names(df)[tolower(names(df)) == "country"][1]
          period_col <- names(df)[tolower(names(df)) %in% c("period", "time_period", "year")][1]
          
          if (!is.na(country_col) && !is.na(period_col)) {
            val_cols <- setdiff(names(df), c(country_col, period_col, names(df)[tolower(names(df)) %in% c("x", "year")]))
            
            df_wide <- df %>%
              group_by(!!sym(country_col), !!sym(period_col)) %>%
              summarise(across(all_of(val_cols), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
              pivot_wider(names_from = !!sym(period_col), values_from = all_of(val_cols), names_sep = sep_char)
            
            df_clean <- as.data.frame(df_wide)
          } else {
            df_clean <- df
          }
          
          # --- Force alignment with Master Structure ---
          missing_cols <- setdiff(master_sorted_cols, names(df_clean))
          if (length(missing_cols) > 0) {
            for (mc in missing_cols) {
              df_clean[[mc]] <- NA
            }
          }
          
          df_sorted <- df_clean[, master_sorted_cols]
          data_matrix <- as.matrix(df_sorted)
          
          # =========================================================
          # Run CIM Algorithm
          # =========================================================
          suffStat <- list(data = data_matrix)
          alpha_val <- 0.01
          p_val <- ncol(suffStat$data)
          
          out <- CIM(suffStat, GCM_wrap, alpha = alpha_val, p = p_val, waves = master_wave_indices)
          
          # =========================================================
          # Export Results
          # =========================================================
          out_df <- as.data.frame(out$f_star)
          colnames(out_df) <- colnames(df_sorted)
          
          output_file <- file.path(output_dir, paste0("CIM_causal_graph_", sample_num, ".xlsx"))
          write_xlsx(out_df, output_file)
          
          return(paste("Successfully processed and saved:", sample_num))
        }

# =========================================================
# 5. Clean up Cluster
# =========================================================
stopCluster(cl)
message("Parallel processing complete. Cluster stopped.")