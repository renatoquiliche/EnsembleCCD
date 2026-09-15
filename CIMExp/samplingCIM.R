# =========================================================
# Phase 1: Bootstrapping - Generate 500 Samples (Blank NAs)
# =========================================================
# Set your working directory
setwd("G:/My Drive/pre_final/SCMExperiments/CIMExp")

# Create output folder for the 500 samples (won't overwrite if it already exists)
dir.create("bootstrapped_samples", showWarnings = FALSE)

# 1. Load the original base data
df_base <- read.csv("train_data_CIM_growth.csv")

n_samples <- 500
message(paste("Starting to generate", n_samples, "bootstrapped samples (100% size, with replacement)..."))

# 2. Loop to generate and save each sample
for (i in 1:n_samples) {
  # Sample row indices with replacement (100% of original size)
  boot_indices <- sample(1:nrow(df_base), size = nrow(df_base), replace = TRUE)
  
  # Create the bootstrapped dataframe
  df_boot <- df_base[boot_indices, ]
  
  # Define the path
  file_path <- file.path("bootstrapped_samples", paste0("sample_", i, ".csv"))
  
  # CRITICAL FIX: na = "" ensures missing values are left completely blank
  write.csv(df_boot, file_path, row.names = FALSE, na = "")
  
  # Print progress every 50 samples so your console doesn't freeze
  if (i %% 50 == 0) {
    message(paste("Successfully saved", i, "samples..."))
  }
}

message("SUCCESS: All 500 bootstrapped samples have been generated with blank spaces for missing values!")