##########################################################################################
#                      BayesDCG Execution Script for Panel Data                          #
#                      Phase 2: Bootstrap Parallel Processing (Isolated Scope)           #
##########################################################################################

# 1. Explicitly define both directories
main_dir <- 'G:/My Drive/pre_final/SCMExperiments/BayesDCG-main'
data_dir <- 'G:/My Drive/pre_final/SCMExperiments/bootstrap_samples'
setwd(main_dir)

if(!require(coda)) install.packages("coda")
if(!require(LaplacesDemon)) install.packages("LaplacesDemon")
if(!require(foreach)) install.packages("foreach")
if(!require(doParallel)) install.packages("doParallel")

library(coda)
library(Rcpp)
library(RcppArmadillo)
library(Matrix)
library(MCMCpack)
library(LaplacesDemon)
library(foreach)
library(doParallel)

# Output directory for the saved graphs
dir.create("bootstrap_graphs_csv", showWarnings = FALSE)

# ========================================================================================
# READ SCRIPTS INTO MEMORY STRINGS
# ========================================================================================
cat("\nReading C++ and R scripts into memory for isolated worker compilation...\n")
cpp_code_string <- paste(readLines('MCMC_Rcpp_Functions.cpp'), collapse = "\n")
r_code_string <- paste(readLines('MCMC_Functions.R'), collapse = "\n")

vars <- c("disaster_impacts_index", "disaster_frequency_index", "vulnerability_index", 
          "gdp_per_capita", "pre_disaster_flows", "post_disaster_flows", 
          "inequality", "Unemployment", "infrastructure", "trade_openness", "governance_index")
Q <- length(vars)
L <- 2
S <- 2

# Hyperparameters
nu_0 <- 2.5e-4
a_nu <- 5
b_nu <- 50
a_rho <- 0.5
b_rho <- 0.5
a_sigma <- 1
b_sigma <- 1

Nit <- 5000
thin.fac <- 50
pip_threshold <- 0.8

# ========================================================================================
# RUN CONTROLS & PARALLEL SETUP
# ========================================================================================
start_sample <- 148
end_sample <- 500    # Change this to 500 when you are ready

num_cores <- 10 
cl <- makeCluster(num_cores, outfile = "") 
registerDoParallel(cl)

cat(sprintf("\n*** Starting Parallel Execution on %d Cores ***\n", num_cores))
overall_start.time = proc.time()

# ----------------------------------------------------------------------------------------
# 2. Main Parallel Loop over Bootstrap Samples
# ----------------------------------------------------------------------------------------

# Notice we export the strings, and pass .errorhandling to keep the loop alive if one fails
results <- foreach(bs_idx = start_sample:end_sample, 
                   .export = c("cpp_code_string", "r_code_string", "main_dir", "data_dir", 
                               "vars", "Q", "L", "S", "Nit", "thin.fac", "pip_threshold",
                               "nu_0", "a_nu", "b_nu", "a_rho", "b_rho", "a_sigma", "b_sigma"), # <-- Added hyperparameters here
                   .packages = c("coda", "Rcpp", "RcppArmadillo", "Matrix", "MCMCpack", "LaplacesDemon"),
                   .errorhandling = 'pass') %dopar% {
                     
                     tryCatch({
                       
                       # ====================================================================================
                       # ISOLATED COMPILATION (The NULL Pointer Fix)
                       # We create a unique temp file for THIS specific iteration to avoid Windows locks,
                       # and compile it directly into the local loop environment to block foreach overwrites.
                       # ====================================================================================
                       worker_tmp <- tempfile(pattern = sprintf("worker_bs_%03d", bs_idx))
                       dir.create(worker_tmp, showWarnings = FALSE)
                       
                       cpp_file <- file.path(worker_tmp, "worker_cpp.cpp")
                       r_file <- file.path(worker_tmp, "worker_r.R")
                       
                       writeLines(cpp_code_string, cpp_file)
                       writeLines(r_code_string, r_file)
                       
                       # env = environment() and local = TRUE guarantee the fresh functions stay right here
                       Rcpp::sourceCpp(cpp_file, env = environment())
                       source(r_file, local = TRUE)
                       # ====================================================================================
                       
                       # 1. Clean Path Construction
                       file_name <- file.path(data_dir, sprintf("sample_%03d.csv", bs_idx))
                       
                       if (!file.exists(file_name)) {
                         return(sprintf("SKIPPED Sample %d: File not found", bs_idx)) 
                       }
                       
                       df <- read.csv(file_name)
                       df <- df[order(df$Country, df$year), ]
                       
                       countries <- unique(df$Country)
                       n <- length(countries)
                       
                       J <- as.numeric(table(df$Country)[countries])
                       max_J <- max(J)
                       
                       df[, vars] <- scale(df[, vars])
                       
                       Y <- array(0, dim = c(n, max_J, Q))
                       for (i in 1:n) {
                         country_data <- df[df$Country == countries[i], vars]
                         Y[i, 1:J[i], ] <- as.matrix(country_data)
                       }
                       
                       X <- array(rnorm(n * max_J * S), dim = c(n, max_J, S))
                       
                       target_density <- runif(1, min = 0, max = 0.3)
                       
                       set.seed(123 + bs_idx) 
                       
                       mcmc <- list()
                       mcmc$beta <- array(NA, dim = c(Nit, L+1, Q, Q))
                       mcmc$gamma_beta <- array(NA, dim = c(Nit, L+1, Q, Q))
                       mcmc$nu_beta <- array(NA, dim = c(Nit, L+1, Q, Q))
                       mcmc$rho_beta <- rep(NA, Nit)
                       mcmc$alpha <- array(NA, dim = c(Nit, L+1, Q, S))
                       mcmc$gamma_alpha <- array(NA, dim = c(Nit, L+1, Q, S))
                       mcmc$nu_alpha <- array(NA, dim = c(Nit, L+1, Q, S))
                       mcmc$rho_alpha <- rep(NA, Nit)
                       mcmc$mu <- array(NA, dim = c(Nit, Q))
                       mcmc$sigma2 <- array(NA, dim = c(Nit, Q))
                       
                       initial <- init()
                       
                       is_stable <- FALSE
                       attempt <- 1
                       while (!is_stable) {
                         random_edges_B0 <- matrix(rbinom(Q * Q, 1, target_density), nrow = Q, ncol = Q)
                         diag(random_edges_B0) <- 0 
                         random_beta_B0 <- random_edges_B0 * matrix(rnorm(Q * Q, mean = 0, sd = 0.01), nrow = Q, ncol = Q)
                         max_eigen <- max(abs(eigen(random_beta_B0)$values))
                         if (max_eigen < 0.95) {
                           is_stable <- TRUE
                         }
                         attempt <- attempt + 1
                       }
                       
                       initial$gamma_beta[1, , ] <- random_edges_B0
                       initial$beta[1, , ] <- random_beta_B0
                       
                       for (l in 2:(L+1)) {
                         random_edges <- matrix(rbinom(Q * Q, 1, target_density), nrow = Q, ncol = Q)
                         initial$gamma_beta[l, , ] <- random_edges
                         initial$beta[l, , ] <- random_edges * matrix(rnorm(Q * Q, mean = 0, sd = 0.01), nrow = Q, ncol = Q)
                       }
                       
                       initial <- init() 
                       mcmc$beta[1,,,] <- initial$beta
                       mcmc$gamma_beta[1,,,] <- initial$gamma_beta
                       mcmc$nu_beta[1,,,] <- initial$nu_beta
                       mcmc$rho_beta[1] <- initial$rho_beta
                       mcmc$alpha[1,,,] <- initial$alpha
                       mcmc$gamma_alpha[1,,,] <- initial$gamma_alpha
                       mcmc$nu_alpha[1,,,] <- initial$nu_alpha
                       mcmc$rho_alpha[1] <- initial$rho_alpha
                       mcmc$Z <- initial$Z
                       mcmc$mu[1,] <- initial$mu
                       mcmc$sigma2[1,] <- initial$sigma2
                       
                       for (nit in 2:Nit){
                         if(nit %% 100 == 0) cat(sprintf("  Sample %d -> Iteration: %d / %d\n", bs_idx, nit, Nit))
                         
                         mcmc$beta[nit,1,,] <- update_beta1(mcmc$beta[nit-1,1,,], mcmc$beta[nit-1,2,,], mcmc$beta[nit-1,3,,], 
                                                            mcmc$gamma_beta[nit-1,,,], mcmc$nu_beta[nit-1,,,], 
                                                            mcmc$alpha[nit-1,1,,], mcmc$alpha[nit-1,2,,], mcmc$alpha[nit-1,3,,], 
                                                            mcmc$Z, mcmc$mu[nit-1,], mcmc$sigma2[nit-1,])
                         mcmc$beta[nit,2,,] <- update_beta2_rcpp(mcmc$beta[nit,1,,], mcmc$beta[nit-1,3,,],
                                                                 mcmc$alpha[nit-1,1,,], mcmc$alpha[nit-1,2,,], mcmc$alpha[nit-1,3,,],
                                                                 mcmc$gamma_beta[nit-1,2,,], mcmc$nu_beta[nit-1,2,,],
                                                                 mcmc$Z, mcmc$mu[nit-1,], mcmc$sigma2[nit-1,], n, J, Q, S, Y, X)
                         mcmc$beta[nit,3,,] <- update_beta3_rcpp(mcmc$beta[nit,1,,], mcmc$beta[nit,2,,],
                                                                 mcmc$alpha[nit-1,1,,], mcmc$alpha[nit-1,2,,], mcmc$alpha[nit-1,3,,],
                                                                 mcmc$gamma_beta[nit-1,3,,], mcmc$nu_beta[nit-1,3,,],
                                                                 mcmc$Z, mcmc$mu[nit-1,], mcmc$sigma2[nit-1,], n, J, Q, S, Y, X)
                         
                         mcmc$gamma_beta[nit,,,] <- update_gamma_beta(mcmc$beta[nit,,,], mcmc$nu_beta[nit-1,,,], mcmc$rho_beta[nit-1])
                         mcmc$nu_beta[nit,,,] <- update_nu_beta(mcmc$beta[nit,,,], mcmc$gamma_beta[nit,,,])
                         mcmc$rho_beta[nit] <- update_rho_beta(mcmc$gamma_beta[nit,,,])
                         
                         mcmc$alpha[nit,1,,] <- update_alpha1_rcpp(mcmc$beta[nit,1,,], mcmc$beta[nit,2,,], mcmc$beta[nit,3,,],
                                                                   mcmc$alpha[nit-1,2,,], mcmc$alpha[nit-1,3,,],
                                                                   mcmc$gamma_alpha[nit-1,1,,], mcmc$nu_alpha[nit-1,1,,],
                                                                   mcmc$Z, mcmc$mu[nit-1,], mcmc$sigma2[nit-1,], n, J, Q, S, Y, X)
                         mcmc$alpha[nit,2,,] <- update_alpha2_rcpp(mcmc$beta[nit,1,,], mcmc$beta[nit,2,,], mcmc$beta[nit,3,,],
                                                                   mcmc$alpha[nit,1,,], mcmc$alpha[nit-1,3,,],
                                                                   mcmc$gamma_alpha[nit-1,2,,], mcmc$nu_alpha[nit-1,2,,],
                                                                   mcmc$Z, mcmc$mu[nit-1,], mcmc$sigma2[nit-1,], n, J, Q, S, Y, X)
                         mcmc$alpha[nit,3,,] <- update_alpha3_rcpp(mcmc$beta[nit,1,,], mcmc$beta[nit,2,,], mcmc$beta[nit,3,,],
                                                                   mcmc$alpha[nit,1,,], mcmc$alpha[nit,2,,],
                                                                   mcmc$gamma_alpha[nit-1,3,,], mcmc$nu_alpha[nit-1,3,,],
                                                                   mcmc$Z, mcmc$mu[nit-1,], mcmc$sigma2[nit-1,], n, J, Q, S, Y, X)
                         
                         mcmc$gamma_alpha[nit,,,] <- update_gamma_alpha(mcmc$alpha[nit,,,], mcmc$nu_alpha[nit-1,,,], mcmc$rho_alpha[nit-1])
                         mcmc$nu_alpha[nit,,,] <- update_nu_alpha(mcmc$alpha[nit,,,], mcmc$gamma_alpha[nit,,,])
                         mcmc$rho_alpha[nit] <- update_rho_alpha(mcmc$gamma_alpha[nit,,,])
                         
                         mcmc$Z <- update_Z_rcpp(mcmc$beta[nit,1,,], mcmc$beta[nit,2,,], mcmc$beta[nit,3,,], 
                                                 mcmc$alpha[nit,1,,], mcmc$alpha[nit,2,,], mcmc$alpha[nit,3,,], 
                                                 mcmc$mu[nit-1,], mcmc$sigma2[nit-1,], n, J, Q, S, Y, X)
                         
                         mcmc$mu[nit,] <- update_mu_rcpp(mcmc$beta[nit,1,,], mcmc$beta[nit,2,,], mcmc$beta[nit,3,,],
                                                         mcmc$alpha[nit,1,,], mcmc$alpha[nit,2,,], mcmc$alpha[nit,3,,],
                                                         mcmc$Z, mcmc$sigma2[nit-1,], n, J, Q, S, Y, X)
                         
                         mcmc$sigma2[nit,] <- update_sigma2_rcpp(mcmc$beta[nit,1,,], mcmc$beta[nit,2,,], mcmc$beta[nit,3,,],
                                                                 mcmc$alpha[nit,1,,], mcmc$alpha[nit,2,,], mcmc$alpha[nit,3,,],
                                                                 mcmc$Z, mcmc$mu[nit,], n, J, Q, S, Y, X, a_sigma, b_sigma)
                       }
                       
                       # ----------------------------------------------------------------------------------------
                       # Collapse Chains and Extract Graphs for Current Sample
                       # ----------------------------------------------------------------------------------------
                       
                       # ----------------------------------------------------------------------------------------
                       # Collapse Chains and Extract Polarity Graphs for Current Sample
                       # ----------------------------------------------------------------------------------------
                       
                       burn.in <- Nit / 10
                       post_index <- seq(burn.in + 1, Nit, by = thin.fac)
                       
                       # 1. Calculate edge inclusion (0 or 1) based on your PIP threshold
                       pip_contemp <- (colMeans(mcmc$gamma_beta[post_index,1,,]) > pip_threshold) * 1.0 
                       pip_lag1    <- (colMeans(mcmc$gamma_beta[post_index,2,,]) > pip_threshold) * 1.0 
                       pip_lag2    <- (colMeans(mcmc$gamma_beta[post_index,3,,]) > pip_threshold) * 1.0 
                       
                       # 2. Extract the polarity (-1 or 1) from the actual beta coefficients
                       sign_contemp <- sign(colMeans(mcmc$beta[post_index,1,,]))
                       sign_lag1    <- sign(colMeans(mcmc$beta[post_index,2,,]))
                       sign_lag2    <- sign(colMeans(mcmc$beta[post_index,3,,]))
                       
                       # 3. Multiply inclusion by polarity to get the final matrix (-1, 0, 1)
                       graph_contemp <- pip_contemp * sign_contemp
                       graph_lag1    <- pip_lag1 * sign_lag1
                       graph_lag2    <- pip_lag2 * sign_lag2
                       
                       # Assign row and column names
                       rownames(graph_contemp) <- paste0("Target_", vars)
                       colnames(graph_contemp) <- paste0("Source_", vars)
                       rownames(graph_lag1) <- paste0("Target_", vars)
                       colnames(graph_lag1) <- paste0("Source_", vars)
                       rownames(graph_lag2) <- paste0("Target_", vars)
                       colnames(graph_lag2) <- paste0("Source_", vars)
                       
                       csv_path_contemp <- file.path(main_dir, "bootstrap_graphs_csv", sprintf("graph_sample_%03d_contemp.csv", bs_idx))
                       csv_path_lag1    <- file.path(main_dir, "bootstrap_graphs_csv", sprintf("graph_sample_%03d_lag1.csv", bs_idx))
                       csv_path_lag2    <- file.path(main_dir, "bootstrap_graphs_csv", sprintf("graph_sample_%03d_lag2.csv", bs_idx))
                       
                       write.csv(graph_contemp, file = csv_path_contemp, row.names = TRUE)
                       write.csv(graph_lag1, file = csv_path_lag1, row.names = TRUE)
                       write.csv(graph_lag2, file = csv_path_lag2, row.names = TRUE)
                       
                       # Return Success Message to Results List
                       return(sprintf("SUCCESS: Sample %d processed and saved.", bs_idx))
                       
                     }, error = function(e) {
                       return(sprintf("ERROR in Sample %d: %s", bs_idx, e$message))
                     })
                   }

# Stop the cluster when finished
stopCluster(cl)

execution_time <- (proc.time() - overall_start.time)[3]
cat("\n======================================================\n")
cat(" PARALLEL EXECUTION REPORT \n")
cat("======================================================\n")
print(unlist(results))
cat(sprintf("\nTotal Execution Time: %.2f seconds \n", execution_time))
cat("======================================================\n")