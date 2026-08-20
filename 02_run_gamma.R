# THE rwMAP and rawMAP PAPER
# Evaluate sensitivity to gamma in rMAP prior
#
# 2026-06-15


rm(list = ls())
library(doParallel)
library(foreach)
library(tidyverse)
library(dplyr)

# setwd("/hpc/home/pw134/aim1/20260615")

# ---- Arguments ----
args <- commandArgs(trailingOnly = TRUE)

job_id <- as.numeric(args[1]); #job_id <- 9

# ---- Parallel setup ----
cluster <- 30    # number of parallel workers
nsim    <- 1000   # simulations per worker per job

cl <- makeCluster(cluster)
registerDoParallel(cl)
on.exit(stopCluster(cl))


# ---- Parameter settings ----
B_values       <- c(1, 2, 3)
lambda_values  <- 0.37
xi_values      <- c(0, c(0.2, 0.4, 0.6, 1), -c(0.2, 0.4, 0.6, 1))
sd_y_ec_values <- c(1, 3)
gamma_values   <- seq(0.7, 0.9, by = 0.05)

scenarios <- expand_grid(B = B_values, lambda = lambda_values,
                         xi = xi_values, sd_y_ec = sd_y_ec_values,
                         gamma = gamma_values) %>% 
  mutate(case = row_number())

# One SLURM array task = one scenario
scenario <- scenarios[job_id, ]

# ---- (2) Parallel simulation ----
comb <- function(x, ...) {  
  mapply(rbind,x,...,SIMPLIFY=FALSE)
}

start <- Sys.time()
OUT <- foreach(iter = seq_len(nsim), .combine = "comb", .multicombine = TRUE, .packages = c("dplyr","tibble")) %dopar% {
  source("01_functions.R")
  source("01_one_iter.R")
  
  seed <- 1000000 * scenario$case + iter
  set.seed(seed)
  
  out <- one_iter_gamma(scenario)
  res <- out %>% mutate(case = scenario$case, iter = iter, seed = seed)
  
  list(res = res)
}

end <- Sys.time()
end - start

# Save results
write_csv(OUT$res, file.path("sim_gamma", paste0("res_case_", scenario$case, ".csv")))
