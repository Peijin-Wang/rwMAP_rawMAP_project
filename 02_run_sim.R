# THE rwMAP and rawMAP PAPER
# Main simulation runner
#
# 2026-3-7

rm(list = ls())
library(doParallel)
library(foreach)
library(tidyverse)
library(dplyr)

# ---- Parallel setup ---
cluster <- 50 # number of parallel workers
nsim    <- 10 # simulations per worker per job
cl <- makeCluster(cluster)
registerDoParallel(cl)
getDoParWorkers()

# setwd("/hpc/home/pw134/aim1/20251007")
args <- (commandArgs(TRUE))
rct_id <- as.numeric(args[1]); #rct_id <- 1  # selects RCT scenario
job_id <- as.numeric(args[2]); #job_id <- 1

# ---- (1) Parameter settings ----
B_values       <- c(1, 2, 3)
lambda_values  <- c(0.37, 0)
d_mu_values    <- c(0, c(0.2, 0.4, 0.6, 1), -c(0.2, 0.4, 0.6, 1))
d_sd_values    <- sqrt(c(1, 2, 3, 5, 10))

## RCT settings: only B and lambda matter for RCT
rct_grid_full <- expand.grid(lambda = lambda_values, B = B_values, KEEP.OUT.ATTRS = FALSE)
rct_grid_full$rct_par <- seq_len(nrow(rct_grid_full))
rct_grid <- rct_grid_full %>% filter(rct_par == rct_id)

## EC settings: contains d_mu and d_sd
ec_grid <- expand.grid(d_mu = d_mu_values, d_sd = d_sd_values, KEEP.OUT.ATTRS = FALSE)
ec_grid$ec_par <- seq_len(nrow(ec_grid))

# ---- (2) Parallel simulation ----
comb <- function(x, ...) {  
  mapply(rbind,x,...,SIMPLIFY=FALSE)
}

OUT <- foreach(i = 1:cluster, .combine = "comb", .multicombine = TRUE, .packages = c("dplyr","tibble")) %dopar% {
  source("01_functions.R")
  source("01_one_iter.R")
  
  start_seed <- (job_id - 1) * (nsim * cluster) + nsim * (i - 1) + 1
  end_seed   <- (job_id - 1) * (nsim * cluster) + nsim * (i - 1) + nsim
  
  res <- res_int <- tibble()
  for(iter in start_seed:end_seed) {
    set.seed(iter)
    for(r in seq_len(nrow(rct_grid))) {
      rct_scenario <- rct_grid[r,]
      rct_par      <- rct_scenario$rct_par
      no_borrow    <- one_iter_rct(rct_scenario)
      
      for(e in seq_len(nrow(ec_grid))) {
        ec_scenario <- ec_grid[e,]
        ec_par      <- ec_scenario$ec_par
        
        out     <- one_iter_ec(ec_scenario, no_borrow)
        res     <- rbind(res, out$output %>% mutate(rct_par = rct_par, ec_par = ec_par, iter = iter))
        res_int <- rbind(res_int, out$output_int %>% mutate(rct_par = rct_par, ec_par = ec_par, iter = iter))
      }
    }
  }
  list(res = res, res_int = res_int)
}

# Save results
write_csv(OUT$res, file = paste0("simulations/simulations_res/res", rct_id, "-", job_id, ".csv"))
write_csv(OUT$res_int, file = paste0("simulations/simulations_res_int/res_int", rct_id, "-", job_id, ".csv"))
