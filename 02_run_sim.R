# THE rwMAP and rawMAP PAPER
# Main simulation runner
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

job_id <- as.numeric(args[1]); # job_id <- 9
cov_adj_id <- as.logical(args[2]); # cov_adj_id <- T

# ---- Parallel setup ----
cluster <- 30    # number of parallel workers
nsim    <- 1000   # simulations per worker per job

cl <- makeCluster(cluster)
registerDoParallel(cl)
on.exit(stopCluster(cl))


# ---- Parameter settings ----
B_values       <- c(1, 2, 3)
lambda_values  <- c(0.37, 0)
mu_x1_ec_values <- c(0, 0.1)
xi_values <- c(0, c(0.2, 0.4, 0.6, 1), -c(0.2, 0.4, 0.6, 1))
sd_y_ec_values   <- c(1, 3)
cov_adj_values <- c(T, F)

scenarios <- expand_grid(B = B_values, lambda = lambda_values,
                         mu_x1_ec = mu_x1_ec_values, xi = xi_values,
                         sd_y_ec = sd_y_ec_values, cov_adj = cov_adj_values,
                         KEEP.OUT.ATTRS = FALSE) %>% 
  mutate(case = row_number()) %>% 
  filter(cov_adj == cov_adj_id)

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
  
  out     <- one_iter(scenario)
  res     <- out$output %>% mutate(case = scenario$case, iter = iter, seed = seed)
  res_int <- out$output_int %>% mutate(case = scenario$case, iter = iter, seed = seed)

  list(res = res, res_int = res_int)
}

end <- Sys.time()
end - start

# Save results
write_csv(OUT$res, file.path("sim", paste0("res_covadj_", cov_adj_id, "_case_", scenario$case, ".csv")))
write_csv(OUT$res_int, file.path("sim", paste0("res_int_covadj_", cov_adj_id, "_case_", scenario$case, ".csv")))
