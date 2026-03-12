# The rwMAP and rawMAP Paper
# Core functions: data generation, Bayesian borrowing models and output summaries.
# Called by 01_one_iter.R during simulation.
#
# 2026-3-7

library(tidyverse)
library(rjags)    # run jags
library(RBesT)    # rMAP prior

# ---- EC and RCT data generating function ----
#' Data generating functions for one RCT or one EC dataset at a time
#' @param type generate "rct" or "ec"
#' @param n_rct RCT sample size
#' @param B RCT allocation ratio B:1
#' @param n_ec EC sample size
#' @param lambda treatment effect
#' @param mu_cc cc population mean
#' @param sd_cc cc population sd
#' @param d_mu mu_ec = mu_cc + d_mu
#' @param d_sd sd_ec = sd_cc * d_sd
gene_data_fun <- function(type = "rct",
                          n_rct = 200, B = 1, n_ec = 200, 
                          mu_cc = 10, sd_cc = 1, d_mu = 0, d_sd = 1,
                          lambda = 0) {
  if(type == "rct") {
    n_cc <- round(n_rct/(B+1)); n_t <- n_rct - n_cc
    A <- c(rep(0, n_cc), rep(1, n_t)) # treatment assignment
    Z <- rep(1, n_rct)                # trial indicator
    
    y <- c(rnorm(n_cc, mu_cc, sd_cc), rnorm(n_t, mu_cc + lambda, sd_cc))
  }else if(type == "ec") {
    A <- Z <- rep(0, n_ec)
    y <- rnorm(n_ec, mu_cc + d_mu, sd_cc * d_sd)
  }
  data <- data.frame(A, Z, y)
  
  return(data)
}

# ---- No borrowing ----
no_borrow_fun <- function(data) {
  # jags data
  X           <- as.matrix(cbind(1, data$A))
  colnames(X) <- c("Intercept", "A")
  jags_data   <- list(n = nrow(data), p = ncol(X), X = X, y = data$y)
  
  # compile model
  model <- jags.model(file = "jags/no_borrow.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  params    <- c("beta", "pred")
  samples   <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  # post dist summary
  post_summary <- data.frame(b0.m = s_samples$statistics["beta[1]","Mean"], b0.sd = s_samples$statistics["beta[1]","SD"], 
                             b0.cl = s_samples$quantiles["beta[1]","2.5%"], b0.cu = s_samples$quantiles["beta[1]","97.5%"],
                             b_trt.m = s_samples$statistics["beta[2]","Mean"], b_trt.sd = s_samples$statistics["beta[2]","SD"], 
                             b_trt.cl = s_samples$quantiles["beta[2]","2.5%"], b_trt.cu = s_samples$quantiles["beta[2]","97.5%"]) %>% 
    mutate(post_p = mean(samples[[1]][,"beta[2]"] > 0),
           ess = 0)
  
  pred <- samples[,"pred"][[1]]
  
  return(list(post_summary = post_summary, pred = pred, var_b_trt = post_summary$b_trt.sd^2))
} 


# ---- Full borrowing ----
#' @param rct RCT data
#' @param ec EC data
#' @param var_b_trt0 variance of treatment effect from no borrowing (reference)
full_borrow_fun <- function(rct, ec, var_b_trt0) {
  # combine rct and ec data
  data   <- rbind(rct, ec %>% dplyr::select(-ec_id))
  output <- no_borrow_fun(data)
  
  # ESS
  update_ess   <- pmax(nrow(rct) * (var_b_trt0 / output$var_b_trt - 1), 0)
  post_summary <- output$post_summary %>% mutate(ess = update_ess)
  
  return(post_summary)
}


# ---- Test-then-pool ----
#' @param rct RCT data
#' @param ec EC data
#' @param var_b_trt0 variance of treatment effect from no borrowing (reference)
#' @param alpha significance level for no heterogeneity
test_then_pool_fun <- function(rct, ec, var_b_trt0, alpha = 0.05){
  ec_ids <- unique(ec$ec_id)
  
  # two-sample t test
  select_ec <- NULL
  for(i in 1:length(ec_ids)) {
    ec_i    <- ec %>% filter(ec_id == ec_ids[i]) %>% dplyr::select(-ec_id)
    dt_test <- rbind(rct %>% filter(A == 0), ec_i)
    fit     <- lm(y ~ Z, data = dt_test)
    pval    <- summary(fit)$coef["Z", "Pr(>|t|)"]
    # include EC if we fail to reject H0 (no significant drift)
    select_ec <- c(select_ec, as.numeric(pval >= alpha))
  }
  
  # pool RCT with selected ECs only
  combine <- rbind(rct, ec %>% filter(ec_id %in% ec_ids[as.logical(select_ec)]) %>% 
                     dplyr::select(-ec_id))
  
  output       <- no_borrow_fun(combine)
  update_ess   <- pmax(nrow(rct) * (var_b_trt0 / output$var_b_trt - 1), 0)
  post_summary <- output$post_summary %>% mutate(ess = update_ess)
  
  return(list(post_summary = post_summary, n_ec = sum(select_ec)))
}

# ---- rMAP prior ----
## (1) (unweighted) MAP prior ####
map_fun <- function(ec) {
  # compute per-EC SE for gMAP input
  ec$y_se <- rep(ec %>% group_by(ec_id) %>% summarise(y_se = sd(y)/sqrt(n())) %>% pull(y_se),
                 times = ec %>% group_by(ec_id) %>% summarise(n = n()) %>% pull(n))
  ec$ec_id <- as.factor(ec$ec_id)
  
  # fit MAP prior with half-normal heterogeneity prior
  options(RBesT.MC.control=list(adapt_delta = 0.999))
  map_mcmc <- gMAP(cbind(y, y_se) ~ 1 | ec_id, data = ec, family = "gaussian",
                   tau.dist = "HalfNormal", tau.prior = 0.5, beta.prior = sqrt(100),
                   REdist = "normal", iter = 15000, warmup = 5000, chains = 1)
  
  map <- automixfit(map_mcmc, type = "normal") # parametric mixture approximation
  
  return(map)
}

my_map_fun <- function(ec) {
  # jags data
  X           <- as.matrix(rep(1, nrow(ec)), nrow = nrow(ec))
  colnames(X) <- c("Intercept")
  jags_data   <- list(n = nrow(ec), p = ncol(X), X = X, y = ec$y, trial_id = ec$ec_id,
                      H = max(ec$ec_id))
  
  # compile model
  model <- jags.model(file = "jags/map.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  ## draw posterior predictive samples for a new trial
  params  <- "beta_new"
  samples <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  
  ## fit normal mixture to posterior predictive samples
  map_b0 <- automixfit(samples[[1]][,"beta_new"], type = "norm")
  
  return(map_b0)
}

## (2) wR of rMAP ####
#' @param map MAP prior
#' @param rct RCT data
#' @param ec EC data
#' @param wR_seq wR candidates
#' @param gamma threshold in determining weight
wR_fun <- function(map, rct, ec, wR_seq = seq(0.1, 1, 0.1), gamma = 0.8) {
  Y <- rct$y; X <- rct$A
  sd_ec <- sd(ec$y)
  
  pval <- NULL
  for (w in wR_seq) {
    rmap      <- robustify(map, weight = w, mean = 0, sigma = 100) # add vague component with weight w
    rmap_pred <- preddist(rmap, n = 1000, sigma = sd_ec) # predictive distribution
    
    T0   <- mean(Y[X == 0])            # sufficient statistic: CC mean
    f_t0 <- dmix(rmap_pred, T0)        # predictive density at observed T0
    f_t  <- dmix(rmap_pred, rmix(rmap_pred, n = 1000))
    pval <- c(pval, mean(f_t <= f_t0)) # ppp
  }
  
  # smallest wR with ppp > gamma; default to no robustification (wR=1) if none found
  final.ind <- which(pval > gamma)
  pos_wR    <- wR_seq[final.ind]
  wR        <- ifelse(length(pos_wR) == 0, 1, min(pos_wR))
  
  return(wR)
}

## (3) rMAP prior ####
#' @param map MAP prior
#' @param rct dataframe: RCT data
#' @param var_b_trt0 numeric: variance of treatment effect from no borrowing (reference)
#' @param weight numeric: weight of vague component in rMAP prior
rmap_fun <- function(map, rct, var_b_trt0, weight = 0.1) {
  # robustify MAP by mixing in a vague normal component
  rmap <- robustify(map, weight = weight, mean = 0, sigma = 100)
  
  # jags data
  X           <- as.matrix(cbind(1, rct$A))
  colnames(X) <- c("Intercept", "A")
  jags_data   <- list(n = nrow(rct), p = ncol(X), X = X, y = rct$y,
                      rmap = rmap, dd = ncol(rmap))
  
  # compile model
  model <- jags.model(file = "jags/rmap.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  params <- "beta"
  samples <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  post_summary <- data.frame(b0.m = s_samples$statistics["beta[1]","Mean"], b0.sd = s_samples$statistics["beta[1]","SD"], 
                             b0.cl = s_samples$quantiles["beta[1]","2.5%"], b0.cu = s_samples$quantiles["beta[1]","97.5%"],
                             b_trt.m = s_samples$statistics["beta[2]","Mean"], b_trt.sd = s_samples$statistics["beta[2]","SD"], 
                             b_trt.cl = s_samples$quantiles["beta[2]","2.5%"], b_trt.cu = s_samples$quantiles["beta[2]","97.5%"]) %>% 
    mutate(post_p = mean(samples[[1]][,"beta[2]"] > 0),
           ess = pmax(nrow(rct) * (var_b_trt0 / b_trt.sd^2 - 1), 0))
  
  return(post_summary)
}

# ---- rwMAP prior ----
## (1) Individual weight for EC ####
#' @param ec dataframe: EC data
#' @param pred posterior predictive distribution of no-borrow model for CC
w_ec_fun <- function(ec, pred) {
  Y0      <- ec$y
  kde     <- density(pred) # posterior predictive density of reference model
  range_x <- range(kde$x)
  
  ppp <- NULL
  for (i in 1:length(Y0)) {
    x0 <- Y0[i] # observed EC
    if (x0 < range_x[1] || x0 > range_x[2]) {
      # if x0 out of range of posterior predict dist samples, f assign to a very small number
      f_x0 <- 1e-05
    } else {
      f_x0 <- approx(kde$x, kde$y, xout = x0)$y
    }
    f_x <- approx(kde$x, kde$y, xout = pred)$y
    ppp <- c(ppp, mean(f_x <= f_x0)) # posterior predictive p-value
  }
  
  return(ppp)
}

## (2) wMAP prior ####
#' @param ec dataframe: EC data
#' @param w_ec vector: EC individual weights
wmap_fun <- function(ec, w_ec) {
  # jags data
  X           <- as.matrix(rep(1, nrow(ec)), nrow = nrow(ec))
  colnames(X) <- c("Intercept")
  jags_data   <- list(n = nrow(ec), p = ncol(X), X = X, y = ec$y, trial_id = ec$ec_id,
                      w = w_ec, H = max(ec$ec_id),
                      zeros = rep(0, nrow(ec)))
  
  # compile model
  model <- jags.model(file = "jags/wmap.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  params <- "beta_new"
  samples <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  # parametric approx MAP
  map_b0 <- automixfit(samples[[1]][,"beta_new"], type = "norm")
  
  return(map_b0)
}

# ---- rawMAP prior ----
# (1) Bayesian p-value ####
#' @param map MAP prior
#' @param rct RCT data
#' @param ec EC data
box_p_fun <- function(map, rct, ec) {
  sd_ec <- sd(ec$y)
  
  map_pred <- preddist(map, n = 1000, sigma = sd_ec) # predictive distribution
  T0   <- mean(rct[rct$A == 0, ]$y) # sufficient stat of CC
  f_t0 <- dmix(map_pred, T0)        # predictive prior density at T=t0
  f_t  <- dmix(map_pred, rmix(map_pred, n = 1000))
  pval <- mean(f_t <= f_t0)
  
  return(pval)
}

# (2) rawMAP prior ####
#' @param map MAP prior
#' @param wmap wMAP prior
#' @param wR_map weight in rMAP prior
#' @param wR_wmap weight in rwMAP prior
#' @param delta_p prior probability of selecting rMAP (=1-box_p)
#' @param rct RCT data
#' @param var_b_trt0 variance of treatment effect from no borrowing (reference)
rawmap_fun <- function(map, wmap, wR_map, wR_wmap,  delta_p, rct, var_b_trt0) {
  # robustify MAP and wMAP
  rmap <- robustify(map, weight = wR_map, mean = 0, sigma = 100)
  rwmap <- robustify(wmap, weight = wR_wmap, mean = 0, sigma = 100)
  
  # jags data
  X           <- as.matrix(cbind(1, rct$A))
  colnames(X) <- c("Intercept", "A")
  jags_data   <- list(n = nrow(rct), p = ncol(X), X = X, y = rct$y,
                      rmap = rmap, d_rmap = ncol(rmap),
                      rwmap = rwmap, d_rwmap = ncol(rwmap),
                      delta_p =  delta_p)
  
  # compile model
  model <- jags.model(file = "jags/rawmap.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  params    <- c("beta", "delta")
  samples   <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  # post dist summary
  post_summary <- data.frame(b0.m = s_samples$statistics["beta[1]","Mean"], b0.sd = s_samples$statistics["beta[1]","SD"], 
                             b0.cl = s_samples$quantiles["beta[1]","2.5%"], b0.cu = s_samples$quantiles["beta[1]","97.5%"],
                             b_trt.m = s_samples$statistics["beta[2]","Mean"], b_trt.sd = s_samples$statistics["beta[2]","SD"], 
                             b_trt.cl = s_samples$quantiles["beta[2]","2.5%"], b_trt.cu = s_samples$quantiles["beta[2]","97.5%"]) %>% 
    mutate(post_p = mean(samples[[1]][,"beta[2]"] > 0),
           ess = pmax(nrow(rct) * (var_b_trt0 / b_trt.sd^2 - 1), 0))
  
  delta <- s_samples$statistics["delta","Mean"]
  
  return(list(post_summary = post_summary, delta = delta))
}


# ---- Commensurate prior ----
#' @param rct RCT data
#' @param ec EC data
#' @param var_b_trt0 variance of treatment effect from no borrowing (reference)
cp_fun <- function(rct, ec, var_b_trt0) {
  # spike-and-slab prior hyper parameters
  p0 <- 0.5; Sl <- 0.1; Su <- 2; K <- 5000
  
  # jags data
  X           <- as.matrix(cbind(1, rct$A))
  colnames(X) <- c("Intercept", "A")
  
  H   <- length(unique(ec$ec_id))
  XEC <- as.matrix(rep(1, nrow(ec)), nrow = nrow(ec))
  colnames(XEC) <- c("Intercept")
  
  jags_data <- list(n = nrow(rct), p = ncol(X), X = X, y = rct$y,
                    nEC = nrow(ec), H = H, XEC = XEC, yEC = ec$y, trial_id = ec$ec_id,
                    p0 = p0, Sl = Sl, Su = Su, K = K)
  
  # compile model
  model <- jags.model(file = "jags/cp.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  params <- c("beta","index")
  samples <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  s_samples <- summary(samples)
  
  # post dist summary
  post_summary <- data.frame(b0.m = s_samples$statistics["beta[1]","Mean"], b0.sd = s_samples$statistics["beta[1]","SD"], 
                             b0.cl = s_samples$quantiles["beta[1]","2.5%"], b0.cu = s_samples$quantiles["beta[1]","97.5%"],
                             b_trt.m = s_samples$statistics["beta[2]","Mean"], b_trt.sd = s_samples$statistics["beta[2]","SD"], 
                             b_trt.cl = s_samples$quantiles["beta[2]","2.5%"], b_trt.cu = s_samples$quantiles["beta[2]","97.5%"]) %>% 
    mutate(post_p = mean(samples[[1]][,"beta[2]"] > 0),
           ess = pmax(nrow(rct) * (var_b_trt0 / b_trt.sd^2 - 1), 0))
  
  slab <- s_samples$statistics["index","Mean"]
  
  return(list(post_summary = post_summary, slab = slab))
}


# ---- Summary stat of output ----
#' @param summary dataframe: post summary statistics
#' @param b0 numeric: true intercept
#' @param b_trt numeric: true treatment effect
output_fun <- function(summary, b0, b_trt) {
  # bias
  b0.bias    <- summary$b0.m - b0
  b_trt.bias <- summary$b_trt.m - b_trt
  # mse
  b0.mse   <- (summary$b0.m - b0)^2
  b_trt.mse <- (summary$b_trt.m - b_trt)^2
  # reject H0
  rej <- (summary$b_trt.cl > 0 | summary$b_trt.cu < 0)
  
  output <- cbind(summary, data.frame(b0.bias, b_trt.bias, b0.mse, b_trt.mse, rej))
  
  return(output)
}
