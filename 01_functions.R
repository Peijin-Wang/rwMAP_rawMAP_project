# THE rwMAP and rawMAP PAPER
# Core functions: data generation, Bayesian borrowing models and output summaries.
# Called by 01_one_iter.R during simulation.
#
# 2026-06-15

library(tidyverse)
library(rjags)    # run jags
library(RBesT)    # rMAP prior

# ---- EC and RCT data generating function ----
#' Data generating functions for one RCT or one EC dataset at a time
#' @param type generate "rct" or "ec"
#' @param n RCT or EC sample size
#' @param B RCT allocation ratio B:1
#' @param lambda treatment effect
#' @param beta0 outcome model intercept
#' @param beta1 outcome model slope of x1
#' @param beta2 outcome model slope of x2
#' @param xi mean different between EC and CC
#' @param sd_y random error standard deviation
gene_data_fun <- function(type = "rct",
                          n = 200, B = 1,
                          beta0 = 10, beta1 = 1, beta2 = 1, xi = 0,
                          mu_x1 = 0, sd_x1 = 1, p_x2 = 0.5,
                          sd_y = 1, lambda = 0) {
  
  x1 <- rnorm(n, mu_x1, sd_x1)
  x2 <- rbinom(n, 1, p_x2)
  
  if(type == "rct") {
    n_cc <- round(n/(B+1)); n_t <- n - n_cc
    A <- c(rep(0, n_cc), rep(1, n_t)) # treatment assignment
    Z <- rep(1, n)                # trial indicator
  }else if(type == "ec") {
    A <- Z <- rep(0, n)
  }
  
  mu_y <- beta0 + lambda*A + beta1*x1 + beta2*x2 + (1-Z)*xi 
  y    <- rnorm(n, mu_y, sd_y)
  
  data <- data.frame(A, Z, x1, x2, y)
  
  return(data)
}

# ---- No borrowing ----
#' @param data input data
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
no_borrow_fun <- function(data, cov_form) {
  # jags data
  X <- model.matrix(update(cov_form, ~ A + .), data = data) # ~ A + x1 + x2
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
  
  return(list(post_summary = post_summary, var_b_trt = post_summary$b_trt.sd^2))
} 


# ---- Full borrowing ----
#' @param rct RCT data
#' @param ec EC data
#' @param var_b_trt0 variance of treatment effect from no borrowing (reference)
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
full_borrow_fun <- function(rct, ec, var_b_trt0, cov_form) {
  # combine rct and ec data
  data   <- rbind(rct, ec %>% dplyr::select(-ec_id))
  output <- no_borrow_fun(data, cov_form)
  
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
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
test_then_pool_fun <- function(rct, ec, var_b_trt0, alpha = 0.05, cov_form){
  ec_ids <- unique(ec$ec_id)
  
  # two-sample t test
  select_ec <- NULL
  for(i in 1:length(ec_ids)) {
    ec_i    <- ec %>% filter(ec_id == ec_ids[i]) %>% dplyr::select(-ec_id)
    dt_test <- rbind(rct %>% filter(A == 0), ec_i)
    # conduct t test by fit linear regression
    fit <- lm(update(cov_form, y ~ Z + .), data = dt_test)
    pval    <- summary(fit)$coef["Z", "Pr(>|t|)"]
    # include EC if we fail to reject H0 (no significant drift)
    select_ec <- c(select_ec, as.numeric(pval >= alpha))
  }
  
  # pool RCT with selected ECs only
  combine <- rbind(rct, ec %>% filter(ec_id %in% ec_ids[as.logical(select_ec)]) %>% 
                     dplyr::select(-ec_id))
  
  output       <- no_borrow_fun(combine, cov_form)
  update_ess   <- pmax(nrow(rct) * (var_b_trt0 / output$var_b_trt - 1), 0)
  post_summary <- output$post_summary %>% mutate(ess = update_ess)
  
  return(list(post_summary = post_summary, n_ec = sum(select_ec)))
}

# ---- rMAP prior ----
## (1) MAP prior ####
#' @param ec EC data
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
map_fun <- function(ec, cov_form) {
  # jags data
  X <- model.matrix(cov_form, data = ec)
  jags_data   <- list(n = nrow(ec), p = ncol(X), X = X, y = ec$y, trial_id = ec$ec_id,
                      H = length(unique(ec$ec_id)))
  
  # compile model
  model <- jags.model(file = "jags/map.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  ## draw posterior predictive samples for a new trial
  params  <- "beta_new"
  samples <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  
  samples_mat <- as.matrix(samples[[1]])  # n.iter x p matrix
  
  # fit normal mixture to posterior predictive samples for each coefficient
  map_list <- vector("list", ncol(X))
  names(map_list) <- colnames(X)
  
  for (j in 1:ncol(X)) {
    col_name <- paste0("beta_new[", j, "]")
    if (!col_name %in% colnames(samples_mat)) col_name <- "beta_new"
    map_list[[j]] <- automixfit(samples_mat[, col_name], type = "norm")
  }
  
  return(map_list)
}

## (2) wR of rMAP ####
#' @param map_list  list of p MAP mixtures (output of my_map_fun)
#' @param rct       RCT data (must have columns matching X matrix)
#' @param ec        EC data
#' @param wR_seq    wR candidates
#' @param gamma     threshold for PPP
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
wR_fun <- function(map_list, rct, ec, wR_seq = seq(0.1, 1, 0.1), gamma = 0.8,
                   cov_form) {
  # numb. of coefficients
  p <- length(map_list)
  
  # sufficient statistics: OLS estimates from RCT control arm
  rct_cc  <- rct[rct$A == 0, ]
  X_rct <- model.matrix(cov_form, data = rct_cc)
  beta_hat <- coef(lm(update(cov_form, y ~ .), data = rct_cc))
  
  sd_ec <- sd(ec$y)
  
  wR <- numeric(p)
  names(wR) <- names(map_list)
  for (j in 1:p) {
    T0_j <- beta_hat[j]   # sufficient statistic for coefficient j
    pval <- numeric(length(wR_seq))
    
    for (wi in seq_along(wR_seq)) {
      w <- wR_seq[wi]
      # robustify MAP mixture for coefficient j
      rmap_j      <- robustify(map_list[[j]], weight = w, mean = 0, sigma = 100)
      rmap_pred_j <- preddist(rmap_j, n = nrow(rct_cc), sigma = sd_ec)
      
      # PPP: proportion of predictive draws less likely than observed T0_j
      f_t0        <- dmix(rmap_pred_j, T0_j)
      f_t         <- dmix(rmap_pred_j, rmix(rmap_pred_j, n = 1000))
      pval[wi]    <- mean(f_t <= f_t0)
    }
    
    # smallest wR with ppp > gamma; default to 1 if none found
    pos_wR <- wR_seq[pval > gamma]
    wR[j]  <- ifelse(length(pos_wR) == 0, 1, min(pos_wR))
  }
  
  return(wR)
}

## (3) rMAP prior ####
#' @param map_list MAP prior
#' @param rct dataframe: RCT data
#' @param var_b_trt0 numeric: variance of treatment effect from no borrowing (reference)
#' @param wR numeric: weight of vague component in rMAP prior
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
rmap_fun <- function(map_list, rct, var_b_trt0, wR, cov_form) {
  # jags data
  X <- model.matrix(update(cov_form, ~ A + .), data = rct)
  
  p <- ncol(X) # include A
  # robustify MAP by mixing in a vague normal component
  robust_list <- vector("list", p-1)
  for (j in 1:(p-1)) {
    robust_list[[j]] <- robustify(map_list[[j]], weight = wR[j], mean = 0, sigma = 100)
  }
  
  dd <- sapply(robust_list, ncol) 
  dd_max <- max(dd)
  
  # --- build [(p-1) x dd] arrays for JAGS ---
  rmap_w  <- matrix(NA, nrow = p-1, ncol = dd_max)
  rmap_m  <- matrix(NA, nrow = p-1, ncol = dd_max)
  rmap_sd <- matrix(NA, nrow = p-1, ncol = dd_max)
  
  for (j in 1:(p-1)) {
    dd_j <- dd[j]
    rmap_w[j, 1:dd_j]  <- robust_list[[j]]["w", ]
    rmap_m[j, 1:dd_j]  <- robust_list[[j]]["m", ]
    rmap_sd[j, 1:dd_j] <- robust_list[[j]]["s", ]
  }
  
  # jags data
  coef <- setdiff(seq_len(p), 2)   # beta indices that get rMAP
  jags_data <- list(n = nrow(rct), p = p, coef = coef, X = X, y = rct$y, dd = dd,
                    rmap_w = rmap_w, rmap_m = rmap_m, rmap_sd = rmap_sd)
  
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
## (1) Individual weight for EC without X ####
#' @param rct dataframe: RCT data
#' @param ec dataframe: EC data
#' @param pred posterior predictive distribution of no-borrow model for CC
w_ec_nox_fun <- function(rct, ec) {
  # jags model
  cc   <- rct[rct$A == 0, ]
  X_cc <- model.matrix(~ 1, data = cc)
  jags_data <- list(n = nrow(cc), p = ncol(X_cc), X = X_cc, y = cc$y)
  
  # compile model
  model <- jags.model(file = "jags/no_borrow.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  params <- "pred"
  samples <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  pred <- samples[,"pred"][[1]]
  
  # Individual level weights
  Y0      <- ec$y
  kde     <- density(pred) # posterior predictive density of reference model
  range_x <- range(kde$x)
  
  a_jh <- NULL
  for (i in 1:length(Y0)) {
    x0 <- Y0[i] # observed EC
    if (x0 < range_x[1] || x0 > range_x[2]) {
      # if x0 out of range of posterior predict dist samples, f assign to a very small number
      f_x0 <- 1e-05
    } else {
      f_x0 <- approx(kde$x, kde$y, xout = x0)$y
    }
    f_x <- approx(kde$x, kde$y, xout = pred)$y
    a_jh <- c(a_jh, mean(f_x <= f_x0)) # posterior predictive p-value
  }
  
  return(a_jh)
}

## (1) Individual weight for EC adjust for X ####
### Step 1. Filter EC by CC covariates ####
#' @param rct dataframe: RCT data
#' @param ec dataframe: EC data
#' @param vars variables
filter_ec_fun <- function(rct, ec, vars = c("x1", "x2")) {
  cc <- rct %>% filter(A == 0)
  
  ranges <- sapply(vars, function(v)
    c(min = min(cc[[v]], na.rm = TRUE),
      max = max(cc[[v]], na.rm = TRUE)))
  
  keep <- apply(ec[, vars], 1, function(x)
    all(x >= ranges["min", ] & x <= ranges["max", ]))
  
  ec_filtered <- ec[keep, ]
  
  return(ec_filtered)
}

### Step 2. Compute individual weight ####
#' @param rct dataframe: RCT data
#' @param ec dataframe: EC data
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
w_ec_x_fun <- function(rct, ec, cov_form) {
  # jags model
  cc   <- rct[rct$A == 0, ]
  X_cc <- model.matrix(cov_form, data = cc)
  X_ec <- model.matrix(cov_form, data = ec)
  
  jags_data <- list(n = nrow(cc), p = ncol(X_cc), X = X_cc, y = cc$y)
  
  # compile model
  model <- jags.model(file = "jags/no_borrow.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  n_iter <- 10000
  params    <- c("beta", "sigma_y")
  samples   <- coda.samples(model, variable.names = params, n.iter = n_iter, progress.bar = "none")
  draws         <- do.call(rbind, samples)
  beta_cols     <- grep("^beta", colnames(draws))
  beta_samples  <- draws[, beta_cols]
  sigma_samples <- draws[, "sigma_y"]
  
  # posterior predictive mean matrix
  #    mu_matrix[j, s] = X_ec[j,] %*% beta_samples[s,]
  mu_matrix <- X_ec %*% t(beta_samples)

  # Leverage correction: accounts for beta uncertainty inflating predictive variance
  XtXinv <- solve(t(X_cc) %*% X_cc)
  h_j    <- diag(X_ec %*% XtXinv %*% t(X_ec))   # [n_ec]
  
  a_jh <- sapply(1:nrow(ec), function(j) {
    # Predictive SD for patient j across all MCMC iterations
    pred_sd <- sigma_samples * sqrt(1 + h_j[j])
    # Mean of the two-tailed probabilities
    mean(2 * pnorm(-abs(ec$y[j] - mu_matrix[j, ]) / pred_sd))
  })

  return(a_jh)
}

## (2) wMAP prior ####
#' @param ec dataframe: EC data
#' @param w_ec vector: EC individual weights
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
wmap_fun <- function(ec, w_ec, cov_form) {
  # jags data
  X <- model.matrix(cov_form, data = ec)
  
  w_ec <- pmax(w_ec, 1e-8) # must > 0
  trial_id <- ec$ec_id
  H  <- length(unique(trial_id))
  Wh <- tapply(w_ec, trial_id, sum)
  nh <- tapply(rep(1, length(trial_id)), trial_id, sum)

  jags_data   <- list(n = nrow(ec), p = ncol(X), X = X, y = ec$y, trial_id = trial_id,
                      w = w_ec, H = H,
                      g_shape = 0.5*(nh - Wh), g_dummy = rep(1e-6, H))
  
  # compile model
  model <- jags.model(file = "jags/wmap.txt", data = jags_data, n.chains = 1,
                      inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 1))
  update(model, n.iter = 5000, progress.bar = "none")
  
  # draw samples
  params <- "beta_new"
  samples <- coda.samples(model, variable.names = params, n.iter = 10000, progress.bar = "none")
  
  samples_mat <- as.matrix(samples[[1]])  # n.iter x p matrix
  
  # fit normal mixture to posterior predictive samples for each coefficient
  map_list <- vector("list", ncol(X))
  names(map_list) <- colnames(X)
  
  for (j in 1:ncol(X)) {
    col_name <- paste0("beta_new[", j, "]")
    if (!col_name %in% colnames(samples_mat)) col_name <- "beta_new"
    map_list[[j]] <- automixfit(samples_mat[, col_name], type = "norm")
  }
  
  return(map_list)
}

# ---- rawMAP prior ----
# (1) Bayesian p-value ####
#' @param map unadjusted MAP prior
#' @param rct RCT data
#' @param ec EC data
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
ppp_fun <- function(map, rct, ec, cov_form, n_mc = 10000) {
  cc <- rct[rct$A == 0, ]
  
  X_cc <- model.matrix(cov_form, data = cc)
  X_ec <- model.matrix(cov_form, data = ec)
  sigma_hat <- sd(resid(lm(update(cov_form, y ~.), data = ec)))
  
  n_cc <- nrow(cc)
  xbar_cc <- colMeans(X_cc)
  t0 <- mean(cc$y)
  
  coef_names <- colnames(X_cc)
  beta_draws <- sapply(coef_names, function(nm) {
    rmix(map[[nm]], n = n_mc)
  })
  
  if (is.null(dim(beta_draws))) {
    beta_draws <- matrix(beta_draws, ncol = 1)
    colnames(beta_draws) <- coef_names
  }
  
  mu_T <- as.vector(beta_draws %*% xbar_cc)
  se_T <- sigma_hat / sqrt(n_cc)
  
  T_rep <- rnorm(n_mc, mean = mu_T, sd = se_T)
  
  g_map <- function(t) {
    mean(dnorm(t, mean = mu_T, sd = se_T))
  }
  
  f_t0 <- g_map(t0)
  f_T  <- vapply(T_rep, g_map, numeric(1))
  
  mean(f_T <= f_t0)
}

# (2) rawMAP prior ####
#' @param map MAP prior
#' @param wmap wMAP prior
#' @param wR_map weight in rMAP prior
#' @param wR_wmap weight in rwMAP prior
#' @param delta_p prior probability of selecting rMAP (=1-box_p)
#' @param rct RCT data
#' @param var_b_trt0 variance of treatment effect from no borrowing (reference)
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
rawmap_fun <- function(map_list, wmap_list, wR_map, wR_wmap,  delta_p, rct, 
                       var_b_trt0, cov_form) {
  # jags data
  X <- model.matrix(update(cov_form, ~ A + .), data = rct)
  
  p <- ncol(X)
  # robustify MAP and wMAP
  robust_list_map <- robust_list_wmap <- vector("list", p-1)
  for (j in 1:(p-1)) {
    robust_list_map[[j]] <- robustify(map_list[[j]], weight = wR_map[j], mean = 0, sigma = 100)
    robust_list_wmap[[j]] <- robustify(wmap_list[[j]], weight = wR_wmap[j], mean = 0, sigma = 100)
  }
  
  dd_rmap <- sapply(robust_list_map, ncol); dd_rwmap <- sapply(robust_list_wmap, ncol)
  dd_max_rmap <- max(dd_rmap); dd_max_rwmap <- max(dd_rwmap)
  
  # --- build [(p-1) x dd] arrays for JAGS ---
  rmap_w <- matrix(NA, nrow = p-1, ncol = dd_max_rmap)
  rmap_m <- matrix(NA, nrow = p-1, ncol = dd_max_rmap)
  rmap_sd <- matrix(NA, nrow = p-1, ncol = dd_max_rmap)
  
  rwmap_w <- matrix(NA, nrow = p-1, ncol = dd_max_rwmap)
  rwmap_m <- matrix(NA, nrow = p-1, ncol = dd_max_rwmap)
  rwmap_sd <- matrix(NA, nrow = p-1, ncol = dd_max_rwmap)
  
  for (j in 1:(p-1)) {
    dd_rmap_j <- dd_rmap[j]
    rmap_w[j, 1:dd_rmap_j]  <- robust_list_map[[j]]["w", ]
    rmap_m[j, 1:dd_rmap_j]  <- robust_list_map[[j]]["m", ]
    rmap_sd[j, 1:dd_rmap_j] <- robust_list_map[[j]]["s", ]
    
    dd_rwmap_j <- dd_rwmap[j]
    rwmap_w[j, 1:dd_rwmap_j]  <- robust_list_wmap[[j]]["w", ]
    rwmap_m[j, 1:dd_rwmap_j]  <- robust_list_wmap[[j]]["m", ]
    rwmap_sd[j, 1:dd_rwmap_j] <- robust_list_wmap[[j]]["s", ]
  }
  
  # jags data
  coef <- setdiff(seq_len(p), 2)  # beta indices that get rMAP/rwMAP
  delta_p <- rep(delta_p, length.out = p - 1)
  jags_data <- list(n = nrow(rct), p = p, coef = coef, X = X, y = rct$y,
                    dd_rmap = dd_rmap, rmap_w = rmap_w, rmap_m = rmap_m, rmap_sd = rmap_sd,
                    dd_rwmap = dd_rwmap, rwmap_w = rwmap_w, rwmap_m = rwmap_m, rwmap_sd = rwmap_sd,
                    delta_p = delta_p)
  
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
  
  delta_names <- grep("^delta\\[", rownames(s_samples$statistics), value = TRUE)
  delta <- s_samples$statistics[delta_names, "Mean"]
  names(delta) <- paste0("delta_beta", coef)   
  
  return(list(post_summary = post_summary, delta = delta))
}



# ---- Commensurate prior ----
#' @param rct RCT data
#' @param ec EC data
#' @param var_b_trt0 variance of treatment effect from no borrowing (reference)
#' @param cov_form covariate formula: ~ 1 or ~ x1 + x2
cp_fun <- function(rct, ec, var_b_trt0, cov_form) {
  # spike-and-slab prior hyper parameters
  p0 <- 0.5; Sl <- 0.1; Su <- 2; K <- 5000
  
  # jags data
  X <- model.matrix(update(cov_form, ~ A + .), data = rct)
  XEC <- model.matrix(cov_form, data = ec)

  p <- ncol(X)
  coef <- setdiff(seq_len(p), 2)
  H <- length(unique(ec$ec_id))
  
  jags_data <- list(n = nrow(rct), p = p, coef = coef, X = X, y = rct$y,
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
  
  # mean of each index[j]  (P(spike) per borrowing coefficient) — handles 1 or many
  idx  <- grep("^index", rownames(s_samples$statistics))
  slab <- s_samples$statistics[idx, "Mean"]
  
  return(list(post_summary = post_summary, slab = slab))
}


# ---- Summary stat of output ----
#' @param summary dataframe: post summary statistics
#' @param b_trt numeric: true treatment effect
output_fun <- function(summary, b_trt) {
  # bias
  b_trt.bias <- summary$b_trt.m - b_trt
  # mse
  b_trt.mse <- (summary$b_trt.m - b_trt)^2
  # reject H0
  rej_ci <- (summary$b_trt.cl > 0 | summary$b_trt.cu < 0)
  
  output <- cbind(summary, data.frame(b_trt.bias, b_trt.mse, rej_ci))
  
  return(output)
}
