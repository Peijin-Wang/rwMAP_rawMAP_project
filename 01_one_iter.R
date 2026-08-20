# THE rwMAP and rawMAP PAPER
# Single-iteration wrappers: each function runs one simulation replicate for a given parameter scenario and returns structured output.
# Called in parallel by 02_run_sim.R and 02_run_gamma.R.
#
# 2026-06-15


# ---- EC borrowing one iteration ----
# Generates EC data and fits all borrowing methods for a single EC scenario,
# using the pre-computed RCT results from one_iter_rct().
one_iter <- function(parlist) {
  
  # fixed EC design
  n_ec <- c(200, 200, 200) # 3 EC sources, 200 patients each
  gamma <- 0.8  # fixed borrowing threshold for main simulations
  
  # parlist parameters
  # B <- 1
  # lambda <- 0
  # xi <- 0
  # mu_x1_ec <- 0
  # sd_y_ec <- 1
  # cov_adj <- F
  B        <- parlist$B
  lambda   <- parlist$lambda
  xi       <- parlist$xi
  mu_x1_ec <- parlist$mu_x1_ec
  sd_y_ec  <- parlist$sd_y_ec
  cov_adj  <- parlist$cov_adj
  
  # generate EC data
  if (cov_adj) {
    # with covariates
    dt_rct <- gene_data_fun(type = "rct", B = B, lambda = lambda)
    
    dt_ec <- do.call(rbind, lapply(seq_along(n_ec), function(i) {
      temp <- gene_data_fun(type = "ec", n = n_ec[i], mu_x1 = mu_x1_ec, sd_y = sd_y_ec,
                            xi = xi)
      temp$ec_id <- i
      return(temp)
    }))
    # covariate formula
    cov_form <- ~ x1 + x2
  }else {
    # no covariates
    dt_rct <- gene_data_fun(type = "rct", B = B, lambda = lambda,
                            beta1 = 0, beta2 = 0)
    
    dt_ec <- do.call(rbind, lapply(seq_along(n_ec), function(i) {
      temp <- gene_data_fun(type = "ec", n = n_ec[i],mu_x1 = mu_x1_ec, sd_y = sd_y_ec,
                            xi = xi, beta1 = 0, beta2 = 0)
      temp$ec_id <- i
      return(temp)
    }))
    # covariate formula
    cov_form <- ~ 1
  }
  
  # no borrowing
  no_borrow  <- no_borrow_fun(dt_rct, cov_form)
  var_b_trt0 <- no_borrow$var_b_trt # reference variance for ESS calculations
  output_no_borrow <- output_fun(no_borrow$post_summary, lambda)
  
  
  # full borrowing
  full_borrow <- full_borrow_fun(dt_rct, dt_ec, var_b_trt0, cov_form)
  output_full_borrow <- output_fun(full_borrow, lambda)
  
  # test-then-pool
  test_then_pool <- test_then_pool_fun(dt_rct, dt_ec, var_b_trt0, cov_form = cov_form)
  output_test_then_pool <- output_fun(test_then_pool$post_summary, lambda)
  
  # rMAP
  map    <- map_fun(dt_ec, cov_form)
  wR_map <- wR_fun(map, dt_rct, dt_ec, gamma = gamma, cov_form = cov_form)
  rmap   <- rmap_fun(map, dt_rct, var_b_trt0, wR_map, cov_form)
  output_rmap <- output_fun(rmap, lambda)
  
  # rwMAP
  if (cov_adj) {
    # covariate adjustment
    dt_ec_filter <- filter_ec_fun(dt_rct, dt_ec)  # filter EC by covariates
    w_ec <- w_ec_x_fun(dt_rct, dt_ec_filter, cov_form)  # use filtered EC
    wmap <- wmap_fun(dt_ec_filter, w_ec, cov_form) # use filtered EC
  }else {
    # without covariate adjustment
    w_ec <- w_ec_nox_fun(dt_rct, dt_ec)
    wmap <- wmap_fun(dt_ec, w_ec, cov_form)
  }
  wR_wmap <- wR_fun(wmap, dt_rct, dt_ec, gamma = gamma, cov_form = cov_form)
  rwmap <- rmap_fun(wmap, dt_rct, var_b_trt0, wR_wmap, cov_form)
  output_rwmap <- output_fun(rwmap, lambda)
  
  # rawMAP
  delta_p   <- ppp_fun(map, dt_rct, dt_ec, cov_form)
  rawmap    <- rawmap_fun(map, wmap, wR_map, wR_wmap, 1-delta_p, dt_rct, var_b_trt0, cov_form)
  output_rawmap <- output_fun(rawmap$post_summary, lambda)
  
  # commensurate prior
  cp        <- cp_fun(dt_rct, dt_ec, var_b_trt0, cov_form)
  output_cp <- output_fun(cp$post_summary, lambda)
  
  output <- cbind(data.frame(method = c("no borrow", "full borrow", "test-then-pool",
                                        "rMAP","rwMAP", "rawMAP", "CP")),
                  rbind(output_no_borrow, output_full_borrow, output_test_then_pool,
                        output_rmap, output_rwmap, output_rawmap, output_cp))
  
  output_int <- data.frame(t(cp$slab), t(rawmap$delta))
  
  return(list(output = output, output_int = output_int))
}

# --- Tune gamma one iteration ----
# Lightweight iteration used by 02_run_gamma.R to evaluate the rMAP vague weight
# (wR_map) across gamma values, without fitting all borrowing models.
one_iter_gamma <- function(parlist) {
  
  # fixed EC design
  n_ec <- c(200, 200, 200) # 3 EC sources, 200 patients each
  
  # parlist parameters
  # B <- 1
  # lambda <- 0
  # xi <- 0
  # mu_x1_ec <- 0
  # sd_y_ec <- 1
  # cov_adj <- F
  # gamma <- 0.7
  B        <- parlist$B
  lambda   <- parlist$lambda
  xi       <- parlist$xi
  sd_y_ec  <- parlist$sd_y_ec
  gamma    <- parlist$gamma # check gamma
  
  # generate EC data (same covariates)
  # with covariates
  dt_rct <- gene_data_fun(type = "rct", B = B, lambda = lambda)
  
  dt_ec <- do.call(rbind, lapply(seq_along(n_ec), function(i) {
    temp <- gene_data_fun(type = "ec", n = n_ec[i],
                          xi = xi)
    temp$ec_id <- i
    return(temp)
  }))
  # covariate formula
  cov_form <- ~ x1 + x2
  
  # rMAP
  map    <- map_fun(dt_ec, cov_form)
  wR_map <- wR_fun(map, dt_rct, dt_ec, gamma = gamma, cov_form = cov_form)
  
  return(data.frame(wR_map))
}