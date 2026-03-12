# The rwMAP and rawMAP Paper
# Single-iteration wrappers: each function runs one simulation replicate for a given parameter scenario and returns structured output.
# Called in parallel by 02_run_sim.R and 02_run_gamma.R.
#
# 2026-3-7


# ---- No borrowing one iteration ----
# Run no-borrowing analysis; output is reused by one_iter_ec() to avoid re-generating CT
one_iter_rct <- function(parlist) {
  # B <- 1
  # lambda <- 0
  B      <- parlist$B
  lambda <- parlist$lambda
  
  # fixed parameters
  n_rct <- 200
  mu_cc <- b0 <- 10
  sd_cc <- 1
  
  # generate RCT and EC data
  dt_rct <- gene_data_fun(type = "rct", n_rct = n_rct, B = B, lambda = lambda, mu_cc = mu_cc, sd_cc = sd_cc)

  # no borrowing
  no_borrow        <- no_borrow_fun(dt_rct)
  output_no_borrow <- output_fun(no_borrow$post_summary, b0, lambda)
  var_b_trt0       <- no_borrow$var_b_trt # reference variance for ESS calculations
  pred             <- no_borrow$pred      # posterior predictive samples for EC weighting
  
  return(list(lambda           = lambda,
              dt_rct           = dt_rct,
              output_no_borrow = output_no_borrow,
              var_b_trt0       = var_b_trt0,
              pred             = pred))
}

# ---- EC borrowing one iteration ----
# Generates EC data and fits all borrowing methods for a single EC scenario,
# using the pre-computed RCT results from one_iter_rct().
one_iter_ec <- function(parlist, no_borrow_results) {
  # no borrow outputs
  lambda           <- no_borrow_results$lambda
  dt_rct           <- no_borrow_results$dt_rct
  output_no_borrow <- no_borrow_results$output_no_borrow
  var_b_trt0       <- no_borrow_results$var_b_trt0
  pred             <- no_borrow_results$pred
  
  # fixed EC design
  n_ec <- c(200, 200, 200) # 3 EC sources, 200 patients each
  mu_cc <- b0 <- 10
  sd_cc <- 1
  gamma <- 0.8  # fixed borrowing threshold for main simulations
  
  # parlist parameters
  # d_mu <- 0
  # d_sd <- 1
  d_mu <- parlist$d_mu
  d_sd <- parlist$d_sd
  
  # generate EC data
  dt_ec <- do.call(rbind, lapply(seq_along(n_ec), function(i) {
    temp <- gene_data_fun(type = "ec", n_ec = n_ec[i],
                          mu_cc = mu_cc, sd_cc = sd_cc, d_mu = d_mu, d_sd = d_sd)
    temp$ec_id <- i
    return(temp)
  }))
  
  # full borrowing
  full_borrow        <- full_borrow_fun(dt_rct, dt_ec, var_b_trt0)
  output_full_borrow <- output_fun(full_borrow, b0, lambda)
  
  # test-then-pool
  test_then_pool        <- test_then_pool_fun(dt_rct, dt_ec, var_b_trt0)
  output_test_then_pool <- output_fun(test_then_pool$post_summary, b0, lambda)
  
  # rMAP
  map         <- my_map_fun(dt_ec)
  wR_map      <- wR_fun(map, dt_rct, dt_ec, gamma = gamma)
  rmap        <- rmap_fun(map, dt_rct, var_b_trt0, wR_map)
  output_rmap <- output_fun(rmap, b0, lambda)
  
  # rwMAP
  w_ec         <- w_ec_fun(dt_ec, pred)
  wmap         <- wmap_fun(dt_ec, w_ec)
  wR_wmap      <- wR_fun(wmap, dt_rct, dt_ec, gamma = gamma)
  rwmap        <- rmap_fun(wmap, dt_rct, var_b_trt0, wR_wmap)
  output_rwmap <- output_fun(rwmap, b0, lambda)
  
  # rawMAP
  delta_p       <- box_p_fun(map, dt_rct, dt_ec)
  rawmap        <- rawmap_fun(map, wmap, wR_map, wR_wmap, 1-delta_p, dt_rct, var_b_trt0)
  output_rawmap <- output_fun(rawmap$post_summary, b0, lambda)
  
  # commensurate prior
  cp        <- cp_fun(dt_rct, dt_ec, var_b_trt0)
  output_cp <- output_fun(cp$post_summary, b0, lambda)
  
  output <- cbind(data.frame(method = c("no borrow", "full borrow", "test-then-pool",
                                        "rMAP", "rwMAP", "rawMAP", "CP")),
                  rbind(output_no_borrow, output_full_borrow, output_test_then_pool,
                        output_rmap, output_rwmap, output_rawmap, output_cp))
  
  output_int <- data.frame(cp_slab = cp$slab, rawmap_delta = rawmap$delta)
  
  return(list(output = output, output_int = output_int))
}


# --- Tune gamma one iteration ----
# Lightweight iteration used by 02_run_gamma.R to evaluate the rMAP vague weight
# (wR_map) across gamma values, without fitting all borrowing models.
one_iter_gamma <- function(parlist, no_borrow_results) {
  # no borrow outputs
  lambda           <- no_borrow_results$lambda
  dt_rct           <- no_borrow_results$dt_rct
  output_no_borrow <- no_borrow_results$output_no_borrow
  var_b_trt0       <- no_borrow_results$var_b_trt0
  pred             <- no_borrow_results$pred
  
  # fixed parameters
  n_ec  <- c(200, 200, 200)
  mu_cc <- b0 <- 10
  sd_cc <- 1
  
  d_mu <- parlist$d_mu
  d_sd <- parlist$d_sd
  gamma <- parlist$gamma
  
  # generate EC data
  dt_ec <- do.call(rbind, lapply(seq_along(n_ec), function(i) {
    temp <- gene_data_fun(type = "ec", n_ec = n_ec[i],
                          mu_cc = mu_cc, sd_cc = sd_cc, d_mu = d_mu, d_sd = d_sd)
    temp$ec_id <- i
    return(temp)
  }))
  
  map    <- my_map_fun(dt_ec)
  wR_map <- wR_fun(map, dt_rct, dt_ec, gamma = gamma)
  
  return(data.frame(wR_map))
}