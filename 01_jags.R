# Dissertation Aim 1
# jags
#
# 2026-06-08

setwd("/hpc/home/pw134/aim1/20260615")

# no borrowing ####
cat("model {
    # likelihood
    for(i in 1:n) {
      y[i] ~ dnorm(mu[i], prec_y)
      mu[i] <- inprod(X[i,1:p], beta[1:p])
    }
    # prior
    for(j in 1:p) { beta[j] ~ dnorm(0, 0.0001) } # beta[2] is treatment effect
    
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
    
    # prediction
    pred ~ dnorm(beta[1], prec_y)
    
}", file = "jags/no_borrow.txt")

# MAP ####
cat("model {
    # likelihood
    for(i in 1:n) {
      y[i] ~ dnorm(mu[i], prec_y[trial_id[i]])
      mu[i] <- inprod(X[i,1:p], beta_trial[trial_id[i],1:p])
    }
    
    # trial-specific coefficients (diagonal, non-centered) + trial-specific variance
    for(h in 1:H) {
      for(j in 1:p) {
        z_b[h,j] ~ dnorm(0, 1)
        beta_trial[h,j] <- beta[j] + tau_b[j] * z_b[h,j]
      }
      sigma_y[h] ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
      prec_y[h] <- 1 / pow(sigma_y[h], 2)
    }
    
    # priors on population coefficients and between-trial SDs
    for(j in 1:p) { 
      beta[j] ~ dnorm(0, 0.0001)
      tau_b[j] ~  dnorm(0,1/pow(0.5,2))T(0,) # half-normal: sd=0.5
    }
    
    # MAP prior: predictive coefficient vector for a new trial
    for(j in 1:p) {
      z_b_new[j] ~ dnorm(0, 1)
      beta_new[j] <- beta[j] + tau_b[j] * z_b_new[j]
    }
}", file = "jags/map.txt")


# rMAP ###
cat("model {
    # likelihood
    for(i in 1:n) {
      y[i] ~ dnorm(mu[i], prec_y)
      mu[i] <- inprod(X[i,1:p], beta[1:p])
    }
    
    # prior
    ## rMAP prior for all parameters
    for (j in 1:(p-1)) {
      # each coef has independent prior
      mix[j] ~ dcat(prob[j,1:dd[j]])
      
      for (k in 1:dd[j]) { prob[j,k] <- rmap_w[j,k] }
      beta[coef[j]] ~ dnorm(rmap_m[j, mix[j]], pow(1/rmap_sd[j, mix[j]], 2))
    }
    
    beta[2] ~ dnorm(0, 0.0001) # beta[2] treatment effect
    
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
    
}", file = "jags/rmap.txt")

# wMAP ####
cat("model {
    # likelihood
    for (i in 1:n) {
      mu[i] <- inprod(X[i,1:p], beta_trial[trial_id[i], 1:p])
      y[i] ~ dnorm(mu[i], w[i]*prec_y[trial_id[i]])
    }
    
    for (h in 1:H) {
      # per-trial correction on variance parameter
      vary[h] <- pow(sigma_y[h], 2)
      g_dummy[h] ~ dgamma(g_shape[h], vary[h])
      
      # beta
      for (j in 1:p) {
        z_b[h,j] ~ dnorm(0, 1)
        beta_trial[h,j] <- beta[j] + tau_b[j] * z_b[h,j]
      }
      
      # variance
      sigma_y[h] ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
      prec_y[h] <- 1 / pow(sigma_y[h], 2)
    }
    
    # hyper prior
    for (j in 1:p) {
      beta[j] ~ dnorm(0, 0.0001)
      tau_b[j] ~  dnorm(0,1/pow(0.5,2))T(0,) # half-normal: sd=0.5
    }
    
    # wMAP prior: post pred
    for(j in 1:p) {
      z_b_new[j] ~ dnorm(0, 1)
      beta_new[j] <- beta[j] + tau_b[j] * z_b_new[j]
    }
}", file = "jags/wmap.txt")


# rawMAP prior ####
cat("model {
    # likelihood
    for(i in 1:n) {
      y[i] ~ dnorm(mu[i], prec_y)
      mu[i] <- inprod(X[i,1:p], beta[1:p])
    }
    
    # prior
    ## rawMAP prior
    for (j in 1:(p-1)) {
      # coefficient-specific rMAP-vs-rwMAP switch
      delta[j] ~ dbern(delta_p[j])
      
      # each coef has independent prior
      ## rmap
      mix_rmap[j] ~ dcat(prob_rmap[j, 1:dd_rmap[j]])
      for (k in 1:dd_rmap[j]) { prob_rmap[j,k] <- rmap_w[j,k]}
      beta_rmap[coef[j]] ~ dnorm(rmap_m[j, mix_rmap[j]], pow(1/rmap_sd[j, mix_rmap[j]], 2))
      
      ## rwmap
      mix_rwmap[j] ~ dcat(prob_rwmap[j, 1:dd_rwmap[j]])
      for (k in 1:dd_rwmap[j]) { prob_rwmap[j,k] <- rwmap_w[j,k]}
      beta_rwmap[coef[j]] ~ dnorm(rwmap_m[j, mix_rwmap[j]], pow(1/rwmap_sd[j, mix_rwmap[j]], 2))
      
      
      beta[coef[j]] <- delta[j]*beta_rmap[coef[j]] + (1-delta[j])*beta_rwmap[coef[j]]
    }
    
    beta[2] ~ dnorm(0, 0.0001) # beta[2] treatment effect
    
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
     
}", file = "jags/rawmap.txt")


# commensurate prior ####
cat("model { 
    # rct likelihood 
    for(i in 1:n) { 
      y[i] ~ dnorm(mu[i], prec_y) 
      mu[i] <- inprod(X[i,1:p], beta[1:p]) 
    } 
    
    # ec likelihood 
    for(i in 1:nEC) { 
      yEC[i] ~ dnorm(muEC[i], prec_yEC[trial_id[i]]) 
      muEC[i] <- inprod(XEC[i, 1:(p-1)], beta_trial[trial_id[i],1:(p-1)])
    }
    
    for(h in 1:H) {
      for(j in 1:(p-1)) {
        z_b[h,j] ~ dnorm(0, 1)
        beta_trial[h,j] <- betaEC[j] + tau_b[j] * z_b[h,j]
      }
    }
    
    ## prior: cp for non-treatment coefficients
    for(j in 1:(p-1)) {
      betaEC[j] ~ dnorm(0, 0.001)
      tau_b[j] ~  dnorm(0,1/pow(0.5,2))T(0,) # half-normal: sd=0.5
      
      beta[coef[j]] ~ dnorm(betaEC[j], tau_j[j]) # spike-and-slab on tau_j[j] 
      index[j] ~ dbern(p0) 
      tau_spike[j] ~ dnorm(K, 1000) 
      tau_slab[j] ~ dunif(Sl, Su) 
      tau_j[j] <- ifelse(index[j]==1, tau_spike[j], tau_slab[j]) 
    }
    
    beta[2] ~ dnorm(0, 0.0001) 
    
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
    
    for(h in 1:H) { 
      sigma_yEC[h] ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
      prec_yEC[h] <- 1 / pow(sigma_yEC[h], 2)
    } 
    
}", file = "jags/cp.txt")
