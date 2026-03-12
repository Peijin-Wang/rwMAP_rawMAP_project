# The rwMAP and rawMAP Paper
# Create JAGS code
#
# 2026-3-7

# setwd("/hpc/home/pw134/aim1/20251007")

# no borrowing ####
cat("model {
    # likelihood
    for(i in 1:n) {
      y[i] ~ dnorm(mu[i], prec_y)
      mu[i] <- inprod(X[i,1:p], beta[1:p])
    }
    # prior
    for(j in 1:p) { beta[j] ~ dnorm(0, 0.0001) }
    
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
    
    # prediction
    pred ~ dnorm(beta[1], prec_y)
    
}", file = "jags/no_borrow.txt")

# MAP ####
cat("model {
    # likelihood
    for(i in 1:n) {
      y[i] ~ dnorm(mu[i], prec_y)
      mu[i] <- inprod(X[i,1:p], beta_trial[trial_id[i],1:p])
    }
    # random effect
    for(h in 1:H) {
      for(j in 1:p) {
        z_b[h,j] ~ dnorm(0, 1)
        beta_trial[h,j] <- beta[j] + tau_b[j] * z_b[h,j]
      }
    }
    
    # prior
    for(j in 1:p) { 
      beta[j] ~ dnorm(0, 0.0001)
      tau_b[j] ~  dnorm(0,1/pow(0.5,2))T(0,) # half-normal: sd=0.5
    }
    
    ## input
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
   
    
    # post pred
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
    ## rMAP prior for intercept
    mix ~ dcat(prob[])
    for(j in 1:dd){prob[j] <- rmap[1,j]}
    beta[1] ~ dnorm(rmap[2,mix],(1/rmap[3,mix])^2)
  
    ## vague prior for other coefficients
    for(j in 2:p) { beta[j] ~ dnorm(0, 0.0001)}
    
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
    
}", file = "jags/rmap.txt")


# wMAP ####
cat("model {
    # likelihood
    C <- 1000
    for (i in 1:n) {
      mu[i] <- inprod(X[i,1:p], beta_trial[trial_id[i], 1:p])
      LL[i] <- w[i] * ( 0.5 * log(prec_y) - 0.5 * log(2 * 3.14) - 0.5 * prec_y * pow(y[i] - mu[i], 2) )
    
      # zeros trick
      phi[i] <- -LL[i] + C
      zeros[i] ~ dpois(phi[i])
    }
    
    # random effect
    for(h in 1:H) {
      for(j in 1:p) {
        z_b[h,j] ~ dnorm(0, 1)
        beta_trial[h,j] <- beta[j] + tau_b[j] * z_b[h,j]
      }
    }
    
    # prior
    for(j in 1:p) { 
      beta[j] ~ dnorm(0, 0.0001)
      tau_b[j] ~  dnorm(0,1/pow(0.5,2))T(0,) # half-normal: sd=0.5
    }
    
    ## input
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
    
    # post pred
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
    ## rawMAP prior for intercept
    mix_rmap ~ dcat(prob_rmap[])
    for(j in 1:d_rmap){ prob_rmap[j] <- rmap[1,j]}
    b0_rmap ~ dnorm(rmap[2, mix_rmap], (1/rmap[3, mix_rmap])^2)
    
    mix_rwmap ~ dcat(prob_rwmap[])
    for(j in 1:d_rwmap){ prob_rwmap[j] <- rwmap[1,j]}
    b0_rwmap ~ dnorm(rwmap[2, mix_rwmap], (1/rwmap[3,mix_rwmap])^2)
      
    delta ~ dbern(delta_p)
    beta[1] <- delta*b0_rmap + (1-delta)*b0_rwmap
      
    ## vague prior for other coefficients
    for(j in 2:p) { beta[j] ~ dnorm(0, 0.0001)}
    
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
    
    ## prior
    for(j in 1:(p-1)) {
      betaEC[j] ~ dnorm(0, 0.001)
      tau_b[j] ~  dnorm(0,1/pow(0.5,2))T(0,) # half-normal: sd=0.5
      
      beta[j] ~ dnorm(betaEC[j], tau_j[j]) # spike-and-slab on tau_j[j] 
      index[j] ~ dbern(p0) 
      tau_spike[j] ~ dnorm(K, 1000) 
      tau_slab[j] ~ dunif(Sl, Su) 
      tau_j[j] <- ifelse(index[j]==1, tau_spike[j], tau_slab[j]) 
    }
    
    beta[p] ~ dnorm(0, 0.0001) 
    sigma_y ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
    prec_y <- 1 / pow(sigma_y, 2)
    
    for(h in 1:H) { 
      sigma_yEC[h] ~ dt(0, pow(1/10,2), 1)T(0,) # approx half-cauchy(0,10)
      prec_yEC[h] <- 1 / pow(sigma_yEC[h], 2)
    } 
    
}", file = "jags/cp.txt")
