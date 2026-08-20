# THE rwMAP and rawMAP PAPER
# Paper visualization
#
# 2026-06-15

rm(list = ls())
library(ggsci)
library(latex2exp)
library(patchwork)
library(ggplot2)
library(ggsci)
library(MASS)
library(ks)
library(dplyr)
library(rayshader)
library(rgl)

setwd("/hpc/home/pw134/aim1/20260615")
source("01_functions.R")

# rMAP illustration plot ####
mixprior_fun <- function(){
  n_rct <- 1000
  B <- 1
  mu_cc <- 10
  sd_cc <- 1
  lambda <- 0
  
  n_ec <- c(500, 500, 500)
  d_sd <- 1
  
  output <- NULL
  dt_combined <- NULL
  for(xi in c(0.1, 0.2, 0.6, 1)) {
    set.seed(1)
    # no covariates
    rct <- gene_data_fun(type = "rct", B = B, lambda = lambda,
                            beta1 = 0, beta2 = 0)
    
    ec <- do.call(rbind, lapply(seq_along(n_ec), function(i) {
      temp <- gene_data_fun(type = "ec", n = n_ec[i],
                            xi = xi, beta1 = 0, beta2 = 0)
      temp$ec_id <- i
      return(temp)
    }))
    # Save EC and CC raw data
    dt_combined <- rbind(dt_combined,
                         rbind(rct %>% filter(A == 0) %>% select(y, Z),
                               ec %>% select(y, Z)) %>% mutate(xi = xi))
    
    # Get MAP prior
    map_list <- map_fun(ec, ~ 1)
    for(wR in c(0.1,0.5,0.9)){
      # rMAP prior
      mixnorm_dist <- rmap <- robustify(map_list[[1]], weight = wR, mean = 0, sigma = 100) # rMAP prior
      
      # jags data
      X <- model.matrix(~ A + 1, data = rct)
      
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
      
      comp <- sample(1:ncol(mixnorm_dist), size = 1000, replace = T, prob = mixnorm_dist[1,])
      prior <- data.frame(X = rnorm(1000, mean = mixnorm_dist[2,][comp], sd = mixnorm_dist[3,][comp]), group = "prior")
      
      post <- data.frame(X = unlist(samples[[1]][,"beta[1]"]), group = "post"); colnames(post) <- c("X","group")
      
      lik <- data.frame(X = rnorm(1000, mean(rct[rct$A==0,]$y), sd(rct[rct$A==0,]$y)/sqrt(sum(rct$A==0))), group = "lik")
      
      # plot prior,lik and post
      data <- bind_rows(prior, lik, post)
      data$group <- as.factor(data$group)
      data$group <- factor(data$group, levels = c("prior", "lik", "post"), labels = c("Prior", "Likelihood", "Posterior"))
      
      output <- rbind(output, data %>% mutate(xi = xi, wR = wR))
    }
  }

  return(list(dt_combined = dt_combined, output = output))
}

output <- mixprior_fun()

# rMAP plot data
plot_data <- output$output
plot_data$xi <- factor(plot_data$xi, labels = c(TeX(r'($\mu_{EC}-\mu_{CC}=0.1$)'), TeX(r'($\mu_{EC}-\mu_{CC}=0.2$)'),
                                                TeX(r'($\mu_{EC}-\mu_{CC}=0.6$)'), TeX(r'($\mu_{EC}-\mu_{CC}=1$)')))
plot_data$wR <- factor(plot_data$wR, labels = c(TeX(r'($w^{rMAP}=0.1$)'), TeX(r'($w^{rMAP}=0.5$)'), TeX(r'($w^{rMAP}=0.9$)')))
pdf("outputs/paper_visualization/20260615_mixprior.pdf", width = 6, height = 6)
ggplot(plot_data, aes(x = X, color = group)) +
  geom_density() +
  facet_grid(xi ~ wR, labeller = label_parsed) +
  xlim(c(9.5,11.5)) +
  scale_color_nejm() +
  labs(x = "Y", y = "Density") +
  theme_bw() + theme(legend.position = "bottom") + 
  guides(color = guide_legend(title = NULL))
dev.off()

dt_combined <- output$dt_combined
dt_combined$source <- factor(dt_combined$Z, levels = c(1, 0), labels = c("CC", "EC"))
dt_combined$xi <- factor(dt_combined$xi, labels = c(TeX(r'($\mu_{EC}-\mu_{CC}=0.1$)'), TeX(r'($\mu_{EC}-\mu_{CC}=0.2$)'),
                                                    TeX(r'($\mu_{EC}-\mu_{CC}=0.6$)'), TeX(r'($\mu_{EC}-\mu_{CC}=1$)')))

pal  <- pal_nejm("default")(3)
cols <- c("CC" = pal[2],
          "EC" = pal[1])

pdf("outputs/paper_visualization/20260615_ec_density.pdf", width = 6, height = 3)
ggplot(dt_combined, aes(x = y, group = source, color = source, fill = source)) +
  geom_density(linewidth = 1, alpha = 0.2) +
  xlim(c(6, 16)) +
  ylim(c(0,0.6)) +
  facet_grid(~ xi, labeller = label_parsed) +
  scale_color_manual(values = cols) +
  scale_fill_manual(values = cols) +
  labs(x = "Y", y = "Density", color = NULL, fill = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")
dev.off()


# Individual-level weight visualization ####
## (1) Y density curve comparisons ####
y_strat_x_fun <- function(mu_x1_ec, xi) {
  
  #mu_x1_ec <- 1
  mu_x1_cc <- 0
  sd_y_ec <- 1
  sd_y_cc <- 1
  #xi <- 1
  lambda <- 0
  
  set.seed(1)
  
  n_ec <- c(1000, 1000, 1000)
  n_rct <- 2000
  
  # generate EC data
  dt_ec <- do.call(rbind, lapply(seq_along(n_ec), function(i) {
    temp <- gene_data_fun(type = "ec", n = n_ec[i], 
                          mu_x1 = mu_x1_ec, sd_y = sd_y_ec, 
                          xi = xi)
    temp$ec_id <- i
    return(temp)
  }))
  dt_ec$id <- seq_len(nrow(dt_ec))
  # generate RCT data
  dt_rct <- gene_data_fun(type = "rct", n = n_rct,  beta2 = 0, lambda = lambda,
                          mu_x1 = mu_x1_cc, sd_y = sd_y_cc)
  
  dt_cc <- dt_rct %>% filter(A == 0)
  
  # individual-level weight
  dt_ec_filter <- filter_ec_fun(dt_rct, dt_ec) # filter EC by covariates
  w_ec         <- w_ec_x_fun(dt_rct, dt_ec_filter, ~ x1)
  
  dt_ec_w <- rbind(dt_ec %>% filter(!(id %in% dt_ec_filter$id)) %>% mutate(w = 0),
                   dt_ec_filter %>% mutate(w = w_ec))
  
  # Plot Y density against stratified X1
  dt_all <- bind_rows(
    dt_cc   %>% transmute(x1, y, w = 1, group = "CC"),
    dt_ec_w %>% transmute(x1, y, w = 1, group = "EC (unweighted)"),
    dt_ec_w %>% transmute(x1, y, w = w, group = "EC (weighted)")
  ) %>%
    filter(w > 0) %>%
    mutate(group = factor(group,
                          levels = c("CC", "EC (unweighted)", "EC (weighted)")))
  
  # X strata
  brk <- c(-Inf, -1, 0, 1, Inf)
  lab <- TeX(c("$x_1 < -1$",
               "$-1 \\leq x_1 < 0$",
               "$0 \\leq x_1 < 1$",
               "$x_1 \\geq 1$"))
  K   <- length(lab)
  
  dt_all <- dt_all %>% mutate(k = cut(x1, brk, labels = FALSE))
  
  # Add density values
  dens <- dt_all %>%
    group_by(group, k) %>%
    group_modify(~ {
      if (nrow(.x) < 5) return(tibble(y = numeric(0), dens = numeric(0)))
      ww <- .x$w / sum(.x$w)
      d  <- density(.x$y, weights = ww, n = 512, from = min(.x$y), to = max(.x$y))
      tibble(y = d$x, dens = d$y / max(d$y))          # scale = "width"
    }) %>% ungroup()
  
  gap   <- 0   # spacing between group baselines within a stratum
  halfw <- 0.7   # max horizontal extent of each half violin
  off   <- c(-gap, 0, gap)
  
  dens <- dens %>%
    mutate(base = k + off[as.integer(group)],
           xmax = base + halfw * dens)
  
  ## weighted median / IQR
  wq <- function(x, w, p) {
    o <- order(x); x <- x[o]; w <- w[o]
    approx(cumsum(w) / sum(w), x, xout = p, method = "constant", rule = 2, f = 1)$y
  }
  
  box <- dt_all %>%
    group_by(group, k) %>%
    summarise(q25 = wq(y, w, .25), q50 = wq(y, w, .50), q75 = wq(y, w, .75),
              n_eff = sum(w)^2 / sum(w^2), .groups = "drop") %>%
    mutate(base = k + off[as.integer(group)])
  
  pal  <- pal_nejm("default")(3)
  cols <- c("CC"              = pal[2],
            "EC (unweighted)" = pal[1],
            "EC (weighted)"   = pal[3])
  
  p <- ggplot() +
    geom_ribbon(data = dens,
                aes(x = y, ymin = base, ymax = xmax,
                    fill = group, colour = group,
                    group = interaction(group, k)),
                alpha = 0.30, linewidth = 0.55) +
    geom_linerange(data = box, aes(y = base, xmin = q25, xmax = q75, color = group),
                   linewidth = 1.1) +
    geom_point(data = box, aes(y = base, x = q50, color = group), size = 1.5) +
    scale_y_continuous(breaks = 1:K, labels = lab,
                       expand = expansion(add = 0.45)) +
    scale_color_manual(values = cols) +
    scale_fill_manual(values = cols) +
    labs(y = TeX(paste0("$X_{1}$ strata")),
         x = "Y",
         title = TeX(paste0("$\\mu_{X_{1_{ec}}}=$", mu_x1_ec, ", $\\xi=$", xi))) +
    theme_bw() +
    theme(legend.position = "bottom", legend.title = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.minor = element_blank())
  
  p
}

y1 <- y_strat_x_fun(mu_x1_ec = 0, xi = 0.2)
y2 <- y_strat_x_fun(mu_x1_ec = 0, xi = 0.6)
y3 <- y_strat_x_fun(mu_x1_ec = 0, xi = 1.0)

pdf("outputs/paper_visualization/20260615_cc_ec_weight_density.pdf", width = 12, height = 4)
(y1 + y2 + y3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
dev.off()

## (2) Weight visualization with stratified density curves
w_strat_x_fun <- function(mu_x1_ec, xi) {
  
  # mu_x1_ec <- 1
  # xi <- 0
  mu_x1_cc <- 0
  sd_y_ec <- 1
  sd_y_cc <- 1
  lambda <- 0
  
  set.seed(1)
  
  n_ec <- c(1000, 1000, 1000)
  n_rct <- 2000
  
  
  # generate EC data
  dt_ec <- do.call(rbind, lapply(seq_along(n_ec), function(i) {
    temp <- gene_data_fun(type = "ec", n = n_ec[i], mu_x1 = mu_x1_ec, sd_y = sd_y_ec,
                          xi = xi)
    temp$ec_id <- i
    return(temp)
  }))
  dt_ec$id <- seq_len(nrow(dt_ec))
  
  # generate RCT data
  dt_rct <- gene_data_fun(type = "rct", n = n_rct, lambda = lambda,
                          mu_x1 = mu_x1_cc, sd_y = sd_y_cc)
  dt_cc <- dt_rct %>% filter(A == 0)
  
  # individual-level weight
  dt_ec_filter <- filter_ec_fun(dt_rct, dt_ec) # filter EC by covariates
  w_ec         <- w_ec_x_fun(dt_rct, dt_ec_filter, ~ x1)
  
  dt_ec_w <- rbind(dt_ec %>% filter(!(id %in% dt_ec_filter$id)) %>% mutate(w = 0),
                   dt_ec_filter %>% mutate(w = w_ec))
  
  
  # Create X strata
  brk <- c(-Inf, -1, 0, 1, Inf)
  lab <- TeX(c("$x_1 < -1$",
               "$-1 \\leq x_1 < 0$",
               "$0 \\leq x_1 < 1$",
               "$x_1 \\geq 1$"))
  K <- length(lab)
  
  dt_cc <- dt_cc %>% mutate(k = cut(x1, brk, labels = FALSE))
  
  dt_ec_w <- dt_ec_w %>% mutate(k = cut(x1, brk, labels = FALSE))
  
  # Density curves
  density_height <- 0.7
  
  dens_cc <- dt_cc %>% filter(!is.na(k)) %>% group_by(k) %>%
    group_modify(~ {
      if (nrow(.x) < 5) return(tibble(y = numeric(0), dens = numeric(0)))
      d <- density(.x$y, n = 512)
      tibble(y = d$x, dens = d$y)
    }) %>% ungroup()
  
  
  dens_ec <- dt_ec_w %>% filter(!is.na(k)) %>% group_by(k) %>%
    group_modify(~ {
      if (nrow(.x) < 5) return(tibble(y = numeric(0), dens = numeric(0)))
      # Unweighted EC density
      d <- density(.x$y, n = 512)
      tibble(y = d$x, dens = d$y)
    }) %>% ungroup()
  
  # Compute density value at each Y
  ec_points <- dt_ec_w %>%
    filter(!is.na(k)) %>%
    group_by(k) %>%
    group_modify(~ {
      dat <- .x
      # Unweighted EC density
      d <- density(dat$y, n = 512)
      
      # Density height at each patient's observed Y
      dat$dens_ec <- approx(x = d$x, y = d$y, xout = dat$y, rule = 2)$y
      
      dat
    }) %>%
    ungroup()
  
  density_scale <- bind_rows(dens_cc %>% select(k, dens),
                             dens_ec %>% select(k, dens)) %>%
    group_by(k) %>%
    summarise(max_dens = max(dens, na.rm = TRUE),
              .groups = "drop")
  
  dens_cc <- dens_cc %>%
    left_join(density_scale, by = "k") %>%
    mutate(y_plot = k + density_height * dens / max_dens)
  
  dens_ec <- dens_ec %>%
    left_join(density_scale, by = "k") %>%
    mutate(y_plot = k + density_height * dens / max_dens)
  
  ec_points <- ec_points %>%
    left_join(density_scale, by = "k") %>%
    mutate(y_plot = k + density_height * dens_ec / max_dens)
  
  p_density <- ggplot() +
    geom_hline(yintercept = 1:K, color = "lightgray", linewidth = 0.4) +
    geom_line(data = dens_ec,
              aes( x = y, y = y_plot, group = k),
              color = "lightgray", linewidth = 0.9) +
    geom_line(data = dens_cc,
              aes(x = y, y = y_plot, group = k),
              color = "black", linewidth = 0.9) +
    geom_point(data = ec_points,
               aes(x = y, y = y_plot, color = w), size = 0.5, alpha = 0.5) +
    scale_color_gradient(low = "lightgray", high = "darkred", #limits = c(0, 0.7),
                        name = "Individual weight") +
    scale_y_continuous(breaks = 1:K, labels = lab,
                       expand = expansion(add = c(0.15, 0.8))) +
    labs(x = "Y", y = expression(X[1] ~ "strata"),
         title = TeX(paste0("$\\mu_{X_{1_{ec}}}=$", mu_x1_ec, ", $\\xi=$", xi))) +
    theme_bw() +
    theme(legend.position = "bottom",
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  
  # Illustration plot
  dt_illust_plot <- bind_rows(dt_cc %>% select(Z, x1, y) %>% mutate(w = 1) %>% 
                                slice_sample(n = 500),
                              dt_ec_w %>% select(Z, x1, y, w) %>% slice_sample(n = 1000))
  dt_illust_plot$Z <- factor(dt_illust_plot$Z, levels = c(1,0), 
                           labels = c("CC", "EC"))
  
  p_illust <- ggplot() +
     geom_point(data = dt_illust_plot %>% filter(Z == "CC"),
               aes(x = y, y = x1, shape = Z), color = pal_nejm("default")(8)[2], size = 1, alpha = 0.7) +
    geom_point(data = dt_illust_plot %>% filter(Z == "EC"),
               aes(x = y, y = x1, color = w, shape = Z), size = 1, alpha = 0.7) +
    scale_color_gradient(low = "lightgray", high = "darkred", limits = c(0, 0.7)) +
    labs(x = "Y", y = TeX(paste0("$X_{1}$")), color = "Individual weight", shape = NULL,
         title = TeX(paste0("$\\mu_{X_{1_{ec}}}=$", mu_x1_ec, ", $\\xi=$", xi))) +
    theme_bw() +
    theme(legend.position = "bottom")
  
  return(list(p_density = p_density , p_illust = p_illust))
}

w1 <- w_strat_x_fun(mu_x1_ec = 0, xi = 0.2)
w2 <- w_strat_x_fun(mu_x1_ec = 0, xi = 0.6)
w3 <- w_strat_x_fun(mu_x1_ec = 0, xi = 1.0)

pdf("outputs/paper_visualization/20260615_ec_weight_density.pdf", width = 12, height = 4)
(w1[[1]] + w2[[1]] + w3[[1]]) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
dev.off()

pdf("outputs/paper_visualization/20260615_ec_weight_diagram.pdf", width = 12, height = 4)
(w1[[2]] + w2[[2]] + w3[[2]]) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
dev.off()
