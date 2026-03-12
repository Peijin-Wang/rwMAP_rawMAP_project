# The rwMAP and rawMAP Paper
# Process and visualize simulation results (from 02_run.R).
#
# 2026-3-7

rm(list = ls())
library(tidyverse)
library(latex2exp)
library(patchwork)
library(RColorBrewer)

setwd("/hpc/home/pw134/aim1/20251007")

# ---- (1) Summary output function ----
summary_output <- function(...) {
  ## (1.1) parameter settings ####
  B_values       <- c(1, 2, 3)
  lambda_values  <- c(0.37, 0)
  d_mu_values    <- c(0, c(0.2, 0.4, 0.6, 1), -c(0.2, 0.4, 0.6, 1))
  d_sd_values    <- sqrt(c(1, 2, 3, 5, 10))
  
  ## RCT settings: only B and lambda matter for RCT
  rct_grid_full <- expand.grid(lambda = lambda_values, B = B_values, KEEP.OUT.ATTRS = FALSE)
  rct_grid_full$rct_par <- seq_len(nrow(rct_grid_full))
  rct_grid <- rct_grid_full
  
  ## EC settings: only d_mu and d_sd matter for EC
  ec_grid <- expand.grid(d_mu = d_mu_values, d_sd = d_sd_values, KEEP.OUT.ATTRS = FALSE)
  ec_grid$ec_par <- seq_len(nrow(ec_grid))
  
  ## (1.2) load and summarize simulation outputs
  files <- list.files(paste0("simulations/simulations_res"), pattern = "\\.csv", full.names = T)
  data_list <- lapply(files, read.csv)
  combined <- do.call(rbind, data_list) %>% 
    left_join(rct_grid, by = "rct_par") %>% left_join(ec_grid, by = "ec_par")
  
  # calibrated power cut off value
  calpow_cut <- function(df, target = 0.05, tol = 5e-4, max_expand = 1e3) {
    cut <- 0 # ci threshold of rejection
    rej <- mean(df$b_trt.cl > cut | df$b_trt.cu < -cut)
    
    while(rej < 0.04 | rej > 0.06) {
      if(rej > 0.06) { cut <- cut + 0.0005} else { cut <- cut - 0.0005}
      rej <- mean(df$b_trt.cl > cut | df$b_trt.cu < -cut)
    }
    cut
  }
  
  # summarize function
  summary_fun <- function(df) {
    df %>% mutate(rej = as.numeric(rej), calpow.rej = as.numeric(calpow.rej)) %>%
      group_by(rct_par, ec_par, method, B, lambda, d_mu, d_sd) %>% 
      summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  }
  
  # compute caliprated power and take mean summaries
  calpow_all_models <- function(data) {
    keys <- c("rct_par", "ec_par", "method", "B", "lambda", "d_mu", "d_sd")
    # 1) Compute one cutoff per (model, d_mu, d_sd, B) from control (beta.trt == 0)
    cuts <- data %>%
      filter(lambda == 0) %>%
      group_by(across(all_of(keys[-c(1,2)]))) %>% 
      summarise(calpow.cut = calpow_cut(cur_data()), .groups = "drop")
    
    # 2) Join cutoffs back; compute calpow.rej only for treatment rows
    augmented <- rbind(data %>% left_join(cuts %>% dplyr::select(-lambda), by =  c("method", "B", "d_mu", "d_sd")) %>% 
                         mutate(calpow.rej = if_else(lambda == 0, NA, (b_trt.cl > calpow.cut | b_trt.cu < -calpow.cut))))
    
    # 3) Summarise
    summary_fun(augmented)
  }
  
  summary <- calpow_all_models(combined)
  summary$method <- factor(summary$method,
                           levels = c("no borrow", "full borrow", "test-then-pool", "CP", "rMAP", "rwMAP", "rawMAP"),
                           labels = c("no borrow", "full borrow", "test-then-pool", "CP", "rMAP", "rwMAP", "rawMAP"))
  
  summary$d_sd <- factor(summary$d_sd, labels = c(TeX(r'($\Delta_{\sigma^2}=1$)'),TeX(r'($\Delta_{\sigma^2}=2$)'),
                                                  TeX(r'($\Delta_{\sigma^2}=3$)'), TeX(r'($\Delta_{\sigma^2}=5$)'),
                                                  TeX(r'($\Delta_{\sigma^2}=10$)')))
  summary$B <- factor(summary$B, labels = c(TeX(r'($B=1$)'),TeX(r'($B=2$)'),TeX(r'($B=3$)')))
  
  
  return(summary)
}

summary <- summary_output()

# ---- (2) Plot functions ----
# treatment effect bias
btrtbias_plot_fun <- function(trt, subtitle, methods){
  ggplot(data = summary %>% filter(lambda == trt & method %in% methods), aes(x = d_mu, y = b_trt.bias, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    #geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
    facet_grid(d_sd~B, labeller = label_parsed) +
    scale_color_manual(values = all_colors, drop = T) +
    scale_y_continuous(breaks = scales::breaks_extended(n = 4)) +
    # labs(x = TeX(r'($\Delta_\theta$)'), y = "Bias", title = TeX(r'(Bias of $\beta_{trt}$ Estimation)'), subtitle = subtitle, color = "Model") +
    labs(x = TeX(r'($\Delta_\theta$)'), y = "Bias",color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}

# treatment effect mse
btrtmse_plot_fun <- function(trt, subtitle, methods){
  ggplot(data = summary %>% filter(lambda == trt & method %in% methods), aes(x = d_mu, y = b_trt.mse, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    facet_grid(d_sd~B, labeller = label_parsed) +
    scale_color_manual(values = all_colors, drop = T) +
    # labs(x = TeX(r'($\Delta_\theta$)'), y = "MSE", title = TeX(r'(MSE of $\beta_{trt}$ Estimation)'), subtitle = subtitle, color = "Model") +
    labs(x = TeX(r'($\Delta_\theta$)'), y = "MSE", color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}
# type I error and power
error_plot_fun <- function(trt, title, y, methods){
  ggplot(data = summary %>% filter(lambda == trt & method %in% methods), aes(x = d_mu, y = rej, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    facet_grid(d_sd~B,labeller = label_parsed) +
    scale_color_manual(values = all_colors, drop = T) +
    # labs(x = TeX(r'($\Delta_\theta$)'), y = y, title = title, color = "Model", shape = "Model") +
    labs(x = TeX(r'($\Delta_\theta$)'), y = y, color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}

# calibrated power
calpow_plot_fun <- function(methods){
  ggplot(data = summary %>% filter(lambda !=0 & method %in% methods), aes(x = d_mu, y = calpow.rej, group = method, color = method)) +
    geom_point(size = 1) + 
    geom_line() +
    facet_grid(d_sd~B,labeller = label_parsed) +
    scale_color_manual(values = all_colors, drop = T) +
    # labs(x = TeX(r'($\Delta_\theta$)'), y = "Calibrated power", 
    #      title = "Calibrated power when treatment effect is 0.21",  color = "Model") +
    labs(x = TeX(r'($\Delta_\theta$)'), y = "Calibrated power", color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}

# ESS
ess_plot_fun <- function(trt, subtitle, methods){
  ggplot(data = summary %>% filter(lambda == trt & method %in% methods), aes(x = d_mu, y = ess, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    facet_grid(d_sd~B, labeller = label_parsed,scales = "free_y") +
    scale_color_manual(values = all_colors, drop = T) +
    # labs(x = TeX(r'($\Delta_\theta$)'), y = "ESS", title = TeX(r'(Effective Sample Size of Prior)'), subtitle = subtitle, color = "Model") +
    labs(x = TeX(r'($\Delta_\theta$)'), y = "ESS", color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}


# ---- (3) Output figures ----
# Color consistency
all_levels <- c("no borrow", "full borrow", "test-then-pool", "CP", "rMAP", "rwMAP", "rawMAP")
all_colors <- brewer.pal(7, "Dark2")
names(all_colors) <- all_levels


methods <- c("no borrow", "rMAP",  "rwMAP", "rawMAP", "CP")
pdf("outputs/20251007_bias.pdf", width = 8, height = 6)
btrtbias_plot_fun(0.37,"Treatment effect = 0.37", methods)
dev.off()

pdf("outputs/20251007_mse.pdf", width = 8, height = 6)
btrtmse_plot_fun(0.37,"Treatment effect = 0.37", methods)
dev.off()

pdf("outputs/20251007_error.pdf", width = 8, height = 6)
error_plot_fun(0,"Type I error","Type I error", methods)
dev.off()

pdf("outputs/20251007_power.pdf", width = 8, height = 6)
error_plot_fun(0.37,"Power when treatment effect is 0.37","Power", methods)
dev.off()

pdf("outputs/20251007_calpower.pdf", width = 8, height = 6)
calpow_plot_fun(methods)
dev.off()

methods <- c("rMAP",  "rwMAP", "rawMAP", "CP", "full borrow", "test-then-pool")
pdf("outputs/20251007_ess.pdf", width = 8, height = 6)
ess_plot_fun(0.37,"Treatment effect = 0.37", methods)
dev.off()
