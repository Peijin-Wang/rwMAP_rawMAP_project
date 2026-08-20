# Dissertation Aim 1
# proceed simulation
# 
# 2026-06-15

rm(list = ls())
library(tidyverse)
library(latex2exp)
library(patchwork)
library(RColorBrewer)

setwd("/hpc/home/pw134/aim1/20260615")

# 1 summary data ####
# parameter settings
B_values       <- c(1, 2, 3)
lambda_values  <- c(0.37, 0)
mu_x1_ec_values <- c(0, 0.1)
xi_values <- c(0, c(0.2, 0.4, 0.6, 1), -c(0.2, 0.4, 0.6, 1))
sd_y_ec_values   <- c(1, 2, 3)
cov_adj_values <- c(T, F)

scenarios <- expand_grid(B = B_values, lambda = lambda_values,
                         mu_x1_ec = mu_x1_ec_values, xi = xi_values,
                         sd_y_ec = sd_y_ec_values, cov_adj = cov_adj_values) %>% 
  mutate(case = row_number())

# read simulation results
files <- list.files(paste0("sim/"), 
                    pattern = "^res_covadj_FALSE.*\\.csv$", full.names = T)
data_list <- lapply(files, read.csv)
combined <- do.call(rbind, data_list) %>% 
  left_join(scenarios, by = "case") %>% 
  mutate(null = lambda == 0, reject = post_p > 0.975)

expected <- scenarios %>% filter(cov_adj == FALSE)

missing <- expected %>% anti_join(distinct(combined, case), by = "case")

missing
nrow(missing)

# summary statistics
## add calibrated power
alpha <- 0.025
cal_cutoff <- combined %>% filter(null) %>% 
  group_by(method, B, mu_x1_ec, sd_y_ec, xi, cov_adj) %>% 
  summarise(post_p_cutoff = quantile(post_p, probs = 1-alpha, na.rm = T),
            # cal_type1_error_check = mean(post_p > post_p_cutoff, na.rm = TRUE),
            .groups = "drop")

combined_cal <- combined %>% 
  left_join(cal_cutoff, by = c("method", "B", "mu_x1_ec", "sd_y_ec", "xi", "cov_adj")) %>% 
  mutate(rej_cal = post_p > post_p_cutoff)


summary_no_borrow <- combined_cal %>%
  filter(method == "no borrow") %>%
  group_by(method, B, lambda, cov_adj) %>%
  summarise(
    n_iter = n(),
    bias = mean(b_trt.bias, na.rm = TRUE),
    mse = mean(b_trt.mse, na.rm = TRUE),
    ess = mean(ess, na.rm = TRUE),
    rej_rate = mean(reject, na.rm = TRUE),
    cal_rej_rate = mean(rej_cal, na.rm = TRUE),
    null = first(null),
    .groups = "drop"
  ) %>%
  left_join(
    scenarios %>% select(case, B, lambda, mu_x1_ec, xi, sd_y_ec, cov_adj),
    by = c("B", "lambda", "cov_adj")
  )

summary_other_methods <- combined_cal %>%
  filter(method != "no borrow") %>%
  group_by(method, case) %>%
  summarise(
    n_iter = n(),
    bias = mean(b_trt.bias, na.rm = TRUE),
    mse = mean(b_trt.mse, na.rm = TRUE),
    ess = mean(ess, na.rm = TRUE),
    rej_rate = mean(reject, na.rm = TRUE),
    cal_rej_rate = mean(rej_cal, na.rm = TRUE),
    null = first(null),
    .groups = "drop"
  ) %>%
  left_join(scenarios, by = "case")

summary_sim <- bind_rows(summary_no_borrow, summary_other_methods) %>%
  mutate(
    error = if_else(null, rej_rate, NA_real_),
    power = if_else(!null, rej_rate, NA_real_),
    cal_power = if_else(!null, cal_rej_rate, NA_real_),
    method = factor(
      method,
      levels = c(
        "no borrow", "full borrow", "test-then-pool",
        "CP", "rMAP", "rwMAP", "rawMAP"
      )
    )
  )
# 
# summary_sim <- combined_cal %>% group_by(method, case) %>% 
#   summarise(n_iter = n(),
#             bias = mean(b_trt.bias, na.rm = T),
#             mse = mean(b_trt.mse, na.rm = T),
#             ess = mean(ess, na.rm = T),
#             
#             rej_rate = mean(reject, na.rm = T),
#             cal_rej_rate = mean(rej_cal, na.rm = T),
#             
#             
#             null = first(null),
#             error = if_else(null, rej_rate, NA_real_),
#             power = if_else(!null, rej_rate, NA_real_),
#             cal_power = if_else(!null, cal_rej_rate, NA_real_),
#             
#             .groups = "drop") %>% 
#   left_join(scenarios, by = "case") %>% 
#   mutate(method = factor(method, levels = c("no borrow", "full borrow", "test-then-pool", "CP", "rMAP", "rwMAP", "rawMAP")))


# 2 plot functions ####
# treatment effect bias
btrtbias_plot_fun <- function(trt, methods, cov_adj_id){
  # all_levels <- c("no borrow", "full borrow", "test-then-pool", "CP", "rMAP", "rMAP x", "rwMAP", "rawMAP")
  # all_colors <- brewer.pal(8, "Dark2")
  # names(all_colors) <- all_levels
  # trt <- 0.37
  # methods <- c("no borrow", "rMAP",  "rMAP x", "rwMAP",  "rawMAP", "CP", "test-then-pool")
  # cov_adj_id <- T
  
  ggplot(data = summary_sim %>% 
           filter(lambda == trt & method %in% methods & cov_adj == cov_adj_id & mu_x1_ec == 0), 
         aes(x = xi, y = bias, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    facet_grid(B ~ sd_y_ec, labeller = labeller(
      B = as_labeller(function(x) paste0(x,":1"), label_parsed),
      sd_y_ec = as_labeller(function(x) paste0("sigma[ec] == ", x), label_parsed),
      mu_x1_ec = as_labeller(function(x) paste0("mu[x[1[ec]]] == ", x), label_parsed)
    )) +
    scale_color_manual(values = all_colors, drop = T) +
    scale_y_continuous(breaks = scales::breaks_extended(n = 4)) +
    labs(x = TeX(r'($\xi$)'), y = "Bias",color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}


# treatment effect mse
btrtmse_plot_fun <- function(trt, methods, cov_adj_id){
  ggplot(data = summary_sim %>% 
           filter(lambda == trt & method %in% methods & cov_adj == cov_adj_id & mu_x1_ec == 0), 
         aes(x = xi, y = mse, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    facet_grid(B ~ sd_y_ec, labeller = labeller(
      B = as_labeller(function(x) paste0(x,":1"), label_parsed),
      sd_y_ec = as_labeller(function(x) paste0("sigma[ec] == ", x), label_parsed),
      mu_x1_ec = as_labeller(function(x) paste0("mu[x[1[ec]]] == ", x), label_parsed)
    )) +
    scale_color_manual(values = all_colors, drop = T) +
    labs(x = TeX(r'($\xi$)'), y = "MSE", color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}
# type I error and power
error_plot_fun <- function(methods, cov_adj_id){
  ggplot(data = summary_sim %>% 
           filter(lambda == 0 & method %in% methods & cov_adj == cov_adj_id & mu_x1_ec == 0), 
         aes(x = xi, y = error, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    facet_grid(B ~ sd_y_ec, labeller = labeller(
      B = as_labeller(function(x) paste0(x,":1"), label_parsed),
      sd_y_ec = as_labeller(function(x) paste0("sigma[ec] == ", x), label_parsed),
      mu_x1_ec = as_labeller(function(x) paste0("mu[x[1[ec]]] == ", x), label_parsed)
    )) +
    scale_color_manual(values = all_colors, drop = T) +
    labs(x = TeX(r'($\xi$)'), y = "Type I error", color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}

power_plot_fun <- function(methods, cov_adj_id){
  ggplot(data = summary_sim %>% 
           filter(lambda != 0 & method %in% methods & cov_adj == cov_adj_id & mu_x1_ec == 0), 
         aes(x = xi, y = power, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    facet_grid(B ~ sd_y_ec, labeller = labeller(
      B = as_labeller(function(x) paste0(x,":1"), label_parsed),
      sd_y_ec = as_labeller(function(x) paste0("sigma[ec] == ", x), label_parsed),
      mu_x1_ec = as_labeller(function(x) paste0("mu[x[1[ec]]] == ", x), label_parsed)
    )) +
    scale_color_manual(values = all_colors, drop = T) +
    labs(x = TeX(r'($\xi$)'), y = "Power", color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}


# calibrated power
calpow_plot_fun <- function(methods, cov_adj_id){
  ggplot(data = summary_sim %>% 
           filter(lambda != 0 & method %in% methods & cov_adj == cov_adj_id & mu_x1_ec == 0), 
         aes(x = xi, y = cal_power, group = method, color = method)) +
    geom_point(size = 1) + 
    geom_line() +
    facet_grid(B ~ sd_y_ec, labeller = labeller(
      B = as_labeller(function(x) paste0(x,":1"), label_parsed),
      sd_y_ec = as_labeller(function(x) paste0("sigma[ec] == ", x), label_parsed),
      mu_x1_ec = as_labeller(function(x) paste0("mu[x[1[ec]]] == ", x), label_parsed)
    )) +
    scale_color_manual(values = all_colors, drop = T) +
    labs(x = TeX(r'($\xi$)'), y = "Calibrated power", color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}

# ESS
ess_plot_fun <- function(trt, methods, cov_adj_id){
  ggplot(data = summary_sim %>% 
           filter(lambda == trt & method %in% methods & cov_adj == cov_adj_id & mu_x1_ec == 0), 
         aes(x = xi, y = ess, group = method, color = method)) +
    geom_point(size = 1) + geom_line() +
    facet_grid(B ~ sd_y_ec, labeller = labeller(
      B = as_labeller(function(x) paste0(x,":1"), label_parsed),
      sd_y_ec = as_labeller(function(x) paste0("sigma[ec] == ", x), label_parsed),
      mu_x1_ec = as_labeller(function(x) paste0("mu[x[1[ec]]] == ", x), label_parsed)
    )) +
    scale_color_manual(values = all_colors, drop = T) +
    labs(x = TeX(r'($\xi$)'), y = "ESS", color = NULL) +
    theme_bw() + theme(legend.position = "bottom")
}

all_levels <- c("no borrow", "full borrow", "test-then-pool", "CP", "rMAP", "rwMAP", "rawMAP")
all_colors <- brewer.pal(7, "Dark2")
names(all_colors) <- all_levels

methods <- c("no borrow", "rMAP",  "rwMAP", "rawMAP", "CP")
#methods <- c("no borrow", "rMAP",  "rMAP x", "rwMAP",  "rawMAP", "CP", "test-then-pool")

pdf("outputs/sim/20260606_cov_adj_F_bias.pdf", width = 10, height = 6)
btrtbias_plot_fun(0.37, methods, F)
dev.off()

pdf("outputs/sim/20260606_cov_adj_F_mse.pdf", width = 10, height = 6)
btrtmse_plot_fun(0.37, methods, F)
dev.off()

pdf("outputs/sim/20260606_cov_adj_F_error.pdf", width = 10, height = 6)
error_plot_fun(methods, F)
dev.off()

pdf("outputs/sim/20260606_cov_adj_F_power.pdf", width = 10, height = 6)
power_plot_fun(methods, F)
dev.off()

pdf("outputs/sim/20260606_cov_adj_F_cal_power.pdf", width = 10, height = 6)
calpow_plot_fun(methods, F)
dev.off()

methods <- c("no borrow", "full borrow", "test-then-pool", "CP", "rMAP", "rwMAP", "rawMAP")
pdf("outputs/sim/20260606_cov_adj_F_ess.pdf", width = 10, height = 6)
ess_plot_fun(0.37, methods, F)
dev.off()



