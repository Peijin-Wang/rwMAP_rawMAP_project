# THE rwMAP and rawMAP PAPER
# Process and visualize gamma simulation results (from 02_run_gamma.R).
#
# 2026-6-15


rm(list = ls())
library(tidyverse)
library(latex2exp)
library(patchwork)
library(RColorBrewer)

setwd("/hpc/home/pw134/aim1/20260615")

# ---- (1) Reconstruct parameter settings ----
B_values       <- c(1, 2, 3)
lambda_values  <- 0.37
xi_values      <- c(0, c(0.2, 0.4, 0.6, 1), -c(0.2, 0.4, 0.6, 1))
sd_y_ec_values <- c(1, 3)
gamma_values   <- seq(0.7, 0.9, by = 0.05)

scenarios <- expand_grid(B = B_values, lambda = lambda_values,
                         xi = xi_values, sd_y_ec = sd_y_ec_values,
                         gamma = gamma_values) %>% 
  mutate(case = row_number())


# ---- (2) Load and summarize simulation results ----
files <- list.files(paste0("sim_gamma"), pattern = "\\.csv", full.names = T)
data_list <- lapply(files, read.csv)
combined <- do.call(rbind, data_list) 

# Average numeric outputs
summary <- combined %>% 
  group_by(case) %>% 
  summarise(across(where(is.numeric), ~ mean(.x, na.rm = T)), .groups = "drop") %>% 
  left_join(scenarios, by = "case")

ggplot(summary, aes(x = xi, y = wR_map, color = factor(gamma))) +
  geom_line(linewidth = 0.8) +
  facet_grid(B ~ sd_y_ec, labeller = labeller(
    B = as_labeller(function(x) paste0("B:1=", x, ":1")),
    sd_y_ec = as_labeller(function(x) paste0("sigma[ec] == ", x), label_parsed)
  )) +
  scale_color_manual(values = RColorBrewer::brewer.pal(9, "Blues")[5:9]) +
  labs(x = TeX("$\\xi$"), y = TeX("$w_0^{rMAP}$"), color = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")


# ---- (3) Plot: rMAP wieght across heterogeneity and gamma ----
pdf("outputs/sim/20260615_cov_adj_T_gamma.pdf", width = 8, height = 5)
ggplot(summary, aes(x = xi, y = wR_map, color = factor(gamma))) +
  geom_line(linewidth = 0.8) +
  facet_grid(B ~ sd_y_ec, labeller = labeller(
    B = as_labeller(function(x) paste0("B:1=", x, ":1")),
    sd_y_ec = as_labeller(function(x) paste0("sigma[ec] == ", x), label_parsed)
  )) +
  scale_color_manual(values = RColorBrewer::brewer.pal(9, "Blues")[5:9]) +
  labs(x = TeX("$\\xi$"), y = TeX("$w_0^{rMAP}$"), color = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")
dev.off()
