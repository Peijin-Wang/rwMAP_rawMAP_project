# THE rwMAP and rawMAP PAPER
# Process and visualize gamma simulation results (from 02_run_gamma.R).
#
# 2026-3-7


rm(list = ls())
library(tidyverse)
library(latex2exp)
library(patchwork)
library(RColorBrewer)

# setwd("/hpc/home/pw134/aim1/20251007")

# ---- (1) Reconstruct parameter settings ----
B_values       <- c(1, 2, 3)
lambda_values  <- 0.37
d_mu_values    <- c(0, c(0.2, 0.4, 0.6, 1), -c(0.2, 0.4, 0.6, 1))
d_sd_values    <- sqrt(c(1, 2, 3, 5, 10))
gamma_values   <- seq(0.7, 0.9, by = 0.05)

## RCT grid
rct_grid_full <- expand.grid(lambda = lambda_values, B = B_values, KEEP.OUT.ATTRS = FALSE)
rct_grid_full$rct_par <- seq_len(nrow(rct_grid_full))
rct_grid <- rct_grid_full

## EC grid
ec_grid <- expand.grid(d_mu = d_mu_values, d_sd = d_sd_values, gamma = gamma_values, KEEP.OUT.ATTRS = FALSE)
ec_grid$ec_par <- seq_len(nrow(ec_grid))

# ---- (2) Load and summarize simulation results ----
files <- list.files(paste0("simulations/gamma"), pattern = "\\.csv", full.names = T)
data_list <- lapply(files, read.csv)
combined <- do.call(rbind, data_list) 

# Average numeric outputs
summary <- combined %>% group_by(rct_par, ec_par) %>%
  summarise(across(where(is.numeric), ~ mean(.x, na.rm = T)), .groups = "drop") %>% 
  left_join(rct_grid, by = "rct_par") %>% \left_join(ec_grid, by = "ec_par")

summary$d_sd <- factor(summary$d_sd, labels = c(TeX(r'($\Delta_{\sigma^2}=1$)'),TeX(r'($\Delta_{\sigma^2}=2$)'),
                                                TeX(r'($\Delta_{\sigma^2}=3$)'), TeX(r'($\Delta_{\sigma^2}=5$)'),
                                                TeX(r'($\Delta_{\sigma^2}=10$)')))
summary$B <- factor(summary$B, labels = c(TeX(r'($B=1$)'),TeX(r'($B=2$)'),TeX(r'($B=3$)')))

# ---- (3) Plot: rMAP wieght across heterogeneity and gamma ----
pdf("outputs/20251007_gamma.pdf", width = 10, height = 6)
ggplot(summary, aes(x = d_mu, y = wR_map, color = factor(gamma))) +
  geom_line(linewidth = 0.8) +
  facet_grid(B ~ d_sd, labeller = label_parsed) +
  scale_color_manual(values = RColorBrewer::brewer.pal(9, "Blues")[5:9]) +
  labs(x = TeX("$\\Delta_\\theta$"), y = TeX("$w_R^{rMAP}$"), color = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")
dev.off()
