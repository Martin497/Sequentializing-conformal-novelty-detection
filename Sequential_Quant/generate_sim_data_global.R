# load packages
library(ggplot2)
library(MASS)
library(binom)
library(extraDistr)
library(VGAM)

# load hochberg procedure with sequential p-values
source("sequential_global.R")
source("sequential_fwer.R")

# load function to simulate data
source("data_generator_global.R")

# results for different proportions of false hypotheses
set.seed(123)
data_generator_global(
  nsim = 1000, nhyp = 20, mu_As = 2.5, mu_N = 0, pis = seq(0.1, 0.9, 0.1), alphas = 0.1,
  param_bm = 0.9, param_bc = 10, param_amt = 0.01,
  params_SeqMC = c(0.001, 0.999), quantile_param = 0.5, peeking_times = seq(1, 1000, by=1),
  peeking_times_AMT = seq(1, 1000, by=1),
  B_large = 1000, B_small = 200,
  filename = "results/Plot_global_pis.rda"
)

# results for different overall significance levels
set.seed(123)
data_generator_global(
  nsim = 1000, nhyp = 20, mu_As = 2.5, mu_N = 0, pis = 0.4, alphas = c(0.01, 0.05, 0.1, 0.15, 0.2),
  param_bm = 0.9, param_bc = 10, param_amt = 0.01,
  params_SeqMC = c(0.001, 0.999), quantile_param = 0.5, peeking_times = seq(1, 1000, by=1),
  peeking_times_AMT = seq(1, 1000, by=1),
  B_large = 1000, B_small = 200,
  filename = "results/Plot_global_alphas.rda"
)

set.seed(123)
data_generator_global(
  nsim = 1000, nhyp = 20, mu_As = 0.0, mu_N = 0, pis = 0.0, alphas = c(0.01, 0.05, 0.1, 0.15, 0.2),
  param_bm = 0.9, param_bc = 10, param_amt = 0.01,
  params_SeqMC = c(0.001, 0.999), quantile_param = 0.5, peeking_times = seq(1, 1000, by=1),
  peeking_times_AMT = seq(1, 1000, by=1),
  B_large = 1000, B_small = 200,
  filename = "results/Plot_global_alphas_null.rda"
)

# results for different strengths of the alternative
set.seed(123)
data_generator_global(
  nsim = 1000, nhyp = 20, mu_As = c(0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4), mu_N = 0, pis = 0.4, alphas = 0.1,
  param_bm = 0.9, param_bc = 10, param_amt = 0.01,
  params_SeqMC = c(0.001, 0.999), quantile_param = 0.5, peeking_times = seq(1, 1000, by=1),
  peeking_times_AMT = seq(1, 1000, by=1),
  B_large = 1000, B_small = 200,
  filename = "results/Plot_global_mus.rda"
)

# results for different numbers of hypotheses
set.seed(123)
data_generator_global(
  nsim = 1000, nhyp = c(10, 20, 50, 100, 150, 200), mu_As = 2.5, mu_N = 0, pis = 0.4, alphas = 0.1,
  param_bm = 0.9, param_bc = 10, param_amt = 0.01,
  params_SeqMC = c(0.001, 0.999), quantile_param = 0.5, peeking_times = seq(1, 1000, by=1),
  peeking_times_AMT = seq(1, 1000, by=1),
  B_large = 1000, B_small = 200,
  filename = "results/Plot_global_Ms.rda"
)

set.seed(123)
data_generator_global(
  nsim = 1000, nhyp = c(10, 20, 50, 100, 150, 200), mu_As = 0.0, mu_N = 0, pis = 0.0, alphas = 0.1,
  param_bm = 0.9, param_bc = 10, param_amt = 0.01,
  params_SeqMC = c(0.001, 0.999), quantile_param = 0.5, peeking_times = seq(1, 1000, by=1),
  peeking_times_AMT = seq(1, 1000, by=1),
  B_large = 1000, B_small = 200,
  filename = "results/Plot_global_Ms_null.rda"
)
