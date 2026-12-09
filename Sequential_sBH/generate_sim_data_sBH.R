# load packages
library(ggplot2)
library(MASS)
library(binom)
library(MGLM)

# load BH procedure with sequential p-values
source("sequential_BH.R")

# load function to simulate data
source("data_generator.R")

# results for different proportions of false hypotheses
set.seed(123)
data_generator(
  nsim = 1000, nhyp = 10, mu_As = 2.5, mu_N = 0, pis = seq(0.1, 0.9, 0.1), alphas = 0.1,
  param_bm = 0.9, param_bc = 10, param_amt = 0.01, params_SeqMC = c(0.001, 0.999),
  peeking_times = seq(1, 100, by=1),
  peeking_times_AMT = seq(1, 100, by=1),
  B_large = 100, B_small = 50,
  filename = "results/Plot_FDR_pis.rda",
  "Storey", 0.5, "conservative", 1000
)

# results for different overall significance levels
set.seed(123)
data_generator(
  nsim = 1000, nhyp = 10, mu_As = 2.5, mu_N = 0, pis = 0.4, alphas = c(0.001, 0.01, 0.05, 0.1, 0.15, 0.2),
  param_bm = 0.9, param_bc = 10, param_amt = 0.01, params_SeqMC = c(0.001, 0.999),
  peeking_times = seq(1, 100, by=1),
  peeking_times_AMT = seq(1, 100, by=1),
  B_large = 100, B_small = 50,
  filename = "results/Plot_FDR_alphas.rda",
  "Storey", 0.5, "conservative", 1000
)

# results for different strengths of the alternative
set.seed(123)
data_generator(
  nsim = 1000, nhyp = 10, mu_As = c(0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4), mu_N = 0, pis = 0.4, alphas = 0.1,
  param_bm = 0.9, param_bc = 10, param_amt = 0.01, params_SeqMC = c(0.001, 0.999),
  peeking_times = seq(1, 100, by=1),
  peeking_times_AMT = seq(1, 100, by=1),
  B_large = 100, B_small = 50,
  filename = "results/Plot_FDR_mus.rda",
  "Storey", 0.5, "conservative", 1000
)

# results for different numbers of hypotheses
set.seed(123)
data_generator(
  nsim = 1000, nhyp = c(5, 10, 15, 20), mu_As = 2.5, mu_N = 0, pis = 0.4, alphas = 0.1,
  param_bm = 0.9, param_bc = 10, param_amt = 0.01, params_SeqMC = c(0.001, 0.999),
  peeking_times = seq(1, 100, by=1),
  peeking_times_AMT = seq(1, 100, by=1),
  B_large = 100, B_small = 50,
  filename = "results/Plot_FDR_Ms.rda",
  "Storey", 0.5, "conservative", 1000
)

