### Simulates data and applies different procedures to it

# input

# nsim:                Number of simulation runs per parameter combination
# nhyp:                Number of hypotheses per trial
# mu_As:               Strength of the alternative (vector of different values)
# mu_N:                Conservativeness of null p-values
# pis:                 Proportion of false hypotheses (vector of different values)
# alphas:              Individual significance levels (vector of different values)
# param_bm:            Parameter 0<b<1 for the binomial mixture strategy.
# param_bc:            Parameter h>=1 (integer) for the anytime-valid BC method.
# param_amt:           Parameter 0<delta<alpha for the AMT algorithm by Zhang et al. (2019).
# param_SeqMC:         Parameters (lth, uth) 0<=lth<uth<=1 for the sequentialized Monte Carlo algorithm with early stopping (proposed).
# peeking_times_AMT:   Times at which it is peaked at the data with AMT algorithm. Number of peeking times
#                     should be of the order log(B)
# B_large:             Number of maximum permutations for all algorithms
# B_small:             Number of permutations smaller than B_large used for the permutation p-value as reference
# filename:            Filename for the results
# adaptive_method:     Options: "Storey", "Quantile", "none".
# adaptive_method_hyperparameter: If adaptive_method = "Storey this is float (0,1), if adaptive_method = "Quantile" this is int (1, M-1)


data_generator <- function(nsim, nhyp, mu_As, mu_N, pis, alphas, param_bm, param_bc, param_amt, params_SeqMC,
                           peeking_times, peeking_times_AMT, B_large, B_small, filename, adaptive_method,
                           adaptive_method_hyperparameter, stopping_criterion, Nrep) {
  ### Predefine vectors for power, FDR and mean number of permutations for different procedures

  # Binomial mixture strategy
  power_bm <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_bm <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_bm <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_bm <- list()

  # Anytime-valid Besag-Clifford method
  power_bc <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_bc <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_bc <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_bc <- list()

  # Aggressive strategy
  power_agg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_agg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_agg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_agg <- list()

  # AMT algorithm
  power_amt <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_amt <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_amt <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_amt <- list()

  # Sequentialized Monte Carlo algorithm
  power_SeqMC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_SeqMC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqMC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqMC <- list()

  # Sequentialized Besag-Clifford algorithm
  power_SeqBC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_SeqBC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqBC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqBC <- list()

  # Sequentialized Monte Carlo algorithm through sampling
  power_SeqMCsamp <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_SeqMCsamp <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqMCsamp <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqMCsamp <- list()

  # Sequentialized Besag-Clifford algorithm through sampling
  power_SeqBCsamp <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_SeqBCsamp <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqBCsamp <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqBCsamp <- list()

  # Classical permutation p-value
  power_BH <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_BH <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))

  # Classical permutation p-value with small B
  power_BH_smallB <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_BH_smallB <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  
  # (Classical) Besag-Clifford method
  power_bc_old <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FDR_bc_old <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_bc_old <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  
  count <- 1
  # Generate test statistics for all combinations of simulation parameters
  for (M in nhyp) {
    for (alpha in alphas) {
      for (mu_A in mu_As) {
        for (pi_A in pis) {
          Z <- matrix(, nrow = M, ncol = nsim)
          hypo <- matrix(, nrow = M, ncol = nsim)
          for (j in 1:nsim) {
            hypo[, j] <- rbinom(M, 1, pi_A)
            X <- rnorm(M)
            # Calculate true test statistics
            Z[, j] <- mu_N * (hypo[, j] - 1) * (-1) + mu_A * hypo[, j] + X
          }
          for (k in 1:nsim) {
            print(k)
            # Generate simulated test statistics
            simZ <- rnorm(B_small)
            simZ_largeB <- rnorm(B_large)

            # Apply algorithms

            results_bc <- sequential_BH(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, peeking_times_AMT, params_SeqMC, "bc", adaptive_method, adaptive_method_hyperparameter, stopping_criterion)
            results_bm <- sequential_BH(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, peeking_times_AMT, params_SeqMC, "bm", adaptive_method, adaptive_method_hyperparameter, stopping_criterion)
            results_agg <- sequential_BH(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, 1, param_amt, peeking_times_AMT, params_SeqMC, "bc", adaptive_method, adaptive_method_hyperparameter, stopping_criterion)
            results_amt <- sequential_BH(Z[, k], simZ_largeB, M, B_large, peeking_times, (alpha - param_amt), param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "AMT", adaptive_method, adaptive_method_hyperparameter, stopping_criterion)
            results_SeqMC <- sequential_BH(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqMC", adaptive_method, adaptive_method_hyperparameter, stopping_criterion)
            results_SeqBC <- sequential_BH(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqBC", adaptive_method, adaptive_method_hyperparameter, stopping_criterion)

            results_SeqMCsamp <- sequential_BH(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqMCsamp", adaptive_method, adaptive_method_hyperparameter, stopping_criterion, Nrep)
            results_SeqBCsamp <- sequential_BH(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqBCsamp", adaptive_method, adaptive_method_hyperparameter, stopping_criterion, Nrep)

            # Calculate results
            result_bm[[k]] <- results_bm
            nperm_bm[k, count] <- results_bm$stop
            power_bm[k, count] <- length(intersect(which(hypo[, k] == 1), results_bm$rejects)) / max(1, sum(hypo[, k]))
            FDR_bm[k, count] <- length(intersect(which(hypo[, k] == 0), results_bm$rejects)) / max(1, max(1, length(results_bm$rejects)))

            result_bc[[k]] <- results_bc
            nperm_bc[k, count] <- results_bc$stop
            power_bc[k, count] <- length(intersect(which(hypo[, k] == 1), results_bc$rejects)) / max(1, sum(hypo[, k]))
            FDR_bc[k, count] <- length(intersect(which(hypo[, k] == 0), results_bc$rejects)) / max(1, length(results_bc$rejects))

            result_agg[[k]] <- results_agg
            nperm_agg[k, count] <- results_agg$stop
            power_agg[k, count] <- length(intersect(which(hypo[, k] == 1), results_agg$rejects)) / max(1, sum(hypo[, k]))
            FDR_agg[k, count] <- length(intersect(which(hypo[, k] == 0), results_agg$rejects)) / max(1, length(results_agg$rejects))

            result_amt[[k]] <- results_amt
            nperm_amt[k, count] <- results_amt$stop
            power_amt[k, count] <- length(intersect(which(hypo[, k] == 1), results_amt$rejects)) / max(1, sum(hypo[, k]))
            FDR_amt[k, count] <- length(intersect(which(hypo[, k] == 0), results_amt$rejects)) / max(1, length(results_amt$rejects))

            result_SeqMC[[k]] <- results_SeqMC
            nperm_SeqMC[k, count] <- results_SeqMC$stop
            power_SeqMC[k, count] <- length(intersect(which(hypo[, k] == 1), results_SeqMC$rejects)) / max(1, sum(hypo[, k]))
            FDR_SeqMC[k, count] <- length(intersect(which(hypo[, k] == 0), results_SeqMC$rejects)) / max(1, length(results_SeqMC$rejects))

            result_SeqBC[[k]] <- results_SeqBC
            nperm_SeqBC[k, count] <- results_SeqBC$stop
            power_SeqBC[k, count] <- length(intersect(which(hypo[, k] == 1), results_SeqBC$rejects)) / max(1, sum(hypo[, k]))
            FDR_SeqBC[k, count] <- length(intersect(which(hypo[, k] == 0), results_SeqBC$rejects)) / max(1, length(results_SeqBC$rejects))

            result_SeqMCsamp[[k]] <- results_SeqMCsamp
            nperm_SeqMCsamp[k, count] <- results_SeqMCsamp$stop
            power_SeqMCsamp[k, count] <- length(intersect(which(hypo[, k] == 1), results_SeqMCsamp$rejects)) / max(1, sum(hypo[, k]))
            FDR_SeqMCsamp[k, count] <- length(intersect(which(hypo[, k] == 0), results_SeqMCsamp$rejects)) / max(1, length(results_SeqMCsamp$rejects))

            result_SeqBCsamp[[k]] <- results_SeqBCsamp
            nperm_SeqBCsamp[k, count] <- results_SeqBCsamp$stop
            power_SeqBCsamp[k, count] <- length(intersect(which(hypo[, k] == 1), results_SeqBCsamp$rejects)) / max(1, sum(hypo[, k]))
            FDR_SeqBCsamp[k, count] <- length(intersect(which(hypo[, k] == 0), results_SeqBCsamp$rejects)) / max(1, length(results_SeqBCsamp$rejects))

            # Calculate classical permutation p-values
            losses_largeB <- rep(0, M)
            for (j in 1:M) {
              losses_largeB[j] <- sum(simZ_largeB >= Z[j, k])
            }
            ps_perm <- (losses_largeB + 1) / (B_large + 1)

            if (adaptive_method == "Storey") {
              m0_hat_largeB <- (1 + sum((1+losses_largeB)/(B_large+1) > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
            } else if (adaptive_method == "Quantile") {
              m0_hat_largeB <- (M - adaptive_method_hyperparameter + 1)/(1 - sort(1+losses_largeB)[adaptive_method_hyperparameter]/(B_large+1))
            } else {
              m0_hat_largeB <- M
            }
            alpha_prime_largeB = alpha*M/m0_hat_largeB

            # Apply BH to classical permutation p-values
            ps_perm_BH <- p.adjust(ps_perm, "fdr")
            power_BH[k, count] <- sum(hypo[, k] == 1 & ps_perm_BH <= alpha_prime_largeB) / max(1, sum(hypo[, k]))
            FDR_BH[k, count] <- sum(hypo[, k] == 0 & ps_perm_BH <= alpha_prime_largeB) / max(1, sum(ps_perm_BH <= alpha_prime_largeB))

            # Calculate classical permutation p-values with small B
            losses_smallB <- rep(0, M)
            for (j in 1:M) {
              losses_smallB[j] <- sum(simZ >= Z[j, k])
            }
            ps_perm_smallB <- (losses_smallB+1) / (B_small + 1)

            if (adaptive_method == "Storey") {
              m0_hat_smallB <- (1 + sum((1+losses_smallB)/(B_small+1) > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
            } else if (adaptive_method == "Quantile") {
              m0_hat_smallB <- (M - adaptive_method_hyperparameter + 1)/(1 - sort(1+losses_smallB)[adaptive_method_hyperparameter]/(B_small+1))
            } else {
              m0_hat_smallB <- M
            }
            alpha_prime_smallB = alpha*M/m0_hat_smallB

            # Apply BH to classical permutation p-values with small B
            ps_perm_BH_smallB <- p.adjust(ps_perm_smallB, "fdr")
            power_BH_smallB[k, count] <- sum(hypo[, k] == 1 & ps_perm_BH_smallB <= alpha_prime_smallB) / max(1, sum(hypo[, k]))
            FDR_BH_smallB[k, count] <- sum(hypo[, k] == 0 & ps_perm_BH_smallB <= alpha_prime_smallB) / max(1, sum(ps_perm_BH_smallB <= alpha_prime_smallB))

            # Calculate classical Besag-Clifford p-value
            time_fut <- rep(0, M)
            for (j in 1:M) {
              csum <- cumsum(simZ_largeB >= Z[j, k])
              idx <- which(csum >= param_bc)
              if (length(idx) == 0) {
                time_fut[j] <- (B_large + 1)
              } else {
                time_fut[j] <- idx[1]
              }
            }
            
            ps_bc_old <- (time_fut <= B_large) * param_bc / time_fut + (time_fut > B_large) * ps_perm
            time_fut <- pmin(time_fut, B_large)

            if (adaptive_method == "Storey") {
              m0_hat_bc_old <- (1 + sum(ps_bc_old > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
            } else if (adaptive_method == "Quantile") {
              m0_hat_bc_old <- (M - adaptive_method_hyperparameter + 1)/(1 - sort(ps_bc_old)[adaptive_method_hyperparameter])
            } else {
              m0_hat_bc_old <- M
            }
            alpha_prime_bc_old = alpha*M/m0_hat_bc_old

            # Apply BH to classical Besag-Clifford p-values
            ps_bc_old_BH <- p.adjust(ps_bc_old, "fdr")
            power_bc_old[k, count] <- sum(hypo[, k] == 1 & ps_bc_old_BH <= alpha_prime_bc_old) / max(1, sum(hypo[, k]))
            FDR_bc_old[k, count] <- sum(hypo[, k] == 0 & ps_bc_old_BH <= alpha_prime_bc_old) / max(1, sum(ps_bc_old_BH <= alpha_prime_bc_old))
            nperm_bc_old[k, count] <- mean(time_fut)
          }
          count <- count + 1
        }
      }
    }
  }

  # Average over different simulations runs
  power_BH <- colMeans(power_BH)
  FDR_BH <- colMeans(FDR_BH)

  power_BH_smallB <- colMeans(power_BH_smallB)
  FDR_BH_smallB <- colMeans(FDR_BH_smallB)

  power_bc_old <- colMeans(power_bc_old)
  FDR_bc_old <- colMeans(FDR_bc_old)
  nperm_bc_old <- colMeans(nperm_bc_old)

  power_bm <- colMeans(power_bm)
  FDR_bm <- colMeans(FDR_bm)
  nperm_bm <- colMeans(nperm_bm)

  power_bc <- colMeans(power_bc)
  FDR_bc <- colMeans(FDR_bc)
  nperm_bc <- colMeans(nperm_bc)

  power_agg <- colMeans(power_agg)
  FDR_agg <- colMeans(FDR_agg)
  nperm_agg <- colMeans(nperm_agg)

  power_amt <- colMeans(power_amt)
  FDR_amt <- colMeans(FDR_amt)
  nperm_amt <- colMeans(nperm_amt)

  power_SeqMC <- colMeans(power_SeqMC)
  FDR_SeqMC <- colMeans(FDR_SeqMC)
  nperm_SeqMC <- colMeans(nperm_SeqMC)

  power_SeqBC <- colMeans(power_SeqBC)
  FDR_SeqBC <- colMeans(FDR_SeqBC)
  nperm_SeqBC <- colMeans(nperm_SeqBC)
  
  power_SeqMCsamp <- colMeans(power_SeqMCsamp)
  FDR_SeqMCsamp <- colMeans(FDR_SeqMCsamp)
  nperm_SeqMCsamp <- colMeans(nperm_SeqMCsamp)

  power_SeqBCsamp <- colMeans(power_SeqBCsamp)
  FDR_SeqBCsamp <- colMeans(FDR_SeqBCsamp)
  nperm_SeqBCsamp <- colMeans(nperm_SeqBCsamp)

  # save results

  save(power_BH, FDR_BH, power_BH_smallB, FDR_BH_smallB, power_bc_old, FDR_bc_old, nperm_bc_old,
    power_bm, FDR_bm, nperm_bm,
    power_bc, FDR_bc, nperm_bc,
    power_agg, FDR_agg, nperm_agg,
    power_amt, FDR_amt, nperm_amt,
    power_SeqMC, FDR_SeqMC, nperm_SeqMC,
    power_SeqBC, FDR_SeqBC, nperm_SeqBC,
    power_SeqMCsamp, FDR_SeqMCsamp, nperm_SeqMCsamp,
    power_SeqBCsamp, FDR_SeqBCsamp, nperm_SeqBCsamp,
    result_bm, result_bc, result_agg, result_amt,
    results_SeqMC, results_SeqBC, results_SeqMCsamp, results_SeqBCsamp,
    file = filename
  )
}

