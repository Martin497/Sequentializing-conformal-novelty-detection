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

data_generator_fwer <- function(nsim, nhyp, mu_As, mu_N, pis, alphas, param_bm, param_bc, param_amt, params_SeqMC,
                                peeking_times, peeking_times_AMT, B_large, B_small, filename) {
  ### Predefine vectors for power, FWER and mean number of permutations for different procedures
  
  # Binomial mixture strategy
  power_bm <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_bm <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_bm <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_bm <- list()
  
  # Anytime-valid Besag-Clifford method
  power_bc <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_bc <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_bc <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_bc <- list()
  
  # Aggressive strategy
  power_agg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_agg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_agg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_agg <- list()
  
  # AMT algorithm
  power_amt <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_amt <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_amt <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_amt <- list()
  
  # Sequentialized Monte Carlo algorithm
  power_SeqMC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_SeqMC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqMC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqMC <- list()
  
  # Conservative sequentialized Monte Carlo algorithm
  power_SeqMCconservative <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_SeqMCconservative <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqMCconservative <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqMCconservative <- list()

  # Sequentialized Besag-Clifford algorithm
  power_SeqBC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_SeqBC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqBC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqBC <- list()

  # Classical permutation p-value
  power_Hochberg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_Hochberg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  
  # Classical permutation p-value with small B
  power_Hochberg_smallB <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_Hochberg_smallB <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  
  # (Classical) Besag-Clifford method
  power_bc_old <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  FWER_bc_old <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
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
            results_bm <- sequential_Hochberg(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_AMT, peeking_times_AMT, params_SeqMC, "bm", "hochberg")
            results_bc <- sequential_Hochberg(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_AMT, peeking_times_AMT, params_SeqMC, "bc", "hochberg")
            results_agg <- sequential_Hochberg(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, 1, param_amt, peeking_times_AMT, params_SeqMC, "bc", "hochberg")
            results_amt <- sequential_Hochberg(Z[, k], simZ_largeB, M, B_large, peeking_times, (alpha - param_amt), param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "AMT", "hochberg")
            results_SeqMC <- sequential_Hochberg(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqMC", "hochberg")
            results_SeqMCconservative <- sequential_Hochberg(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, c(0, 1), peeking_times_AMT, "SeqMC", "hochberg")
            results_SeqBC <- sequential_Hochberg(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqBC", "hochberg")

            # Calculate results
            result_bm[[k]] <- results_bm
            nperm_bm[k, count] <- results_bm$stop
            power_bm[k, count] <- length(intersect(which(hypo[, k] == 1), results_bm$rejects)) / max(1, sum(hypo[, k]))
            FWER_bm[k, count] <- length(intersect(which(hypo[, k] == 0), results_bm$rejects)) >= 1
            
            result_bc[[k]] <- results_bc
            nperm_bc[k, count] <- results_bc$stop
            power_bc[k, count] <- length(intersect(which(hypo[, k] == 1), results_bc$rejects)) / max(1, sum(hypo[, k]))
            FWER_bc[k, count] <- length(intersect(which(hypo[, k] == 0), results_bc$rejects)) >= 1
            
            result_agg[[k]] <- results_agg
            nperm_agg[k, count] <- results_agg$stop
            power_agg[k, count] <- length(intersect(which(hypo[, k] == 1), results_agg$rejects)) / max(1, sum(hypo[, k]))
            FWER_agg[k, count] <- length(intersect(which(hypo[, k] == 0), results_agg$rejects)) >= 1
            
            result_amt[[k]] <- results_amt
            nperm_amt[k, count] <- results_amt$stop
            power_amt[k, count] <- length(intersect(which(hypo[, k] == 1), results_amt$rejects)) / max(1, sum(hypo[, k]))
            FWER_amt[k, count] <- length(intersect(which(hypo[, k] == 0), results_amt$rejects)) >= 1
            
            result_SeqMC[[k]] <- results_SeqMC
            nperm_SeqMC[k, count] <- results_SeqMC$stop
            power_SeqMC[k, count] <- length(intersect(which(hypo[, k] == 1), results_SeqMC$rejects)) / max(1, sum(hypo[, k]))
            FWER_SeqMC[k, count] <- length(intersect(which(hypo[, k] == 0), results_SeqMC$rejects)) >= 1
            
            result_SeqMCconservative[[k]] <- results_SeqMCconservative
            nperm_SeqMCconservative[k, count] <- results_SeqMCconservative$stop
            power_SeqMCconservative[k, count] <- length(intersect(which(hypo[, k] == 1), results_SeqMCconservative$rejects)) / max(1, sum(hypo[, k]))
            FWER_SeqMCconservative[k, count] <- length(intersect(which(hypo[, k] == 0), results_SeqMCconservative$rejects)) >= 1

            result_SeqBC[[k]] <- results_SeqBC
            nperm_SeqBC[k, count] <- results_SeqBC$stop
            power_SeqBC[k, count] <- length(intersect(which(hypo[, k] == 1), results_SeqBC$rejects)) / max(1, sum(hypo[, k]))
            FWER_SeqBC[k, count] <- length(intersect(which(hypo[, k] == 0), results_SeqBC$rejects)) >= 1
            
            # Calculate classical permutation p-values
            losses_largeB <- rep(0, M)
            for (j in 1:M) {
              losses_largeB[j] <- sum(simZ_largeB >= Z[j, k])
            }
            ps_perm <- (losses_largeB + 1) / (B_large + 1)

            # Apply BH to classical permutation p-values
            ps_perm_Hochberg <- p.adjust(ps_perm, method="hochberg")
            power_Hochberg[k, count] <- sum(hypo[, k] == 1 & ps_perm_Hochberg <= alpha) / max(1, sum(hypo[, k]))
            FWER_Hochberg[k, count] <- sum(hypo[, k] == 0 & ps_perm_Hochberg <= alpha) >= 1
            
            # Calculate classical permutation p-values with small B
            losses_smallB <- rep(0, M)
            for (j in 1:M) {
              losses_smallB[j] <- sum(simZ >= Z[j, k])
            }
            ps_perm_smallB <- (losses_smallB+1) / (B_small + 1)
            
            # Apply BH to classical permutation p-values with small B
            ps_perm_Hochberg_smallB <- p.adjust(ps_perm_smallB, "hochberg")
            power_Hochberg_smallB[k, count] <- sum(hypo[, k] == 1 & ps_perm_Hochberg_smallB <= alpha) / max(1, sum(hypo[, k]))
            FWER_Hochberg_smallB[k, count] <- sum(hypo[, k] == 0 & ps_perm_Hochberg_smallB <= alpha) >= 1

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

            # Apply BH to classical Besag-Clifford p-values
            ps_bc_old_Hochberg <- p.adjust(ps_bc_old, "hochberg")
            power_bc_old[k, count] <- sum(hypo[, k] == 1 & ps_bc_old_Hochberg <= alpha) / max(1, sum(hypo[, k]))
            FWER_bc_old[k, count] <- sum(hypo[, k] == 0 & ps_bc_old_Hochberg <= alpha) >= 1
            nperm_bc_old[k, count] <- mean(time_fut)
          }
          count <- count + 1
        }
      }
    }
  }
  
  # Average over different simulations runs
  power_Hochberg <- colMeans(power_Hochberg)
  FWER_Hochberg <- colMeans(FWER_Hochberg)
  
  power_Hochberg_smallB <- colMeans(power_Hochberg_smallB)
  FWER_Hochberg_smallB <- colMeans(FWER_Hochberg_smallB)
  
  power_bc_old <- colMeans(power_bc_old)
  FWER_bc_old <- colMeans(FWER_bc_old)
  nperm_bc_old <- colMeans(nperm_bc_old)
  
  power_bm <- colMeans(power_bm)
  FWER_bm <- colMeans(FWER_bm)
  nperm_bm <- colMeans(nperm_bm)
  
  power_bc <- colMeans(power_bc)
  FWER_bc <- colMeans(FWER_bc)
  nperm_bc <- colMeans(nperm_bc)
  
  power_agg <- colMeans(power_agg)
  FWER_agg <- colMeans(FWER_agg)
  nperm_agg <- colMeans(nperm_agg)
  
  power_amt <- colMeans(power_amt)
  FWER_amt <- colMeans(FWER_amt)
  nperm_amt <- colMeans(nperm_amt)
  
  power_SeqMC <- colMeans(power_SeqMC)
  FWER_SeqMC <- colMeans(FWER_SeqMC)
  nperm_SeqMC <- colMeans(nperm_SeqMC)
  
  power_SeqMCconservative <- colMeans(power_SeqMCconservative)
  FWER_SeqMCconservative <- colMeans(FWER_SeqMCconservative)
  nperm_SeqMCconservative <- colMeans(nperm_SeqMCconservative)

  power_SeqBC <- colMeans(power_SeqBC)
  FWER_SeqBC <- colMeans(FWER_SeqBC)
  nperm_SeqBC <- colMeans(nperm_SeqBC)
  
  # save results
  save(power_Hochberg, FWER_Hochberg, power_Hochberg_smallB, FWER_Hochberg_smallB, power_bc_old, FWER_bc_old, nperm_bc_old,
       power_bm, FWER_bm, nperm_bm,
       power_bc, FWER_bc, nperm_bc,
       power_agg, FWER_agg, nperm_agg,
       power_amt, FWER_amt, nperm_amt,
       power_SeqMC, FWER_SeqMC, nperm_SeqMC,
       power_SeqMCconservative, FWER_SeqMCconservative, nperm_SeqMCconservative,
       power_SeqBC, FWER_SeqBC, nperm_SeqBC,
       result_bm, result_bc, result_agg, result_amt, result_SeqMC, result_SeqMCconservative, results_SeqBC,
       file = filename
  )
}

