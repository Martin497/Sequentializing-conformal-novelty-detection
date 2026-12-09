### Simulates data and applies different procedures to it

# input

# nsim:                Number of simulation runs per parameter combination
# nhyp:                Number of hypotheses per trial
# mu_As:               Strength of the alternative (vector of different values)
# mu_N:                Conservativeness of null p-values
# pis:                 Proportion of false hypotheses (vector of different values)
# alphas:              Individual significance levels (vector of different values)
# param_SeqMC:         Parameters (lth, uth) 0<=lth<uth<=1 for the sequentialized Monte Carlo algorithm with early stopping (proposed).
# quantile_param:      Parameter for the quantile combination test
# peeking_times:       Times at which it is peaked at the data
# B_large:             Number of maximum permutations for all algorithms
# B_small:             Number of permutations smaller than B_large used for the permutation p-value as reference
# filename:            Filename for the results

data_generator_global <- function(nsim, nhyp, mu_As, mu_N, pis, alphas, param_bm, param_bc, param_amt, params_SeqMC, quantile_param,
                                  peeking_times, peeking_times_AMT, B_large, B_small, filename) {
  ### Predefine vectors

  
  # Binomial mixture strategy
  reject_bm <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_bm <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_bm <- list()
  
  # Anytime-valid Besag-Clifford method
  reject_bc <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_bc <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_bc <- list()
  
  # Aggressive strategy
  reject_agg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_agg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_agg <- list()
  
  # AMT algorithm
  reject_amt <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_amt <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_amt <- list()
  
  # Sequentialized Monte Carlo algorithm
  reject_SeqMC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqMC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqMC <- list()

  # Sequentialized Besag-Clifford algorithm
  reject_SeqBC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqBC <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqBC <- list()
  
  # Classical permutation p-value
  reject_Hochberg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_Hochberg <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))

  # Classical permutation p-value with small B
  reject_Hochberg_smallB <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_Hochberg_smallB <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  
  # (Classical) Besag-Clifford method
  reject_bc_old <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_bc_old <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_bc_old <- list()

  # Sequentialized Monte Carlo algorithm
  reject_SeqMC_Uq <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_SeqMC_Uq <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  result_SeqMC_Uq <- list()

  # Classical permutation p-value
  reject_perm_Uq <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_perm_Uq <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  
  # Classical permutation p-value with small B
  reject_perm_smallB_Uq <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))
  nperm_perm_smallB_Uq <- matrix(0, nsim, length(pis) * length(alphas) * length(mu_As) * length(nhyp))

  count <- 1
  # Generate test statistics for all combinations of simulation parameters
  for (M in nhyp) {
    qpar <- round(M*quantile_param)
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
            results_SeqBC <- sequential_Hochberg(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqBC", "hochberg")
            results_SeqMC_Uq <- sequential_global(Z[, k], simZ_largeB, M, B_large, peeking_times, alpha, params_SeqMC, "Quantile", qpar)

            # Calculate results
            result_SeqMC_Uq[[k]] <- results_SeqMC_Uq
            nperm_SeqMC_Uq[k, count] <- results_SeqMC_Uq$stop
            reject_SeqMC_Uq[k, count] <- results_SeqMC_Uq$reject

            result_bm[[k]] <- results_bm
            nperm_bm[k, count] <- results_bm$stop
            reject_bm[k, count] <- sum(results_bm$rejects) > 0

            result_bc[[k]] <- results_bc
            nperm_bc[k, count] <- results_bc$stop
            reject_bc[k, count] <- sum(results_bc$rejects) > 0

            result_agg[[k]] <- results_agg
            nperm_agg[k, count] <- results_agg$stop
            reject_agg[k, count] <- sum(results_agg$rejects) > 0

            result_amt[[k]] <- results_amt
            nperm_amt[k, count] <- results_amt$stop
            reject_amt[k, count] <- sum(results_amt$rejects) > 0

            result_SeqMC[[k]] <- results_SeqMC
            nperm_SeqMC[k, count] <- results_SeqMC$stop
            reject_SeqMC[k, count] <- sum(results_SeqMC$rejects) > 0

            result_SeqBC[[k]] <- results_SeqBC
            nperm_SeqBC[k, count] <- results_SeqBC$stop
            reject_SeqBC[k, count] <- sum(results_SeqBC$rejects) > 0
            
            # Calculate classical permutation p-values
            losses_largeB <- rep(0, M)
            for (j in 1:M) {
              losses_largeB[j] <- sum(simZ_largeB >= Z[j, k])
            }

            stat_order <- order(Z[,k], decreasing=TRUE)
            Lj_largeB <- losses_largeB[stat_order[M-qpar]]
            pval_largeB <- pbetabinom(Lj_largeB, B_large, (M-qpar)/(M+1), 1/(M+2))
            if (pval_largeB <= alpha) {
              reject_perm_Uq[k, count] <- 1
            } else {
              reject_perm_Uq[k, count] <- 0
            }
            nperm_perm_Uq[k, count] <- B_large

            # Apply Hochberg to classical permutation p-values
            ps_perm <- (losses_largeB + 1) / (B_large + 1)
            ps_perm_Hochberg <- p.adjust(ps_perm, method="hochberg")
            reject_Hochberg[k, count] <- sum(ps_perm_Hochberg <= alpha) > 0
            nperm_Hochberg[k, count] <- B_large
            
            # Calculate classical permutation p-values with small B
            losses_smallB <- rep(0, M)
            for (j in 1:M) {
              losses_smallB[j] <- sum(simZ >= Z[j, k])
            }
            Lj_smallB <- losses_smallB[stat_order[M-qpar]]
            pval_smallB <- pbetabinom(Lj_smallB, B_small, (M-qpar)/(M+1), 1/(M+2))
            if (pval_smallB <= alpha) {
              reject_perm_smallB_Uq[k, count] <- 1
            } else {
              reject_perm_smallB_Uq[k, count] <- 0
            }
            nperm_perm_smallB_Uq[k, count] <- B_small

            # Apply Hochberg to classical permutation p-values with small B
            ps_perm_smallB <- (losses_smallB+1) / (B_small + 1)
            ps_perm_Hochberg_smallB <- p.adjust(ps_perm_smallB, "hochberg")
            reject_Hochberg_smallB[k, count] <- sum(ps_perm_Hochberg_smallB <= alpha) > 0
            nperm_Hochberg_smallB[k, count] <- B_small
  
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
  
            # Apply Hochberg to classical Besag-Clifford p-values
            ps_bc_old_Hochberg <- p.adjust(ps_bc_old, "hochberg")
            reject_bc_old[k, count] <- sum(ps_bc_old_Hochberg <= alpha) > 0
            nperm_bc_old[k, count] <- mean(time_fut)
          }

          count <- count + 1
          
        }
      }
    }
  }
  
  # Average over different simulations runs

  rejection_rate_bm <- colMeans(reject_bm)
  nperm_bm <- colMeans(nperm_bm)

  rejection_rate_bc <- colMeans(reject_bc)
  nperm_bc <- colMeans(nperm_bc)

  rejection_rate_agg <- colMeans(reject_agg)
  nperm_agg <- colMeans(nperm_agg)

  rejection_rate_amt <- colMeans(reject_amt)
  nperm_amt <- colMeans(nperm_amt)

  rejection_rate_bc_old <- colMeans(reject_bc_old)
  nperm_bc_old <- colMeans(nperm_bc_old)

  rejection_rate_Hochberg <- colMeans(reject_Hochberg)
  nperm_Hochberg <- colMeans(nperm_Hochberg)
  
  rejection_rate_Hochberg_smallB <- colMeans(reject_Hochberg_smallB)
  nperm_Hochberg_smallB <- colMeans(nperm_Hochberg_smallB)

  rejection_rate_SeqMC <- colMeans(reject_SeqMC)
  nperm_SeqMC <- colMeans(nperm_SeqMC)
  
  rejection_rate_SeqBC <- colMeans(reject_SeqBC)
  nperm_SeqBC <- colMeans(nperm_SeqBC)
  
  rejection_rate_SeqMC_Uq <- colMeans(reject_SeqMC_Uq)
  nperm_SeqMC_Uq <- colMeans(nperm_SeqMC_Uq)

  rejection_rate_perm_Uq <- colMeans(reject_perm_Uq)
  nperm_perm_Uq <- colMeans(nperm_perm_Uq)

  rejection_rate_perm_smallB_Uq <- colMeans(reject_perm_smallB_Uq)
  nperm_perm_smallB_Uq <- colMeans(nperm_perm_smallB_Uq)

  # save results
  save(rejection_rate_SeqMC_Uq, nperm_SeqMC_Uq,
       rejection_rate_SeqMC, nperm_SeqMC,
       rejection_rate_SeqBC, nperm_SeqBC,
       rejection_rate_perm_Uq, nperm_perm_Uq,
       rejection_rate_perm_smallB_Uq, nperm_perm_smallB_Uq,
       rejection_rate_Hochberg, nperm_Hochberg,
       rejection_rate_Hochberg_smallB, nperm_Hochberg_smallB,
       rejection_rate_bm, nperm_bm,
       rejection_rate_bc, nperm_bc,
       rejection_rate_bc_old, nperm_bc_old,
       rejection_rate_agg, nperm_agg,
       rejection_rate_amt, nperm_amt,
       result_SeqMC_Uq, result_bm, result_bc, result_agg, result_amt, result_SeqMC, result_SeqBC,
       file = filename
  )
}

