### Applies combination tests to sequential permutation p-values

# input

# true_stat:         M-dimensional vector of observed test statistics, where M is the number of hypotheses.
# perm_stat:         B-dimensional matrix of permuted test statistics, where B is the number of permutations.
# M:                 Number of hypotheses.
# B:                 Number of permutations.
# peeking_times:     Prespecify times at which it is peaked at the data to reduce run time (optional).
# alpha:             Overall significance level.
# param_SeqMC:       Parameters (lth, uth) 0<=lth<uth<=1 for the sequentialized Monte Carlo algorithm with early stopping (proposed).
# method:            Options: "Quantile".

# output

# list of rejects and stop

# stop:              Stopping times of the hypotheses
# rejects:           Index set of the rejected hypotheses

sequential_global <- function(true_stat, perm_stat, M, B, peeking_times = (1:B),
                              alpha = 0.05, params_SeqMC = c(0.01, 0.99), method = "Quantile", param = 2) {
  consider <- (1:M)
  losses <- rep(0, M)
  stat_order <- order(true_stat, decreasing=TRUE)
  for (i in peeking_times) {
    # Calculate number of losses
    if (i > 1) {
      for (u in consider) {
        losses[u] <- sum(perm_stat[(1:i)] >= true_stat[u])
      }
    } else {
      for (u in consider) {
        losses[u] <- (perm_stat[1] >= true_stat[u])
      }
    }
    # Compute the rejection probabilities
    if (method == "Quantile") {
      Ri <- losses[stat_order[M-param]] + 1
      karr <- (1:(B-i))
      pval <- pbetabinom(Ri-1, B, (M-param)/(M+1), 1/(M+2))
      if (pval > alpha) {
        kmax <- -1
      } else {
        for (k in karr) {
          pval <- pval + dbetabinom(Ri-1+k, B, (M-param)/(M+1), 1/(M+2))
          if (pval > alpha) {
            kmax <- k-1
            break
          }
        }
      }
      if (kmax < 0) {
        rejectprob <- 0
      } else {
        rejectprob <- pbetabinom(kmax, B-i, (M-param-1+Ri)/(M+i+1), 1/(M+i+2))
        if (!is.finite(rejectprob)) {
          rejectprob <- 0
        }
      }
    }
    # print(rejectprob)
    if ((i == B) || (rejectprob <= params_SeqMC[1]) || (rejectprob >= params_SeqMC[2])) {
      #print(i)
      stop <- i
      if (rejectprob > 1) {
        rejectprob <- 1
      } else if (rejectprob < 0) {
        rejectprob <- 0
      }
      reject <- rbinom(1, 1, rejectprob)
      break
    }
  }
  # print(reject)
  # print(stop)
  return(list(reject = reject, stop = stop))
}
