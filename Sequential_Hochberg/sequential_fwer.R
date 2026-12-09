### Applies Hochberg procedure to sequential permutation p-values

# input

# true_stat:         M-dimensional vector of observed test statistics, where M is the number of hypotheses.
# perm_stat:         B-dimensional matrix of permuted test statistics, where B is the number of permutations.
# M:                 Number of hypotheses.
# B:                 Number of permutations.
# peeking_times:     Prespecify times at which it is peaked at the data to reduce run time (optional).
# alpha:             Overall significance level.
# param_bm:          Parameter 0<b<1 for the binomial mixture strategy.
# param_bc:          Parameter h>=1 (integer) for the anytime-valid BC method.
# param_amt:         Parameter 0<delta<alpha for the AMT algorithm by Zhang et al. (2019).
# param_SeqMC:       Parameters (lth, uth) 0<=lth<uth<=1 for the sequentialized Monte Carlo algorithm with early stopping (proposed).
# peeking_times_AMT: Times at which it is peaked at the data with AMT algorithm. Number of peeking times
#                    should be of the order log(B)
# method:            "bm" for binomial mixture, "bc" for anytime-valid Besag-Clifford, "amt" for AMT algorithm
#                    by Zhang et al. (2019).
# correction:        Options: "hochberg".

# output

# list of rejects and stop

# stop:              Stopping times of the hypotheses
# rejects:           Index set of the rejected hypotheses

sequential_Hochberg <- function(true_stat, perm_stat, M, B, peeking_times = (1:B), alpha = 0.05, param_bm = 0.9, param_bc = 10,
                                param_amt = 0.01, params_SeqMC = c(0.01, 0.99), peeking_times_AMT = floor(c(cumsum(c(B / 100, B / 100 * cumprod(rep(1.1, 24)))), B)),
                                method = "SeqMC", correction = "hochberg") {
  if (method == "SeqMC") {
    rejects <- rep(1, M)
    consider <- (1:M)
    losses <- rep(0, M)
    rejectprob <- rep(-1, M)
    previ <- 0
    prevRi <- 1
    if (correction == "hochberg") {
      thresholds <- alpha / (M-(1:M)+1)
    }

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
      for (u in consider) {
        if ((rejectprob[u] != 1) && (rejectprob[u] != 0)) {
          rejectprob[u] <- 0
          Ri <- losses[stat_order[u]] + 1
          kmax <- floor(thresholds[u]*(B+1)) - Ri
          if (kmax > 0) {
            kmaxarr <- (1:kmax)
            arr <- c(prod((i+1+(1:(B-i))-Ri)/(i+1+(1:(B-i)))),
                     (Ri+kmaxarr-1)*(B+1-i-kmaxarr)/kmaxarr/(B+2-Ri-kmaxarr))
            rejectprob[u] <- sum(cumprod(arr))
          } else if (kmax == 0) {
            rejectprob[u] <- prod((i+1+(1:(B-i))-Ri)/(i+1+(1:(B-i))))
          }
        }
      }

      # Stop if (i == B) OR
      # OR (all rejection probabilities are below or above the thresholds)
      # OR (all rejection probabilities with index above the max index with rejection probability above the upper threshold is below the lower threshold)
      max_sorted_idx_above_uth <- max(c(which(rejectprob >= params_SeqMC[2]), 0), na.rm=TRUE)
      stop_ <- ((i == B) || (all(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE)) || (all(rejectprob[(max_sorted_idx_above_uth+1):M] <= params_SeqMC[1], na.rm=TRUE) && max_sorted_idx_above_uth < M) || (max_sorted_idx_above_uth == M))
      if (stop_) {
        # At stopping time, run step-down procedure
        stop <- i
        iter_ <- M
        while (iter_ >= 1) {
          if (iter_ == M) {
            phi_prime <- rejectprob[M]
          } else {
            phi_prime <- (rejectprob[iter_] - sum(rejectprob[(iter_+1):M]))/(1 - rejectprob[iter_+1])
          }
          if ((phi_prime < 1) && (phi_prime > 0)) {
            rejects[stat_order[iter_]] <- rbinom(1, 1, phi_prime)
          } else if (phi_prime >= 1) {
            rejects[stat_order[iter_]] <- 1
          } else if (phi_prime <= 0) {
            rejects[stat_order[iter_]] <- 0
          }
          if (rejects[stat_order[iter_]] == 1) {
            break
          }
          iter_ <- iter_ - 1
        }
        break
      }
      previ <- i
      prevRi <- Ri
    }
    rejects <- which(rejects==1, arr.ind=TRUE)
    return(list(rejects = rejects, stop = stop))
  }

  if (method == "SeqBC") {
    rejects <- rep(1, M)
    consider <- (1:M)
    losses <- rep(0, M)
    rejectprob <- rep(-1, M)
    crossing <- rep(B, M)

    stat_order <- order(true_stat, decreasing=TRUE)
    previ <- 0
    prevRi <- 1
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
      
      if (correction == "hochberg") {
        thresholds <- alpha / (M-(1:M)+1)
      }

      # Compute the rejection probabilities
      for (u in consider) {
        if ((rejectprob[u] != 1) && (rejectprob[u] != 0)) {
          Ri <- losses[stat_order[u]] + 1
          if ((Ri + B - i)/(B+1) <= thresholds[u]) {
            rejectprob[u] <- 1
          } else if ((Ri < param_bc + 1) && (i < B)) {
            if (param_bc/(i+param_bc-Ri+1) <= thresholds[u]) {
              rejectprob[u] <- 1
            } else {
              rejectprob[u] <- 0
              kmax <- min(param_bc, floor(thresholds[u]*(B+1))) - Ri
              if ((kmax > 0) && (kmax < B-i)) {
                kmaxarr <- (1:kmax)
                arr <- c(prod((i+1+(1:(B-i))-Ri)/(i+1+(1:(B-i)))),
                         (Ri+kmaxarr-1)*(B+1-i-kmaxarr)/kmaxarr/(B+2-Ri-kmaxarr))
                rejectprob[u] <- rejectprob[u] + sum(cumprod(arr))
              } else if (kmax == 0) {
                rejectprob[u] <- rejectprob[u] + prod((i+1+(1:(B-i))-Ri)/(i+1+(1:(B-i))))
              } else if (kmax >= B-i) {
                rejectprob[u] <- 1
              }
              cei <- ceiling(param_bc/thresholds[u])
              if ((cei <= B) && (cei > i-1+Ri+param_bc)) {
                term1 <- choose(param_bc-1, param_bc-Ri)
                term2 <- prod((cei-param_bc-(0:(i+1-Ri)))/(cei-(0:(i+1-Ri))))/prod(cei-((i+2-Ri):(i+1)))
                for (j in ((cei+1):B)) {
                  term2 <- term2 * (j-param_bc)/(j-param_bc+Ri-i-1)*(j-2-i)/j
                  rejectprob[u] <- rejectprob[u] + param_bc/j * term1*term2
                }
              }
            }
          } else if ((Ri < param_bc + 1) && (i == B)) {
            if (Ri / (B+1) <= thresholds[u]) {
              rejectprob[u] <- 1
            } else {
              rejectprob[u] <- 0
            }
          }
          else if (Ri >= param_bc + 1) {
            for (i_ in ((previ+1):i)) {
              ltemp <- sum(perm_stat[(1:i_)] >= true_stat[stat_order[u]])
              if (ltemp == param_bc) {
                crossing[u] <- i_
                break
              }
            }
            if (crossing[u] >= param_bc/thresholds[u]) {
              rejectprob[u] <- 1
            } else
              rejectprob[u] <- 0
          }
          # print(c(rejectprob[u], Ri, param_bc, i, B))
          if (rejectprob[u] >= 1) {
            rejectprob[u] <- 1
          } else if (rejectprob[u] <= 0) {
            rejectprob[u] <- 0
          }
        }
      }
      
      # Stop if (i == B) OR
      # OR (all rejection probabilities are below or above the thresholds)
      # OR (all rejection probabilities with index above the max index with rejection probability above the upper threshold is below the lower threshold)
      max_sorted_idx_above_uth <- max(c(which(rejectprob >= params_SeqMC[2]), 0), na.rm=TRUE)
      stop_ <- ((i == B) || (all(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE)) || (all(rejectprob[(max_sorted_idx_above_uth+1):M] <= params_SeqMC[1], na.rm=TRUE) && max_sorted_idx_above_uth < M) || (max_sorted_idx_above_uth == M))
      if (stop_) {
        # At stopping time, run step-down procedure
        stop <- i
        iter_ <- M
        while (iter_ >= 1) {
          if (iter_ == M) {
            phi_prime <- rejectprob[M]
          } else {
            phi_prime <- (rejectprob[iter_] - sum(rejectprob[(iter_+1):M]))/(1 - rejectprob[iter_+1])
          }
          if ((phi_prime < 1) && (phi_prime > 0)) {
            rejects[stat_order[iter_]] <- rbinom(1, 1, phi_prime)
          } else if (phi_prime >= 1) {
            rejects[stat_order[iter_]] <- 1
          } else if (phi_prime <= 0) {
            rejects[stat_order[iter_]] <- 0
          }
          if (rejects[stat_order[iter_]] == 1) {
            break
          }
          iter_ <- iter_ - 1
        }
        break
      }
      previ <- i
      prevRi <- Ri
    }
    rejects <- which(rejects==1, arr.ind=TRUE)
    return(list(rejects = rejects, stop = stop))
  }
  
  if (method == "bm") {
    c <- param_bm * alpha
    rejects <- c()
    consider <- (1:M)
    losses <- rep(0, M)
    lowest_rej <- rep(M + 1, M)
    m_star <- 1
    
    stop <- rep(B, M)

    if (correction == "hochberg") {
      thresholds <- alpha / (M-(1:M)+1)
    }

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
      
      # Calculate critical vector for number of losses
      critical <- qbinom(1 - param_bm, i + 1, param_bm * thresholds) - 1
      max_crit <- max(critical)
      
      if (max_crit >= 0) {
        idx_critical <- match((0:max_crit), critical)
        idx_critical <- idx_critical[!is.na(idx_critical)]
        critical <- critical[idx_critical]
        idx_critical <- c(idx_critical, M + 1)
        
        
        # Calculate lowest level a p-value could reject at
        if (length(consider) > 1) {
          lowest_rej[consider] <- pmin(lowest_rej[consider], idx_critical[length(idx_critical) - rowSums(outer((losses[consider]), critical, "<="))])
        } else {
          lowest_rej[consider] <- pmin(lowest_rej[consider], idx_critical[length(idx_critical) - sum((losses[consider]) <= critical)])
        }
        
        # Calculate m_star of the BH procedure
        sort_lowest_rej <- sort(lowest_rej)
        m_star <- max(c(which(sort_lowest_rej <= (1:M)), 1), na.rm = TRUE)
        # Set rejections and stops
        rejects <- which(lowest_rej <= m_star)
        consider <- setdiff(consider, rejects)
      }
      # Stop for futility
      consider <- setdiff(consider, which(ifelse((1 - pbinom(losses, i + 1,
        param_bm * thresholds[length(consider) + m_star]))
        / (param_bm * thresholds[length(consider) + m_star])
          < thresholds[length(consider) + m_star],
      TRUE, FALSE)))
      
      stop[setdiff(1:M, consider)] <- pmin(i, stop[setdiff(1:M, consider)])
      
      if (length(consider) == 0) {
        break
      }
    }
    return(list(rejects = rejects, stop = max(stop)))
  }
  
  if (method == "bc") {
    h <- param_bc
    rejects <- c()
    consider <- (1:M)
    losses <- rep(0, M)
    lowest_rej <- rep(M + 1, M)
    
    stop <- rep(B, M)
    if (correction == "hochberg") {
      thresholds <- alpha / (M-(1:M)+1)
    }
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
      
      # Calculate critical vector for number of losses
      critical <- pmin(floor((i + h - h / thresholds)), h - 1)
      max_crit <- max(critical)
      
      if (max_crit >= 0) {
        idx_critical <- match((0:max_crit), critical)
        idx_critical <- idx_critical[!is.na(idx_critical)]
        critical <- critical[idx_critical]
        idx_critical <- c(idx_critical, M + 1)
        
        # Calculate lowest level a p-value could reject at
        if (length(consider) > 1) {
          lowest_rej[consider] <- pmin(lowest_rej[consider],
                                       idx_critical[length(idx_critical) - rowSums(outer((losses[consider]), critical, "<="))])
        } else {
          lowest_rej[consider] <- pmin(lowest_rej[consider],
                                       idx_critical[length(idx_critical) - sum((losses[consider]) <= critical)])
        }
        
        # Calculate m_star of the BH procedure
        sort_lowest_rej <- sort(lowest_rej)
        m_star <- max(c(which(sort_lowest_rej <= (1:M)), 1), na.rm = TRUE)
        # Set rejections and stops
        rejects <- which(lowest_rej <= m_star)
        consider <- setdiff(consider, rejects)
      }
      # Stop for futility
      consider <- setdiff(consider, which(losses >= h))
      stop[setdiff(1:M, consider)] <- pmin(i, stop[setdiff(1:M, consider)])
      
      if (length(consider) == 0) {
        break
      }
      
      if (i == max(peeking_times)){
        p_vals <- rep(1, M)
        p_vals[rejects] <- rep(0, length(rejects))
        p_vals[consider] <- (losses[consider]+1)/(i+1)
        rejects <- which(p.adjust(p_vals, correction) <= alpha)
      }
      
    }
    return(list(rejects = rejects, stop = max(stop)))
  }
  
  
  # AMT by Zhang et al. (2019)
  
  if (method == "AMT") {
    rejects <- c()
    consider <- (1:M)
    losses <- rep(0, M)
    r_hat <- alpha
    p_lower <- rep(0, M)
    p_upper <- rep(1, M)
    C_g <- c()
    time <- rep(0, M)

    if (correction == "hochberg") {
      thresholds <- alpha / (M-(1:M)+1)
    }

    repeat{
      # Count number of times it was peaked at the data for each hypothesis
      time[consider] <- time[consider] + 1
      for (u in consider) {
        # Calculate number of losses
        losses[u] <- sum(perm_stat[(1:peeking_times_AMT[time[u]])] >= true_stat[u])
        # Calculate confidence interval for permutation p-values
        if (time[u] < length(peeking_times_AMT)) {
          ac <- binom.confint(losses[u],
                              n = peeking_times_AMT[time[u]],
                              conf.level = 1 - (param_amt / (2 * M * length(peeking_times_AMT))), method = "ac"
          )
          p_lower[u] <- ac$lower
          p_upper[u] <- ac$upper
        } else {
          p_lower[u] <- (losses[u] + 1) / (B + 1)
          p_upper[u] <- (losses[u] + 1) / (B + 1)
        }
      }

      # Perform AMT algorithm
      for (j in (M:0)) {
        r_hat <- j
        C_g <- which(p_lower > thresholds)
        if (r_hat == M - length(C_g)) {
          break
        }
      }

      tau_hat <- thresholds[r_hat]
      consider <- which((p_lower <= tau_hat & p_upper > tau_hat))
      rejects <- which(p_upper <= tau_hat)

      if (length(consider) == 0) {
        break
      }
    }
    stop <- peeking_times_AMT[time]
    return(list(rejects = rejects, stop = max(stop)))
  }
}

# References

# Martin Zhang, James Zou, and David Tse. Adaptive Monte Carlo multiple testing via multi-armed
# bandits. In International Conference on Machine Learning, pages 7512–7522. PMLR, 2019
