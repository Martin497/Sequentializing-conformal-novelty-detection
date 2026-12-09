### Applies Benjamini Hochberg procedure to sequential permutation p-values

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
#                    by Zhang et al. (2019), "SeqMC" for the proposed method.
# adaptive_method:   Options: "Storey", "Quantile", "none".
# adaptive_method_hyperparameter: If adaptive_method = "Storey this is float (0,1), if adaptive_method = "Quantile" this is int (1, M-1)

# output

# list of rejects and stop

# stop:              Stopping times of the hypotheses
# rejects:           Index set of the rejected hypotheses

sequential_BH <- function(true_stat, perm_stat, M, B, peeking_times = (1:B), alpha = 0.05, param_bm = 0.9, param_bc = 10,
                          param_amt = 0.01, params_SeqMC = c(0.01, 0.99), peeking_times_AMT = floor(c(cumsum(c(B / 100, B / 100 * cumprod(rep(1.1, 24)))), B)),
                          method = "SeqMC", adaptive_method = "none", adaptive_method_hyperparameter = 0.5, stopping_criterion = "conservative",
                          Nrep = NULL) {
  if (method == "SeqMC") {
    rejects <- rep(1, M)
    consider <- (1:M)
    losses <- rep(0, M)
    rejectprob <- rep(-1, M)
    m0_hat <- M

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
      if (adaptive_method == "Storey") {
        m0_hat <- (1 + sum((1+losses)/(i+1) > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
      } else if (adaptive_method == "Quantile") {
        m0_hat <- (M - adaptive_method_hyperparameter + 1)/(1 - sort(1+losses)[adaptive_method_hyperparameter]/(i+1))
      } else {
        m0_hat <- M
      }
      alpha_prime = alpha*M/m0_hat
      thresholds <- (1:M)/M * alpha_prime

      # Compute the rejection probabilities
      for (u in consider) {
        if ((rejectprob[u] != 1) && (rejectprob[u] != 0)) {
          rejectprob[u] <- 0
          Ri <- losses[stat_order[u]] + 1
          kmax <- floor(thresholds[u]*(B+1)) - Ri
          if ((kmax > 0) && (kmax < B-i)) {
            kmaxarr <- (1:kmax)
            arr <- c(prod((i+1+(1:(B-i))-Ri)/(i+1+(1:(B-i)))),
                    (Ri+kmaxarr-1)*(B+1-i-kmaxarr)/kmaxarr/(B+2-Ri-kmaxarr))
            rejectprob[u] <- sum(cumprod(arr))
          } else if (kmax == 0) {
            rejectprob[u] <- prod((i+1+(1:(B-i))-Ri)/(i+1+(1:(B-i))))
          } else if (kmax >= B-i) {
            rejectprob[u] <- 1
          } else if (kmax < 0) {
            rejectprob[u] <- 0
          }
        }
      }

      if (stopping_criterion == "conservative") {
        # Stop if (i == B) OR
        # OR (all rejection probabilities are below or above the thresholds)
        # OR (all rejection probabilities with index above the max index with rejection probability above the upper threshold is below the lower threshold)
        max_sorted_idx_above_uth <- max(c(which(rejectprob >= params_SeqMC[2]), 0), na.rm=TRUE)
        stop_ <- ((i == B) || (all(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE)) || (all(rejectprob[(max_sorted_idx_above_uth+1):M] <= params_SeqMC[1], na.rm=TRUE) && max_sorted_idx_above_uth < M) || (max_sorted_idx_above_uth == M))
      } else if (stopping_criterion == "proportion") {
        # Stop if (i == B) OR
        # OR (at least 90 % rejection probabilities are below or above the thresholds)
        stop_ <- ((i == B) || (sum(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE) >= params_SeqMC[3]*M))
      }
      if (stop_) {
        # At stopping time, run Benjamini-Hochberg procedure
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
    }
    rejects <- which(rejects==1, arr.ind=TRUE)
    return(list(rejects = rejects, stop = stop))
  }

  if (method == "SeqMCsamp") {
    rejects <- rep(0, M)
    consider <- (1:M)
    losses <- rep(0, M)
    rejectprob <- rep(0, M)
    joint_rejectprob <- rep(0, M+1)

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

      # Run Monte Carlo realization of unobserved calibration data
      for (rep in (1:Nrep)) {
        gen_pvals <- rep(0, M)
        # Conservative simulation of unobserved calibration data
        mass_vec <- rdirmn(1, B-i, rep(1, i+1))
        # Make rejection decisions with simulated mass vector
        for (u in consider) {
          gen_pvals[u] <- (1 + losses[stat_order[u]] + sum(mass_vec[1:(losses[stat_order[u]]+1)]))/(B+1)
        }

        # Define thresholds sequence
        if (adaptive_method == "Storey") {
          m0_hat <- (1 + sum(gen_pvals > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
        } else if (adaptive_method == "Quantile") {
          m0_hat <- (M - adaptive_method_hyperparameter + 1)/(1 - gen_pvals[adaptive_method_hyperparameter])
        } else {
          m0_hat <- M
        }
        alpha_prime = alpha*M/m0_hat
        if (adaptive_method == "Storey") {
          thresholds <- pmin((1:M)/M * alpha_prime, adaptive_method_hyperparameter)
        } else {
          thresholds <- (1:M)/M * alpha_prime
        }

        # Run BH procedure
        iter_ <- M
        while (iter_ >= 1) {
          if (gen_pvals[iter_] <= thresholds[iter_]) {
            break
          } else {
            iter_ <- iter_ - 1
          }
        }
        if (iter_ > 0) {
          rejectprob[1:iter_] <- rejectprob[1:iter_] + 1
        }
        joint_rejectprob[iter_+1] <- joint_rejectprob[iter_+1] + 1
      }
      rejectprob <- rejectprob/Nrep
      joint_rejectprob <- joint_rejectprob/Nrep

      if (stopping_criterion == "conservative") {
        # Stop if (i == B) OR
        # OR (all rejection probabilities are below or above the thresholds)
        # OR (all rejection probabilities with index above the max index with rejection probability above the upper threshold is below the lower threshold)
        max_sorted_idx_above_uth <- max(c(which(rejectprob >= params_SeqMC[2]), 0), na.rm=TRUE)
        stop_ <- ((i == B) || (all(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE)) || (all(rejectprob[(max_sorted_idx_above_uth+1):M] <= params_SeqMC[1], na.rm=TRUE) && max_sorted_idx_above_uth < M) || (max_sorted_idx_above_uth == M))
      } else if (stopping_criterion == "proportion") {
        # Stop if (i == B) OR
        # OR (at least 90 % rejection probabilities are below or above the thresholds)
        stop_ <- ((i == B) || (sum(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE) >= params_SeqMC[3]*M))
      }
      if (stop_) {
        # At stopping time, run Benjamini-Hochberg procedure
        stop <- i
        reject_index <- sample((0:M), 1, replace = FALSE, prob = joint_rejectprob/sum(joint_rejectprob))
        if (reject_index > 0) {
          rejects[stat_order[1:reject_index]] <- 1
        }
        break
      }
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
    m0_hat <- M
    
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
      if (adaptive_method == "Storey") {
        m0_hat <- (1 + sum((1+losses)/(i+1) > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
      } else if (adaptive_method == "Quantile") {
        m0_hat <- (M - adaptive_method_hyperparameter + 1)/(1 - sort(1+losses)[adaptive_method_hyperparameter]/(i+1))
      } else {
        m0_hat <- M
      }
      alpha_prime = alpha*M/m0_hat
      thresholds <- (1:M)/M * alpha_prime
      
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
          if (rejectprob[u] >= 1) {
            rejectprob[u] <- 1
          } else if (rejectprob[u] <= 0) {
            rejectprob[u] <- 0
          }
        }
      }

      if (stopping_criterion == "conservative") {
        # Stop if (i == B) OR
        # OR (all rejection probabilities are below or above the thresholds)
        # OR (all rejection probabilities with index above the max index with rejection probability above the upper threshold is below the lower threshold)
        max_sorted_idx_above_uth <- max(c(which(rejectprob >= params_SeqMC[2]), 0), na.rm=TRUE)
        stop_ <- ((i == B) || (all(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE)) || (all(rejectprob[(max_sorted_idx_above_uth+1):M] <= params_SeqMC[1], na.rm=TRUE) && max_sorted_idx_above_uth < M) || (max_sorted_idx_above_uth == M))
      } else if (stopping_criterion == "proportion") {
        # Stop if (i == B) OR
        # OR (at least 90 % rejection probabilities are below or above the thresholds)
        stop_ <- ((i == B) || (sum(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE) >= params_SeqMC[3]*M))
      }
      if (stop_) {
        # At stopping time, run Benjamini-Hochberg procedure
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

  if (method == "SeqBCsamp") {
    rejects <- rep(0, M)
    consider <- (1:M)
    losses <- rep(0, M)
    rejectprob <- rep(0, M)
    joint_rejectprob <- rep(0, M+1)
    pvals <- rep(-1, M)
    done <- rep(0, M)
    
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

      for (u in consider) {
        if (losses[stat_order[u]] == param_bc) {
          done[u] <- 1
          pvals[u] <- param_bc/i
        }
      }

      # Run Monte Carlo realization of unobserved calibration data
      for (rep in (1:Nrep)) {
        gen_done <- done
        gen_ranks <- rep(0, M)
        gen_pvals <- pvals

        # Conservative simulation of unobserved calibration data
        mass_vec <- rep(1, i+1)
        for (iprime in ((i+1):B)) {
          mass_vec <- mass_vec + rdirmn(1, 1, mass_vec)
          # Find Besag-Clifford p-values
          for (u in consider) {
            if (gen_done[u] == 0) {
              gen_ranks[u] <- sum(mass_vec[1:(losses[stat_order[u]]+1)])
              if (gen_ranks[u] == param_bc + 1) {
                gen_done[u] <- 1
                gen_pvals[u] <- param_bc/iprime
              }
              if (iprime == B && gen_ranks[u] <= param_bc) {
                gen_done[u] <- 1
                gen_pvals[u] <- gen_ranks[u]/(B+1)
              }
            }
          }
        }

        # Define thresholds sequence
        if (adaptive_method == "Storey") {
          m0_hat <- (1 + sum(gen_pvals > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
        } else if (adaptive_method == "Quantile") {
          m0_hat <- (M - adaptive_method_hyperparameter + 1)/(1 - gen_pvals[adaptive_method_hyperparameter])
        } else {
          m0_hat <- M
        }
        # print(m0_hat)
        alpha_prime = alpha*M/m0_hat
        if (adaptive_method == "Storey") {
          thresholds <- pmin((1:M)/M * alpha_prime, adaptive_method_hyperparameter)
        } else {
          thresholds <- (1:M)/M * alpha_prime
        }

        # Run BH procedure
        iter_ <- M
        while (iter_ >= 1) {
          if (gen_pvals[iter_] <= thresholds[iter_]) {
            break
          } else {
            iter_ <- iter_ - 1
          }
        }
        if (iter_ > 0) {
          rejectprob[1:iter_] <- rejectprob[1:iter_] + 1
        }
        joint_rejectprob[iter_+1] <- joint_rejectprob[iter_+1] + 1
      }
      rejectprob <- rejectprob/Nrep
      joint_rejectprob <- joint_rejectprob/Nrep
      
      if (stopping_criterion == "conservative") {
        # Stop if (i == B) OR
        # OR (all rejection probabilities are below or above the thresholds)
        # OR (all rejection probabilities with index above the max index with rejection probability above the upper threshold is below the lower threshold)
        max_sorted_idx_above_uth <- max(c(which(rejectprob >= params_SeqMC[2]), 0), na.rm=TRUE)
        stop_ <- ((i == B) || (all(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE)) || (all(rejectprob[(max_sorted_idx_above_uth+1):M] <= params_SeqMC[1], na.rm=TRUE) && max_sorted_idx_above_uth < M) || (max_sorted_idx_above_uth == M))
      } else if (stopping_criterion == "proportion") {
        # Stop if (i == B) OR
        # OR (at least 90 % rejection probabilities are below or above the thresholds)
        stop_ <- ((i == B) || (sum(rejectprob <= params_SeqMC[1] | rejectprob >= params_SeqMC[2], na.rm=TRUE) >= params_SeqMC[3]*M))
      }
      if (stop_) {
        # At stopping time, run Benjamini-Hochberg procedure
        stop <- i
        reject_index <- sample((0:M), 1, replace = FALSE, prob = joint_rejectprob/sum(joint_rejectprob))
        if (reject_index > 0) {
          rejects[stat_order[1:reject_index]] <- 1
        }
        break
      }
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

    for (i in (1:B)) {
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
      if (adaptive_method == "Storey") {
        m0_hat <- (1 + sum((1+losses)/(i+1) > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
      } else if (adaptive_method == "Quantile") {
        m0_hat <- (M - adaptive_method_hyperparameter + 1)/(1 - sort(1+losses)[adaptive_method_hyperparameter]/(i+1))
      } else {
        m0_hat <- M
      }
      alpha_prime = alpha*M/m0_hat

      # Calculate critical vector for number of losses
      critical <- qbinom(1 - param_bm, i + 1, pmax(pmin(param_bm * alpha_prime * (1:M) / M, 1), 0)) - 1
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
      consider <- setdiff(consider, which(ifelse((1 - pbinom(
        losses, i + 1,
        param_bm * alpha_prime * (length(consider) + m_star) / M
      )) / (param_bm * alpha_prime *
        (length(consider) + m_star) / M) < alpha_prime * (length(consider) + m_star) / M,
      TRUE, FALSE
      )))
      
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

    for (i in (1:B)) {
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
      if (adaptive_method == "Storey") {
        m0_hat <- (1 + sum((1+losses)/(i+1) > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
      } else if (adaptive_method == "Quantile") {
        m0_hat <- (M - adaptive_method_hyperparameter + 1)/(1 - sort(1+losses)[adaptive_method_hyperparameter]/(i+1))
      } else {
        m0_hat <- M
      }
      alpha_prime = alpha*M/m0_hat

      # Calculate critical vector for number of losses
      critical <- pmin(floor((i + h - h / (alpha_prime * (1:M) / M))), h - 1)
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
        rejects <- which(p.adjust(p_vals, "fdr") <= alpha_prime)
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

    repeat{
      # Count number of times it was peaked at the data for each hypothesis
      time[consider] <- time[consider] + 1
      i <- peeking_times_AMT[time[1]]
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
      if (adaptive_method == "Storey") {
        m0_hat <- (1 + sum((1+losses)/(i+1) > adaptive_method_hyperparameter)) / (1-adaptive_method_hyperparameter)
      } else if (adaptive_method == "Quantile") {
        m0_hat <- (M - adaptive_method_hyperparameter + 1)/(1 - sort(1+losses)[adaptive_method_hyperparameter]/(i+1))
      } else {
        m0_hat <- M
      }
      alpha_prime = alpha*M/m0_hat

      # Perform AMT algorithm
      for (j in (M:0)) {
        r_hat <- j
        C_g <- which(p_lower > j / M * alpha_prime)
        if (r_hat == M - length(C_g)) {
          break
        }
      }

      tau_hat <- r_hat * alpha_prime / M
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
