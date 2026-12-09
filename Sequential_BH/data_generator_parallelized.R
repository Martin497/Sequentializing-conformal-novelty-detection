# Worker: everything that used to be inside `for (k in 1:nsim)`.
# Defined at top level so only the needed arguments are shipped to the workers.
run_one_sim <- function(k, Z, hypo, M, alpha, B_small, B_large, peeking_times,
                        param_bm, param_bc, param_amt, params_SeqMC,
                        peeking_times_AMT) {
  print(k)
  simZ        <- rnorm(B_small)
  simZ_largeB <- rnorm(B_large)
  Zk <- Z[, k]; hk <- hypo[, k]
  
  metrics <- function(rejects) {
    c(power = length(intersect(which(hk == 1), rejects)) / max(1, sum(hk)),
      FDR   = length(intersect(which(hk == 0), rejects)) / max(1, length(rejects)))
  }
  
  # Sequential procedures (argument orders kept exactly as in your original calls)
  res <- list(
    bc    = sequential_BH(Zk, simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, peeking_times_AMT, params_SeqMC, "bc"),
    bm    = sequential_BH(Zk, simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, peeking_times_AMT, params_SeqMC, "bm"),
    agg   = sequential_BH(Zk, simZ_largeB, M, B_large, peeking_times, alpha, param_bm, 1,        param_amt, peeking_times_AMT, params_SeqMC, "bc"),
    amt   = sequential_BH(Zk, simZ_largeB, M, B_large, peeking_times, alpha - param_amt, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "AMT"),
    SeqMC = sequential_BH(Zk, simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqMC"),
    SeqBC = sequential_BH(Zk, simZ_largeB, M, B_large, peeking_times, alpha, param_bm, param_bc, param_amt, params_SeqMC, peeking_times_AMT, "SeqBC")
  )
  out <- lapply(res, function(r) c(metrics(r$rejects), nperm = r$stop))
  out$results <- res
  
  # Classical permutation p-values + BH (large B)
  ps_perm <- (sapply(Zk, function(z) sum(simZ_largeB >= z)) + 1) / (B_large + 1)
  rej <- p.adjust(ps_perm, "fdr") <= alpha
  out$BH <- c(power = sum(hk == 1 & rej) / max(1, sum(hk)),
              FDR   = sum(hk == 0 & rej) / max(1, sum(rej)))
  
  # Classical permutation p-values + BH (small B)
  ps_small <- (sapply(Zk, function(z) sum(simZ >= z)) + 1) / (B_small + 1)
  rej <- p.adjust(ps_small, "fdr") <= alpha
  out$BH_smallB <- c(power = sum(hk == 1 & rej) / max(1, sum(hk)),
                     FDR   = sum(hk == 0 & rej) / max(1, sum(rej)))
  
  # Classical Besag-Clifford + BH
  time_fut <- sapply(Zk, function(z) {
    idx <- which(cumsum(simZ_largeB >= z) >= param_bc)
    if (length(idx) == 0) B_large + 1 else idx[1]
  })
  ps_bc_old <- (time_fut <= B_large) * param_bc / time_fut + (time_fut > B_large) * ps_perm
  rej <- p.adjust(ps_bc_old, "fdr") <= alpha
  out$bc_old <- c(power = sum(hk == 1 & rej) / max(1, sum(hk)),
                  FDR   = sum(hk == 0 & rej) / max(1, sum(rej)),
                  nperm = mean(pmin(time_fut, B_large)))
  out
}

data_generator <- function(nsim, nhyp, mu_As, mu_N, pis, alphas, param_bm, param_bc,
                           param_amt, params_SeqMC, peeking_times, peeking_times_AMT,
                           B_large, B_small, filename,
                           ncores = max(1, detectCores() - 1), seed = 1) {
  
  ncomb <- length(pis) * length(alphas) * length(mu_As) * length(nhyp)
  seq_methods <- c("bm", "bc", "agg", "amt", "SeqMC", "SeqBC")
  all_methods <- c(seq_methods, "BH", "BH_smallB", "bc_old")
  
  # Storage: one nsim x ncomb matrix per method and metric
  mk <- function() matrix(0, nsim, ncomb)
  store <- lapply(all_methods, function(m) list(power = mk(), FDR = mk(), nperm = mk()))
  names(store) <- all_methods
  result_list <- setNames(replicate(length(seq_methods), vector("list", nsim), simplify = FALSE), seq_methods)
  
  # Cluster set up once, reused for all parameter combinations
  cl <- makeCluster(ncores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterSetRNGStream(cl, seed)
  clusterExport(cl, c("sequential_BH", "run_one_sim"), envir = environment())
  # If sequential_BH uses other helper functions/packages, export/load them too, e.g.
  # clusterExport(cl, c("helper1", "helper2")); clusterEvalQ(cl, library(somepkg))
  
  count <- 1
  for (M in nhyp) {
    for (alpha in alphas) {
      for (mu_A in mu_As) {
        for (pi_A in pis) {
          print(c(M, alpha, mu_A, pi_A))
          # Data generation stays serial (cheap)
          hypo <- matrix(rbinom(M * nsim, 1, pi_A), nrow = M, ncol = nsim)
          Z <- mu_N * (hypo - 1) * (-1) + mu_A * hypo + matrix(rnorm(M * nsim), M, nsim)
          
          res <- pblapply(1:nsim, run_one_sim,
                           Z = Z, hypo = hypo, M = M, alpha = alpha,
                           B_small = B_small, B_large = B_large,
                           peeking_times = peeking_times,
                           param_bm = param_bm, param_bc = param_bc,
                           param_amt = param_amt, params_SeqMC = params_SeqMC,
                           peeking_times_AMT = peeking_times_AMT, cl=ncores)
          
          for (m in all_methods) {
            store[[m]]$power[, count] <- vapply(res, function(r) r[[m]][["power"]], numeric(1))
            store[[m]]$FDR[, count]   <- vapply(res, function(r) r[[m]][["FDR"]],   numeric(1))
            if (m %in% c(seq_methods, "bc_old"))
              store[[m]]$nperm[, count] <- vapply(res, function(r) r[[m]][["nperm"]], numeric(1))
          }
          for (m in seq_methods)
            result_list[[m]] <- lapply(res, function(r) r$results[[m]])  # as in original: last combination only
          
          count <- count + 1
        }
      }
    }
  }
  
  # Average over simulation runs and save under the original variable names
  for (m in all_methods) {
    assign(paste0("power_", m), colMeans(store[[m]]$power))
    assign(paste0("FDR_",   m), colMeans(store[[m]]$FDR))
    if (m %in% c(seq_methods, "bc_old")) assign(paste0("nperm_", m), colMeans(store[[m]]$nperm))
  }
  result_bm <- result_list$bm;   result_bc <- result_list$bc;   result_agg <- result_list$agg
  result_amt <- result_list$amt; result_SeqMC <- result_list$SeqMC; result_SeqBC <- result_list$SeqBC
  
  save(power_BH, FDR_BH, power_BH_smallB, FDR_BH_smallB, power_bc_old, FDR_bc_old, nperm_bc_old,
       power_bm, FDR_bm, nperm_bm, power_bc, FDR_bc, nperm_bc,
       power_agg, FDR_agg, nperm_agg, power_amt, FDR_amt, nperm_amt,
       power_SeqMC, FDR_SeqMC, nperm_SeqMC, power_SeqBC, FDR_SeqBC, nperm_SeqBC,
       result_bm, result_bc, result_agg, result_amt, result_SeqMC, result_SeqBC,
       file = filename)
}