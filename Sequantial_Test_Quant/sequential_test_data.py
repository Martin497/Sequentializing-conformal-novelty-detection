#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Feb 25 14:25:20 2026
"""

import numpy as np
from scipy.stats import irwinhall, chi2, nhypergeom
from math import floor
import matplotlib.pyplot as plt
import numba

def dirichlet_multinomial_sample(alpha, m, reps):
    p = rng.dirichlet(alpha, size=reps)
    x = rng.multinomial(m, p, size=reps)
    return x

@numba.njit(parallel=True)
def bin_insert(conformal_pvalues_hyp, start_idx, end_idx, bin_, n, Nrep):
    term_ = (1 + bin_) / (n + 1)
    for rep in numba.prange(Nrep):
        conformal_pvalues_hyp[rep, start_idx[rep]:end_idx[rep]] = term_
    return conformal_pvalues_hyp

def sequential_test_data(calibration_data, test_data_total, significance_level=0.1, l_th=0, u_th=1,
                         method="quantile", Nrep=1000, i0=10, lambda_=0.5, alpha_spending: list=[1], type_="SeqMC"):
    if type_ == "SeqMC":
        # Nrep = int(20/significance_level**2)
        n = len(calibration_data)
        m = len(test_data_total)
        calibration_data_sorted = np.sort(calibration_data)
        for t in range(1, m-1):
            test_data = test_data_total[:t]
            conformal_pvalues_t = (1 + np.sum(test_data[:, None] <= calibration_data[None, :], axis=1))/(n+1)

            ### alpha parameter vector (bin counts)
            alpha = np.zeros(n+1, dtype=np.uint32)
            alpha[0] = 1 + np.sum(test_data <= calibration_data_sorted[0])
            alpha[-1] = 1 + np.sum(test_data > calibration_data_sorted[-1])
            for i in range(1, n):
                alpha[i] = 1 + np.sum(np.logical_and(test_data > calibration_data_sorted[i-1], test_data <= calibration_data_sorted[i]))

            ### Estimate the rejection probability
            dms = dirichlet_multinomial_sample(alpha, m-t, Nrep)
            rejects_dms = np.zeros(Nrep, dtype=bool)

            conformal_pvalues_hyp = np.zeros((Nrep, m - t), dtype=np.float32)
            counter = np.cumsum(dms, axis=1)  # Cumulative sum along bins for slicing
            for bin_ in range(n + 1):
                start_idx = counter[:, bin_ - 1] if bin_ > 0 else np.zeros(Nrep).astype(np.int32)
                end_idx = counter[:, bin_]
                conformal_pvalues_hyp = bin_insert(conformal_pvalues_hyp, start_idx, end_idx, bin_, n, Nrep)
            conformal_pvalues = np.hstack([np.tile(conformal_pvalues_t, (Nrep, 1)), conformal_pvalues_hyp])

            if method == "linear":
                test_statistic = np.sum(conformal_pvalues, axis=1)
                pval = irwinhall.cdf((test_statistic + m * (np.sqrt(1 + m / n) - 1) / 2) / np.sqrt(1 + m / n), m)
            elif method == "fisher":
                test_statistic = -2 * m * np.log(1 / (n + 1)) + 2 * np.sum(np.log(conformal_pvalues), axis=1)
                xi = np.sqrt(1 + m / n)
                test_statistic_part = -test_statistic - 2 * m * np.log(1 / (n + 1))
                pval = 1 - chi2.cdf((test_statistic_part + 2 * m * (xi - 1)) / xi, 2 * m)
            elif method == "storey":
                test_statistic = np.round(np.sum(conformal_pvalues > lambda_, axis=1))
                pval = nhypergeom.cdf(np.floor(lambda_ * (n + 1)) - 1, n + m, n, m - test_statistic)
            elif method == "quantile":
                test_statistic = np.round(np.sort(conformal_pvalues, axis=1)[:, m - i0 - 1] * (n + 1))
                pval = nhypergeom.cdf(test_statistic - 1, n + m, n, m - i0)

            rejects_dms = pval <= significance_level
            rejection_probability = np.mean(rejects_dms)

            # for rep in range(Nrep):
            #     conformal_pvalues_hyp = np.zeros(m-t, dtype=np.float32)
            #     counter = 0
            #     for bin_ in range(n+1):
            #         bin_count = dms[rep, bin_]
            #         conformal_pvalues_hyp[counter:counter+bin_count] = (1+bin_)/(n+1)
            #         counter += bin_count

            #     conformal_pvalues = np.hstack((conformal_pvalues_t, conformal_pvalues_hyp))
            #     if method == "linear":
            #         test_statistic = np.sum(conformal_pvalues)
            #         pval = irwinhall.cdf((test_statistic+m*(np.sqrt(1+m/n)-1)/2)/np.sqrt(1+m/n), m)
            #     elif method == "fisher":
            #         test_statistic = -2*m*np.log(1/(n+1)) + 2*np.sum(np.log(conformal_pvalues))
            #         xi = np.sqrt(1+m/n)
            #         test_statistic_part = -test_statistic - 2*m*np.log(1/(n+1))
            #         pval = 1 - chi2.cdf((test_statistic_part+2*m*(xi-1))/xi, 2*m)
            #     elif method == "storey":
            #         test_statistic = round(np.sum(conformal_pvalues > lambda_))
            #         pval = nhypergeom.cdf(floor(lambda_*(n+1))-1, n+m, n, m-test_statistic)
            #     elif method == "quantile":
            #         test_statistic = round(np.sort(conformal_pvalues)[m-i0-1] * (n+1))
            #         pval = nhypergeom.cdf(test_statistic-1, n+m, n, m-i0)
    
            #     if pval <= significance_level:
            #         rejects_dms[rep] = 1
            # rejection_probability = np.mean(rejects_dms)

            ### Stopping criterion
            if (rejection_probability <= l_th) or (rejection_probability >= u_th):
                tau = t+1
                if rejection_probability <= 0:
                    reject = 0
                elif rejection_probability >= 1:
                    reject = 1
                else:
                    reject = np.random.binomial(1, rejection_probability)
                break
        else:
            tau = m
            conformal_pvalues = (1 + np.sum(test_data_total[:, None] <= calibration_data[None, :], axis=1))/(n+1)
        
            if method == "linear":
                test_statistic = np.sum(conformal_pvalues)
                pval = irwinhall.cdf((test_statistic+m*(np.sqrt(1+m/n)-1)/2)/np.sqrt(1+m/n), m)
            elif method == "fisher":
                test_statistic = -2*m*np.log(1/(n+1)) + 2*np.sum(np.log(conformal_pvalues))
                xi = np.sqrt(1+m/n)
                test_statistic_part = -test_statistic - 2*m*np.log(1/(n+1))
                pval = 1 - chi2.cdf((test_statistic_part+2*m*(xi-1))/xi, 2*m)
            elif method == "storey":
                test_statistic = round(np.sum(conformal_pvalues > lambda_))
                pval = nhypergeom.cdf(floor(lambda_*(n+1))-1, n+m, n, m-test_statistic)
            elif method == "quantile":
                test_statistic = round(np.sort(conformal_pvalues)[m-i0-1] * (n+1))
                pval = nhypergeom.cdf(test_statistic-1, n+m, n, m-i0)

            if pval <= significance_level:
                reject = 1
            else:
                reject = 0
    elif type_ == "alpha_spending":
        alpha_spending = alpha_spending*significance_level
        n = len(calibration_data)
        m = len(test_data_total)
        calibration_data_sorted = np.sort(calibration_data)
        for t in range(1, m-1):
            if alpha_spending[t] > 0:
                i0 = t//2
                test_data = test_data_total[:t]
                conformal_pvalues_t = (1 + np.sum(test_data[:, None] <= calibration_data[None, :], axis=1))/(n+1)

                if method == "linear":
                    test_statistic = np.sum(conformal_pvalues_t)
                    pval = irwinhall.cdf((test_statistic+t*(np.sqrt(1+t/n)-1)/2)/np.sqrt(1+t/n), t)
                elif method == "fisher":
                    test_statistic = -2*t*np.log(1/(n+1)) + 2*np.sum(np.log(conformal_pvalues_t))
                    xi = np.sqrt(1+t/n)
                    test_statistic_part = -test_statistic - 2*t*np.log(1/(n+1))
                    pval = 1 - chi2.cdf((test_statistic_part+2*t*(xi-1))/xi, 2*t)
                elif method == "storey":
                    test_statistic = round(np.sum(conformal_pvalues_t > lambda_))
                    pval = nhypergeom.cdf(floor(lambda_*(n+1))-1, n+t, n, t-test_statistic)
                elif method == "quantile":
                    test_statistic = round(np.sort(conformal_pvalues_t)[t-i0-1] * (n+1))
                    pval = nhypergeom.cdf(test_statistic-1, n+t, n, t-i0)

                if pval <= alpha_spending[t]:
                    tau = t
                    reject = 1
                    break
                else:
                    reject = 0
        else:
            tau = m
            if alpha_spending[-1] > 0:
                i0 = m//2
                conformal_pvalues_m = (1 + np.sum(test_data_total[:, None] <= calibration_data[None, :], axis=1))/(n+1)

                if method == "linear":
                    test_statistic = np.sum(conformal_pvalues_m)
                    pval = irwinhall.cdf((test_statistic+m*(np.sqrt(1+m/n)-1)/2)/np.sqrt(1+m/n), m)
                elif method == "fisher":
                    test_statistic = -2*m*np.log(1/(n+1)) + 2*np.sum(np.log(conformal_pvalues_m))
                    xi = np.sqrt(1+m/n)
                    test_statistic_part = -test_statistic - 2*m*np.log(1/(n+1))
                    pval = 1 - chi2.cdf((test_statistic_part+2*m*(xi-1))/xi, 2*m)
                elif method == "storey":
                    test_statistic = round(np.sum(conformal_pvalues_m > lambda_))
                    pval = nhypergeom.cdf(floor(lambda_*(n+1))-1, n+m, n, m-test_statistic)
                elif method == "quantile":
                    test_statistic = round(np.sort(conformal_pvalues_m)[m-i0-1] * (n+1))
                    pval = nhypergeom.cdf(test_statistic-1, n+m, n, m-i0)
                if pval <= alpha_spending[-1]:
                    reject = 1
                else:
                    reject = 0
    return reject, tau

def endtime_test(calibration_data, test_data, significance_level=0.1, l_th=0, u_th=1, method="quantile", Nrep=1000, i0=10, lambda_=0.5):
    n = len(calibration_data)
    m = len(test_data)
    i0 = m//2
    conformal_pvalues = (1 + np.sum(test_data[:, None] <= calibration_data[None, :], axis=1))/(n+1)
    if method == "linear":
        test_statistic = np.sum(conformal_pvalues)
        pval = irwinhall.cdf((test_statistic+m*(np.sqrt(1+m/n)-1)/2)/np.sqrt(1+m/n), m)
    elif method == "fisher":
        test_statistic = -2*m*np.log(1/(n+1)) + 2*np.sum(np.log(conformal_pvalues))
        xi = np.sqrt(1+m/n)
        test_statistic_part = -test_statistic - 2*m*np.log(1/(n+1))
        pval = 1 - chi2.cdf((test_statistic_part+2*m*(xi-1))/xi, 2*m)
    elif method == "storey":
        test_statistic = round(np.sum(conformal_pvalues > lambda_))
        pval = nhypergeom.cdf(floor(lambda_*(n+1))-1, n+m, n, m-test_statistic)
    elif method == "quantile":
        test_statistic = round(np.sort(conformal_pvalues)[m-i0-1] * (n+1))
        pval = nhypergeom.cdf(test_statistic-1, n+m, n, m-i0)
    if pval <= significance_level:
        reject = 1
    else:
        reject = 0
    return reject


if __name__ == "__main__":
    Nrep = 2000 # int(20/0.1**2)
    sims = 2000
    muN = 0
    m = 50
    smallm = 10
    i0 = m//2
    lambda_ = 0.5
    l_th = 0.01
    u_th = 0.99
    alpha_spending = np.hstack((np.zeros(1), np.ones(m-1)))/(m-1)

    # # =============================================================================
    # # alphas (null)
    # # =============================================================================
    # np.random.seed(123)
    # rng = np.random.default_rng(28469824356873456)

    # n = 50
    # mu = 0
    # pi = 0
    # significance_levels = np.linspace(0.01, 0.3, 10)

    # rejection_rate_SeqMC = np.zeros(len(significance_levels), dtype=np.float32)
    # average_stopping_time_SeqMC = np.zeros(len(significance_levels), dtype=np.float32)
    # rejection_rate_largem = np.zeros(len(significance_levels), dtype=np.float32)
    # average_stopping_time_largem = np.zeros(len(significance_levels), dtype=np.float32)
    # rejection_rate_smallm = np.zeros(len(significance_levels), dtype=np.float32)
    # average_stopping_time_smallm = np.zeros(len(significance_levels), dtype=np.float32)
    # rejection_rate_alpha_spending = np.zeros(len(significance_levels), dtype=np.float32)
    # average_stopping_time_alpha_spending = np.zeros(len(significance_levels), dtype=np.float32)

    # for sl_idx, significance_level in enumerate(significance_levels):
    #     reject = np.zeros((sims, 4), dtype=bool)
    #     tau = np.zeros((sims, 2), dtype=np.uint32)
    #     for sim in range(sims):
    #         print(significance_level, sim)
    #         calibration_data = np.random.normal(muN, 1, size=n)
    #         hypo = np.random.binomial(1, pi, size=m)
    #         testX = np.random.normal(0, 1, size=m)
    #         test_data_total = muN * (hypo - 1) * (-1) + mu * hypo + testX
    #         reject[sim, 0], tau[sim, 0] = sequential_test_data(calibration_data, test_data_total, significance_level,
    #                                                       l_th, u_th, "quantile", Nrep, i0, lambda_, None, "SeqMC")
    #         reject[sim, 1] = endtime_test(calibration_data, test_data_total, significance_level,
    #                                       l_th, u_th, "quantile", Nrep, i0, lambda_)
    #         reject[sim, 2] = endtime_test(calibration_data, test_data_total[:smallm], significance_level,
    #                                       l_th, u_th, "quantile", Nrep, smallm//2, lambda_)
    #         reject[sim, 3], tau[sim, 1] = sequential_test_data(calibration_data, test_data_total, significance_level,
    #                                                       l_th, u_th, "quantile", Nrep, i0, lambda_, alpha_spending, "alpha_spending")

    #     rejection_rate_SeqMC[sl_idx] = np.mean(reject[:, 0])
    #     average_stopping_time_SeqMC[sl_idx] = np.mean(tau[:, 0])
    #     rejection_rate_largem[sl_idx] = np.mean(reject[:, 1])
    #     average_stopping_time_largem[sl_idx] = m
    #     rejection_rate_smallm[sl_idx] = np.mean(reject[:, 2])
    #     average_stopping_time_smallm[sl_idx] = smallm
    #     rejection_rate_alpha_spending[sl_idx] = np.mean(reject[:, 3])
    #     average_stopping_time_alpha_spending[sl_idx] = np.mean(tau[:, 1])

    # np.savez("test_data_results/plot_alphas_data_null.npz",
    #           rejection_rate_alphas_SeqMC=rejection_rate_SeqMC,
    #           average_stopping_time_alphas_SeqMC=average_stopping_time_SeqMC,
    #           rejection_rate_alphas_largem=rejection_rate_largem,
    #           average_stopping_time_alphas_largem=average_stopping_time_largem,
    #           rejection_rate_alphas_smallm=rejection_rate_smallm,
    #           average_stopping_time_alphas_smallm=average_stopping_time_smallm,
    #           rejection_rate_alphas_alpha_spending=rejection_rate_alpha_spending,
    #           average_stopping_time_alphas_alpha_spending=average_stopping_time_alpha_spending)

    # # =============================================================================
    # # alphas
    # # =============================================================================
    # np.random.seed(123)
    # rng = np.random.default_rng(28469824356873456)

    # n = 50
    # muN = 0
    # mu = 2.5
    # pi = 0.5
    # significance_levels = np.linspace(0.01, 0.3, 10)

    # rejection_rate_SeqMC = np.zeros(len(significance_levels), dtype=np.float32)
    # average_stopping_time_SeqMC = np.zeros(len(significance_levels), dtype=np.float32)
    # rejection_rate_largem = np.zeros(len(significance_levels), dtype=np.float32)
    # average_stopping_time_largem = np.zeros(len(significance_levels), dtype=np.float32)
    # rejection_rate_smallm = np.zeros(len(significance_levels), dtype=np.float32)
    # average_stopping_time_smallm = np.zeros(len(significance_levels), dtype=np.float32)
    # rejection_rate_alpha_spending = np.zeros(len(significance_levels), dtype=np.float32)
    # average_stopping_time_alpha_spending = np.zeros(len(significance_levels), dtype=np.float32)

    # for sl_idx, significance_level in enumerate(significance_levels):
    #     reject = np.zeros((sims, 4), dtype=bool)
    #     tau = np.zeros((sims, 2), dtype=np.uint32)
    #     for sim in range(sims):
    #         print(significance_level, sim)
    #         calibration_data = np.random.normal(muN, 1, size=n)
    #         hypo = np.random.binomial(1, pi, size=m)
    #         testX = np.random.normal(0, 1, size=m)
    #         test_data_total = muN * (hypo - 1) * (-1) + mu * hypo + testX
    #         reject[sim, 0], tau[sim, 0] = sequential_test_data(calibration_data, test_data_total, significance_level,
    #                                                       l_th, u_th, "fisher", Nrep, i0, lambda_, None, "SeqMC")
    #         reject[sim, 1] = endtime_test(calibration_data, test_data_total, significance_level,
    #                                       l_th, u_th, "fisher", Nrep, i0, lambda_)
    #         reject[sim, 2] = endtime_test(calibration_data, test_data_total[:smallm], significance_level,
    #                                       l_th, u_th, "quantile", Nrep, smallm//2, lambda_)
    #         reject[sim, 3], tau[sim, 1] = sequential_test_data(calibration_data, test_data_total, significance_level,
    #                                                       l_th, u_th, "quantile", Nrep, i0, lambda_, alpha_spending, "alpha_spending")

    #     rejection_rate_SeqMC[sl_idx] = np.mean(reject[:, 0])
    #     average_stopping_time_SeqMC[sl_idx] = np.mean(tau[:, 0])
    #     rejection_rate_largem[sl_idx] = np.mean(reject[:, 1])
    #     average_stopping_time_largem[sl_idx] = m
    #     rejection_rate_smallm[sl_idx] = np.mean(reject[:, 2])
    #     average_stopping_time_smallm[sl_idx] = smallm
    #     rejection_rate_alpha_spending[sl_idx] = np.mean(reject[:, 3])
    #     average_stopping_time_alpha_spending[sl_idx] = np.mean(tau[:, 1])

    # np.savez("test_data_results/plot_alphas_data.npz",
    #           rejection_rate_alphas_SeqMC=rejection_rate_SeqMC,
    #           average_stopping_time_alphas_SeqMC=average_stopping_time_SeqMC,
    #           rejection_rate_alphas_largem=rejection_rate_largem,
    #           average_stopping_time_alphas_largem=average_stopping_time_largem,
    #           rejection_rate_alphas_smallm=rejection_rate_smallm,
    #           average_stopping_time_alphas_smallm=average_stopping_time_smallm,
    #           rejection_rate_alphas_alpha_spending=rejection_rate_alpha_spending,
    #           average_stopping_time_alphas_alpha_spending=average_stopping_time_alpha_spending)

    # # =============================================================================
    # # mus
    # # =============================================================================
    # np.random.seed(123)
    # rng = np.random.default_rng(28469824356873456)

    # n = 50
    # muN = 0
    # mus = np.linspace(0, 4, 20)
    # pi = 0.5
    # significance_level = 0.1

    # rejection_rate_SeqMC = np.zeros(len(mus), dtype=np.float32)
    # average_stopping_time_SeqMC = np.zeros(len(mus), dtype=np.float32)
    # rejection_rate_largem = np.zeros(len(mus), dtype=np.float32)
    # average_stopping_time_largem = np.zeros(len(mus), dtype=np.float32)
    # rejection_rate_smallm = np.zeros(len(mus), dtype=np.float32)
    # average_stopping_time_smallm = np.zeros(len(mus), dtype=np.float32)
    # rejection_rate_alpha_spending = np.zeros(len(mus), dtype=np.float32)
    # average_stopping_time_alpha_spending = np.zeros(len(mus), dtype=np.float32)

    # for idx, mu in enumerate(mus):
    #     reject = np.zeros((sims, 4), dtype=bool)
    #     tau = np.zeros((sims, 2), dtype=np.uint32)
    #     for sim in range(sims):
    #         print(significance_level, sim)
    #         calibration_data = np.random.normal(muN, 1, size=n)
    #         hypo = np.random.binomial(1, pi, size=m)
    #         testX = np.random.normal(0, 1, size=m)
    #         test_data_total = muN * (hypo - 1) * (-1) + mu * hypo + testX
    #         reject[sim, 0], tau[sim, 0] = sequential_test_data(calibration_data, test_data_total, significance_level,
    #                                                       l_th, u_th, "quantile", Nrep, i0, lambda_, None, "SeqMC")
    #         reject[sim, 1] = endtime_test(calibration_data, test_data_total, significance_level,
    #                                       l_th, u_th, "quantile", Nrep, i0, lambda_)
    #         reject[sim, 2] = endtime_test(calibration_data, test_data_total[:smallm], significance_level,
    #                                       l_th, u_th, "quantile", Nrep, smallm//2, lambda_)
    #         reject[sim, 3], tau[sim, 1] = sequential_test_data(calibration_data, test_data_total, significance_level,
    #                                                       l_th, u_th, "quantile", Nrep, i0, lambda_, alpha_spending, "alpha_spending")

    #     rejection_rate_SeqMC[idx] = np.mean(reject[:, 0])
    #     average_stopping_time_SeqMC[idx] = np.mean(tau[:, 0])
    #     rejection_rate_largem[idx] = np.mean(reject[:, 1])
    #     average_stopping_time_largem[idx] = m
    #     rejection_rate_smallm[idx] = np.mean(reject[:, 2])
    #     average_stopping_time_smallm[idx] = smallm
    #     rejection_rate_alpha_spending[idx] = np.mean(reject[:, 3])
    #     average_stopping_time_alpha_spending[idx] = np.mean(tau[:, 1])

    # np.savez("test_data_results/plot_mus_data.npz",
    #           rejection_rate_mus_SeqMC=rejection_rate_SeqMC,
    #           average_stopping_time_mus_SeqMC=average_stopping_time_SeqMC,
    #           rejection_rate_mus_largem=rejection_rate_largem,
    #           average_stopping_time_mus_largem=average_stopping_time_largem,
    #           rejection_rate_mus_smallm=rejection_rate_smallm,
    #           average_stopping_time_mus_smallm=average_stopping_time_smallm,
    #           rejection_rate_mus_alpha_spending=rejection_rate_alpha_spending,
    #           average_stopping_time_mus_alpha_spending=average_stopping_time_alpha_spending)

    # =============================================================================
    # pis
    # =============================================================================
    np.random.seed(123)
    rng = np.random.default_rng(28469824356873456)

    n = 50
    muN = 0
    mu = 2.5
    pis = np.linspace(0.1, 0.9, 9)
    significance_level = 0.1

    rejection_rate_SeqMC = np.zeros(len(pis), dtype=np.float32)
    average_stopping_time_SeqMC = np.zeros(len(pis), dtype=np.float32)
    rejection_rate_largem = np.zeros(len(pis), dtype=np.float32)
    average_stopping_time_largem = np.zeros(len(pis), dtype=np.float32)
    rejection_rate_smallm = np.zeros(len(pis), dtype=np.float32)
    average_stopping_time_smallm = np.zeros(len(pis), dtype=np.float32)
    rejection_rate_alpha_spending = np.zeros(len(pis), dtype=np.float32)
    average_stopping_time_alpha_spending = np.zeros(len(pis), dtype=np.float32)

    for idx, pi in enumerate(pis):
        reject = np.zeros((sims, 4), dtype=bool)
        tau = np.zeros((sims, 2), dtype=np.uint32)
        for sim in range(sims):
            print(significance_level, sim)
            calibration_data = np.random.normal(muN, 1, size=n)
            hypo = np.random.binomial(1, pi, size=m)
            testX = np.random.normal(0, 1, size=m)
            test_data_total = muN * (hypo - 1) * (-1) + mu * hypo + testX
            reject[sim, 0], tau[sim, 0] = sequential_test_data(calibration_data, test_data_total, significance_level,
                                                          l_th, u_th, "quantile", Nrep, i0, lambda_, None, "SeqMC")
            reject[sim, 1] = endtime_test(calibration_data, test_data_total, significance_level,
                                          l_th, u_th, "quantile", Nrep, i0, lambda_)
            reject[sim, 2] = endtime_test(calibration_data, test_data_total[:smallm], significance_level,
                                          l_th, u_th, "quantile", Nrep, smallm//2, lambda_)
            reject[sim, 3], tau[sim, 1] = sequential_test_data(calibration_data, test_data_total, significance_level,
                                                          l_th, u_th, "quantile", Nrep, i0, lambda_, alpha_spending, "alpha_spending")

        rejection_rate_SeqMC[idx] = np.mean(reject[:, 0])
        average_stopping_time_SeqMC[idx] = np.mean(tau[:, 0])
        rejection_rate_largem[idx] = np.mean(reject[:, 1])
        average_stopping_time_largem[idx] = m
        rejection_rate_smallm[idx] = np.mean(reject[:, 2])
        average_stopping_time_smallm[idx] = smallm
        rejection_rate_alpha_spending[idx] = np.mean(reject[:, 3])
        average_stopping_time_alpha_spending[idx] = np.mean(tau[:, 1])

    np.savez("test_data_results/plot_pis_data.npz",
              rejection_rate_pis_SeqMC=rejection_rate_SeqMC,
              average_stopping_time_pis_SeqMC=average_stopping_time_SeqMC,
              rejection_rate_pis_largem=rejection_rate_largem,
              average_stopping_time_pis_largem=average_stopping_time_largem,
              rejection_rate_pis_smallm=rejection_rate_smallm,
              average_stopping_time_pis_smallm=average_stopping_time_smallm,
              rejection_rate_pis_alpha_spending=rejection_rate_alpha_spending,
              average_stopping_time_pis_alpha_spending=average_stopping_time_alpha_spending)

    # =============================================================================
    # ns
    # =============================================================================
    np.random.seed(123)
    rng = np.random.default_rng(28469824356873456)

    ns = np.array([10, 25, 50, 100, 500])
    muN = 0
    mu = 2.5
    pi = 0.5
    significance_level = 0.1

    rejection_rate_SeqMC = np.zeros(len(ns), dtype=np.float32)
    average_stopping_time_SeqMC = np.zeros(len(ns), dtype=np.float32)
    rejection_rate_largem = np.zeros(len(ns), dtype=np.float32)
    average_stopping_time_largem = np.zeros(len(ns), dtype=np.float32)
    rejection_rate_smallm = np.zeros(len(ns), dtype=np.float32)
    average_stopping_time_smallm = np.zeros(len(ns), dtype=np.float32)
    rejection_rate_alpha_spending = np.zeros(len(ns), dtype=np.float32)
    average_stopping_time_alpha_spending = np.zeros(len(ns), dtype=np.float32)

    for idx, n in enumerate(ns):
        reject = np.zeros((sims, 4), dtype=bool)
        tau = np.zeros((sims, 2), dtype=np.uint32)
        for sim in range(sims):
            print(significance_level, sim)
            calibration_data = np.random.normal(muN, 1, size=n)
            hypo = np.random.binomial(1, pi, size=m)
            testX = np.random.normal(0, 1, size=m)
            test_data_total = muN * (hypo - 1) * (-1) + mu * hypo + testX
            reject[sim, 0], tau[sim, 0] = sequential_test_data(calibration_data, test_data_total, significance_level,
                                                          l_th, u_th, "quantile", Nrep, i0, lambda_, None, "SeqMC")
            reject[sim, 1] = endtime_test(calibration_data, test_data_total, significance_level,
                                          l_th, u_th, "quantile", Nrep, i0, lambda_)
            reject[sim, 2] = endtime_test(calibration_data, test_data_total[:smallm], significance_level,
                                          l_th, u_th, "quantile", Nrep, smallm//2, lambda_)
            reject[sim, 3], tau[sim, 1] = sequential_test_data(calibration_data, test_data_total, significance_level,
                                                          l_th, u_th, "quantile", Nrep, i0, lambda_, alpha_spending, "alpha_spending")

        rejection_rate_SeqMC[idx] = np.mean(reject[:, 0])
        average_stopping_time_SeqMC[idx] = np.mean(tau[:, 0])
        rejection_rate_largem[idx] = np.mean(reject[:, 1])
        average_stopping_time_largem[idx] = m
        rejection_rate_smallm[idx] = np.mean(reject[:, 2])
        average_stopping_time_smallm[idx] = smallm
        rejection_rate_alpha_spending[idx] = np.mean(reject[:, 3])
        average_stopping_time_alpha_spending[idx] = np.mean(tau[:, 1])

    np.savez("test_data_results/plot_ns_data.npz",
              rejection_rate_ns_SeqMC=rejection_rate_SeqMC,
              average_stopping_time_ns_SeqMC=average_stopping_time_SeqMC,
              rejection_rate_ns_largem=rejection_rate_largem,
              average_stopping_time_ns_largem=average_stopping_time_largem,
              rejection_rate_ns_smallm=rejection_rate_smallm,
              average_stopping_time_ns_smallm=average_stopping_time_smallm,
              rejection_rate_ns_alpha_spending=rejection_rate_alpha_spending,
              average_stopping_time_ns_alpha_spending=average_stopping_time_alpha_spending)

    # =============================================================================
    # ns (null)
    # =============================================================================
    np.random.seed(123)
    rng = np.random.default_rng(28469824356873456)

    ns = np.array([10, 25, 50, 100, 500])
    muN = 0
    mu = 0
    pi = 0
    significance_level = 0.1

    rejection_rate_SeqMC = np.zeros(len(ns), dtype=np.float32)
    average_stopping_time_SeqMC = np.zeros(len(ns), dtype=np.float32)
    rejection_rate_largem = np.zeros(len(ns), dtype=np.float32)
    average_stopping_time_largem = np.zeros(len(ns), dtype=np.float32)
    rejection_rate_smallm = np.zeros(len(ns), dtype=np.float32)
    average_stopping_time_smallm = np.zeros(len(ns), dtype=np.float32)
    rejection_rate_alpha_spending = np.zeros(len(ns), dtype=np.float32)
    average_stopping_time_alpha_spending = np.zeros(len(ns), dtype=np.float32)

    for idx, n in enumerate(ns):
        reject = np.zeros((sims, 4), dtype=bool)
        tau = np.zeros((sims, 2), dtype=np.uint32)
        for sim in range(sims):
            print(significance_level, sim)
            calibration_data = np.random.normal(muN, 1, size=n)
            hypo = np.random.binomial(1, pi, size=m)
            testX = np.random.normal(0, 1, size=m)
            test_data_total = muN * (hypo - 1) * (-1) + mu * hypo + testX
            reject[sim, 0], tau[sim, 0] = sequential_test_data(calibration_data, test_data_total, significance_level,
                                                          l_th, u_th, "quantile", Nrep, i0, lambda_, None, "SeqMC")
            reject[sim, 1] = endtime_test(calibration_data, test_data_total, significance_level,
                                          l_th, u_th, "quantile", Nrep, i0, lambda_)
            reject[sim, 2] = endtime_test(calibration_data, test_data_total[:smallm], significance_level,
                                          l_th, u_th, "quantile", Nrep, smallm//2, lambda_)
            reject[sim, 3], tau[sim, 1] = sequential_test_data(calibration_data, test_data_total, significance_level,
                                                          l_th, u_th, "quantile", Nrep, i0, lambda_, alpha_spending, "alpha_spending")

        rejection_rate_SeqMC[idx] = np.mean(reject[:, 0])
        average_stopping_time_SeqMC[idx] = np.mean(tau[:, 0])
        rejection_rate_largem[idx] = np.mean(reject[:, 1])
        average_stopping_time_largem[idx] = m
        rejection_rate_smallm[idx] = np.mean(reject[:, 2])
        average_stopping_time_smallm[idx] = smallm
        rejection_rate_alpha_spending[idx] = np.mean(reject[:, 3])
        average_stopping_time_alpha_spending[idx] = np.mean(tau[:, 1])

    np.savez("test_data_results/plot_ns_data_null.npz",
              rejection_rate_ns_SeqMC=rejection_rate_SeqMC,
              average_stopping_time_ns_SeqMC=average_stopping_time_SeqMC,
              rejection_rate_ns_largem=rejection_rate_largem,
              average_stopping_time_ns_largem=average_stopping_time_largem,
              rejection_rate_ns_smallm=rejection_rate_smallm,
              average_stopping_time_ns_smallm=average_stopping_time_smallm,
              rejection_rate_ns_alpha_spending=rejection_rate_alpha_spending,
              average_stopping_time_ns_alpha_spending=average_stopping_time_alpha_spending)
