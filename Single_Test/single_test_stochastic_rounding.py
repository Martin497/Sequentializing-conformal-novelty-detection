#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Sep 24 15:08:52 2026

"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from math import ceil, floor
from scipy.stats import nhypergeom


def SeqMC(Rtarr, tarr, n, alpha, lth, uth):
    for t in tarr:
        phi_prime = nhypergeom.cdf(floor((n+1)*alpha)-Rtarr[t-1], n+1, n-t, Rtarr[t-1])
        if ((t == tarr[-1]) or ((phi_prime >= uth) or (phi_prime <= lth))):
            U = np.random.uniform(0, 1)
            if phi_prime >= U:
                return t, 1
            else:
                return t, 0

def SeqBC(Rtarr, tarr, n, h, alpha, lth, uth):
    for t in tarr:
        if ((Rtarr[t-1] == h + 1) and (h/alpha <= t)):
            phi_prime = 1
        elif ((Rtarr[t-1] == h + 1) and (h/alpha > t)):
            phi_prime = 0
        elif (Rtarr[t-1] + n - t)/(n+1) <= alpha:
            phi_prime = 1
        else:
            phi_prime = nhypergeom.cdf(min(h, floor(alpha*(n+1)))-Rtarr[t-1], n+1, n-t, Rtarr[t-1])
            if phi_prime < 1:
                for j in range(ceil(h/alpha), n+1):
                    phi_prime += h/j * nhypergeom.pmf(h-Rtarr[t-1], j, j-1-t, Rtarr[t-1])
        if ((t == tarr[-1]) or ((phi_prime >= uth) or (phi_prime <= lth))):
            U = np.random.uniform(0, 1)
            if phi_prime >= U:
                return t, 1
            else:
                return t, 0

def avBC(Rtarr, tarr, n, h, alpha):
    for t in tarr:
        if Rtarr[t-1] <= h + 1:
            pavbc = min(h/(t+h+1-Rtarr[t-1]), (Rtarr[t-1]+n-t)/(n+1))
        if ((t == tarr[-1]) or (pavbc <= alpha) or (Rtarr[t-1] == h+1)):
            if pavbc <= alpha:
                reject = 1
            else:
                reject = 0
            return t, reject

def avMC(Rtarr, tarr, n, alpha):
    for t in tarr:
        pavmc = (Rtarr[t-1] + n - t) / (n + 1)
        if ((t == tarr[-1]) or (pavmc <= alpha)):
            if pavmc <= alpha:
                reject = 1
            else:
                reject = 0
            return t, reject


if __name__ == "__main__":
    plt.style.use("seaborn-v0_8-whitegrid")
    fsize = (4.8, 2.65)
    mpl.rcParams['figure.dpi'] = 600

    n = 100
    alpha = 0.1
    eps = 0.001
    h = 5
    tarr = np.arange(1, n+1)
    mu_A_arr = np.linspace(0, 3, 20)
    repeats = 500

    method_names = ["SeqMC", "SeqBC", "avBC", "avMC"]
    markers = ["square", "square", "x", "x"]
    colors = ["8", "9", "4", "1"]

    load = True
    if load is False:
        stoparr = np.zeros((len(mu_A_arr), repeats, len(method_names)), dtype=np.float32)
        rejectarr = np.zeros((len(mu_A_arr), repeats, len(method_names)), dtype=np.uint8)
        for mu_A_idx, mu_A in enumerate(mu_A_arr):
            print(mu_A)
            for rep in range(repeats):
                s_test = np.random.randn() - mu_A
                s_cal = np.random.randn(n)
                Rtarr = 1 + np.cumsum(s_cal <= s_test)
                stoparr[mu_A_idx, rep, 0], rejectarr[mu_A_idx, rep, 0] = SeqMC(Rtarr, tarr, n, alpha, 0+eps, 1-eps)
                stoparr[mu_A_idx, rep, 1], rejectarr[mu_A_idx, rep, 1] = SeqBC(Rtarr, tarr, n, h, alpha, 0+eps, 1-eps)
                stoparr[mu_A_idx, rep, 2], rejectarr[mu_A_idx, rep, 2] = avBC(Rtarr, tarr, n, h, alpha)
                stoparr[mu_A_idx, rep, 3], rejectarr[mu_A_idx, rep, 3] = avMC(Rtarr, tarr, n, alpha)
        np.savez("results/single_test.npz", stoparr=stoparr, rejectarr=rejectarr)
    else:
        data = np.load("results/single_test.npz")
        stoparr = data["stoparr"]
        rejectarr = data["rejectarr"]

    fig = plt.figure(figsize=fsize)
    plt.plot(mu_A_arr, np.mean(rejectarr, axis=1)[:, 0], label="SeqMC", color="tab:red")
    plt.plot(mu_A_arr, np.mean(rejectarr, axis=1)[:, 1], label="SeqBC", color="tab:blue")
    plt.plot(mu_A_arr, np.mean(rejectarr, axis=1)[:, 2], label="avBC", color="tab:purple", linestyle="dashed")
    plt.plot(mu_A_arr, np.mean(rejectarr, axis=1)[:, 3], label="avMC", color="tab:orange", linestyle="dashed")
    plt.legend()
    plt.ylabel("Rejection rate")
    plt.xlabel("Signal strength")
    plt.savefig("figures/single_test_rejection_rate.png", dpi=500, bbox_inches="tight")
    plt.show()

    with open("figures/single_test_rejection_rate.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", color"+colors[me]+"]\ntable{%\n")
            for x, y in zip(mu_A_arr, np.mean(rejectarr, axis=1)[:, me]):
                file.write(f"{x:.3f} {y:.4f}\n")
            file.write("};\n\\label{plot:single_test_rr_"+method_names[me]+"}\n")

    fig = plt.figure(figsize=fsize)
    plt.plot(mu_A_arr, np.mean(stoparr, axis=1)[:, 0], label="SeqMC", color="tab:red")
    plt.plot(mu_A_arr, np.mean(stoparr, axis=1)[:, 1], label="SeqBC", color="tab:blue")
    plt.plot(mu_A_arr, np.mean(stoparr, axis=1)[:, 2], label="avBC", color="tab:purple", linestyle="dashed")
    plt.plot(mu_A_arr, np.mean(stoparr, axis=1)[:, 3], label="avMC", color="tab:orange", linestyle="dashed")
    plt.legend()
    plt.ylabel("Average stopping time")
    plt.xlabel("Signal strength")
    plt.savefig("figures/single_test_stopping_time.png", dpi=500, bbox_inches="tight")
    plt.show()

    with open("figures/single_test_stopping_time.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", color"+colors[me]+"]\ntable{%\n")
            for x, y in zip(mu_A_arr, np.mean(stoparr, axis=1)[:, me]):
                file.write(f"{x:.3f} {y:.4f}\n")
            file.write("};\n\\label{plot:single_test_st_"+method_names[me]+"}\n")
