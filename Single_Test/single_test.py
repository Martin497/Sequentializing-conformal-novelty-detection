#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Sep 22 12:55:18 2026
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from math import ceil, floor
from scipy.stats import nhypergeom, binom
from scipy.special import binom as binomcoef

def SeqMC(Rtarr, tarr, n, alpha):
    phi_prime = np.zeros(n, dtype=np.float32)
    crossing = n
    reject = None
    for t in tarr:
        if t > 1:
            if (phi_prime[t-2] >= 1):
                phi_prime[t-1] = 1
            elif (phi_prime[t-2] <= 0):
                phi_prime[t-1] = 0
            else:
                phi_prime[t-1] = nhypergeom.cdf(floor((n+1)*alpha)-Rtarr[t-1], n+1, n-t, Rtarr[t-1])
        elif t == 1:
            phi_prime[t-1] = nhypergeom.cdf(floor((n+1)*alpha)-Rtarr[t-1], n+1, n-t, Rtarr[t-1])
        if (phi_prime[t-1] >= 1):
            phi_prime[t-1] = 1
        elif (phi_prime[t-1] <= 0):
            phi_prime[t-1] = 0
        if ((crossing == n) and ((phi_prime[t-1] >= 1) or (phi_prime[t-1] <= 0))):
            crossing = t
            if phi_prime[t-1] >= 1:
                reject = 1
            elif phi_prime[t-1] <= 0:
                reject = 0
    return phi_prime, crossing, reject

def SeqBC(Rtarr, tarr, n, h, alpha):
    phi_prime = np.zeros(n, dtype=np.float32)
    crossing = n
    reject = None
    for t in tarr:
        if t > 1:
            if (phi_prime[t-2] >= 1):
                phi_prime[t-1] = 1
            elif (phi_prime[t-2] <= 0):
                phi_prime[t-1] = 0
            else:
                if ((Rtarr[t-1] == h + 1) and (h/alpha <= t)):
                    phi_prime[t-1] = 1
                elif ((Rtarr[t-1] == h + 1) and (h/alpha > t)):
                    phi_prime[t-1] = 0
                elif (Rtarr[t-1] + n - t)/(n+1) <= alpha:
                    phi_prime[t-1] = 1
                else:
                    phi_prime[t-1] = nhypergeom.cdf(min(h, floor(alpha*(n+1)))-Rtarr[t-1], n+1, n-t, Rtarr[t-1])
                    if phi_prime[t-1] < 1:
                        for j in range(ceil(h/alpha), n+1):
                            phi_prime[t-1] += h/j * nhypergeom.pmf(h-Rtarr[t-1], j, j-1-t, Rtarr[t-1])
        elif t == 1:
            phi_prime[t-1] = nhypergeom.cdf(min(h, floor(alpha*(n+1)))-Rtarr[t-1], n+1, n-t, Rtarr[t-1])
            if phi_prime[t-1] < 1:
                for j in range(ceil(h/alpha), n+1):
                    phi_prime[t-1] += h/j * nhypergeom.pmf(h-Rtarr[t-1], j, j-1-t, Rtarr[t-1])
        if (phi_prime[t-1] >= 1):
            phi_prime[t-1] = 1
        elif (phi_prime[t-1] <= 0):
            phi_prime[t-1] = 0
        if ((crossing == n) and ((phi_prime[t-1] >= 1) or (phi_prime[t-1] <= 0))):
            crossing = t
            if phi_prime[t-1] >= 1:
                reject = 1
            elif phi_prime[t-1] <= 0:
                reject = 0
    return phi_prime, crossing, reject

def avBC(Rtarr, tarr, n, h, alpha):
    pavbc = np.zeros(n, dtype=np.float32)
    crossing = n
    reject = 0
    for t in tarr:
        if Rtarr[t-1] <= h + 1:
            pavbc[t-1] = min(h/(t+h+1-Rtarr[t-1]), (Rtarr[t-1]+n-t)/(n+1))
        else:
            pavbc[t-1] = pavbc[t-2]
        if ((crossing == n) and (pavbc[t-1] <= alpha)):
            crossing = t
            reject = 1
    return pavbc, crossing, reject

def avMC(Rtarr, tarr, n, alpha):
    pavmc = np.zeros(n, dtype=np.float32)
    crossing = n
    reject = 0
    for t in tarr:
        pavmc[t-1] = (Rtarr[t-1] + n - t) / (n + 1)
        if ((crossing == n) and (pavmc[t-1] <= alpha)):
            crossing = t
            reject = 1
    return pavmc, crossing, reject

def bm(Rtarr, tarr, n, c, alpha):
    ebm = np.zeros(n, dtype=np.float32)
    crossing = -1
    for t in tarr:
        ebm[t-1] = (1 - binom.cdf(Rtarr[t-1]-1, t+1, c))/c
        if ((crossing == -1) and (ebm[t-1] >= 1/alpha)):
            crossing = t
    return ebm, crossing

def bs(Rtarr, tarr, n, alpha):
    p = 1/ceil(np.sqrt(2*np.pi*np.exp(1/6))/alpha)
    ebs = np.zeros(n, dtype=np.float32)
    crossing = -1
    for t in tarr:
        ebs[t-1] = (t+1)*p**(Rtarr[t-1]-1)*(1-p)**(t-Rtarr[t-1]+1)*binomcoef(t, Rtarr[t-1]-1)
        if ((crossing == -1) and (ebs[t-1] >= 1/alpha)):
            crossing = t
    return ebs, crossing

# def bs_powerless(Rtarr, tarr, n, alpha):
#     ebs = np.ones(n, dtype=np.float32)
#     crossing = -1
#     for t in tarr:
#         p = Rtarr[t-1]/(t+1)
#         if t > 1:
#             if Rtarr[t-1] > Rtarr[t-2]:
#                 bet = p*(t+1)/Rtarr[t-1]
#             else:
#                 bet = (1-p)*(t+1)/(t-Rtarr[t-1]+1)
#             ebs[t-1] = ebs[t-2]*bet
#         elif t == 0:
#             if Rtarr[t-1] > 1:
#                 bet = p*(t+1)/Rtarr[t-1]
#             else:
#                 bet = (1-p)*(t+1)/(t-Rtarr[t-1]+1)
#             ebs[t-1] = bet
#         if ((crossing == -1) and (ebs[t-1] >= 1/alpha)):
#             crossing = t
#     return ebs, crossing


if __name__ == "__main__":
    plt.style.use("seaborn-v0_8-whitegrid")
    fsize = (4.8, 2.65)
    mpl.rcParams['figure.dpi'] = 600

    n = 100
    alpha = 0.1
    h = 5
    # c = 0.9*alpha
    mu_A = 5

    tarr = np.arange(1, n+1)

    method_names = ["SeqMC", "SeqBC", "avBC", "avMC"]
    markers = ["square", "Mercedes star", "asterisk", "x"]
    colors = ["8", "9", "4", "1"]

    repeats = 1
    parr = np.zeros((repeats, 4, n), dtype=np.float32)
    crossingarr = np.zeros((repeats, 4), dtype=np.float32)
    for rep in range(repeats):
        fail = True
        while fail is True:
            s_test = np.random.randn() - mu_A
            s_cal = np.random.randn(n)
            Rtarr = 1 + np.cumsum(s_cal <= s_test)

            phi_prime_SeqMC, crossingarr[rep, 0], reject_SeqMC = SeqMC(Rtarr, tarr, n, alpha)
            eSeqMC = phi_prime_SeqMC/alpha
            parr[rep, 0] = np.minimum(1, 1/eSeqMC)

            phi_prime_SeqBC, crossingarr[rep, 1], reject_SeqBC = SeqBC(Rtarr, tarr, n, h, alpha)
            eSeqBC = phi_prime_SeqBC/alpha
            parr[rep, 1] = np.minimum(1, 1/eSeqBC)

            parr[rep, 2], crossingarr[rep, 2], reject_avBC = avBC(Rtarr, tarr, n, h, alpha)
            phi_avbc = np.where(parr[rep, 2] <= alpha, 1, 0)

            parr[rep, 3], crossingarr[rep, 3], reject_avMC = avMC(Rtarr, tarr, n, alpha)
            phi_avmc = np.where(parr[rep, 3] <= alpha, 1, 0)

            if (phi_avmc[-1] == 0) or (phi_avbc[-1] == 0) or \
            (np.any(phi_prime_SeqMC) == 0) or (np.any(phi_prime_SeqBC) == 0):
                fail = True
            else:
                fail = False

        # ebm, crossing_bm = bm(Rtarr, tarr, n, c, alpha)
        # phi_ebm = np.where(ebm >= 1/alpha, 1, 0)
        # prob_ebm = np.minimum(ebm*alpha, 1)
        # pbm = np.minimum(1, 1/ebm)

        # ebs, crossing_bs = bs(Rtarr, tarr, n, alpha)
        # phi_ebs = np.where(ebs >= 1/alpha, 1, 0)
        # prob_ebs = np.minimum(ebs*alpha, 1)
        # pbs = np.minimum(1, 1/ebs)

    print(np.max(crossingarr[:, 0]-crossingarr[:, 3]), np.mean(crossingarr[:, 0]-crossingarr[:, 3]))
    print(np.max(crossingarr[:, 1]-crossingarr[:, 2]), np.mean(crossingarr[:, 1]-crossingarr[:, 2]))

    fig = plt.figure(figsize=fsize)
    plt.axhline(alpha, linestyle="dashed", color="k")
    plt.plot(tarr, np.nanmean(parr[:, 1], axis=0), color="tab:red", label="SeqBC")
    plt.plot(tarr, np.nanmean(parr[:, 2], axis=0), color="tab:green", label="avbc")
    plt.xlabel("t")
    plt.ylabel("p-value")
    # plt.savefig("figures/MC_pseq.png", dpi=500, bbox_inches="tight")
    # plt.show()
    # fig = plt.figure(figsize=fsize)
    # plt.axhline(alpha, linestyle="dashed", color="k")
    plt.plot(tarr, np.nanmean(parr[:, 0], axis=0), color="tab:purple", label="SeqMC")
    plt.plot(tarr, np.nanmean(parr[:, 3], axis=0), color="tab:orange", label="avmc")
    plt.legend()
    plt.savefig("figures/pseq.png", dpi=500, bbox_inches="tight")
    plt.show()
    # plt.legend()
    # plt.xlabel("t")
    # plt.ylabel("p-value")
    # plt.savefig("figures/BC_pseq.png", dpi=500, bbox_inches="tight")
    # plt.show()

    with open("figures/pseq.txt", "w") as file:
        file.write("\n")
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", color"+colors[me]+"]\ntable{%\n")
            for x, y in zip(tarr, np.mean(parr[:, me], axis=0)):
                file.write(f"{x:d} {y:.4f}\n")
            file.write("};\n\\label{plot:pseq_"+method_names[me]+"}\n")

    # plt.axhline(1/alpha, linestyle="dashed", color="k")
    # plt.plot(tarr, phi_prime_SeqBC/alpha, color="tab:red", label="SeqBC")
    # plt.plot(tarr, phi_prime_SeqMC/alpha, color="tab:blue", label="SeqMC")
    # plt.plot(tarr, ebm, color="tab:purple", label="bm")
    # plt.legend()
    # plt.show()
