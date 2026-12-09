#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 07:19:09 2026
"""

import numpy as np
import matplotlib.pyplot as plt
import rdata

if __name__ == "__main__":
    method_names = ["BH", "BH_smallB", "bm", "bc", "bc_old", "amt", "SeqMC", "SeqBC"]
    label_names = [f"Monte Carlo (n={10000:d})", f"Monte Carlo (n={200:d})",
                    "Binomial mixture", "Anytime-valid BC", "BC", "AMT",
                    "SeqMC", "SeqBC"]
    markers = ["x", "+", "star", "asterisk", "o", "triangle", "diamond", "square"]

    # =============================================================================
    # pis
    # =============================================================================
    data_pis = rdata.read_rda("results/Plot_FDR_pis.rda")
    data_pis["nperm_BH"] = (np.ones(len(data_pis["FDR_BH"]))*1000).astype(np.uint32)
    data_pis["nperm_BH_smallB"] = (np.ones(len(data_pis["FDR_BH"]))*200).astype(np.uint32)

    pis_arr = np.arange(1, 10, 1)/10

    for me in range(len(method_names)):
        plt.plot(pis_arr, data_pis["FDR_"+method_names[me]], label=method_names[me])
    plt.legend()
    plt.show()

    for me in range(len(method_names)):
        plt.plot(pis_arr, data_pis["power_"+method_names[me]], label=method_names[me])
    plt.legend()
    plt.show()

    for me in range(len(method_names)):
        plt.plot(pis_arr, data_pis["nperm_"+method_names[me]], label=method_names[me])
    plt.legend()
    plt.show()

    # =============================================================================
    # alphas
    # =============================================================================
    data_alphas = rdata.read_rda("results/Plot_FDR_alphas.rda")
    data_alphas["nperm_BH"] = (np.ones(len(data_alphas["FDR_BH"]))*1000).astype(np.uint32)
    data_alphas["nperm_BH_smallB"] = (np.ones(len(data_alphas["FDR_BH"]))*200).astype(np.uint32)

    alphas_arr = np.array([0.01, 0.05, 0.1, 0.15, 0.2])

    for me in range(len(method_names)):
        plt.plot(alphas_arr, data_alphas["FDR_"+method_names[me]], label=method_names[me])
    plt.legend()
    plt.show()

    for me in range(len(method_names)):
        plt.plot(alphas_arr, data_alphas["power_"+method_names[me]], label=method_names[me])
    plt.legend()
    plt.show()

    for me in range(len(method_names)):
        plt.plot(alphas_arr, data_alphas["nperm_"+method_names[me]], label=method_names[me])
    plt.legend()
    plt.show()
