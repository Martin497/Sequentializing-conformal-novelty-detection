#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Feb 27 09:59:41 2026
"""

import numpy as np
import rdata

if __name__ == "__main__":
    method_names = ["Hochberg", "Hochberg_smallB", "bm", "bc", "bc_old", "agg", "amt", "SeqMC", "SeqBC"]
    label_names = [f"Monte Carlo (n={1000:d})", f"Monte Carlo (n={200:d})",
                   "Binomial mixture", "Anytime-valid BC", "BC", "Aggressive", "AMT", "SeqMC", "SeqBC"]
    markers = ["x", "+", "star", "asterisk", "o", "triangle", "diamond", "square", "Mercedes star", "pentagon"]
    colors = [f"color{i+1:d}" for i in range(len(method_names))]

    # =============================================================================
    # pis
    # =============================================================================
    data_pis = rdata.read_rda("results/Plot_FWER_pis.rda")
    data_pis["nperm_Hochberg"] = (np.ones(len(data_pis["FWER_Hochberg"]))*1000).astype(np.uint32)
    data_pis["nperm_Hochberg_smallB"] = (np.ones(len(data_pis["FWER_Hochberg"]))*200).astype(np.uint32)

    pis_arr = np.arange(1, 10, 1)/10

    with open("results/pis_plot_hochberg_FWER.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/pis_plot_hochberg_FWER.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(pis_arr, data_pis["FWER_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:pis_hochberg_"+method_names[me]+"}\n")

    with open("results/pis_plot_hochberg_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/pis_plot_hochberg_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(pis_arr, data_pis["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:pis_hochberg_nperm_"+method_names[me]+"}\n")

    with open("results/pis_plot_hochberg_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/pis_plot_hochberg_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(pis_arr, data_pis["power_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:pis_hochberg_power_"+method_names[me]+"}\n")

    # =============================================================================
    # alphas
    # =============================================================================
    data_alphas = rdata.read_rda("results/Plot_FWER_alphas.rda")
    data_alphas["nperm_Hochberg"] = (np.ones(len(data_alphas["FWER_Hochberg"]))*1000).astype(np.uint32)
    data_alphas["nperm_Hochberg_smallB"] = (np.ones(len(data_alphas["FWER_Hochberg"]))*200).astype(np.uint32)

    alphas_arr = np.array([0.001, 0.01, 0.05, 0.1, 0.15, 0.2])

    with open("results/alphas_plot_hochberg_FWER.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/alphas_plot_hochberg_FWER.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas["FWER_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_hochberg_FWER_"+method_names[me]+"}\n")

    with open("results/alphas_plot_hochberg_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/alphas_plot_hochberg_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_hochberg_nperm_"+method_names[me]+"}\n")

    with open("results/alphas_plot_hochberg_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/alphas_plot_hochberg_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas["power_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_hochberg_power_"+method_names[me]+"}\n")

    # =============================================================================
    # mus
    # =============================================================================
    data_mus = rdata.read_rda("results/Plot_FWER_mus.rda")
    data_mus["nperm_Hochberg"] = (np.ones(len(data_mus["FWER_Hochberg"]))*1000).astype(np.uint32)
    data_mus["nperm_Hochberg_smallB"] = (np.ones(len(data_mus["FWER_Hochberg"]))*200).astype(np.uint32)

    mus_arr = np.array([0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4])

    with open("results/mus_plot_hochberg_FWER.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/mus_plot_hochberg_FWER.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(mus_arr, data_mus["FWER_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:mus_hochberg_FWER_"+method_names[me]+"}\n")

    with open("results/mus_plot_hochberg_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/mus_plot_hochberg_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(mus_arr, data_mus["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:mus_hochberg_nperm_"+method_names[me]+"}\n")

    with open("results/mus_plot_hochberg_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/mus_plot_hochberg_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(mus_arr, data_mus["power_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:mus_hochberg_power_"+method_names[me]+"}\n")

    # =============================================================================
    # Ms
    # =============================================================================
    data_Ms = rdata.read_rda("results/Plot_FWER_Ms.rda")
    data_Ms["nperm_Hochberg"] = (np.ones(len(data_Ms["FWER_Hochberg"]))*1000).astype(np.uint32)
    data_Ms["nperm_Hochberg_smallB"] = (np.ones(len(data_Ms["FWER_Hochberg"]))*200).astype(np.uint32)

    Ms_arr = np.array([5, 10, 15, 20])

    with open("results/Ms_plot_hochberg_FWER.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Ms_plot_hochberg_FWER.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_arr, data_Ms["FWER_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_hochberg_FWER_"+method_names[me]+"}\n")

    with open("results/Ms_plot_hochberg_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Ms_plot_hochberg_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_arr, data_Ms["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_hochberg_nperm_"+method_names[me]+"}\n")

    with open("results/Ms_plot_hochberg_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Ms_plot_hochberg_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_arr, data_Ms["power_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_hochberg_power_"+method_names[me]+"}\n")