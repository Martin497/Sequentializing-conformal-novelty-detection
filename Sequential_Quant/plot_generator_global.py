#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Mar 23 13:38:33 2026
"""

import numpy as np
import rdata

if __name__ == "__main__":
    method_names = ["Hochberg", "Hochberg_smallB", "bm", "bc", "bc_old", "agg", "amt", "SeqMC", "SeqBC", "SeqMC_Uq"]
    label_names = [f"Monte Carlo (n={1000:d})", f"Monte Carlo (n={200:d})",
                   "Binomial mixture", "Anytime-valid BC", "BC", "Aggressive", "AMT", "SeqMC", "SeqBC", "SeqMC_Uq"]
    markers = ["x", "+", "star", "asterisk", "o", "triangle", "diamond", "square", "Mercedes star", "pentagon"]
    colors = [f"color{i+1:d}" for i in range(len(method_names))]

    
    # method_names = ["SeqMC"]
    # label_names = ["Proposed Uq"]
    # markers = ["Mercedes star"]
    # colors = ["color9"]

    # method_names_fwer = ["Hochberg", "Hochberg_smallB", "bm", "bc", "bc_old", "agg", "amt", "SeqMC"]
    # label_names_fwer = [f"Monte Carlo (n={1000:d})", f"Monte Carlo (n={200:d})",
    #                "Binomial mixture", "Anytime-valid BC", "BC", "Aggressive", "AMT", "Proposed"]
    # markers_fwer = ["x", "+", "star", "asterisk", "o", "triangle", "diamond", "square"]
    # colors_fwer = [f"color{i+1:d}" for i in range(len(method_names))]

    # =============================================================================
    # pis
    # =============================================================================
    data_pis = rdata.read_rda("results/Plot_global_pis.rda")
    # data_pis_fwer = rdata.read_rda("results/Plot_FWER_pis.rda")
    # data_pis_fwer["nperm_Hochberg"] = (np.ones(len(data_pis_fwer["FWER_Hochberg"]))*1000).astype(np.uint32)
    # data_pis_fwer["nperm_Hochberg_smallB"] = (np.ones(len(data_pis_fwer["FWER_Hochberg"]))*200).astype(np.uint32)

    # for method_name in method_names_fwer:
        # res = data_pis_fwer["results_{method_name}"]
        # data_pis_fwer["rejection_rate_{method_name}"]

    pis_arr = np.arange(1, 10, 1)/10

    with open("results/Figures/pis_plot_global_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/pis_plot_global_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(pis_arr, data_pis["rejection_rate_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:pis_global_power_"+method_names[me]+"}\n")

    with open("results/Figures/pis_plot_global_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/pis_plot_global_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(pis_arr, data_pis["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:pis_global_nperm_"+method_names[me]+"}\n")

    # =============================================================================
    # alphas
    # =============================================================================
    data_alphas = rdata.read_rda("results/Plot_global_alphas.rda")

    alphas_arr = np.array([0.01, 0.05, 0.1, 0.15, 0.2])

    with open("results/Figures/alphas_plot_global_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/alphas_plot_global_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas["rejection_rate_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_global_power_"+method_names[me]+"}\n")

    with open("results/Figures/alphas_plot_global_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/alphas_plot_global_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_global_nperm_"+method_names[me]+"}\n")

    # =============================================================================
    # alphas null
    # =============================================================================
    data_alphas_null = rdata.read_rda("results/Plot_global_alphas_null.rda")

    with open("results/Figures/alphas_plot_global_type1.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/alphas_plot_global_type1.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas_null["rejection_rate_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_global_type1_"+method_names[me]+"}\n")

    with open("results/Figures/alphas_plot_global_nperm_null.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/alphas_plot_global_nperm_null.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas_null["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_global_nperm_null_"+method_names[me]+"}\n")

    # =============================================================================
    # mus
    # =============================================================================
    data_mus = rdata.read_rda("results/Plot_global_mus.rda")

    mus_arr = np.array([0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4])

    with open("results/Figures/mus_plot_global_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/mus_plot_global_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(mus_arr, data_mus["rejection_rate_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:mus_global_power_"+method_names[me]+"}\n")

    with open("results/Figures/mus_plot_global_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/mus_plot_global_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(mus_arr, data_mus["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:mus_global_nperm_"+method_names[me]+"}\n")

    # =============================================================================
    # Ms
    # =============================================================================
    data_Ms = rdata.read_rda("results/Plot_global_Ms.rda")

    Ms_arr = np.array([10, 20, 50, 100, 150, 200])

    with open("results/Figures/Ms_plot_global_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/Ms_plot_global_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_arr, data_Ms["rejection_rate_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_global_power_"+method_names[me]+"}\n")

    with open("results/Figures/Ms_plot_global_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/Ms_plot_global_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_arr, data_Ms["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_global_nperm_"+method_names[me]+"}\n")

    # =============================================================================
    # Ms null
    # =============================================================================
    data_Ms_null = rdata.read_rda("results/Plot_global_Ms_null.rda")

    Ms_null_arr = np.array([10, 20, 50, 100, 150, 200])

    with open("results/Figures/Ms_null_plot_global_type1.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/Ms_null_plot_global_type1.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_null_arr, data_Ms_null["rejection_rate_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_null_global_type1_"+method_names[me]+"}\n")

    with open("results/Figures/Ms_null_plot_global_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/Ms_null_plot_global_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_null_arr, data_Ms_null["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_null_global_nperm_"+method_names[me]+"}\n")