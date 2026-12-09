#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Aug 19 08:56:08 2026
"""

import numpy as np
import rdata

if __name__ == "__main__":
    method_names = ["BH", "BH_smallB", "bm", "bc", "bc_old", "agg", "amt", "SeqMC"]
    label_names = [f"Monte Carlo (n={10000:d})", f"Monte Carlo (n={200:d})",
                   "Binomial mixture", "Anytime-valid BC", "BC", "Aggressive", "AMT", "Proposed"]
    markers = ["x", "+", "star", "asterisk", "o", "triangle", "diamond", "square"]
    colors = [f"color{i+1:d}" for i in range(len(method_names))]

    # =============================================================================
    # pis
    # =============================================================================
    data_pis = rdata.read_rda("results/Plot_FDR_pis_s05.rda")
    data_pis["nperm_BH"] = (np.ones(len(data_pis["FDR_BH"]))*10000).astype(np.uint32)
    data_pis["nperm_BH_smallB"] = (np.ones(len(data_pis["FDR_BH"]))*200).astype(np.uint32)

    pis_arr = np.arange(1, 10, 1)/10

    with open("results/Figures/sBH/pis_plot_FDR.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/pis_plot_FDR.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(pis_arr, data_pis["FDR_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:pis_FDR_s_"+method_names[me]+"}\n")

    with open("results/Figures/sBH/pis_plot_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/pis_plot_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(pis_arr, data_pis["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:pis_nperm_s_"+method_names[me]+"}\n")

    with open("results/Figures/sBH/pis_plot_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/pis_plot_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(pis_arr, data_pis["power_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:pis_power_s_"+method_names[me]+"}\n")

    # =============================================================================
    # alphas
    # =============================================================================
    data_alphas = rdata.read_rda("results/Plot_FDR_alphas_s05.rda")
    data_alphas["nperm_BH"] = (np.ones(len(data_alphas["FDR_BH"]))*10000).astype(np.uint32)
    data_alphas["nperm_BH_smallB"] = (np.ones(len(data_alphas["FDR_BH"]))*200).astype(np.uint32)

    alphas_arr = np.array([0.001, 0.01, 0.05, 0.1, 0.15, 0.2])

    with open("results/Figures/sBH/alphas_plot_FDR.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/alphas_plot_FDR.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas["FDR_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_FDR_s_"+method_names[me]+"}\n")

    with open("results/Figures/sBH/alphas_plot_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/alphas_plot_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_nperm_s_"+method_names[me]+"}\n")

    with open("results/Figures/sBH/alphas_plot_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/alphas_plot_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas["power_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_power_s_"+method_names[me]+"}\n")

    # =============================================================================
    # mus
    # =============================================================================
    data_mus = rdata.read_rda("results/Plot_FDR_mus_s05.rda")
    data_mus["nperm_BH"] = (np.ones(len(data_mus["FDR_BH"]))*10000).astype(np.uint32)
    data_mus["nperm_BH_smallB"] = (np.ones(len(data_mus["FDR_BH"]))*200).astype(np.uint32)

    mus_arr = np.array([0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4])

    with open("results/Figures/sBH/mus_plot_FDR.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/mus_plot_FDR.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(mus_arr, data_mus["FDR_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:mus_FDR_s_"+method_names[me]+"}\n")

    with open("results/Figures/sBH/mus_plot_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/mus_plot_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(mus_arr, data_mus["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:mus_nperm_s_"+method_names[me]+"}\n")

    with open("results/Figures/sBH/mus_plot_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/mus_plot_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(mus_arr, data_mus["power_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:mus_power_s_"+method_names[me]+"}\n")

    # =============================================================================
    # mus
    # =============================================================================
    data_Ms = rdata.read_rda("results/Plot_FDR_Ms_s05.rda")
    data_Ms["nperm_BH"] = (np.ones(len(data_Ms["FDR_BH"]))*10000).astype(np.uint32)
    data_Ms["nperm_BH_smallB"] = (np.ones(len(data_Ms["FDR_BH"]))*200).astype(np.uint32)

    Ms_arr = np.array([10, 20, 50, 100, 500, 1000])

    with open("results/Figures/sBH/Ms_plot_FDR.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/Ms_plot_FDR.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_arr, data_Ms["FDR_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_FDR_s_"+method_names[me]+"}\n")

    with open("results/Figures/sBH/Ms_plot_nperm.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/Ms_plot_nperm.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_arr, data_Ms["nperm_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_nperm_s_"+method_names[me]+"}\n")

    with open("results/Figures/sBH/Ms_plot_power.txt", "w") as file:
        file.write("\n")
    for me in range(len(method_names)):
        with open("results/Figures/sBH/Ms_plot_power.txt", "a") as file:
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(Ms_arr, data_Ms["power_"+method_names[me]]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:Ms_power_s_"+method_names[me]+"}\n")