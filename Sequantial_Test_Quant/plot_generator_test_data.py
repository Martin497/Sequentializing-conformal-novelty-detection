#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Mar 23 14:15:24 2026
"""

import numpy as np

if __name__ == "__main__":
    method_names = ["SeqMC", "alpha_spending", "largem", "smallm"]
    markers = ["square", "triangle", "x", "+"]
    colors = ["color8", "color3", "color1", "color2"]

    # =============================================================================
    # alphas null
    # =============================================================================
    data_alphas_null = np.load("test_data_results/plot_alphas_data_null.npz")
    alphas_arr = np.linspace(0.01, 0.3, 10)

    with open("test_data_results/Figures/alphas_plot_type1.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas_null[f"rejection_rate_alphas_{method_names[me]}"]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_test_type1_"+method_names[me]+"}\n")

    with open("test_data_results/Figures/alphas_null_plot_nperm.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas_null[f"average_stopping_time_alphas_{method_names[me]}"]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_test_nperm_"+method_names[me]+"}\n")


    # =============================================================================
    # alphas
    # =============================================================================
    data_alphas = np.load("test_data_results/plot_alphas_data.npz")
    alphas_arr = np.linspace(0.01, 0.3, 10)

    with open("test_data_results/Figures/alphas_plot_power.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas[f"rejection_rate_alphas_{method_names[me]}"]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_test_power_"+method_names[me]+"}\n")

    with open("test_data_results/Figures/alphas_plot_nperm.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            for x, y in zip(alphas_arr, data_alphas[f"average_stopping_time_alphas_{method_names[me]}"]):
                file.write(f"{x} {y}\n")
            file.write("};\n\\label{plot:alphas_test_nperm_"+method_names[me]+"}\n")


    # =============================================================================
    # ns
    # =============================================================================
    data_ns = np.load("test_data_results/plot_ns_data.npz")
    ns_arr = np.array([10, 25, 50, 100, 500])

    with open("test_data_results/Figures/ns_plot_power.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            try:
                for x, y in zip(ns_arr, data_ns[f"rejection_rate_ns_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:ns_test_power_"+method_names[me]+"}\n")
            except KeyError:
                for x, y in zip(ns_arr, data_ns[f"rejection_rate_alphas_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:ns_test_power_"+method_names[me]+"}\n")

    with open("test_data_results/Figures/ns_plot_nperm.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            try:
                for x, y in zip(ns_arr, data_ns[f"average_stopping_time_ns_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:ns_test_nperm_"+method_names[me]+"}\n")
            except KeyError:
                for x, y in zip(ns_arr, data_ns[f"average_stopping_time_alphas_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:ns_test_nperm_"+method_names[me]+"}\n")


    # =============================================================================
    # ns (null)
    # =============================================================================
    data_ns_null = np.load("test_data_results/plot_ns_data_null.npz")

    with open("test_data_results/Figures/ns_plot_type1.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            try:
                for x, y in zip(ns_arr, data_ns_null[f"rejection_rate_ns_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:ns_test_type1_"+method_names[me]+"}\n")
            except KeyError:
                for x, y in zip(ns_arr, data_ns_null[f"rejection_rate_alphas_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:ns_test_type1_"+method_names[me]+"}\n")

    with open("test_data_results/Figures/ns_null_plot_nperm.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            try:
                for x, y in zip(ns_arr, data_ns_null[f"average_stopping_time_ns_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:ns_test_nperm_"+method_names[me]+"}\n")
            except KeyError:
                for x, y in zip(ns_arr, data_ns_null[f"average_stopping_time_alphas_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:ns_test_nperm_"+method_names[me]+"}\n")


    # =============================================================================
    # mus
    # =============================================================================
    data_mus = np.load("test_data_results/plot_mus_data.npz")
    mus_arr = np.linspace(0, 4, 20)

    with open("test_data_results/Figures/mus_plot_power.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            try:
                for x, y in zip(mus_arr, data_mus[f"rejection_rate_mus_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:mus_test_power_"+method_names[me]+"}\n")
            except KeyError:
                for x, y in zip(mus_arr, data_mus[f"rejection_rate_alphas_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:mus_test_power_"+method_names[me]+"}\n")

    with open("test_data_results/Figures/mus_plot_nperm.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            try:
                for x, y in zip(mus_arr, data_mus[f"average_stopping_time_mus_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:mus_test_nperm_"+method_names[me]+"}\n")
            except KeyError:
                for x, y in zip(mus_arr, data_mus[f"average_stopping_time_alphas_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:mus_test_nperm_"+method_names[me]+"}\n")


    # =============================================================================
    # pis
    # =============================================================================
    data_pis = np.load("test_data_results/plot_pis_data.npz")
    pis_arr = np.linspace(0.1, 0.9, 9)

    with open("test_data_results/Figures/pis_plot_power.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            try:
                for x, y in zip(pis_arr, data_pis[f"rejection_rate_pis_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:pis_test_power_"+method_names[me]+"}\n")
            except KeyError:
                for x, y in zip(pis_arr, data_pis[f"rejection_rate_alphas_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:pis_test_power_"+method_names[me]+"}\n")

    with open("test_data_results/Figures/pis_plot_nperm.txt", "w") as file:
        for me in range(len(method_names)):
            file.write("\\addplot[very thick, mark="+markers[me]+", "+colors[me]+"]\ntable{%\n")
            try:
                for x, y in zip(pis_arr, data_pis[f"average_stopping_time_pis_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:pis_test_nperm_"+method_names[me]+"}\n")
            except KeyError:
                for x, y in zip(pis_arr, data_pis[f"average_stopping_time_alphas_{method_names[me]}"]):
                    file.write(f"{x} {y}\n")
                file.write("};\n\\label{plot:pis_test_nperm_"+method_names[me]+"}\n")