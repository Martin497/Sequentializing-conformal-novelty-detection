#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Nov 29 08:55:59 2026
"""

import numpy as np
import pandas as pd
import rdata


def main():
    METHOD_NAMES = ["BH", "BH_smallB", "bm", "bc", "bc_old", "amt", "SeqMC", "SeqBC"]
    LABEL_NAMES = {
        "BH": "BH", "BH_smallB": "BH (B=200)", "bm": "Binomial mixture",
        "bc": "Anytime-valid BC", "bc_old": "BC", "amt": "AMT",
        "SeqMC": "SeqMC", "SeqBC": "SeqBC",
    }
    ALPHAS_ARR = np.array([0.01, 0.05, 0.1, 0.15, 0.2])
    ALPHAS_SHOW = [0.05, 0.1, 0.2]
    METRICS = [("nperm", "tau"), ("FDR", "FDR"), ("power", "Power")]

    data = rdata.read_rda("results/Plot_FDR_alphas_B1000_eps0001.rda")

    # BH variants have fixed permutation budgets, as in the plotting script
    data["nperm_BH"] = np.full(len(data["FDR_BH"]), 1000, dtype=np.uint32)
    data["nperm_BH_smallB"] = np.full(len(data["FDR_BH"]), 200, dtype=np.uint32)

    cols = pd.MultiIndex.from_product(
        [ALPHAS_SHOW, [label for _, label in METRICS]],
        names=["alpha", "metric"])
    table = pd.DataFrame(index=[LABEL_NAMES[m] for m in METHOD_NAMES],
                         columns=cols, dtype=float)

    for m in METHOD_NAMES:
        for a in ALPHAS_SHOW:
            i = int(np.flatnonzero(ALPHAS_ARR == a)[0])
            for key, label in METRICS:
                table.loc[LABEL_NAMES[m], (a, label)] = float(data[f"{key}_{m}"][i])

    print(table.round(3))
    table.to_csv("results/table_alphas_wide.csv")

    # ---- booktabs LaTeX table with nested headers ----
    n_groups = len(ALPHAS_SHOW)
    col_spec = "l" + "rrr" * n_groups
    first_col = 2                      # first data column index (1-based, after Method)
    lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{FDR, power and average stopping time for each method, nested by significance level $\alpha$.}",
        r"\label{tab:results_alphas}",
        r"\begin{tabular}{" + col_spec + "}",
        r"\toprule",
    ]
    # outer header row: alpha groups
    alpha_cells = " & ".join(
        r"\multicolumn{3}{c}{$\alpha = " + f"{a:.2f}" + "$}" for a in ALPHAS_SHOW)
    lines.append(" & " + alpha_cells + r" \\")
    # cmidrules under each alpha group
    cmid_parts = []
    for g in range(n_groups):
        start = first_col + 3 * g
        end = start + 2
        cmid_parts.append(r"\cmidrule(lr){" + str(start) + "-" + str(end) + "}")
    lines.append(" ".join(cmid_parts))
    # inner header row: metric names within each alpha group
    metric_cells = " & ".join(label for _ in ALPHAS_SHOW for _, label in METRICS)
    lines.append(r"Method & " + metric_cells + r" \\")
    lines.append(r"\midrule")
    for m_label in table.index:
        cells = []
        for a in ALPHAS_SHOW:
            for key, label in METRICS:
                v = table.loc[m_label, (a, label)]
                cells.append(f"{v:.0f}" if key == "nperm" else f"{v:.3f}")
        lines.append(m_label + " & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]

    with open("results/table_alphas_wide.tex", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("Wrote results/table_alphas_wide.csv and results/table_alphas_wide.tex")

if __name__ == "__main__":
    main()