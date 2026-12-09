# Sequentializing conformal novelty detection

This GitHub repository contains the code library used to create the results of the paper `Inducing sequential tests for anytime valid conformal novelty detection`.

Authors: Martin Voigt Vejling and Mikkel Hviid Thorn

E-Mails: mvv@math.aau.dk and mikkelht@math.aau.dk


## Organization of repository

The repository is based on the repository: https://github.com/fischer23/MC-testing-by-betting/.

The repository consists of folder
- `Single_Test`: Use to generate Figure 1.
- `Sequential_BH`: Use to generate Figure 2.
- `Sequential_sBH`: Use to generate Figure 3.
- `mammography`: Use to generate Table 1.
- `Sequential_Quant`: Use to generate Figure D.4.
- `Sequential_Test_Quant`: Use to generate Figure E.5
- `Sequential_Hochberg`: Use to generate Figure F.6.

Folders `Sequential_BH`, `Sequential_sBH`, `mammography`, `Sequential_Quant`, and `Sequential_Hochberg`, uses R scripts `generate_sim_data[...].R` to generate .rda files. The results are then visualized using python scripts `plot_generator[...].py`.


