#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 26 15:43:14 2026
"""

# import matplotlib.pyplot as plt
import numpy as np
from scipy.io.arff import loadarff
from sklearn.ensemble import IsolationForest
# from sklearn.svm import OneClassSVM


if __name__ == "__main__":
    data, meta = loadarff("phpn1jVwe.arff")
    n = data["class"].shape[0]
    d = 6

    features = np.zeros((n, d), dtype=np.float32)
    labels = np.zeros(n, dtype=np.int16)
    for i in range(n):
        features[i] = np.array([data[f"attr{j}"][i] for j in range(1, 7)]).astype(np.float32)
        labels[i] = data["class"][i].astype(np.int16)

    

    normal_idx = np.argwhere(labels == -1)[:, 0]
    fraud_idx = np.argwhere(labels == 1)[:, 0]

    normal_features = features[normal_idx]
    fraud_features = features[fraud_idx]

    ell = 5000
    train_data = normal_features[:ell]

    # n = 1000
    # m0 = 100
    # m1 = 100
    # calibration_data = normal_features[ell:ell+n]
    # test_data = np.concatenate((normal_features[ell+n:ell+n+m0], fraud_features[:m1]), axis=0)

    mod = IsolationForest()
    mod.fit(train_data)
    normal_scores = mod.score_samples(normal_features[ell:])
    fraud_scores = mod.score_samples(fraud_features)
    print(np.mean(normal_scores), np.mean(fraud_scores))

    np.savetxt("IF_normal_scores.csv", normal_scores, delimiter=",", fmt="%.6g")
    np.savetxt("IF_fraud_scores.csv", fraud_scores, delimiter=",", fmt="%.6g")

    # mod = OneClassSVM()
    # mod.fit(train_data)
    # normal_scores = mod.score_samples(normal_features[ell:])
    # fraud_scores = mod.score_samples(fraud_features)
    # print(np.mean(normal_scores), np.mean(fraud_scores))

    # plt.hist(normal_scores, color="tab:red", alpha=0.5)
    # plt.hist(fraud_scores, color="tab:blue", alpha=0.5)
    # plt.show()