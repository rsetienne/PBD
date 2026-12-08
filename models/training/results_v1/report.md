# PBD_NN: validation and comparison with maximum likelihood (2026-12-07 17:30)

Run folder: `/scratch/$USER/PBD_nn/training/run`. PBD 1.7, treestats 1.71.13.

## 1a. Network `full` on 20000 held-out check trees (4000000 training trees)

Held-out loss (mean -log q of the true ln rates): 5.084; members: 5.136, 5.134, 5.137, 5.137, 5.132.

Posterior median against the truth (log10 of the rates per crown age; durspec = mean duration of speciation), width of the 90% interval relative to the prior, and coverage of the central intervals:

| parameter | n | MAE_log10 | RMSE_log10 | bias_log10 | rel_width90 | cov50 | cov80 | cov90 | cov95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| b_g | 20000 | 0.217 | 0.306 | -0.0133 | 0.455 | 0.499 | 0.801 | 0.903 | 0.953 |
| b_i | 20000 | 0.179 | 0.260 | 0.0259 | 0.380 | 0.499 | 0.801 | 0.902 | 0.950 |
| lambda | 20000 | 0.235 | 0.338 | -0.0100 | 0.330 | 0.495 | 0.803 | 0.903 | 0.949 |
| mu_g | 20000 | 0.595 | 0.744 | -0.00209 | 0.811 | 0.501 | 0.804 | 0.902 | 0.949 |
| mu_i | 20000 | 0.605 | 0.755 | -0.0156 | 0.827 | 0.508 | 0.804 | 0.902 | 0.949 |
| durspec | 20000 | 0.154 | 0.247 | 0.0186 | NA | 0.508 | 0.813 | 0.910 | 0.956 |
| b_i_over_b_g | 20000 | 0.324 | 0.448 | 0.0211 | NA | 0.498 | 0.799 | 0.902 | 0.951 |

By number of tips (MAE of log10, coverage of the 90% interval):

| parameter | MAE 10-20 | MAE 21-50 | MAE 51-100 | MAE 101-200 | MAE 201-500 | cov90 10-20 | cov90 21-50 | cov90 51-100 | cov90 101-200 | cov90 201-500 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| b_g | 0.278 | 0.252 | 0.210 | 0.184 | 0.150 | 0.904 | 0.897 | 0.902 | 0.906 | 0.909 |
| b_i | 0.237 | 0.204 | 0.172 | 0.146 | 0.126 | 0.895 | 0.896 | 0.909 | 0.907 | 0.908 |
| lambda | 0.385 | 0.281 | 0.205 | 0.164 | 0.121 | 0.905 | 0.894 | 0.906 | 0.903 | 0.906 |
| mu_g | 0.625 | 0.597 | 0.593 | 0.574 | 0.581 | 0.895 | 0.900 | 0.902 | 0.907 | 0.906 |
| mu_i | 0.618 | 0.616 | 0.594 | 0.592 | 0.602 | 0.907 | 0.896 | 0.903 | 0.903 | 0.902 |
| durspec | 0.257 | 0.186 | 0.135 | 0.106 | 0.0739 | 0.908 | 0.906 | 0.916 | 0.912 | 0.910 |
| b_i_over_b_g | 0.415 | 0.373 | 0.321 | 0.275 | 0.223 | 0.897 | 0.896 | 0.901 | 0.905 | 0.911 |

Rank statistics (chi-square, 9 df, 95% limit 16.9): b_g 6.9, b_i 18.6, lambda 22.2, mu_g 45.9, mu_i 84.6, durspec 52.3, b_i_over_b_g 9.2.

Warning rates on the check trees: mahal 8e-04, outside_range 3e-04, share_outside_above_1pct 5e-05.

Is b_i > b_g? Brier score of the posterior probability 0.159 (0.25 without information); share of trees with P(b_i > b_g) above 0.95 or below 0.05: 0.145, of which correct: 0.987.

## 1b. Network `equal_b` on 20000 held-out check trees (4000000 training trees)

Held-out loss (mean -log q of the true ln rates): 3.889; members: 3.904, 3.901, 3.906, 3.905, 3.903.

Posterior median against the truth (log10 of the rates per crown age; durspec = mean duration of speciation), width of the 90% interval relative to the prior, and coverage of the central intervals:

| parameter | n | MAE_log10 | RMSE_log10 | bias_log10 | rel_width90 | cov50 | cov80 | cov90 | cov95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| b | 20000 | 0.0908 | 0.132 | -0.00835 | 0.191 | 0.499 | 0.800 | 0.899 | 0.949 |
| lambda | 20000 | 0.232 | 0.328 | -0.0122 | 0.324 | 0.499 | 0.802 | 0.900 | 0.952 |
| mu_g | 20000 | 0.586 | 0.734 | 0.0149 | 0.799 | 0.499 | 0.799 | 0.901 | 0.951 |
| mu_i | 20000 | 0.598 | 0.749 | 0.00463 | 0.816 | 0.507 | 0.797 | 0.898 | 0.948 |
| durspec | 20000 | 0.143 | 0.231 | 0.0259 | NA | 0.497 | 0.803 | 0.903 | 0.953 |

By number of tips (MAE of log10, coverage of the 90% interval):

| parameter | MAE 10-20 | MAE 21-50 | MAE 51-100 | MAE 101-200 | MAE 201-500 | cov90 10-20 | cov90 21-50 | cov90 51-100 | cov90 101-200 | cov90 201-500 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| b | 0.140 | 0.102 | 0.0757 | 0.0625 | 0.0487 | 0.897 | 0.900 | 0.910 | 0.892 | 0.895 |
| lambda | 0.370 | 0.265 | 0.198 | 0.148 | 0.109 | 0.895 | 0.901 | 0.902 | 0.900 | 0.901 |
| mu_g | 0.596 | 0.579 | 0.585 | 0.585 | 0.584 | 0.894 | 0.905 | 0.905 | 0.894 | 0.907 |
| mu_i | 0.613 | 0.601 | 0.581 | 0.594 | 0.594 | 0.892 | 0.899 | 0.906 | 0.890 | 0.903 |
| durspec | 0.237 | 0.163 | 0.122 | 0.0854 | 0.0609 | 0.898 | 0.906 | 0.896 | 0.912 | 0.905 |

Rank statistics (chi-square, 9 df, 95% limit 16.9): b 14, lambda 19.6, mu_g 5.7, mu_i 21.1, durspec 22.5.

Warning rates on the check trees: mahal 0.001, outside_range 3e-04, share_outside_above_1pct 0.

## 2. Maximum likelihood against the networks on 2000 check trees of the equal_b model (b_g = b_i)

ML converged on 1420 trees (71%), stopped at the iteration limit of pbd_ML (the estimate is the best point found) on 580, and failed on 0; median time per tree (two starts) 10.8 s. The start at the true rates gave the best likelihood on 49.9% of the trees. ML estimates at the edge: mu_g < 1e-4 in 38.4%, mu_i < 1e-4 in 21%, lambda > 1e5 in 0% of the trees.

Error of the estimates (log10 of the rates per crown age; for the networks the posterior median), on the trees where ML gave an estimate (converged or at the iteration limit):

| estimator | parameter | n | MAE_log10 | median_AE | RMSE_log10 | bias_log10 |
| --- | --- | --- | --- | --- | --- | --- |
| ML | b | 2000 | 0.426 | 0.111 | 0.841 | 0.378 |
| ML | lambda | 2000 | 0.550 | 0.261 | 0.905 | -0.233 |
| ML | mu_g | 2000 | 2.21 | 2.18 | 2.55 | -0.468 |
| ML | mu_i | 2000 | 1.84 | 1.53 | 2.31 | -0.0713 |
| ML | durspec | 2000 | 0.198 | 0.115 | 0.313 | -0.0650 |
| NN equal_b | b | 2000 | 0.0925 | 0.0609 | 0.140 | -0.00985 |
| NN equal_b | lambda | 2000 | 0.239 | 0.168 | 0.341 | -0.0101 |
| NN equal_b | mu_g | 2000 | 0.585 | 0.507 | 0.731 | 0.00113 |
| NN equal_b | mu_i | 2000 | 0.592 | 0.491 | 0.747 | -0.0151 |
| NN equal_b | durspec | 2000 | 0.150 | 0.0838 | 0.244 | 0.0253 |
| NN full (b_g) | b | 2000 | 0.166 | 0.133 | 0.216 | 0.0797 |
| NN full (b_g) | lambda | 2000 | 0.248 | 0.166 | 0.357 | -0.0760 |
| NN full (b_g) | mu_g | 2000 | 0.591 | 0.503 | 0.739 | 0.0500 |
| NN full (b_g) | mu_i | 2000 | 0.595 | 0.500 | 0.748 | 0.0162 |
| NN full (b_g) | durspec | 2000 | 0.160 | 0.0908 | 0.260 | 0.0674 |
| NN full (b_i) | b | 2000 | 0.129 | 0.0946 | 0.180 | -0.0272 |
| NN full (b_i) | lambda | 2000 | 0.248 | 0.166 | 0.357 | -0.0760 |
| NN full (b_i) | mu_g | 2000 | 0.591 | 0.503 | 0.739 | 0.0500 |
| NN full (b_i) | mu_i | 2000 | 0.595 | 0.500 | 0.748 | 0.0162 |
| NN full (b_i) | durspec | 2000 | 0.160 | 0.0908 | 0.260 | 0.0674 |

Only the trees on which ML converged:

| estimator | parameter | n | MAE_log10 | median_AE | RMSE_log10 | bias_log10 |
| --- | --- | --- | --- | --- | --- | --- |
| ML | b | 1420 | 0.255 | 0.0789 | 0.605 | 0.195 |
| ML | lambda | 1420 | 0.419 | 0.221 | 0.702 | -0.0657 |
| ML | mu_g | 1420 | 2.48 | 2.68 | 2.80 | -1.27 |
| ML | mu_i | 1420 | 1.84 | 1.50 | 2.32 | -0.539 |
| ML | durspec | 1420 | 0.200 | 0.109 | 0.324 | -0.0795 |
| NN equal_b | b | 1420 | 0.0933 | 0.0599 | 0.143 | -0.00863 |
| NN equal_b | lambda | 1420 | 0.246 | 0.173 | 0.352 | -0.0106 |
| NN equal_b | mu_g | 1420 | 0.576 | 0.493 | 0.721 | -0.00312 |
| NN equal_b | mu_i | 1420 | 0.592 | 0.491 | 0.745 | -0.0181 |
| NN equal_b | durspec | 1420 | 0.152 | 0.0851 | 0.251 | 0.0268 |
| NN full (b_g) | b | 1420 | 0.171 | 0.137 | 0.222 | 0.0851 |
| NN full (b_g) | lambda | 1420 | 0.256 | 0.172 | 0.369 | -0.0775 |
| NN full (b_g) | mu_g | 1420 | 0.581 | 0.489 | 0.728 | 0.0425 |
| NN full (b_g) | mu_i | 1420 | 0.596 | 0.491 | 0.747 | 0.0139 |
| NN full (b_g) | durspec | 1420 | 0.164 | 0.0905 | 0.267 | 0.0695 |
| NN full (b_i) | b | 1420 | 0.129 | 0.0939 | 0.181 | -0.0248 |
| NN full (b_i) | lambda | 1420 | 0.256 | 0.172 | 0.369 | -0.0775 |
| NN full (b_i) | mu_g | 1420 | 0.581 | 0.489 | 0.728 | 0.0425 |
| NN full (b_i) | mu_i | 1420 | 0.596 | 0.491 | 0.747 | 0.0139 |
| NN full (b_i) | durspec | 1420 | 0.164 | 0.0905 | 0.267 | 0.0695 |

Share of the trees (where ML gave an estimate) on which the equal_b network is closer to the truth than ML: b 0.669, lambda 0.662, mu_g 0.879, mu_i 0.793, durspec 0.624.

The full network on these trees (true b_g = b_i): the 90% interval of b_g contains the true b in 95.8% of the trees, that of b_i in 95.3%; median of log10(b_i / b_g) -0.133.

MAE of log10 by number of tips (trees where ML gave an estimate), ML against the equal_b network:

| tips | n | b.ML | b.NN | lambda.ML | lambda.NN | mu_g.ML | mu_g.NN | mu_i.ML | mu_i.NN | durspec.ML | durspec.NN |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 10-20 | 493 | 0.727 | 0.140 | 0.937 | 0.386 | 2.26 | 0.603 | 2.19 | 0.626 | 0.320 | 0.257 |
| 21-50 | 492 | 0.520 | 0.104 | 0.660 | 0.272 | 2.18 | 0.570 | 2.06 | 0.562 | 0.221 | 0.165 |
| 51-100 | 340 | 0.351 | 0.0792 | 0.447 | 0.201 | 2.18 | 0.572 | 1.80 | 0.625 | 0.166 | 0.121 |
| 101-200 | 302 | 0.205 | 0.0641 | 0.275 | 0.145 | 2.16 | 0.606 | 1.63 | 0.574 | 0.130 | 0.0874 |
| 201-500 | 373 | 0.149 | 0.0494 | 0.211 | 0.111 | 2.24 | 0.574 | 1.31 | 0.569 | 0.0908 | 0.0625 |

Figure: `ml_vs_nn_equal_b.pdf` (true against estimated, log10; rows: ML, equal_b network, full network).

## 3. The full model's check trees (b_g != b_i): ML with b_g = b_i (misspecified) against the full network, 1000 trees

ML converged on 70% of the trees, stopped at the iteration limit on 30% and failed on 0%. Spearman correlation of the ML estimate of b with the true b_g: 0.094, with the true b_i: 0.213.

Errors on the trees where ML gave an estimate:

| estimator | parameter | n | MAE_log10 | median_AE | RMSE_log10 | bias_log10 |
| --- | --- | --- | --- | --- | --- | --- |
| ML (b_g = b_i, misspecified) | lambda | 1000 | 0.588 | 0.303 | 0.928 | -0.184 |
| ML (b_g = b_i, misspecified) | mu_g | 1000 | 2.16 | 2.09 | 2.51 | -0.371 |
| ML (b_g = b_i, misspecified) | mu_i | 1000 | 1.93 | 1.69 | 2.37 | -0.111 |
| ML (b_g = b_i, misspecified) | durspec | 1000 | 0.232 | 0.150 | 0.339 | -0.122 |
| NN full | lambda | 1000 | 0.227 | 0.153 | 0.319 | -0.0189 |
| NN full | mu_g | 1000 | 0.580 | 0.478 | 0.729 | -0.0428 |
| NN full | mu_i | 1000 | 0.618 | 0.544 | 0.760 | -0.00709 |
| NN full | durspec | 1000 | 0.142 | 0.0867 | 0.222 | 0.0238 |

Figure: `ml_vs_nn_full.pdf`.

