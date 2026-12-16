# PBD_NN: validation and comparison with maximum likelihood (2026-12-16 11:47)

Run folder: `/scratch/$USER/PBD_nn/models/training/run_v2`. PBD 1.8.1, treestats 1.71.13.

## 1a. Network `full` on 20000 held-out check trees (20000000 training trees)

Held-out loss (mean -log q of the true ln rates): 5.505; members: 5.542, 5.546, 5.545, 5.541, 5.537.

Posterior median against the truth (log10 of the rates per crown age; durspec = mean duration of speciation), width of the 90% interval relative to the prior, and coverage of the central intervals:

| parameter | n | MAE_log10 | RMSE_log10 | bias_log10 | rel_width90 | cov50 | cov80 | cov90 | cov95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| b_g | 20000 | 0.326 | 0.473 | 0.0158 | 0.456 | 0.502 | 0.806 | 0.907 | 0.954 |
| b_i | 20000 | 0.252 | 0.402 | 0.0540 | 0.356 | 0.495 | 0.803 | 0.903 | 0.952 |
| lambda | 20000 | 0.288 | 0.433 | -0.0182 | 0.241 | 0.498 | 0.799 | 0.897 | 0.949 |
| mu_g | 20000 | 0.571 | 0.718 | 0.00132 | 0.782 | 0.505 | 0.801 | 0.901 | 0.949 |
| mu_i | 20000 | 0.578 | 0.720 | -0.00114 | 0.781 | 0.498 | 0.799 | 0.899 | 0.948 |
| durspec | 20000 | 0.158 | 0.295 | 0.0251 | NA | 0.521 | 0.817 | 0.910 | 0.958 |
| b_i_over_b_g | 20000 | 0.502 | 0.695 | 0.0101 | NA | 0.503 | 0.807 | 0.906 | 0.953 |

By number of tips (MAE of log10, coverage of the 90% interval):

| parameter | MAE 10-20 | MAE 21-50 | MAE 51-100 | MAE 101-200 | MAE 201-500 | MAE 501-1000 | cov90 10-20 | cov90 21-50 | cov90 51-100 | cov90 101-200 | cov90 201-500 | cov90 501-1000 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| b_g | 0.416 | 0.350 | 0.305 | 0.265 | 0.246 | 0.209 | 0.907 | 0.905 | 0.908 | 0.901 | 0.908 | 0.913 |
| b_i | 0.332 | 0.280 | 0.226 | 0.210 | 0.171 | 0.134 | 0.907 | 0.907 | 0.899 | 0.894 | 0.899 | 0.907 |
| lambda | 0.470 | 0.324 | 0.226 | 0.173 | 0.130 | 0.0986 | 0.897 | 0.896 | 0.903 | 0.896 | 0.893 | 0.901 |
| mu_g | 0.581 | 0.581 | 0.580 | 0.564 | 0.553 | 0.541 | 0.900 | 0.900 | 0.895 | 0.907 | 0.909 | 0.904 |
| mu_i | 0.576 | 0.583 | 0.579 | 0.586 | 0.565 | 0.580 | 0.904 | 0.902 | 0.900 | 0.886 | 0.901 | 0.893 |
| durspec | 0.258 | 0.181 | 0.124 | 0.0955 | 0.0663 | 0.0488 | 0.907 | 0.906 | 0.923 | 0.908 | 0.909 | 0.917 |
| b_i_over_b_g | 0.650 | 0.543 | 0.463 | 0.416 | 0.365 | 0.299 | 0.904 | 0.904 | 0.906 | 0.905 | 0.911 | 0.916 |

Rank statistics (chi-square, 9 df, 95% limit 16.9): b_g 13, b_i 22.5, lambda 13.2, mu_g 30.4, mu_i 49.8, durspec 62.3, b_i_over_b_g 16.7.

Warning rates on the check trees: mahal 9e-04, outside_range 1e-04, share_outside_above_1pct 0.

Is b_i > b_g? Brier score of the posterior probability 0.142 (0.25 without information); share of trees with P(b_i > b_g) above 0.95 or below 0.05: 0.217, of which correct: 0.991.

## 1b. Network `equal_b` on 20000 held-out check trees (20000000 training trees)

Held-out loss (mean -log q of the true ln rates): 3.732; members: 3.743, 3.744, 3.742, 3.744, 3.744.

Posterior median against the truth (log10 of the rates per crown age; durspec = mean duration of speciation), width of the 90% interval relative to the prior, and coverage of the central intervals:

| parameter | n | MAE_log10 | RMSE_log10 | bias_log10 | rel_width90 | cov50 | cov80 | cov90 | cov95 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| b | 20000 | 0.0883 | 0.132 | -0.00546 | 0.122 | 0.500 | 0.796 | 0.896 | 0.947 |
| lambda | 20000 | 0.272 | 0.404 | -0.0170 | 0.227 | 0.496 | 0.801 | 0.899 | 0.950 |
| mu_g | 20000 | 0.585 | 0.734 | -0.00160 | 0.795 | 0.495 | 0.797 | 0.898 | 0.947 |
| mu_i | 20000 | 0.575 | 0.718 | 0.00781 | 0.790 | 0.501 | 0.804 | 0.902 | 0.947 |
| durspec | 20000 | 0.132 | 0.267 | 0.0344 | NA | 0.503 | 0.805 | 0.904 | 0.954 |

By number of tips (MAE of log10, coverage of the 90% interval):

| parameter | MAE 10-20 | MAE 21-50 | MAE 51-100 | MAE 101-200 | MAE 201-500 | MAE 501-1000 | cov90 10-20 | cov90 21-50 | cov90 51-100 | cov90 101-200 | cov90 201-500 | cov90 501-1000 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| b | 0.142 | 0.0966 | 0.0674 | 0.0561 | 0.0438 | 0.0342 | 0.898 | 0.891 | 0.902 | 0.890 | 0.896 | 0.902 |
| lambda | 0.445 | 0.310 | 0.210 | 0.161 | 0.118 | 0.0831 | 0.899 | 0.893 | 0.906 | 0.905 | 0.896 | 0.896 |
| mu_g | 0.590 | 0.584 | 0.578 | 0.581 | 0.587 | 0.589 | 0.897 | 0.897 | 0.908 | 0.897 | 0.892 | 0.897 |
| mu_i | 0.575 | 0.577 | 0.579 | 0.572 | 0.585 | 0.552 | 0.906 | 0.901 | 0.897 | 0.899 | 0.892 | 0.916 |
| durspec | 0.223 | 0.151 | 0.100 | 0.0754 | 0.0512 | 0.0345 | 0.906 | 0.899 | 0.906 | 0.917 | 0.898 | 0.903 |

Rank statistics (chi-square, 9 df, 95% limit 16.9): b 13.3, lambda 12.8, mu_g 9.1, mu_i 14.2, durspec 16.6.

Warning rates on the check trees: mahal 0.00075, outside_range 3e-04, share_outside_above_1pct 0.

## 2. Maximum likelihood against the networks on 2000 check trees of the equal_b model (b_g = b_i)

ML converged on 1486 trees (74.3%), stopped at the iteration limit of pbd_ML (the estimate is the best point found) on 514, and failed on 0; median time per tree (two starts) 8.7 s. The start at the true rates gave the best likelihood on 51.7% of the trees. ML estimates at the edge: mu_g < 1e-4 in 44.5%, mu_i < 1e-4 in 21.7%, lambda > 1e5 in 0% of the trees.

Error of the estimates (log10 of the rates per crown age; for the networks the posterior median), on the trees where ML gave an estimate (converged or at the iteration limit):

| estimator | parameter | n | MAE_log10 | median_AE | RMSE_log10 | bias_log10 |
| --- | --- | --- | --- | --- | --- | --- |
| ML | b | 2000 | 0.303 | 0.0866 | 0.674 | 0.264 |
| ML | lambda | 2000 | 0.515 | 0.268 | 0.836 | -0.103 |
| ML | mu_g | 2000 | 2.44 | 2.55 | 2.74 | -0.621 |
| ML | mu_i | 2000 | 1.71 | 1.31 | 2.19 | -0.300 |
| ML | durspec | 2000 | 0.184 | 0.0880 | 0.323 | -0.0526 |
| NN equal_b | b | 2000 | 0.0874 | 0.0579 | 0.128 | -0.0000900 |
| NN equal_b | lambda | 2000 | 0.271 | 0.178 | 0.400 | -0.0226 |
| NN equal_b | mu_g | 2000 | 0.582 | 0.511 | 0.726 | 0.0296 |
| NN equal_b | mu_i | 2000 | 0.566 | 0.478 | 0.709 | 0.0163 |
| NN equal_b | durspec | 2000 | 0.132 | 0.0474 | 0.265 | 0.0371 |
| NN full (b_g) | b | 2000 | 0.247 | 0.187 | 0.327 | -0.0433 |
| NN full (b_g) | lambda | 2000 | 0.281 | 0.187 | 0.411 | -0.0473 |
| NN full (b_g) | mu_g | 2000 | 0.591 | 0.509 | 0.736 | 0.0604 |
| NN full (b_g) | mu_i | 2000 | 0.566 | 0.481 | 0.708 | 0.00962 |
| NN full (b_g) | durspec | 2000 | 0.143 | 0.0561 | 0.278 | 0.0659 |
| NN full (b_i) | b | 2000 | 0.166 | 0.104 | 0.240 | -0.106 |
| NN full (b_i) | lambda | 2000 | 0.281 | 0.187 | 0.411 | -0.0473 |
| NN full (b_i) | mu_g | 2000 | 0.591 | 0.509 | 0.736 | 0.0604 |
| NN full (b_i) | mu_i | 2000 | 0.566 | 0.481 | 0.708 | 0.00962 |
| NN full (b_i) | durspec | 2000 | 0.143 | 0.0561 | 0.278 | 0.0659 |

Only the trees on which ML converged:

| estimator | parameter | n | MAE_log10 | median_AE | RMSE_log10 | bias_log10 |
| --- | --- | --- | --- | --- | --- | --- |
| ML | b | 1486 | 0.189 | 0.0668 | 0.483 | 0.141 |
| ML | lambda | 1486 | 0.399 | 0.222 | 0.665 | -0.0394 |
| ML | mu_g | 1486 | 2.64 | 2.84 | 2.92 | -1.46 |
| ML | mu_i | 1486 | 1.70 | 1.27 | 2.18 | -0.619 |
| ML | durspec | 1486 | 0.166 | 0.0687 | 0.308 | -0.0489 |
| NN equal_b | b | 1486 | 0.0893 | 0.0581 | 0.131 | 0.00299 |
| NN equal_b | lambda | 1486 | 0.278 | 0.186 | 0.404 | -0.0317 |
| NN equal_b | mu_g | 1486 | 0.576 | 0.509 | 0.714 | 0.0183 |
| NN equal_b | mu_i | 1486 | 0.560 | 0.476 | 0.699 | 0.00957 |
| NN equal_b | durspec | 1486 | 0.134 | 0.0474 | 0.265 | 0.0400 |
| NN full (b_g) | b | 1486 | 0.265 | 0.201 | 0.349 | -0.0697 |
| NN full (b_g) | lambda | 1486 | 0.290 | 0.195 | 0.417 | -0.0553 |
| NN full (b_g) | mu_g | 1486 | 0.583 | 0.512 | 0.723 | 0.0473 |
| NN full (b_g) | mu_i | 1486 | 0.559 | 0.479 | 0.697 | 0.00221 |
| NN full (b_g) | durspec | 1486 | 0.146 | 0.0572 | 0.278 | 0.0668 |
| NN full (b_i) | b | 1486 | 0.162 | 0.105 | 0.233 | -0.0970 |
| NN full (b_i) | lambda | 1486 | 0.290 | 0.195 | 0.417 | -0.0553 |
| NN full (b_i) | mu_g | 1486 | 0.583 | 0.512 | 0.723 | 0.0473 |
| NN full (b_i) | mu_i | 1486 | 0.559 | 0.479 | 0.697 | 0.00221 |
| NN full (b_i) | durspec | 1486 | 0.146 | 0.0572 | 0.278 | 0.0668 |

Share of the trees (where ML gave an estimate) on which the equal_b network is closer to the truth than ML: b 0.614, lambda 0.623, mu_g 0.898, mu_i 0.77, durspec 0.625.

The full network on these trees (true b_g = b_i): the 90% interval of b_g contains the true b in 95.1% of the trees, that of b_i in 92.7%; median of log10(b_i / b_g) -0.109.

MAE of log10 by number of tips (trees where ML gave an estimate), ML against the equal_b network:

| tips | n | b.ML | b.NN | lambda.ML | lambda.NN | mu_g.ML | mu_g.NN | mu_i.ML | mu_i.NN | durspec.ML | durspec.NN |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 10-20 | 587 | 0.521 | 0.135 | 0.812 | 0.440 | 2.52 | 0.599 | 1.89 | 0.559 | 0.280 | 0.227 |
| 21-50 | 468 | 0.353 | 0.101 | 0.591 | 0.309 | 2.45 | 0.587 | 1.84 | 0.582 | 0.208 | 0.151 |
| 51-100 | 278 | 0.222 | 0.0644 | 0.402 | 0.194 | 2.36 | 0.568 | 1.69 | 0.612 | 0.149 | 0.0843 |
| 101-200 | 227 | 0.158 | 0.0583 | 0.290 | 0.166 | 2.50 | 0.605 | 1.55 | 0.540 | 0.118 | 0.0699 |
| 201-500 | 261 | 0.0902 | 0.0446 | 0.244 | 0.122 | 2.32 | 0.528 | 1.44 | 0.556 | 0.0934 | 0.0514 |
| 501-1000 | 179 | 0.0763 | 0.0305 | 0.204 | 0.0845 | 2.36 | 0.591 | 1.40 | 0.528 | 0.0748 | 0.0384 |

Figure: `ml_vs_nn_equal_b.pdf` (true against estimated, log10; rows: ML, equal_b network, full network).

## 3. The full model's check trees (b_g != b_i): ML with b_g = b_i (misspecified) against the full network, 1000 trees

ML converged on 77.1% of the trees, stopped at the iteration limit on 22.9% and failed on 0%. Spearman correlation of the ML estimate of b with the true b_g: -0.042, with the true b_i: 0.349.

Errors on the trees where ML gave an estimate:

| estimator | parameter | n | MAE_log10 | median_AE | RMSE_log10 | bias_log10 |
| --- | --- | --- | --- | --- | --- | --- |
| ML (b_g = b_i, misspecified) | lambda | 1000 | 0.561 | 0.329 | 0.863 | -0.0597 |
| ML (b_g = b_i, misspecified) | mu_g | 1000 | 2.53 | 2.59 | 2.82 | -0.855 |
| ML (b_g = b_i, misspecified) | mu_i | 1000 | 1.73 | 1.35 | 2.19 | -0.200 |
| ML (b_g = b_i, misspecified) | durspec | 1000 | 0.263 | 0.158 | 0.403 | -0.135 |
| NN full | lambda | 1000 | 0.304 | 0.190 | 0.464 | -0.0134 |
| NN full | mu_g | 1000 | 0.584 | 0.488 | 0.731 | -0.000705 |
| NN full | mu_i | 1000 | 0.602 | 0.536 | 0.744 | 0.00609 |
| NN full | durspec | 1000 | 0.168 | 0.0762 | 0.316 | 0.0256 |

Figure: `ml_vs_nn_full.pdf`.

