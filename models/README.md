# Trained models of `PBD_NN()`

This folder holds the trained neural networks that `PBD_NN()` uses to estimate the rates of the protracted birth-death model from one reconstructed tree. They are **not** part of the R package (the folder is listed in `.Rbuildignore`, so `R CMD build` leaves it out), because each file is about 4.6 MB and a package on CRAN must be small. Download a model once from R:

```r
library(PBD)
pbd_nn_download_model("full")         # or "equal_b"
```

The function asks where to save the file (or use `dest =` or `options(PBD.model_dir = "<folder>")`), checks the file against the checksum that is stored in the package, and only then keeps it. `PBD_NN()` finds a downloaded model by itself when it is in the folder of the option `PBD.model_dir` or in the user data folder of R.

## The files

| file | model | size (bytes) | md5 |
|---|---|---|---|
| `PBD_NN_full_v2.rds` | `type = "full"`: b_g, b_i, lambda, mu_g, mu_i | 4,775,856 | `4c35548f7be716c5d00b6a0c0e667f49` |
| `PBD_NN_equal_b_v2.rds` | `type = "equal_b"`: b (= b_g = b_i), lambda, mu_g, mu_i | 4,561,464 | `ab6504f8e19b88baa1e7f00833bae0be` |
| `PBD_NN_full_v1.rds` | `type = "full"` (version 1) | 4,765,492 | `0f41373f3cf138a5cdb1fda3e27ecea4` |
| `PBD_NN_equal_b_v1.rds` | `type = "equal_b"` (version 1) | 4,553,424 | `53467fef44f562c44eac9ca4fb592ea3` |

`pbd_nn_download_model()` gives version 2 unless you ask for `version = "v1"`, and `PBD_NN()` uses the newest version that it finds in your folder.

`MD5SUMS` holds the same checksums; check a file by hand with `md5sum -c MD5SUMS` (Linux, macOS) or `tools::md5sum()` in R. **Do not change or recompress these files**: the package accepts a file only if its checksum is the stored one.

## What the version 2 models are

* Trained on 20 million simulated trees per model, with 10 to 1,000 tips, using PBD 1.8.1 and treestats 1.71.13; an ensemble of 5 networks per model (the same design as version 1), 40 passes over the data (the lowest validation loss was at the last pass, or the one before); made on Habrok on 2026-12-15 and 16 (`training/README.md`, section 1). The files are byte for byte the files `PBD_NN_<type>_production.rds` of that run.
* Simulator: `pbd_sim_fast()` of PBD 1.8, whose number of lineages is not limited except by an emergency brake at 30 million living lineages, and whose early stops do not change which trees are accepted.
* Prior: lognormal, per crown age, independent; the central 95% interval is **0.1 to 100** for the speciation-initiation rates (`b_g`, `b_i`, `b`), **0.001 to 100** for the completion rate `lambda`, and 0.01 to 10 for the extinction rates `mu_g` and `mu_i`.
* Validation (20,000 held-out trees per model; `training/results_v2/report.md`): the credible intervals have their nominal coverage (89.6 to 91.0% for the 90% intervals); rank statistics of the equal_b network are all below the 95% limit (9 df, 16.9), those of the full network above it for b_i (22.5), mu_g (30.4), mu_i (49.8) and the duration of speciation (62.3), with good coverage. Mean absolute error of log10 (posterior median), equal_b network: b 0.088, lambda 0.27, duration of speciation 0.13; full network: b_g 0.33, b_i 0.25, lambda 0.29, duration of speciation 0.16; the extinction rates stay close to the prior (90% intervals about 79% as wide as the prior). Lambda is recovered down to 10^-4 per crown age. For the full network, P(b_i > b_g) has a Brier score of 0.142; on 21.7% of the trees it is above 0.95 or below 0.05, and then right in 99.1%.
* Against maximum likelihood (`pbd_ML()`, 2,000 trees of the equal_b model): mean absolute error of log10, ML against the equal_b network, b 0.30 against 0.087, lambda 0.52 against 0.27, duration of speciation 0.18 against 0.13; the network is closer to the truth on 61% (b), 62% (lambda) and 63% (duration) of the trees.
* **One corner of the prior has too few training trees.** Where the initiation rate (`b_i`, or `b`) is above 15 and `lambda` below 0.003 per crown age, the number of incipient lineages explodes while few species complete; 0.07% of the draws (all but a few in that corner) were given up at the emergency brake. Re-simulating 500 of them per model with a limit of 200 million lineages showed that about 10 to 20% of the trees of that corner are missing, nearly all with `lambda` below 0.001 per crown age. On those trees the networks overestimate `lambda` by a factor of about 2 to 3 with too narrow intervals and underestimate `b_i` (or `b`) by about 10%; the mean duration of speciation stays reliable. `PBD_NN()` warns when more than 5% of the posterior lies in the corner (`training/README.md`, section 1.1; `training/results_v2/rerun_summary.txt`, `network_check.txt`). Per unit of time the corner is `lambda` below 0.003 divided by the crown age: for a clade of 10 million years, below 0.0003 per million years.

## What the version 1 models are

* Trained on 4 million simulated trees per model, with 10 to 500 tips, using PBD 1.7 and treestats 1.71.13; an ensemble of 5 networks per model, 150 passes over the data (the weights of the pass with the lowest validation loss are kept); made on Habrok on 2026-12-07. The files are byte for byte the files `PBD_NN_<type>_production.rds` of that run.
* Simulator: `pbd_sim_fast()`, the exact protracted process (the process of `pbd_sim()`), crown age 1; one random extant member represents every species; both crown lineages must have a representative.
* Input: the 69 summary statistics of `pbd_nn_features()` (all statistics of treestats, Janzen & Etienne 2024, except crown age and tree height); output: a mixture of 8 normal distributions for the logarithms of the rates (the posterior).
* Prior: lognormal, per crown age, independent; the central 95% interval is 1 to 100 for the speciation-initiation rates (`b_g`, `b_i`, `b`), 0.1 to 100 for the completion rate `lambda`, and 0.01 to 10 for the extinction rates `mu_g` and `mu_i`. The posterior is relative to this prior; `PBD_NN()` returns it in the element `prior`.
* How well they recover known rates (20,000 held-out trees per model) and how they compare with maximum likelihood (`pbd_ML()`, 2,000 trees of the `equal_b` model and 1,000 of the `full` model): `training/results_v1/report.md`. In short: the credible intervals have their nominal coverage (89.8 to 91.0% for the 90% intervals); the speciation-initiation and completion rates and the mean duration of speciation are well estimated, the extinction rates hardly (their intervals are about 80% as wide as the prior); on trees with equal initiation rates the `equal_b` network had smaller errors than maximum likelihood for `b`, `lambda` and the duration of speciation (median absolute error of log10: 0.061 against 0.111, 0.168 against 0.261, 0.084 against 0.115); for the extinction rates neither method recovers the truth (maximum likelihood often puts them at 0, the network stays near the prior).
* The scripts that made them (simulation, merge, training of the 5 members, model files, validation, maximum likelihood, report), with the settings, the random seeds and the commands to run them again on a Slurm cluster, are in the folder `training/`. Start with `training/README.md`. The scripts in that folder now make version 2; the scripts of version 1 are those of the commit `7f4fbde`.

## Adding a new version of a model

1. Save the new file here under the name `PBD_NN_<type>_v<n>.rds` (with a new number `n`; never replace a published file) and add its checksum to `MD5SUMS` and to the table above.
2. Add the two rows (full and equal_b) to the function `pbd_nn_models()` in `R/pbd_nn_download.R` of the package: the file name, the md5 checksum and the size in bytes (the column `ref` stays `"master"`).
3. Commit the files. No tag is needed. The package downloads a file from `https://raw.githubusercontent.com/rsetienne/PBD/master/models/<file>` and, if it is not found there (for example because the commit is only on `develop`), from `https://raw.githubusercontent.com/rsetienne/PBD/develop/models/<file>`. A file is kept only if its md5 checksum is the one stored in the package, so a branch that moves cannot give a wrong file.
