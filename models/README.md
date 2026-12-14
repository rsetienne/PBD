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
| `PBD_NN_full_v1.rds` | `type = "full"`: b_g, b_i, lambda, mu_g, mu_i | 4,765,492 | `0f41373f3cf138a5cdb1fda3e27ecea4` |
| `PBD_NN_equal_b_v1.rds` | `type = "equal_b"`: b (= b_g = b_i), lambda, mu_g, mu_i | 4,553,424 | `53467fef44f562c44eac9ca4fb592ea3` |

`MD5SUMS` holds the same checksums; check a file by hand with `md5sum -c MD5SUMS` (Linux, macOS) or `tools::md5sum()` in R. **Do not change or recompress these files**: the package accepts a file only if its checksum is the stored one.

## What the version 1 models are

* Trained on 4 million simulated trees per model, with 10 to 500 tips, using PBD 1.7 and treestats 1.71.13; an ensemble of 5 networks per model, 150 passes over the data (the weights of the pass with the lowest validation loss are kept); made on Habrok on 2026-12-07. The files are byte for byte the files `PBD_NN_<type>_production.rds` of that run.
* Simulator: `pbd_sim_fast()`, the exact protracted process (the process of `pbd_sim()`), crown age 1; one random extant member represents every species; both crown lineages must have a representative.
* Input: the 69 summary statistics of `pbd_nn_features()` (all statistics of treestats, Janzen & Etienne 2024, except crown age and tree height); output: a mixture of 8 normal distributions for the logarithms of the rates (the posterior).
* Prior: lognormal, per crown age, independent; the central 95% interval is 1 to 100 for the speciation-initiation rates (`b_g`, `b_i`, `b`), 0.1 to 100 for the completion rate `lambda`, and 0.01 to 10 for the extinction rates `mu_g` and `mu_i`. The posterior is relative to this prior; `PBD_NN()` returns it in the element `prior`.
* How well they recover known rates (20,000 held-out trees per model) and how they compare with maximum likelihood (`pbd_ML()`, 2,000 trees of the `equal_b` model and 1,000 of the `full` model): `training/results_v1/report.md`. In short: the credible intervals have their nominal coverage (89.8 to 91.0% for the 90% intervals); the speciation-initiation and completion rates and the mean duration of speciation are well estimated, the extinction rates hardly (their intervals are about 80% as wide as the prior); on trees with equal initiation rates the `equal_b` network had smaller errors than maximum likelihood for `b`, `lambda` and the duration of speciation (median absolute error of log10: 0.061 against 0.111, 0.168 against 0.261, 0.084 against 0.115); for the extinction rates neither method recovers the truth (maximum likelihood often puts them at 0, the network stays near the prior).
* The scripts that made them (simulation, merge, training of the 5 members, model files, validation, maximum likelihood, report), with the settings, the random seeds and the commands to run them again on a Slurm cluster, are in the folder `training/`. Start with `training/README.md`. Since PBD 1.8 these scripts make version 2 (prior of the initiation rates from 0.1 and of `lambda` from 0.001, trees of 10 to 1,000 tips, 20 million trees per model; not yet run); the scripts of version 1 are those of the commit `7f4fbde`.

## Adding a new version of a model

1. Save the new file here under the name `PBD_NN_<type>_v<n>.rds` (with a new number `n`; never replace a published file) and add its checksum to `MD5SUMS` and to the table above.
2. Add the two rows (full and equal_b) to the function `pbd_nn_models()` in `R/pbd_nn_download.R` of the package: the file name, the md5 checksum and the size in bytes (the column `ref` stays `"master"`).
3. Commit the files. No tag is needed. The package downloads a file from `https://raw.githubusercontent.com/rsetienne/PBD/master/models/<file>` and, if it is not found there (for example because the commit is only on `develop`), from `https://raw.githubusercontent.com/rsetienne/PBD/develop/models/<file>`. A file is kept only if its md5 checksum is the one stored in the package, so a branch that moves cannot give a wrong file.
