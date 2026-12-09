# How the version 1 models were made, and how to make them again

This folder holds the scripts that made the two files in the folder above (`PBD_NN_full_v1.rds` and `PBD_NN_equal_b_v1.rds`), their settings and random seeds, and the report of the run (`results_v1/`). The folder is not part of the R package (`models/` is listed in `.Rbuildignore`).

## 1. Short answer

There is no single script: the models were made by a chain of Slurm jobs on the Habrok cluster (simulate trees, merge them, train 5 networks per model, build the model files, check them, run maximum likelihood on check trees for the comparison, write a report). One command starts the whole chain for both models, `bash submit_nn.sh production`; it was run on 2026-12-07 with PBD 1.7. The step-by-step instructions (installation, a trial run, the production run, what to do when a job fails) are in **`README_HABROK.md`**.

## 2. The steps of the chain

All settings are in `config.sh` (`MODE=trial` is a tiny test, `MODE=pilot` a medium one, `MODE=production` the real run). The prior, the window of 10 to 500 tips and the limits of the simulation are in `prior_def.R`.

| step | scripts | what happens | production settings, and what was measured on 2026-12-07 |
|---|---|---|---|
| 1. Simulate | `nn_sim.sh`, `sim_task.R`, `prior_def.R` | For every draw the rates are drawn from the lognormal prior, a tree is simulated with `pbd_sim_fast()` (crown age 1, one random representative per species, both crown lineages represented), and kept if it has 10 to 500 tips; then its 69 summary statistics are computed. The seed of every tree is stored. | 101 tasks per model: tasks 0 to 99 keep 40,000 trees each (**4 million training trees per model**), task 100 keeps 20,000 **held-out check trees** with their branching times. Measured: 16 to 44 minutes per task, below 0.5 GB; 57 and 52 core-hours (full, equal_b). About 24% of the draws were accepted. |
| 2. Merge | `nn_merge.sh`, `merge_stream.R` | The pool files become `X.bin` (trees x 69 statistics) and `Z.bin` (trees x ln rates), plus the branching times and true rates of the check trees. | 2 minutes, 3.9 GB per model |
| 3. Train | `nn_train.sh`, `train_mdn.py` (PyTorch) | One member of the ensemble per job: 4 layers of 256 units, a mixture of 8 normal distributions (full covariance) for the ln rates; Adam, batch 1,024, learning rate falling in a straight line from 0.001 to 0 over 150 passes, gradient clip 10; the weights of the pass with the lowest validation loss (200,000 trees kept apart) are kept. | **5 members per model**, 4 cores each: 1.3 to 2.3 hours, 2.5 GB. The lowest validation loss was reached at pass 44 to 65 (full) and 56 to 102 (equal_b); after that the validation loss rose slowly while the training loss kept falling. |
| 4. Model file and checks | `nn_validate.sh`, `check_r_vs_torch.R`, `validate_prod.R` | The members are put into one model file with `PBD:::pbd_nn_build_model()`; the log density of the R code is compared with PyTorch (largest difference 1.0e-05 and 1.3e-05); the 20,000 check trees are scored with the code that users run. | 2 to 3 minutes, 1.1 GB |
| 5. Maximum likelihood | `nn_ml.sh`, `ml_task.R` | `pbd_ML()` with 4 free rates (b, mu_1, lambda_1, mu_2), conditioned on survival, two starts (the true rates, and a start that does not know them), on 2,000 check trees of the `equal_b` model and 1,000 of the `full` model (misspecified: b_g != b_i). | 150 jobs of 20 trees, 3 to 7 minutes each; 11 core-hours |
| 6. Report | `nn_report.sh`, `report_prod.R`, `collect_results.sh` | Tables and figures of the validation and of the comparison, and one results tarball. | |

In all, about 200 core-hours; the chain took a little over 3 hours (the first simulation task started at 14:24, the results were collected at 17:31).

`nn_validate.sh` copies the finished model file to `PBD_NN_<type>_production.rds`. The files in the folder above are those files, renamed `PBD_NN_<type>_v1.rds`; their checksums are in `../MD5SUMS`.

Random seeds, so that everything can be made again:

* **Trees.** Task `t` of a model uses the seeds `base + t * 1,000,000 + 1, 2, 3, ...`, with `base` = 100,000,000 for the full model and 400,000,000 for the equal_b model. Each stored tree keeps its seed; `set.seed(seed)`, `prior_draw()` and `pbd_sim_fast()` regenerate it. (Checked: trees regenerated from their seeds are identical to the stored ones, and the trial run on Habrok gave the same trees as the sandbox where the scripts were written.)
* **Members.** Member `k` (0 to 4) is trained with `torch.manual_seed(1000 + k)` and the same number for numpy; the numpy generator also decides which trees go to validation.

Software: R 4.5.1 (Habrok module `R/4.5.1-gfbf-2025a`), PBD 1.7, treestats 1.71.13, PyTorch 2.7.1 (module `PyTorch/2.7.1-foss-2024a-CUDA-12.6.0`, used on CPU; Python 3.12.3, numpy 1.26.4).

## 3. The results: `results_v1/`

* `report.md`: the validation of both networks (errors, width of the intervals, coverage, rank statistics, all also by number of tips; for the full network how well it tells whether b_i > b_g) and the comparison with maximum likelihood; `ml_vs_nn_equal_b.png` and `ml_vs_nn_full.png`: true against estimated rates; the csv files: the tables of the report, and two tables per tree, written by `report_prod.R` (added to the repository on 2026-12-08 for the vignette): `ml_vs_nn_equal_b.csv` (for the first 2,000 check trees of the equal_b model: seed, number of tips, the maximum likelihood fit and its status, and the log10 of the true rates and of the posterior medians of the equal_b network, all per crown age) and `full_network_on_equal_b_trees.csv` (the posterior medians of `b_g` and `b_i` of the full network on the same trees, log10, and whether their 90% intervals contain the true `b`).
* `val_full.log`, `val_equal_b.log`, `check_r_vs_torch_*.log`, `data_summary_*.txt`, `contents.txt`: the logs of the run.
* The complete results tarball of the run, `pbd_nn_production_results.tar.gz` (58.7 MB, md5 `022fbd9f9fb533f095d95829aa17f488`: all logs, training histories, the maximum likelihood fit of every tree, the per-tree tables and the pdf figures), is not in the repository. In the copies here, the user name in the path of the run folder is replaced by `$USER`; nothing else is changed.

## 4. The scripts as they were run

The run used the scripts in the folder `training/` of the commit `8b400d7` of the branch `develop`. In PBD 1.7.1 the folder was moved here (`models/training/`, as in the BDR package). Of the scripts only `install_PBD.sh` changed: it looks for the package two folders up instead of one (one line; two comments name the new folder). `README_HABROK.md` names the new folder and the published models, and gives the measured cost. `MD5SUMS` lists the checksum of every file in this folder.

## 5. To make the models again

Follow `README_HABROK.md`: install the package and its dependencies (`install_PBD.sh`), run the trial (`bash submit_nn.sh trial`), then the production run (`bash submit_nn.sh production`). The trees will be the same (same seeds); the trained weights can differ a little on another machine or with another PyTorch, because training adds numbers in single precision in an order that can differ (the trial on Habrok gave the same losses as the sandbox to the printed four decimals). To make an independent replicate, change `SEED_BASE_FULL` and `SEED_BASE_EQUAL_B` in `config.sh` (keep the largest seed below 2,147,483,647).
