# Training the PBD_NN networks on Habrok, and the comparison with maximum likelihood

Written 2026-11-30 for PBD 1.7 (in PBD 1.7.1 the folder was moved from `training/` to `models/training/`, as in the BDR package). This folder (`models/training/` of the PBD repository; not part of the R package: `models/` is in `.Rbuildignore`) holds the scripts that

1. simulate trees of the protracted birth-death model with `pbd_sim_fast()` (the exact process of `pbd_sim()`, in C++), for two models:
   * **`full`**: 5 rates, `b_g` and `b_i` (speciation initiation of good and of incipient species, independent), `lambda` (completion), `mu_g`, `mu_i`;
   * **`equal_b`**: 4 rates, `b = b_g = b_i`, `lambda`, `mu_g`, `mu_i`: the model of `pbd_loglik()` / `pbd_ML()`;
2. compute the summary statistics of every tree (`pbd_nn_features()`: the 69 statistics of the package **treestats** of Janzen & Etienne, all of `treestats::calc_all_stats()` except crown age and tree height, for the tree scaled to crown age 1);
3. train an ensemble of 5 mixture density networks per model (PyTorch; the same design as `BDR_NN` of the BDR package);
4. build the model files `PBD_NN_full_production.rds` and `PBD_NN_equal_b_production.rds` for `PBD_NN()` and check them on 20,000 held-out trees per model;
5. run maximum likelihood (`pbd_ML`, all 4 rates free) on 2,000 held-out trees of the `equal_b` model (where the likelihood is the right model) and on 1,000 of the `full` model (where it is misspecified), and compare it with both networks on the same trees;
6. write a report (`run/report/report.md`, tables as csv, figures) and one results tarball.

Everything is started with one command (`bash submit_nn.sh production`), after a small trial run.

## 1. What is simulated (the prior and the conditioning)

All settings are in `config.sh` (sizes, times, seeds) and `prior_def.R` (prior and window). Every rate is per crown age (the trees are simulated with crown age 1; `PBD_NN()` scales the user's tree to crown age 1 and converts the rates back). Each rate has a lognormal prior, independent of the others, with the central 95% interval

| rate | 95% interval of the prior (per crown age) |
|---|---|
| `b_g`, `b_i` (full) or `b` (equal_b) | 1 to 100 |
| `lambda` | 0.1 to 100 |
| `mu_g`, `mu_i` | 0.01 to 10 |

The process starts at the crown with a good species and an incipient daughter of it (as `pbd_sim()`). Every extant species is represented by one **random** extant member (`SAMPLING` in `prior_def.R`); a tree is kept only if both crown lineages have a representative (so the root is the crown) and if it has **10 to 500 tips**. A simulation is stopped when more than 1,000 species or 200,000 lineages are alive (checked: such draws do not end in the window). The seed of every tree is stored, so every tree can be regenerated (`set.seed(seed)`, the prior draw, `pbd_sim_fast()`).

`pbd_sim_fast()` was checked against `pbd_sim()`: for 299 random settings the tree of the chosen representatives is identical (topology and branch lengths) to the tree that `pbd_sim()`'s own code makes of the same lineages, and for 4 parameter sets the distributions (number of species, lineages, tree length, share of trees that lose the crown) agree (500 + 500 simulations each, Kolmogorov-Smirnov p > 0.19).

## 2. Once: get the files and install the package

The scripts run inside a checkout of the whole repository on `/scratch` (they write their results into this folder; `.gitignore` keeps them out of git). Either clone the branch with these changes, or copy the repository tarball that you received:

```
cd /scratch/$USER
git clone -b <branch> https://github.com/rsetienne/PBD.git PBD_nn        # or: tar xzf PBD_repo.tar.gz && mv PBD PBD_nn
cd PBD_nn/models/training
srun --time=01:00:00 --cpus-per-task=2 --mem=4GB --pty bash             # an interactive node: R packages are compiled
bash install_PBD.sh          # installs the CRAN packages (DDD, treestats, ...) and PBD from this repository into $HOME/R/PBD_lib_R451; ends with check_PBD.R
bash check_environment.sh    # the R and PyTorch modules; every line should say OK (the first import of PyTorch can take minutes)
exit
```

* `install_PBD.sh` must end with `OK: the package fits these scripts.` If it says `WRONG`, do not submit anything; the line above says what differs.
* The modules are named at the top of `config.sh` (`R/4.5.1-gfbf-2025a` and `PyTorch/2.7.1-foss-2024a-CUDA-12.6.0`, the modules of the BDR run of November 2026); `module spider R` and `module spider PyTorch` show what exists today. The R library is `$HOME/R/PBD_lib_R451` (`PBD_LIB` in `config.sh`).
* If the installation of `nloptr` (needed by treestats) fails because CMake is missing: `module load CMake` (see `module spider CMake`) after `module load R/...`, and run `bash install_PBD.sh` again.
* Start every script with `bash`. A file with Windows line endings fails with `$'\r': command not found` (`.gitattributes` prevents this for a git checkout).

## 3. A small run first (about 15 minutes)

```
bash submit_nn.sh trial      # the whole chain with tiny sizes: 3,000 training trees per model, 3 passes, 1 member, 6 + 4 maximum likelihood fits
bash status_nn.sh trial      # how far it is; also: squeue --me
```

When `status_nn.sh trial` says `report: done`, look at

* `trial/check_r_vs_torch_full.log` and `..._equal_b.log`: the log density of R and of PyTorch must agree (difference below 1e-4; on the sandbox 5e-07);
* `trial/val_full.log`, `trial/val_equal_b.log`: tables of the validation (a trial network is not a good network: coverage and errors are only a test of the scripts);
* `trial/report/report.md`: the report, with the maximum likelihood comparison;
* `logs/`: the log of every job (`nn_sim_...`, `nn_merge_...`, `nn_train_...`, `nn_val_...`, `nn_ml_...`, `nn_report_...`).

In the sandbox where the scripts were written (no Slurm; `run_local.sh` runs the same scripts one after the other) the trial took about 20 minutes on 2 cores.

Optionally, a medium test: `bash submit_nn.sh pilot` (folder `pilot/`: 40,000 training trees per model, 3 members of 40 passes, 300 maximum likelihood fits; about 3 core-hours of simulation and 1 of maximum likelihood). Section 5 shows what it gave in the sandbox.

## 4. The real run

```
bash submit_nn.sh production
bash status_nn.sh production       # again and again
```

It submits, for each model: 101 simulation tasks (tasks 0 to 99: 40,000 training trees each, **4 million per model**; task 100: 20,000 check trees with their branching times), the merge, 5 training jobs (4 cores, 150 passes), the validation, and the maximum likelihood array (2,000 trees of `equal_b` in 100 jobs, 1,000 of `full` in 50 jobs, which start right after the merge and run next to the training); at the end one report job that also collects everything into `pbd_nn_production_results.tar.gz`.

Expected cost (from the times measured in the sandbox, 2 cores, and from the BDR run for the training):

| step | time |
|---|---|
| simulation | about 0.14 s per accepted tree (95% of it the treestats statistics; 0.9 s for a tree of 500 tips): 1.5 to 2 h per task, about 160 core-hours per model |
| merge | a few minutes, below 8 GB |
| training | about 40 to 70 s per pass of 4 million trees on 4 cores: 2 to 3 h per member; 10 members |
| validation | 20,000 trees x 1,000 posterior draws: below 30 minutes per model |
| maximum likelihood | 2 starts per tree, 1 to 60 s per fit: roughly 10 to 30 core-hours in total |

So about 350 to 450 core-hours and, with free cores, about one day. **Measured in the run of 2026-12-07** (version 1 of the models): about 200 core-hours (simulation 16 to 44 minutes per task, training 1.3 to 2.3 hours per member, maximum likelihood 11 core-hours), and a little over 3 hours from submission to the report; details in `README.md` of this folder.

* A step starts only if the step before it ended without error. Submitting again (`bash submit_nn.sh production`) is safe: finished pool files, the merge, finished members and finished maximum likelihood tasks are skipped. If jobs of the first submission are still in the queue it refuses; `bash cancel_nn.sh` cancels them (finished work stays).
* A member that has not finished all passes when its job ends (23 h 50 min) **pauses** (exit code 3, `history.json` says `paused`); `status_nn.sh` says so. Then cancel the waiting jobs (`bash cancel_nn.sh`) and run `bash submit_nn.sh production` again: the member continues after its last pass.
* If only the validation or the report failed (or after correcting one of their scripts): `bash submit_validation.sh production`.
* To make the training set larger: `N_TASKS` and `N_PER_TASK` in `config.sh` (each task needs its own seeds: base + task x 1,000,000; the largest seed must stay below 2,147,483,647).
* Do not start the production run in a folder that already holds one (the folder `run/` would be reused).

## 5. The results

`pbd_nn_production_results.tar.gz` holds the two model files, the validation results (`val_<model>_val.rds`, `val_<model>.log`), the maximum likelihood results (`ml/`), the training histories, `report/report.md` with its csv tables and figures, all logs and a table of the run times and memory (`slurm_summary.tsv`). Copy it to your computer, e.g. `scp habrok:/scratch/$USER/PBD_nn/models/training/pbd_nn_production_results.tar.gz .`.

The report has

1. for each network: the error of the posterior median (log10 scale), the width of the 90% interval relative to the prior, the coverage of the 50/80/90/95% intervals, all also by number of tips; rank statistics; for the full network how well it tells whether `b_i > b_g`;
2. **the comparison where a likelihood exists** (equal_b trees): errors of ML, of the equal_b network and of the full network (whose `b_g` and `b_i` are both compared with the true `b`), for `b`, `lambda`, `mu_g`, `mu_i` and the mean duration of speciation, on all trees and on the trees where ML converged, by number of tips, and per tree how often the network is closer to the truth than ML; figure `ml_vs_nn_equal_b.pdf`;
3. the full model's trees (`b_g != b_i`): ML with `b_g = b_i` (misspecified) against the full network for `lambda`, `mu_g`, `mu_i` and the duration of speciation, and which of `b_g`, `b_i` the ML estimate of `b` follows; figure `ml_vs_nn_full.pdf`.

The models of the run of 2026-12-07 are published in the folder `models/` of the repository as `PBD_NN_full_v1.rds` and `PBD_NN_equal_b_v1.rds` (the files `PBD_NN_<type>_production.rds`, renamed); their report is in `results_v1/` (see `README.md` in this folder). To use a model in R:

```r
library(PBD)
options(PBD.model_dir = "~/PBD_models")   # a folder of your choice
pbd_nn_download_model("full")             # once; or "equal_b"
fit <- PBD_NN(tree, type = "full")        # finds the model in that folder
fit                       # posterior medians, means and 95% intervals per unit of time; mean duration of speciation; P(b_i > b_g)
fit$draws                 # posterior draws per crown age
# a model file of your own run: PBD_NN(tree, type = "full", model = "PBD_NN_full_production.rds")
```

`PBD_NN()` stops for a tree with fewer than 10 or more than 500 tips (the window of the training), and warns when a summary statistic is outside the range of the training trees or when the version of treestats differs from the one of the training (a statistic of treestats that changes would change the input of the network).

### What the pilot gave (sandbox, 2026-11-30: 40,000 training trees per model, 3 members, 40 passes, 2,000 check trees per model)

These numbers are from a small training set; the production run should be better, but they show what to expect. Errors are on the log10 scale of the rates per crown age (posterior median for the networks).

* **Both networks are calibrated**: the 50/80/90/95% intervals contain the truth in 48-52%, 78-82%, 89-91% and 94-96% of the check trees for every rate; rank statistics are uniform (chi-square below the 95% limit of 16.9, 9 df) except for mu_g (17.4) and mu_i (28.4) of the full network.
* **What the trees tell**: b (equal_b) MAE 0.094, width of the 90% interval 19% of the prior; lambda MAE 0.24 (33%); mean duration of speciation MAE 0.15; in the full model b_i (MAE 0.18, 38%) is better known than b_g (0.23, 48%). **The extinction rates mu_g and mu_i are hardly identifiable** (90% intervals 80% as wide as the prior; the medians stay near the prior median). Errors fall with the number of tips (lambda, full network: MAE 0.37 for 10-20 tips, 0.13 for 201-500).
* **b_i against b_g** (full network): the posterior probability that b_i > b_g has a Brier score of 0.17 (0.25 without information); on 9.6% of the trees it is above 0.95 or below 0.05, and then it is right in 98.4%.
* **Maximum likelihood on 200 equal_b trees** (where the likelihood is the right model): pbd_ML (4 free rates, best of two starts, one of them the true rates) converged on 68% and stopped at its iteration limit on 32%; it put mu_g at 0 on 40% and mu_i at 0 on 20% of the trees. Median absolute error, ML against the equal_b network: b 0.158 / 0.065, lambda 0.342 / 0.179, mean duration of speciation 0.122 / 0.093; the network was closer to the truth than ML on 69% (b), 67% (lambda) and 59% (duration) of the trees, and the gap is largest for small trees. For mu_g and mu_i neither method recovers the truth: ML gives extreme values, the network the prior median (so its smaller error for mu means little).
* The **full network on the same trees** (true b_g = b_i) loses little: its 90% intervals of b_g and b_i contain the true b in 94% of the trees; lambda MAE 0.28 (0.26 for the equal_b network).
* **Full model's trees, ML misspecified** (b_g = b_i assumed; 100 trees): lambda MAE 0.55 (ML) against 0.20 (full network), duration of speciation 0.25 against 0.14. The ML estimate of b correlates weakly with the true b_i (Spearman 0.22) and not with b_g (0.02).

Two caveats for the comparison: the trees have one **random** representative per species, the situation of real data, for which the likelihood of PBD (the coalescent point process of Lambert et al.) is an approximation, whereas the networks are trained on exactly such trees; and the networks are trained on trees with 10 to 500 tips under the prior of section 1, while ML has no prior.

## 6. The files

| file | what it is |
|---|---|
| `config.sh` | all settings (trial and production), seeds, modules, library |
| `prior_def.R` | the prior, the window of 10 to 500 tips, the limits of the simulation, the sampling |
| `install_PBD.sh`, `check_PBD.R`, `check_environment.sh` | installation and tests, run by hand once |
| `submit_nn.sh` | submits the whole chain (`trial`, `pilot` or `production`); `submit_validation.sh` only validation and report; `status_nn.sh` progress; `cancel_nn.sh` cancels the jobs of the run; `run_local.sh` runs the trial without Slurm |
| `nn_sim.sh`, `sim_task.R` | step 1: simulation and summary statistics |
| `nn_merge.sh`, `merge_stream.R` | step 2: merge into `X.bin`, `Z.bin` (+ `check_brts.rds`: branching times of the check trees) |
| `nn_train.sh`, `train_mdn.py` | step 3: training of one member (PyTorch) |
| `nn_validate.sh`, `check_r_vs_torch.R`, `validate_prod.R` | step 4: model file, R against PyTorch, validation |
| `nn_ml.sh`, `ml_task.R` | step 5: maximum likelihood on check trees |
| `nn_report.sh`, `report_prod.R`, `collect_results.sh` | step 6: report and results tarball |

## 7. What was tested, and what not (2026-11-30, sandbox: R 4.3.3, treestats 1.71.13, PyTorch 2.15 on 2 CPU cores, no Slurm)

Tested: all scripts ran from beginning to end with `run_local.sh` at the trial size and at the pilot size (simulation, merge, maximum likelihood, training, model files, R against PyTorch: largest difference of the log density below 1e-6, validation, report, results tarball). Training that pauses (`--resume`) gives bit-identical weights to training without a pause. Trees regenerated from their stored seeds are identical to the stored ones. `R CMD check` of the package: no errors; the remaining warnings and notes are of the sandbox (locale, the BH package of Ubuntu) or of the existing odeint code (`sprintf` in boost); the tests include tiny trained toy networks (`tests/testthat/nn_toy/`).

Not tested: Slurm itself (dependencies, array jobs), the module names on Habrok and PyTorch 2.7.1, the installation of treestats from CRAN on Habrok, and the production size (memory, run times, 150 passes). The trial on Habrok tests all of these except the size.
