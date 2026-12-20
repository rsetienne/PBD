# Training the PBD_NN networks on Habrok, and the comparison with maximum likelihood

Written 2026-11-30 for PBD 1.7 (in PBD 1.7.1 the folder was moved from `training/` to `models/training/`, as in the BDR package); **updated 2026-12-14 for PBD 1.8 and version 2 of the networks**: a wider prior, trees of 10 to 1,000 tips, 20 million training trees per model and the new simulator (see `README.md`, section 1). Version 1 was made with the scripts of the commit `7f4fbde`. This folder (`models/training/` of the PBD repository; not part of the R package: `models/` is in `.Rbuildignore`) holds the scripts that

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

| rate | 95% interval of the prior (per crown age), version 2 | version 1 |
|---|---|---|
| `b_g`, `b_i` (full) or `b` (equal_b) | 0.1 to 100 | 1 to 100 |
| `lambda` | 0.001 to 100 | 0.1 to 100 |
| `mu_g`, `mu_i` | 0.01 to 10 | 0.01 to 10 |

The process starts at the crown with a good species and an incipient daughter of it (as `pbd_sim()`). Every extant species is represented by one **random** extant member (`SAMPLING` in `prior_def.R`); a tree is kept only if both crown lineages have a representative (so the root is the crown) and if it has **10 to 1,000 tips** (version 1: 10 to 500). The number of lineages is not limited: `pbd_sim_fast()` of PBD 1.8 keeps only the living lineages and their ancestors. To save time a crown lineage is not simulated further once it has more than 2,000 species, or once it is bound to found more than 3,000; whether the conditioning would have repeated the attempt is decided exactly, so these stops do not change which trees are accepted. Only an emergency brake (more than 30 million living lineages, about 2 GB, or more than 300 s for one draw) gives draws up: in the sandbox about 0.07% of the draws, all with `b_i` (or `b`) between 16 and 27 and, but for one (0.005), `lambda` below 0.0013 per crown age, some of which would have given a tree of the window (`README.md`, section 1). The seed of every tree is stored, so every tree can be regenerated (`set.seed(seed)`, the prior draw, `pbd_sim_fast()`), and so are the seed and rates of every draw given up.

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
bash submit_nn.sh trial      # the whole chain with tiny sizes: 3,000 training trees per model, 3 passes, 1 member, 6 + 4 maximum likelihood fits (folder trial_v2/)
bash status_nn.sh trial      # how far it is; also: squeue --me
```

When `status_nn.sh trial` says `report: done`, look at

* `trial_v2/check_r_vs_torch_full.log` and `..._equal_b.log`: the log density of R and of PyTorch must agree (difference below 1e-4; on the sandbox 5e-07);
* `trial_v2/data_full/data_summary.txt` and `trial_v2/data_equal_b/data_summary.txt`: about 20% (full) and 16% (equal_b) of the draws accepted, a few draws given up at the emergency brake, and the bound of the early rejection failed 0 times;
* `trial_v2/val_full.log`, `trial_v2/val_equal_b.log`: tables of the validation (a trial network is not a good network: coverage and errors are only a test of the scripts);
* `trial_v2/report/report.md`: the report, with the maximum likelihood comparison;
* `logs/`: the log of every job (`nn_sim_...`, `nn_merge_...`, `nn_train_...`, `nn_val_...`, `nn_ml_...`, `nn_report_...`).

In the sandbox where the scripts were written (no Slurm; `run_local.sh` runs the same scripts one after the other) the trial took about 20 minutes on 2 cores.

Optionally, a medium test: `bash submit_nn.sh pilot` (folder `pilot_v2/`: 40,000 training trees per model, 3 members of 40 passes, 300 maximum likelihood fits; about 3 core-hours of simulation and 1 of maximum likelihood). Section 5 shows what it gave in the sandbox.

## 4. The real run

```
bash submit_nn.sh production
bash status_nn.sh production       # again and again
```

It submits, for each model: 401 simulation tasks (tasks 0 to 399: 50,000 training trees each, **20 million per model**; task 400: 20,000 check trees with their branching times; at most `SIM_THROTTLE` = 150 tasks of a model run at the same time), the merge, 5 training jobs (8 cores, 40 passes), the validation, and the maximum likelihood array (2,000 trees of `equal_b` in 100 jobs, 1,000 of `full` in 50 jobs, which start right after the merge and run next to the training); at the end one report job that also collects everything into `pbd_nn_v2_production_results.tar.gz`. The run writes into the folder `run_v2/` (version 1 is in `run/`, which is not touched). An array of 401 tasks must be allowed: `scontrol show config | grep MaxArraySize` (it must be more than 401).

Expected cost (measured in the sandbox, 2 cores, with the settings of version 2; version 1 ran 2.8 times faster on Habrok than measured in the sandbox, so the hours below are probably too high):

| step | time |
|---|---|
| simulation | about 0.27 s (full) and 0.25 s (equal_b) per accepted tree in the sandbox, of which 0.13 s the treestats statistics (1.1 s for a tree of 501 to 1,000 tips): 3.5 to 4 h per task in the sandbox, perhaps 1.5 to 3 h on Habrok; about 1,500 and 1,400 core-hours per model in the sandbox; up to 2 GB per task |
| merge | below an hour, 24 GB |
| training | 20 million trees: expect 4 to 7 minutes per pass on 8 cores, 3 to 5 hours per member (40 passes); 10 members; 32 GB each |
| validation | 20,000 trees x 1,000 posterior draws: below an hour per model |
| maximum likelihood | 2 starts per tree, 1 to 60 s per fit: roughly 10 to 30 core-hours in total |

So, from the sandbox times, up to about 3,000 core-hours (likely 1,000 to 2,000 on Habrok), nearly all of it simulation. **Measured in the run of 2026-12-07** (version 1 of the models: 4 million trees of 10 to 500 tips per model): about 200 core-hours (simulation 16 to 44 minutes per task, training 1.3 to 2.3 hours per member, maximum likelihood 11 core-hours), and a little over 3 hours from submission to the report; details in `README.md` of this folder.

* A step starts only if the step before it ended without error. Submitting again (`bash submit_nn.sh production`) is safe: finished pool files, the merge, finished members and finished maximum likelihood tasks are skipped. If jobs of the first submission are still in the queue it refuses; `bash cancel_nn.sh` cancels them (finished work stays).
* A member that has not finished all passes when its job ends (23 h 50 min) **pauses** (exit code 3, `history.json` says `paused`); `status_nn.sh` says so. Then cancel the waiting jobs (`bash cancel_nn.sh`) and run `bash submit_nn.sh production` again: the member continues after its last pass.
* If only the validation or the report failed (or after correcting one of their scripts): `bash submit_validation.sh production`.
* To make the training set larger: `N_TASKS` and `N_PER_TASK` in `config.sh` (each task needs its own seeds: base + task x 1,000,000; the largest seed must stay below 2,147,483,647).
* Do not start the production run in a folder that already holds one (the folder `run_v2/` would be reused).
* A simulation task that ends with `Out Of Memory` or `TIMEOUT`: submitting again redoes only the missing tasks (with the same seeds, so the same trees). If it happens to the same task again, raise `MEM_SIM` or `T_SIM` in `config.sh`.

## 5. The results

`pbd_nn_v2_production_results.tar.gz` (version 1: `pbd_nn_production_results.tar.gz`) holds the two model files, the validation results (`val_<model>_val.rds`, `val_<model>.log`), the maximum likelihood results (`ml/`), the training histories, `report/report.md` with its csv tables and figures, all logs and a table of the run times and memory (`slurm_summary.tsv`). Copy it to your computer, e.g. `scp habrok:/scratch/$USER/PBD_nn/models/training/pbd_nn_v2_production_results.tar.gz .`. The data folders `run_v2/data_<model>/` also hold `bad_draws.rds` (seed, rates and reason of every draw that was given up; since PBD 1.8.2 also in the tarball as `bad_draws_<model>.rds`) and `data_summary.txt` (counts, among them the early stops; the line on the early rejection must say that its bound failed 0 times).

The report has

1. for each network: the error of the posterior median (log10 scale), the width of the 90% interval relative to the prior, the coverage of the 50/80/90/95% intervals, all also by number of tips; rank statistics; for the full network how well it tells whether `b_i > b_g`;
2. **the comparison where a likelihood exists** (equal_b trees): errors of ML, of the equal_b network and of the full network (whose `b_g` and `b_i` are both compared with the true `b`), for `b`, `lambda`, `mu_g`, `mu_i` and the mean duration of speciation, on all trees and on the trees where ML converged, by number of tips, and per tree how often the network is closer to the truth than ML; figure `ml_vs_nn_equal_b.pdf`;
3. the full model's trees (`b_g != b_i`): ML with `b_g = b_i` (misspecified) against the full network for `lambda`, `mu_g`, `mu_i` and the duration of speciation, and which of `b_g`, `b_i` the ML estimate of `b` follows; figure `ml_vs_nn_full.pdf`.

The models of the run of 2026-12-07 are published in the folder `models/` of the repository as `PBD_NN_full_v1.rds` and `PBD_NN_equal_b_v1.rds` (the files `PBD_NN_<type>_production.rds`, renamed), those of the run of 2026-12-15 and 16 as `PBD_NN_full_v2.rds` and `PBD_NN_equal_b_v2.rds`; their reports are in `results_v1/` and `results_v2/` (see `README.md` in this folder). To use a model in R:

```r
library(PBD)
options(PBD.model_dir = "~/PBD_models")   # a folder of your choice
pbd_nn_download_model("full")             # once; or "equal_b"
fit <- PBD_NN(tree, type = "full")        # finds the model in that folder
fit                       # posterior medians, means and 95% intervals per unit of time; mean duration of speciation; P(b_i > b_g)
fit$draws                 # posterior draws per crown age
# a model file of your own run: PBD_NN(tree, type = "full", model = "PBD_NN_full_production.rds")
```

`PBD_NN()` stops for a tree outside the window of the training (version 1: 10 to 500 tips; version 2: 10 to 1,000), and warns when a summary statistic is outside the range of the training trees or when the version of treestats differs from the one of the training (a statistic of treestats that changes would change the input of the network).

### What the pilot gave (sandbox, 2026-11-30, with the prior and window of version 1: 40,000 training trees per model, 3 members, 40 passes, 2,000 check trees per model)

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
| `prior_def.R` | the prior, the window of 10 to 1,000 tips, the limits of the simulation, the sampling |
| `install_PBD.sh`, `check_PBD.R`, `check_environment.sh` | installation and tests, run by hand once |
| `submit_nn.sh` | submits the whole chain (`trial`, `pilot` or `production`); `submit_validation.sh` only validation and report; `status_nn.sh` progress; `cancel_nn.sh` cancels the jobs of the run; `run_local.sh` runs the trial without Slurm |
| `nn_sim.sh`, `sim_task.R` | step 1: simulation and summary statistics |
| `nn_merge.sh`, `merge_stream.R` | step 2: merge into `X.bin`, `Z.bin` (+ `check_brts.rds`: branching times of the check trees) |
| `nn_train.sh`, `train_mdn.py` | step 3: training of one member (PyTorch) |
| `nn_validate.sh`, `check_r_vs_torch.R`, `validate_prod.R` | step 4: model file, R against PyTorch, validation |
| `nn_ml.sh`, `ml_task.R` | step 5: maximum likelihood on check trees |
| `nn_report.sh`, `report_prod.R`, `collect_results.sh` | step 6: report and results tarball |
| `submit_rerun.sh`, `nn_rerun.sh`, `nn_rerun_summary.sh`, `rerun_setup.R`, `rerun_task.R`, `rerun_summary.R`, `rerun_network_check.R` | after the run: re-simulation of the draws given up, and the networks on the trees that were missing (section 8) |

## 7. What was tested, and what not (2026-11-30, sandbox: R 4.3.3, treestats 1.71.13, PyTorch 2.15 on 2 CPU cores, no Slurm)

Tested: all scripts ran from beginning to end with `run_local.sh` at the trial size and at the pilot size (simulation, merge, maximum likelihood, training, model files, R against PyTorch: largest difference of the log density below 1e-6, validation, report, results tarball). Training that pauses (`--resume`) gives bit-identical weights to training without a pause. Trees regenerated from their stored seeds are identical to the stored ones. `R CMD check` of the package: no errors; the remaining warnings and notes are of the sandbox (locale, the BH package of Ubuntu) or of the existing odeint code (`sprintf` in boost); the tests include tiny trained toy networks (`tests/testthat/nn_toy/`).

Not tested: Slurm itself (dependencies, array jobs), the module names on Habrok and PyTorch 2.7.1, the installation of treestats from CRAN on Habrok, and the production size (memory, run times, 150 passes). The trial on Habrok tests all of these except the size. (Since then all of it ran on Habrok: version 1, 2026-12-07.)

**Version 2 (2026-12-14, same sandbox, PBD 1.8).** The whole chain ran with `run_local.sh` at the trial size with the settings of version 2 (folder `trial_v2/`: 17,850 draws of the full model and 21,170 of the equal_b model gave the 3,500 trees each, 19.6% and 16.5%; 13 and 14 draws were given up at the emergency brake; the bound of the early rejection never failed; R against PyTorch 4.5e-07 and 4.0e-07; validation, maximum likelihood and report with the tip class 501 to 1,000; 0.3 core-hours per model for 3,500 trees, i.e. 0.31 s per tree). The new `pbd_sim_fast()` was checked as described in `README.md` (section 1) and `NEWS.md`: the same trees as PBD 1.7 for the same seeds without the new early stops, the same distribution of trees with and without the early stops and the early rejection, and every stopped crown lineage simulated to the end instead ended with too many species. Not tested: the production size of version 2 (401 tasks per model, 20 million trees in the merge and in training, 32 GB, 8 cores, 40 passes).

## 8. After the run: re-simulating the draws given up at the emergency brake

The production run of version 2 gave up 71,270 (full) and 75,692 (equal_b) draws at the emergency brake (more than 30 million living lineages) or the time limit, nearly all in the corner of the prior where `b_i` (or `b`) is above 15 and `lambda` below 0.003 per crown age (`README.md`, section 1.1). Some of them would have given trees of the window, which are then missing from the training data. Every such draw is stored with its seed (`run_v2/data_<model>/bad_draws.rds`). A re-simulation from the seed with a higher limit follows exactly the path of the first simulation up to the old limit and then goes on, so it gives the tree that a simulation without a limit gives. The scripts below re-simulate a random sample of these draws, to measure how many trees of the window are missing (step 1); with `RERUN_N=all` the same scripts re-simulate all of them, and the trees of the window that they find (with their summary statistics) could then be added to the training data (step 2).

```
cd /scratch/$USER/PBD_nn/models/training
git pull                       # PBD 1.8.4 or later (the scripts); the package itself need not be installed again
bash submit_rerun.sh           # 500 draws per model (and the 3 draws given up at the time limit), 10 per array task
squeue --me                    # pbdrerun_full, pbdrerun_equal_b, then pbdrerunsum
cat run_v2/rerun/rerun_summary.txt
```

* **Settings** (`config.sh`, or set them before the command, e.g. `RERUN_N=1000 bash submit_rerun.sh`): `RERUN_N` = 500 draws per model, `RERUN_PER_TASK` = 10, `RERUN_MAX_LINEAGES` = 2e8 (the new limit: about 11 GB), `RERUN_TIME_LIMIT` = 1800 s per draw, `MEM_RERUN` = 16G, `T_RERUN` = 12 hours. `submit_rerun.sh` draws the sample on the login node (a few seconds of R) and keeps it in `run_v2/rerun/sample_<model>.rds`; submitting again uses the same draws and skips finished tasks. To draw a new (e.g. larger) sample, remove `run_v2/rerun` first.
* **Cost**: a draw stops at the first of: the end of the simulation, more than 1,000 species found early, 2e8 lineages (about 1 to 3 minutes and 11 GB), 1,800 s. Expect 20 to 60 core-hours for 1,000 draws, in 100 tasks of up to a few hours. If the memory of a task runs out (`OUT_OF_MEMORY` in `sacct`), raise `MEM_RERUN` (e.g. 24G) and submit again.
* **What the summary says** (`rerun_summary.txt`, per model): how the re-simulated draws ended (a tree of the window; more than 1,000 tips; too many species found early; fewer than 10 tips; still more than 2e8 lineages; time limit), the share of the draws given up that give a tree of the window (with an exact 95% interval; the draws that are still open count once as no and once as yes), how many training trees and draws given up there are in the corner, and from these **the share of the trees of the window that is missing, in the corner and in all**; the tips and lineages of the trees found; time and memory per draw, and what re-simulating all draws given up would cost. `rerun_results_<model>.rds` has one row per draw and the summary statistics of the trees of the window.
* For every draw `rerun_task.R` first checks that the seed gives the stored rates again (it stops if not). With the old limit (`RERUN_MAX_LINEAGES=3e7`) a re-simulation stops exactly where the first one did (checked in the sandbox).
* **How the networks do on the trees that were missing** (a minute of R; needs `run_v2/val_<model>_val.rds` of the validation and the model files in `models/`):

  ```
  Rscript rerun_network_check.R run_v2 ..      # writes run_v2/rerun/network_check.txt and network_check.csv
  ```

  It compares the posterior of the networks on the trees of the window that the re-simulation found with the check trees of the validation (all of them, those in the corner, and check trees with the same true rates and number of tips).
* **Result of the run of version 2** (2026-12-17; `results_v2/rerun_summary.txt`, `results_v2/network_check.txt`): 8.7 to 17.1% (full) and 11.1 to 20.1% (equal_b) of the trees of the window in the corner are missing, all with lambda below 0.001 per crown age; on them the networks overestimate lambda by a factor of about 2.4 with too narrow intervals and underestimate b_i (or b) by about 10%, while the mean duration of speciation stays reliable. The networks were not trained again (`README.md`, section 1.1).
