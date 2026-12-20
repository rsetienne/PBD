# How the models are made, and how to make them again

This folder holds the scripts that make the networks of `PBD_NN()` in the folder above, their settings and random seeds, and the reports of the runs (`results_v1/`, `results_v2/`). The folder is not part of the R package (`models/` is listed in `.Rbuildignore`).

* **Version 1** (`PBD_NN_full_v1.rds`, `PBD_NN_equal_b_v1.rds`, published) was made on 2026-12-07 with PBD 1.7: 4 million trees per model with 10 to 500 tips. Section 3.
* **Version 2** (`PBD_NN_full_v2.rds`, `PBD_NN_equal_b_v2.rds`, published) is what the scripts in this folder make (PBD 1.8): a wider prior (initiation rates from 0.1, completion rate from 0.001), trees with 10 to 1,000 tips, 20 million trees per model, and a simulator whose number of lineages is not limited. It was made on 2026-12-15 and 16 with PBD 1.8.1. Sections 1 and 2; the run in section 1.1, its report in `results_v2/`.

The step-by-step instructions for the Habrok cluster (installation, a trial run, the production run, what to do when a job fails) are in **`README_HABROK.md`**.

## 1. Version 2: what changes, and why

| | version 1 (2026-12-07) | version 2 |
|---|---|---|
| prior of `b`, `b_g`, `b_i` (central 95%, per crown age) | 1 to 100 | **0.1 to 100** |
| prior of `lambda` | 0.1 to 100 | **0.001 to 100** |
| prior of `mu_g`, `mu_i` | 0.01 to 10 | 0.01 to 10 |
| window (tips) | 10 to 500 | **10 to 1,000** |
| training trees per model | 4 million (100 tasks of 40,000) | **20 million** (400 tasks of 50,000) |
| check trees per model | 20,000 | 20,000 |
| simulator | `pbd_sim_fast()` of PBD 1.7: stopped at 1,000 living species or 200,000 living lineages | `pbd_sim_fast()` of PBD 1.8 (see below): no limit on the lineages except an emergency brake at 30 million living lineages; the early stop for too many species is exact |
| training | 5 members, 150 passes, 4 cores | 5 members, **40 passes** (each pass has 5 times as many trees; the best pass of version 1 was 44 to 102), **8 cores** |
| seeds (bases) | 100,000,000 (full), 400,000,000 (equal_b) | 1,000,000,000 (full), 1,500,000,000 (equal_b) |
| folder of the run | `run/` | `run_v2/` |

All settings are in `config.sh` and `prior_def.R`. With a completion rate down to 0.001 per crown age, a tree of the window can have millions of incipient lineages for only tens of species. Under the old limit of 200,000 lineages such trees were lost, and the old stop for too many species could end a draw during an attempt that the conditioning would have repeated (and then accepted). Both are fixed in PBD 1.8:

* **Memory grows with the living lineages only** (dead lineages without living descendants are removed): about 55 bytes per living lineage; 30 million living lineages take 20 s and 1.7 GB.
* **The early stop is exact.** A crown lineage is no longer simulated once it has more than 2,000 species alive, or once its incipient lineages (at least 10,000) are bound to found more than 3,000 new species (a lower bound of the expectation); whether the attempt would have been repeated because of the conditioning is decided by drawing the members of species 1 that the stopped crown lineage would have at the present from their exact distribution (Kendall 1948). Checked: with and without the early stop the accepted trees have the same distribution (5 parameter sets, 100,000 + 100,000 simulations each), whereas stopping naively loses up to 58% of them; and every stopped crown lineage, simulated to the end instead, ended with more than the largest number of tips (all of 1,139 crown lineages, in checks with a largest number of tips of 50 and of 1,000).
* **Early rejection.** When the first crown lineage has only members of species 1, the attempt is accepted only if the representative of species 1 is one of them; when the second crown lineage has many members of species 1 (common in the full model when `b_g` is much smaller than `b_i`) this is unlikely, and such attempts used to be simulated to the end and then thrown away (in the sandbox 74% of the simulation time of the full model went to draws with `b_g` < `b_i` / 10). Now such an attempt is thrown away early with the right probability (two stages, exact; see `NEWS.md`).
* **The same trees as version 1 for the same seeds**: for every seed for which the simulator of PBD 1.7 ended with a tree, that of PBD 1.8 gives exactly the same tree with `early_reject = FALSE` (and no limits).

**What the emergency brake costs.** A draw is given up when more than 30 million lineages are alive (`MAX_LINEAGES`, memory) or after 300 s (`TIME_LIMIT`). In 24,000 draws of the sandbox (12,000 per model, two probes) this happened to 16 draws (0.07%), all with `b_i` (or `b`) between 16 and 27 and, but for one (0.005), `lambda` below 0.0013 per crown age, where the number of lineages grows like exp((b_i - mu_i) t) while few species complete. Simulated again with a limit of 50 million, 2 of the 8 draws of the first probe gave a tree of the window (460 and 539 tips, 17 and 39 million lineages), one more than 1,000 tips, and five passed 50 million again. So roughly 0.1 to 0.4% of the trees of the window are missing, all in this corner (high initiation, very slow completion), where the training trees are then too few (in the sandbox 10 trees of the window in the corner against 8 draws given up, in the second probe). Every draw given up is stored with its seed and rates (`bad_draws.rds` of the merge), so the corner is known after the run; the networks should be read with care for trees whose posterior lies there.

**Measured in the sandbox** (2 cores; version 1 ran 2.8 times faster on Habrok than measured in the sandbox), 6,000 draws per model with the settings and the simulator of version 2:

| | full | equal_b |
|---|---|---|
| draws that give a tree of the window | 19.8% | 15.6% |
| simulation time per tree of the window (a few draws with millions of lineages take a third of it, so this varies) | 0.14 s | 0.12 s |
| summary statistics per tree of the window (10 to 100 tips: 67%, 0.02 s; 101 to 500: 24%, 0.18 s; 501 to 1,000: 9%, 1.1 s) | 0.13 s | 0.13 s |
| living lineages of the trees of the window (median; 99%; largest) | 469; 1.1 million; 7.8 million | 424; 580,000; 22 million |
| trees of the window with `lambda` < 0.01 (< 0.001) | 4.6% (0.6%) | 4.4% (0.6%) |

So about 0.27 s (full) and 0.25 s (equal_b) per training tree in the sandbox, and the simulation of 20 million trees per model takes about 1,500 and 1,400 core-hours in the sandbox; on Habrok expect perhaps half to a third of that (each task of 50,000 trees 1.5 to 4 hours, `T_SIM` 12 hours). Training: 20 million trees of 69 float32 statistics are 5.5 GB in memory (`MEM_TRAIN` 32 GB); expect 4 to 7 minutes per pass on 8 cores, 3 to 5 hours per member (the job pauses and continues as in version 1).

### 1.1 The run of 2026-12-15 and 16 (version 2)

The chain ran on Habrok with `bash submit_nn.sh production` (PBD 1.8.1, treestats 1.71.13, R 4.5.1, PyTorch 2.7.1 on CPU), after a trial that gave the same trees, counts and losses as the sandbox where the scripts were written. From the submission (2026-12-15, 21:27) to the results tarball (2026-12-16, 11:48) it took 14.4 hours; all 967 jobs ended COMPLETED.

| step | measured |
|---|---|
| simulation | full: 100.7 million draws for 20.02 million trees (19.9%), 1,228 core-hours; equal_b: 122.2 million draws (16.4%), 1,301 core-hours. A task of 50,000 trees took 0.9 to 4.5 hours (median 3.0 and 3.2), at most 2.3 GB. Given up: emergency brake 71,268 and 75,691 draws (0.071% and 0.062%; they took 242 and 262 core-hours, a fifth of the simulation), time limit 2 and 1, no surviving clade after 100,000 attempts 304,914 and 487,262 (extinction far above initiation). The bound of the early rejection never failed; it repeated 10.3 million (full) and 0.42 million (equal_b) attempts early. |
| merge | 9 to 10 minutes, 18 to 19 GB |
| training | 160 s per pass on 8 cores; 1.7 to 3.4 hours per member (40 passes), 7 to 8 GB. The validation loss fell until the end (best pass 40, once 39), with a gap of about 0.014 (full) and 0.001 (equal_b) to the training loss. |
| validation | 2.5 minutes per model; R against PyTorch: largest difference of the log density 1.0e-05 (full) and 4.3e-06 (equal_b) |
| maximum likelihood | 150 jobs, 9.4 core-hours |

In all about 2,700 core-hours, nearly all simulation.

**Results** (`results_v2/report.md`; 20,000 held-out check trees per model): the 50, 80, 90 and 95% intervals have their nominal coverage for every rate (90% intervals: 89.6 to 91.0%); rank statistics (9 df, 95% limit 16.9) are all below the limit for the equal_b network, and for the full network above it for b_i (22.5), mu_g (30.4), mu_i (49.8) and the duration of speciation (62.3), with good coverage. Mean absolute error of log10 of the posterior median: equal_b b 0.088, lambda 0.27, duration of speciation 0.13; full b_g 0.33, b_i 0.25, lambda 0.29, duration 0.16; the errors fall with the number of tips (lambda, equal_b: 0.45 for 10 to 20 tips, 0.083 for 501 to 1,000). The extinction rates stay close to the prior (90% intervals about 79% as wide). P(b_i > b_g) of the full network: Brier score 0.142; above 0.95 or below 0.05 on 21.7% of the trees, then right in 99.1%. Maximum likelihood on 2,000 equal_b trees: converged on 74%, mean absolute error of log10 against the equal_b network b 0.30 / 0.087, lambda 0.52 / 0.27, duration 0.18 / 0.13 (the network closer to the truth on 61, 62 and 63% of the trees). Version 2 is not directly comparable with version 1, whose prior was narrower.

**The draws given up at the emergency brake** (`results_v2/emergency_brake_draws.csv`: per bin of log10 b_i (or b) and log10 lambda, the draws given up, the check trees and the training trees estimated from them). 99% of them have b_i (or b) above 15 and lambda below 0.003 per crown age; that corner holds 104,039 (full) and 108,129 (equal_b) of the 20 million training trees (0.5%), against 71,268 and 75,691 draws given up. **Re-simulation** (2026-12-17 on Habrok, `submit_rerun.sh`, `README_HABROK.md` section 8; `results_v2/rerun_summary.txt`): 500 of these draws per model were simulated again from their seeds with a limit of 200 million living lineages. Of them 14.2% (full) and 17.8% (equal_b) gave a tree of the window, 69% and 64% more than 1,000 tips, and 16% and 18% passed 200 million lineages again; the 3 draws given up at the time limit gave fewer than 10 tips. So **8.7 to 17.1% (full) and 11.1 to 20.1% (equal_b) of the trees of the window in the corner are missing** (the range: the draws still open counted as no or as yes; 95% intervals 7.0 to 19.1% and 9.2 to 22.0%), 0.1% of all trees of the window. They are large trees (median about 480 tips, 50 to 70 million living lineages at the end) with lambda below 0.00065: none of the 142 re-simulated draws with lambda above 0.001 gave a tree of the window. Re-simulating all draws given up would take about 1,540 core-hours and leave about 17% of them open. **The networks on the missing trees** (`rerun_network_check.R`; `results_v2/network_check.txt` and `.csv`): lambda is overestimated by a factor of 2.4 (median; 90% of the trees 1.2 to 13), and its 90% intervals contain the true value for only 38% (full) and 33% (equal_b) of the trees, against 74% and 80% for check trees with the same true rates and number of tips; b_i (or b) is underestimated by about 10% (0.045 log10; 90% intervals: 79% and 73%, against 86% and 88%); the mean duration of speciation remains reliable (90% intervals 94% and 93%, error below 1.2%). (Check trees deep in the prior's tails have intervals that cover the truth less often than 90% anyway, because the prior pulls the estimates towards its bulk; the coverage is nominal only over the whole prior.) `PBD_NN()` warns when more than 5% of the posterior lies in the corner; it did so for 159 of the 160 missing trees. Per unit of time the corner is lambda below 0.003 divided by the crown age (for a clade of 10 million years, below 0.0003 per million years). The networks were not trained again: above a lambda of 0.001 per crown age no training trees are missing.

## 2. The steps of the chain

| step | scripts | what happens | settings of version 2 |
|---|---|---|---|
| 1. Simulate | `nn_sim.sh`, `sim_task.R`, `prior_def.R` | For every draw the rates are drawn from the lognormal prior, a tree is simulated with `pbd_sim_fast()` (crown age 1, one random representative per species, both crown lineages represented), and kept if it has 10 to 1,000 tips; then its 69 summary statistics are computed. The seed of every tree is stored, and so are the seed and rates of every draw that is given up. | 401 tasks per model: tasks 0 to 399 keep 50,000 trees each (**20 million training trees per model**), task 400 keeps 20,000 **held-out check trees** with their branching times. Up to 2 GB per task. |
| 2. Merge | `nn_merge.sh`, `merge_stream.R` | The pool files become `X.bin` (trees x 69 statistics) and `Z.bin` (trees x ln rates), plus the branching times and true rates of the check trees, a summary of the simulation and the draws given up (`bad_draws.rds`). | about 6 GB of data per model; 24 GB of memory |
| 3. Train | `nn_train.sh`, `train_mdn.py` (PyTorch) | One member of the ensemble per job: 4 layers of 256 units, a mixture of 8 normal distributions (full covariance) for the ln rates; Adam, batch 1,024, learning rate falling in a straight line from 0.001 to 0 over the passes, gradient clip 10; the weights of the pass with the lowest validation loss (200,000 trees kept apart) are kept. | 5 members per model, 40 passes, 8 cores, 32 GB |
| 4. Model file and checks | `nn_validate.sh`, `check_r_vs_torch.R`, `validate_prod.R` | The members are put into one model file with `PBD:::pbd_nn_build_model()` (with the window 10 to 1,000); the log density of the R code is compared with PyTorch; the 20,000 check trees are scored with the code that users run. | |
| 5. Maximum likelihood | `nn_ml.sh`, `ml_task.R` | `pbd_ML()` with 4 free rates (b, mu_1, lambda_1, mu_2), conditioned on survival, two starts (the true rates, and a start that does not know them), on 2,000 check trees of the `equal_b` model and 1,000 of the `full` model (misspecified: b_g != b_i). | 150 jobs of 20 trees (a tree of 971 tips took 4 s) |
| 6. Report | `nn_report.sh`, `report_prod.R`, `collect_results.sh` | Tables and figures of the validation and of the comparison, and one results tarball (`pbd_nn_v2_production_results.tar.gz`). | |

`nn_validate.sh` copies the finished model file to `PBD_NN_<type>_production.rds`; to publish it, rename it `PBD_NN_<type>_v2.rds` and follow "Adding a new version of a model" in `../README.md`.

Random seeds: task `t` of a model uses the seeds `base + t * 1,000,000 + 1, 2, 3, ...` (bases above); each stored tree keeps its seed, and `set.seed(seed)`, `prior_draw()` and `pbd_sim_fast()` with the arguments of `sim_task.R` regenerate it. Member `k` (0 to 4) is trained with `torch.manual_seed(1000 + k)` and the same number for numpy.

## 3. Version 1 (as run on 2026-12-07)

### 3.1 Short answer

There is no single script: the models were made by a chain of Slurm jobs on the Habrok cluster (simulate trees, merge them, train 5 networks per model, build the model files, check them, run maximum likelihood on check trees for the comparison, write a report). One command starts the whole chain for both models, `bash submit_nn.sh production`; it was run on 2026-12-07 with PBD 1.7. The step-by-step instructions (installation, a trial run, the production run, what to do when a job fails) are in **`README_HABROK.md`**.

### 3.2 The steps of the chain (version 1)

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

* **Trees.** Task `t` of a model uses the seeds `base + t * 1,000,000 + 1, 2, 3, ...`, with `base` = 100,000,000 for the full model and 400,000,000 for the equal_b model. Each stored tree keeps its seed; `set.seed(seed)`, `prior_draw()` and `pbd_sim_fast()` regenerate it (with PBD 1.8 or later: `pbd_sim_fast(..., early_reject = FALSE)`). (Checked: trees regenerated from their seeds are identical to the stored ones, and the trial run on Habrok gave the same trees as the sandbox where the scripts were written.)
* **Members.** Member `k` (0 to 4) is trained with `torch.manual_seed(1000 + k)` and the same number for numpy; the numpy generator also decides which trees go to validation.

Software: R 4.5.1 (Habrok module `R/4.5.1-gfbf-2025a`), PBD 1.7, treestats 1.71.13, PyTorch 2.7.1 (module `PyTorch/2.7.1-foss-2024a-CUDA-12.6.0`, used on CPU; Python 3.12.3, numpy 1.26.4).

### 3.3 The results: `results_v1/`

* `report.md`: the validation of both networks (errors, width of the intervals, coverage, rank statistics, all also by number of tips; for the full network how well it tells whether b_i > b_g) and the comparison with maximum likelihood; `ml_vs_nn_equal_b.png` and `ml_vs_nn_full.png`: true against estimated rates; the csv files: the tables of the report, and two tables per tree, written by `report_prod.R` (added to the repository on 2026-12-08 for the vignette): `ml_vs_nn_equal_b.csv` (for the first 2,000 check trees of the equal_b model: seed, number of tips, the maximum likelihood fit and its status, and the log10 of the true rates and of the posterior medians of the equal_b network, all per crown age) and `full_network_on_equal_b_trees.csv` (the posterior medians of `b_g` and `b_i` of the full network on the same trees, log10, and whether their 90% intervals contain the true `b`).
* `val_full.log`, `val_equal_b.log`, `check_r_vs_torch_*.log`, `data_summary_*.txt`, `contents.txt`: the logs of the run.
* The complete results tarball of the run, `pbd_nn_production_results.tar.gz` (58.7 MB, md5 `022fbd9f9fb533f095d95829aa17f488`: all logs, training histories, the maximum likelihood fit of every tree, the per-tree tables and the pdf figures), is not in the repository. In the copies here, the user name in the path of the run folder is replaced by `$USER`; nothing else is changed.

### 3.4 The scripts as they were run

The run used the scripts in the folder `training/` of the commit `8b400d7` of the branch `develop`. In PBD 1.7.1 the folder was moved here (`models/training/`, as in the BDR package). Of the scripts only `install_PBD.sh` changed: it looks for the package two folders up instead of one (one line; two comments name the new folder). In PBD 1.8 the scripts were changed for version 2 (section 1); the version 1 scripts, with this README as it was, are those of the commit `7f4fbde` of `develop` (`git show 7f4fbde:models/training/<file>`).

### 3.5 To make the version 1 models again

Check out the commit `7f4fbde` (`git checkout 7f4fbde`) and follow its `README_HABROK.md`: install the package and its dependencies (`install_PBD.sh`), run the trial (`bash submit_nn.sh trial`), then the production run (`bash submit_nn.sh production`). The trees will be the same (same seeds; the simulator of PBD 1.8 gives the same trees as that of PBD 1.7 for the same seeds); the trained weights can differ a little on another machine or with another PyTorch, because training adds numbers in single precision in an order that can differ (the trial on Habrok gave the same losses as the sandbox to the printed four decimals). To make an independent replicate, change `SEED_BASE_FULL` and `SEED_BASE_EQUAL_B` in `config.sh` (keep the largest seed below 2,147,483,647).
