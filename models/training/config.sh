# Settings shared by all steps of the PBD_NN training run.  Edit here, not in the other scripts.  Every script does:  source ./config.sh
#   MODE=trial        tiny sizes, folder trial_v2/   (run this first: a few minutes)
#   MODE=pilot        a medium test, folder pilot_v2/ (optional)
#   MODE=production   the real run, folder run_v2/
# Two models are trained, each with its own simulated trees:
#   full     5 rates: b_g, b_i (speciation initiation of good / incipient species), lambda (completion), mu_g, mu_i   (no likelihood exists)
#   equal_b  4 rates: b (= b_g = b_i), lambda, mu_g, mu_i                                                            (the model of pbd_loglik / pbd_ML)
# and maximum likelihood (pbd_ML, 4 free rates) is run on check trees of both models, for the comparison with the networks.

export R_MODULE=${R_MODULE:-R/4.5.1-gfbf-2025a}                                       # the R module of Habrok; check with `module spider R`
export PY_MODULE=${PY_MODULE:-PyTorch/2.7.1-foss-2024a-CUDA-12.6.0}                   # the PyTorch module (brings Python and numpy); check with `module spider PyTorch`
export PBD_LIB=${PBD_LIB:-$HOME/R/PBD_lib_R451}                                       # the R library with PBD (1.7 or later), treestats and their dependencies (install_PBD.sh)
MIN_PBD=1.8
MODE=${MODE:-production}
MODELS="full equal_b"

case "$MODE" in
  production)
    RUN=run_v2            # version 2 of the networks (the folder of version 1 was run/: it is not touched)
    N_TASKS=400           # simulation tasks 0..399 give the training trees, task 400 gives the held-out check trees
    N_PER_TASK=50000      # accepted trees (10 to 1,000 tips) per training task:  400 x 50,000 = 20,000,000 per model
    N_CHECK=20000         # held-out check trees per model (never used for training)
    EPOCHS=40; PATIENCE=100000   # PATIENCE=100000: no early stopping; the weights of the pass with the lowest validation loss are kept
    # A pass shows every training tree once (20 million minus 200,000 for validation, batches of 1,024: about 19,300 weight updates, 5 times as many as
    # in version 1, whose best passes were 44 to 102 of 150); the learning rate falls in a straight line from 0.001 to 0 over the EPOCHS passes.
    # Expected (version 1: 75 s per pass of 3.8 million trees on 4 cores): about 4 to 7 minutes per pass on 8 cores, so 3 to 5 hours per member.
    NDRAWS=1000           # posterior draws per check tree in the validation
    N_ML=2000             # check trees of the equal_b model on which maximum likelihood is run (the comparison where the likelihood is the right model)
    N_ML_FULL=1000        # check trees of the full model on which maximum likelihood (with b_g = b_i, a misspecified model) is run
    ML_PER_TASK=20        # trees per maximum likelihood job (pbd_ML on a tree of 971 tips: 4 s in the sandbox)
    T_SIM=12:00:00; T_MERGE=03:00:00; T_TRAIN=23:50:00; T_VAL=06:00:00; T_ML=12:00:00; T_REPORT=03:00:00
    MEM_SIM=4G; MEM_MERGE=24G; MEM_TRAIN=32G; MEM_VAL=16G; MEM_ML=3G; CPUS_TRAIN=8
    # Measured in the sandbox (2 cores, slower than Habrok: version 1 ran 2.8 times faster on Habrok than measured there): 0.12 to 0.14 s of simulation
    # and 0.13 s of summary statistics per accepted tree, so a task of 50,000 trees takes about 3.5 to 4 hours in the sandbox (expected: 1.5 to 3 hours
    # on Habrok; the time varies between tasks, because a few draws with millions of lineages take seconds each), about 1,500 core-hours per model in the
    # sandbox, expected 500 to 1,000 on Habrok.  A simulation task needs up to 2 GB (MAX_LINEAGES in prior_def.R).
    TRAIN_MAX_MIN=1380    # the training pauses itself after this many minutes in one job and continues in the next (train_mdn.py --resume)
    SEED_BASE_FULL=1000000000; SEED_BASE_EQUAL_B=1500000000 ;;
    # (task t of a model draws with seed base + t x 1,000,000 + 1, 2, 3, ...; a task of 50,000 trees needs about 250,000 draws; the largest seed is
    #  1.5e9 + 400 x 1e6 + 1e6 = 1.901e9, below 2,147,483,647, the largest seed of R; version 1 used the bases 1e8 and 4e8)
  trial)
    RUN=trial_v2          # (version 1: trial/)
    N_TASKS=2; N_PER_TASK=1500; N_CHECK=500
    EPOCHS=3; PATIENCE=100000; NDRAWS=200
    N_ML=6; N_ML_FULL=4; ML_PER_TASK=2
    T_SIM=00:30:00; T_MERGE=00:10:00; T_TRAIN=00:30:00; T_VAL=00:30:00; T_ML=00:30:00; T_REPORT=00:20:00
    MEM_SIM=4G; MEM_MERGE=4G; MEM_TRAIN=8G; MEM_VAL=8G; MEM_ML=3G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=20
    SEED_BASE_FULL=900000000; SEED_BASE_EQUAL_B=950000000 ;;
  pilot)
    # a medium-sized test (about 3 core-hours for simulation and maximum likelihood, minutes of training): 40,000 training trees per model, 3 members,
    # 300 maximum likelihood fits.  Run in the sandbox where the scripts were written (run_local.sh with JOBS=2); it can also run on Habrok.
    RUN=pilot_v2          # (version 1: pilot/)
    N_TASKS=10; N_PER_TASK=4000; N_CHECK=2000
    EPOCHS=40; PATIENCE=100000; NDRAWS=500
    N_ML=200; N_ML_FULL=100; ML_PER_TASK=10
    T_SIM=02:00:00; T_MERGE=00:20:00; T_TRAIN=02:00:00; T_VAL=01:00:00; T_ML=04:00:00; T_REPORT=00:30:00
    MEM_SIM=4G; MEM_MERGE=4G; MEM_TRAIN=8G; MEM_VAL=8G; MEM_ML=3G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=110
    SEED_BASE_FULL=2000000000; SEED_BASE_EQUAL_B=2060000000 ;;   # (outside the seeds of production)
  *) echo "MODE must be trial, pilot or production"; return 1 2>/dev/null || exit 1 ;;
esac
SEEDS_PER_TASK=1000000   # sim_task.R stops with an error if a task would need more seeds than this

# Re-simulation of the draws that the simulation gave up at the emergency brake (MAX_LINEAGES in prior_def.R), from their stored seeds, with a much
# higher limit: submit_rerun.sh, nn_rerun.sh, rerun_setup.R, rerun_task.R, rerun_summary.R.  A re-run follows exactly the path of the first simulation
# up to the old limit and then goes on, so it gives the tree that a simulation without a limit gives (if it ends below the new limit).
RERUN_N=${RERUN_N:-500}                          # draws given up per model that are re-simulated (a random sample; all of them: RERUN_N=all)
RERUN_PER_TASK=${RERUN_PER_TASK:-10}             # draws per array task
RERUN_MAX_LINEAGES=${RERUN_MAX_LINEAGES:-2e8}    # the new limit on living lineages (about 55 bytes each: 2e8 needs about 11 GB)
RERUN_TIME_LIMIT=${RERUN_TIME_LIMIT:-1800}       # seconds of CPU time per draw
T_RERUN=${T_RERUN:-12:00:00}; MEM_RERUN=${MEM_RERUN:-16G}; T_RERUN_SUMMARY=${T_RERUN_SUMMARY:-01:00:00}; MEM_RERUN_SUMMARY=${MEM_RERUN_SUMMARY:-24G}
export RERUN_N RERUN_PER_TASK RERUN_MAX_LINEAGES RERUN_TIME_LIMIT
SIM_THROTTLE=${SIM_THROTTLE:-150}   # at most this many simulation tasks of one model run at the same time (0 = no limit)
N_MEMBERS=5; [ "$MODE" = trial ] && N_MEMBERS=1; [ "$MODE" = pilot ] && N_MEMBERS=3
RESULTS_NAME=pbd_nn_v2_${MODE}_results   # name of the folder and of the tarball that collect_results.sh writes
export MODE RUN N_TASKS N_PER_TASK N_CHECK EPOCHS PATIENCE NDRAWS N_MEMBERS SEEDS_PER_TASK N_ML N_ML_FULL ML_PER_TASK MODELS

seed_base() { if [ "$1" = full ]; then echo $SEED_BASE_FULL; else echo $SEED_BASE_EQUAL_B; fi; }
n_ml() { if [ "$1" = full ]; then echo $N_ML_FULL; else echo $N_ML; fi; }
n_ml_tasks() { local n=$(n_ml $1); echo $(( (n + ML_PER_TASK - 1) / ML_PER_TASK )); }

# On Habrok the `module` command exists.  Set NO_MODULES=1 to skip it (for a test on another machine).
# The R jobs use one core: BLAS (used by treestats for the eigenvalues) must not start threads of its own.
load_r()  { if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE"; fi; export R_LIBS_USER="$PBD_LIB" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1; }
load_py() { if [ -z "$NO_MODULES" ]; then module purge; module load "$PY_MODULE"; fi; PYTHON=${PYTHON:-python}; export PYTHON; }
