# Settings shared by all steps of the PBD_NN training run.  Edit here, not in the other scripts.  Every script does:  source ./config.sh
#   MODE=trial        tiny sizes, folder trial/   (run this first: a few minutes)
#   MODE=pilot        a medium test, folder pilot/ (optional)
#   MODE=production   the real run, folder run/
# Two models are trained, each with its own simulated trees:
#   full     5 rates: b_g, b_i (speciation initiation of good / incipient species), lambda (completion), mu_g, mu_i   (no likelihood exists)
#   equal_b  4 rates: b (= b_g = b_i), lambda, mu_g, mu_i                                                            (the model of pbd_loglik / pbd_ML)
# and maximum likelihood (pbd_ML, 4 free rates) is run on check trees of both models, for the comparison with the networks.

export R_MODULE=${R_MODULE:-R/4.5.1-gfbf-2025a}                                       # the R module of Habrok; check with `module spider R`
export PY_MODULE=${PY_MODULE:-PyTorch/2.7.1-foss-2024a-CUDA-12.6.0}                   # the PyTorch module (brings Python and numpy); check with `module spider PyTorch`
export PBD_LIB=${PBD_LIB:-$HOME/R/PBD_lib_R451}                                       # the R library with PBD (1.7 or later), treestats and their dependencies (install_PBD.sh)
MIN_PBD=1.7
MODE=${MODE:-production}
MODELS="full equal_b"

case "$MODE" in
  production)
    RUN=run
    N_TASKS=100           # simulation tasks 0..99 give the training trees, task 100 gives the held-out check trees
    N_PER_TASK=40000      # accepted trees (10 to 500 tips) per training task:  100 x 40,000 = 4,000,000 per model
    N_CHECK=20000         # held-out check trees per model (never used for training)
    EPOCHS=150; PATIENCE=100000   # PATIENCE=100000: no early stopping; the weights of the pass with the lowest validation loss are kept
    # A pass shows every training tree once (4 million minus 200,000 for validation, batches of 1,024: about 3,700 weight updates); the learning rate falls
    # in a straight line from 0.001 to 0 over the EPOCHS passes.  Expected (from BDR, 4 cores): about 40 to 70 s per pass, so 2 to 3 hours per member.
    NDRAWS=1000           # posterior draws per check tree in the validation
    N_ML=2000             # check trees of the equal_b model on which maximum likelihood is run (the comparison where the likelihood is the right model)
    N_ML_FULL=1000        # check trees of the full model on which maximum likelihood (with b_g = b_i, a misspecified model) is run
    ML_PER_TASK=20        # trees per maximum likelihood job
    T_SIM=08:00:00; T_MERGE=01:00:00; T_TRAIN=23:50:00; T_VAL=04:00:00; T_ML=12:00:00; T_REPORT=02:00:00
    MEM_SIM=3G; MEM_MERGE=8G; MEM_TRAIN=16G; MEM_VAL=16G; MEM_ML=3G; CPUS_TRAIN=4
    # Measured on 2 cores in the sandbox: about 0.14 s per accepted tree (the summary statistics take 95% of it; 0.9 s for a tree of 500 tips),
    # so a task of 40,000 trees takes about 1.5 to 2 hours, and the simulation about 160 core-hours per model.
    TRAIN_MAX_MIN=1380    # the training pauses itself after this many minutes in one job and continues in the next (train_mdn.py --resume)
    SEED_BASE_FULL=100000000; SEED_BASE_EQUAL_B=400000000 ;;
    # (task t of a model draws with seed base + t x 1,000,000 + 1, 2, 3, ...; a task of 40,000 trees needs about 200,000 draws; the largest seed is
    #  4e8 + 100 x 1e6 + 1e6 = 5.01e8, below 2,147,483,647, the largest seed of R)
  trial)
    RUN=trial
    N_TASKS=2; N_PER_TASK=1500; N_CHECK=500
    EPOCHS=3; PATIENCE=100000; NDRAWS=200
    N_ML=6; N_ML_FULL=4; ML_PER_TASK=2
    T_SIM=00:30:00; T_MERGE=00:10:00; T_TRAIN=00:30:00; T_VAL=00:30:00; T_ML=00:30:00; T_REPORT=00:20:00
    MEM_SIM=3G; MEM_MERGE=4G; MEM_TRAIN=8G; MEM_VAL=8G; MEM_ML=3G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=20
    SEED_BASE_FULL=900000000; SEED_BASE_EQUAL_B=950000000 ;;
  pilot)
    # a medium-sized test (about 3 core-hours for simulation and maximum likelihood, minutes of training): 40,000 training trees per model, 3 members,
    # 300 maximum likelihood fits.  Run in the sandbox where the scripts were written (run_local.sh with JOBS=2); it can also run on Habrok.
    RUN=pilot
    N_TASKS=10; N_PER_TASK=4000; N_CHECK=2000
    EPOCHS=40; PATIENCE=100000; NDRAWS=500
    N_ML=200; N_ML_FULL=100; ML_PER_TASK=10
    T_SIM=02:00:00; T_MERGE=00:20:00; T_TRAIN=02:00:00; T_VAL=01:00:00; T_ML=04:00:00; T_REPORT=00:30:00
    MEM_SIM=3G; MEM_MERGE=4G; MEM_TRAIN=8G; MEM_VAL=8G; MEM_ML=3G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=110
    SEED_BASE_FULL=1700000000; SEED_BASE_EQUAL_B=1800000000 ;;
  *) echo "MODE must be trial, pilot or production"; return 1 2>/dev/null || exit 1 ;;
esac
SEEDS_PER_TASK=1000000   # sim_task.R stops with an error if a task would need more seeds than this
SIM_THROTTLE=${SIM_THROTTLE:-150}   # at most this many simulation tasks of one model run at the same time (0 = no limit)
N_MEMBERS=5; [ "$MODE" = trial ] && N_MEMBERS=1; [ "$MODE" = pilot ] && N_MEMBERS=3
RESULTS_NAME=pbd_nn_${MODE}_results   # name of the folder and of the tarball that collect_results.sh writes
export MODE RUN N_TASKS N_PER_TASK N_CHECK EPOCHS PATIENCE NDRAWS N_MEMBERS SEEDS_PER_TASK N_ML N_ML_FULL ML_PER_TASK MODELS

seed_base() { if [ "$1" = full ]; then echo $SEED_BASE_FULL; else echo $SEED_BASE_EQUAL_B; fi; }
n_ml() { if [ "$1" = full ]; then echo $N_ML_FULL; else echo $N_ML; fi; }
n_ml_tasks() { local n=$(n_ml $1); echo $(( (n + ML_PER_TASK - 1) / ML_PER_TASK )); }

# On Habrok the `module` command exists.  Set NO_MODULES=1 to skip it (for a test on another machine).
# The R jobs use one core: BLAS (used by treestats for the eigenvalues) must not start threads of its own.
load_r()  { if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE"; fi; export R_LIBS_USER="$PBD_LIB" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1; }
load_py() { if [ -z "$NO_MODULES" ]; then module purge; module load "$PY_MODULE"; fi; PYTHON=${PYTHON:-python}; export PYTHON; }
