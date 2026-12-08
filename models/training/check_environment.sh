#!/bin/bash
# Checks that the modules and packages of the run are there.  Run it on an interactive node after install_PBD.sh:  bash check_environment.sh
# It changes nothing.  Each step prints OK, WRONG, FAILED or TIMEOUT (a step is stopped after CHECK_TIMEOUT seconds, default 300).
cd "$(dirname "$0")"; source ./config.sh
T=${CHECK_TIMEOUT:-300}
say()  { echo; echo "[$(date +%H:%M:%S)] $*"; }
run()  { local t0=$SECONDS; timeout "$T" "$@"; local rc=$?
         if [ $rc -eq 124 ]; then echo "TIMEOUT  stopped after $T s"; elif [ $rc -ne 0 ]; then echo "FAILED   (exit code $rc)"; else echo "(took $((SECONDS - t0)) s)"; fi; return 0; }
say "1. R: loading the module $R_MODULE (the R library is $PBD_LIB)"
module purge; module load "$R_MODULE" && echo "OK  module $R_MODULE" || echo "WRONG  the module $R_MODULE cannot be loaded: look with 'module spider R' and edit R_MODULE in config.sh"
export R_LIBS_USER="$PBD_LIB"
say "2. R: the packages, and does PBD give the numbers the run needs? (check_PBD.R)"
run Rscript check_PBD.R
say "3. Python: loading the module $PY_MODULE"
module purge; module load "$PY_MODULE" && echo "OK  module $PY_MODULE" || echo "WRONG  the module $PY_MODULE cannot be loaded: look with 'module spider PyTorch' and edit PY_MODULE in config.sh"
say "4. Python: importing numpy and torch (the FIRST import on a node can take minutes)"
run python -c "import sys, numpy, torch; print('OK  python', sys.version.split()[0], ' numpy', numpy.__version__, ' torch', torch.__version__)"
say "5. The folder"
echo "this folder should be on /scratch:  $(pwd)"; case "$(pwd)" in /scratch/*) echo "OK";; *) echo "WARNING  not on /scratch";; esac
echo; echo "[$(date +%H:%M:%S)] done"
