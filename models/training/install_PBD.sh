#!/bin/bash
# Installs PBD (from this repository) and the R packages it needs (from CRAN, among them treestats) into a personal library, and tests the result.
# Run it ONCE, by hand, on an interactive node of Habrok (R packages are compiled):
#     srun --time=01:00:00 --cpus-per-task=2 --mem=4GB --pty bash
#     bash install_PBD.sh                        # PBD from the repository that this folder is in (models/training/ of the PBD repository)
#     bash install_PBD.sh /path/to/PBD_x.y.tar.gz   # or from a tarball, or from another folder with the package
# It uses R_MODULE and PBD_LIB of config.sh.  Use a library folder that is new for this R version.  Running it again reinstalls PBD only.
set -e
cd "$(dirname "$0")"; HERE=$PWD; source ./config.sh
mkdir -p "$PBD_LIB"; if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE"; fi; export R_LIBS_USER="$PBD_LIB"
is_pbd_dir() { [ -f "$1/DESCRIPTION" ] && grep -q '^Package: PBD' "$1/DESCRIPTION"; }
SRC=${1:-$PBD_SRC}
if [ -z "$SRC" ]; then if is_pbd_dir "$HERE/../.."; then SRC=$(cd "$HERE/../.." && pwd); else SRC=$(ls -t "$HERE"/PBD_*.tar.gz 2>/dev/null | head -n 1); fi; fi
[ -n "$SRC" ] && { [ -f "$SRC" ] || is_pbd_dir "$SRC"; } || { echo "cannot find PBD: give a tarball or a folder as the first argument (or set PBD_SRC)"; exit 1; }
echo "installing the packages from CRAN and PBD from $SRC into $PBD_LIB"
Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); lib <- Sys.getenv("R_LIBS_USER");
            want <- c("Rcpp", "RcppEigen", "BH", "deSolve", "ade4", "ape", "DDD", "Matrix", "phytools", "testit", "treestats", "testthat");
            need <- setdiff(want, rownames(installed.packages(lib.loc = c(lib, .libPaths()))));
            if (length(need)) install.packages(need, lib = lib, Ncpus = 2);
            miss <- setdiff(want, rownames(installed.packages(lib.loc = c(lib, .libPaths())))); if (length(miss)) stop("not installed: ", paste(miss, collapse = ", "))'
if [ -d "$SRC" ]; then                      # a folder: build the tarball first (.Rbuildignore leaves out models/)
  W=$(mktemp -d); (cd "$W" && R CMD build --no-build-vignettes --no-manual "$SRC"); SRC=$(ls "$W"/PBD_*.tar.gz | head -n 1)
fi
R CMD INSTALL --library="$PBD_LIB" "$SRC"
Rscript check_PBD.R
