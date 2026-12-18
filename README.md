# PBD

Branch|[![Travis CI logo](TravisCI.png)](https://travis-ci.org)|[![Codecov logo](Codecov.png)](https://www.codecov.io)
---|---|---
master|[![Build Status](https://travis-ci.org/rsetienne/PBD.svg?branch=master)](https://travis-ci.org/rsetienne/PBD) | [![codecov.io](https://codecov.io/github/rsetienne/PBD/coverage.svg?branch=master)](https://codecov.io/github/rsetienne/PBD?branch=master)
master|[![Build Status](https://travis-ci.org/richelbilderbeek/PBD.svg?branch=master)](https://travis-ci.org/richelbilderbeek/PBD) | [![codecov.io](https://codecov.io/github/richelbilderbeek/PBD/coverage.svg?branch=master)](https://codecov.io/github/richelbilderbeek/PBD?branch=master)
develop|[![Build Status](https://travis-ci.org/richelbilderbeek/PBD.svg?branch=develop)](https://travis-ci.org/richelbilderbeek/PBD) | [![codecov.io](https://codecov.io/github/richelbilderbeek/PBD/coverage.svg?branch=develop)](https://codecov.io/github/richelbilderbeek/PBD?branch=develop)

[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/PBD)](https://cran.r-project.org/package=PBD)
[![](https://cranlogs.r-pkg.org/badges/grand-total/PBD)]( https://CRAN.R-project.org/package=PBD)
[![](https://cranlogs.r-pkg.org/badges/PBD)](https://CRAN.R-project.org/package=PBD)

Protracted Birth-Death model in R

This is a development version before the official release on CRAN.

## Installing PBD

The PBD package has a stable version on CRAN and 
a development version on GitHub.

### From CRAN

From within R, do:

```
install.packages("PBD")
```

### From GitHub

The package is at the top level of the repository:

```
remotes::install_github("rsetienne/PBD")             # master
remotes::install_github("rsetienne/PBD@develop")     # development version
```

## Neural network estimation (PBD_NN)

`PBD_NN()` estimates the rates of the protracted birth-death model from one tree with a trained neural network, also for the model in which good and incipient species have different speciation-initiation rates. The trained networks are in the folder [`models/`](models) of this repository and are downloaded once from R:

```
library(PBD)
options(PBD.model_dir = "~/PBD_models")   # a folder of your choice
pbd_nn_download_model("full")             # or "equal_b"
fit <- PBD_NN(tree, type = "full")
```

See the vignette `vignette("PBD", package = "PBD")` (simulation, plotting, maximum likelihood and the neural networks), [`models/README.md`](models/README.md) and, for the training on a cluster, [`models/training/README.md`](models/training/README.md).

## Using PBD as a package dependency

### From CRAN

To your DESCRIPTION file, add `PBD` as any normal package.

If your package directly uses `PBD`:

```
Imports:
  PBD
```

If your package uses `PBD` in its perepherals (e.g. vignettes and tests):

```
Suggests:
  PBD
```

### From GitHub

```
Remotes:
  rsetienne/PBD
```
