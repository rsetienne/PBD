# PBD_vignette_precompute.R
#
# Makes the file PBD_vignette_results.rds that the vignette "PBD_NN" reads.
# The vignette would need the trained neural networks (which are not in the package) and would take long to build (maximum likelihood) if it did
# these computations itself.  Everything here is made by the functions of the package, with the seeds given below, so the file can be made again:
#
#   Rscript PBD_vignette_precompute.R <folder with PBD_NN_full_v1.rds and PBD_NN_equal_b_v1.rds> <output file> [folder results_v1 of the repository]
#
# (the model files are those of pbd_nn_download_model("full") and pbd_nn_download_model("equal_b"); the output file is PBD_vignette_results.rds;
# the third argument is the folder models/training/results_v1 of the repository, with the tables of the validation of the version 1 models).
args <- commandArgs(trailingOnly = TRUE)
model_dir <- args[1]
out_file <- if (length(args) >= 2) args[2] else "PBD_vignette_results.rds"
results_dir <- if (length(args) >= 3) args[3] else NA
suppressPackageStartupMessages(library(PBD))
files <- c(full = file.path(model_dir, "PBD_NN_full_v1.rds"), equal_b = file.path(model_dir, "PBD_NN_equal_b_v1.rds"))
stopifnot(all(file.exists(files)))

res <- list(info = list(PBD_version = as.character(packageVersion("PBD")), treestats_version = as.character(packageVersion("treestats")),
                        R_version = R.version.string, date = as.character(Sys.Date()), model_files = unname(basename(files))))

# ---- 1. a tree with equal speciation-initiation rates (b_g = b_i), the model of pbd_loglik and pbd_ML ---------------------------------------
# pbd_sim_fast takes the rates in the order of pbd_sim: b_g, lambda, b_i, mu_g, mu_i
pars1 <- c(b_g = 0.5, lambda = 0.3, b_i = 0.5, mu_g = 0.05, mu_i = 0.05)
set.seed(1)
sim1 <- pbd_sim_fast(pars1, age = 10)
tree1 <- sim1$tree
res$example1 <- list(pars = pars1, age = 10, seed = 1, newick = ape::write.tree(tree1), tips = length(tree1$tip.label),
                     n_good = sim1$n_good, n_incipient = sim1$n_incipient)

# maximum likelihood: all four rates of the likelihood free (b, mu_1 = mu_g, lambda_1 = lambda, mu_2 = mu_i), conditioned on survival
brts1 <- ape::branching.times(tree1)
t0 <- proc.time()[["elapsed"]]
junk <- utils::capture.output(ml1 <- pbd_ML(brts1, initparsopt = c(0.4, 0.1, 0.4, 0.1), idparsopt = 1:4, exteq = 0, cond = 1, btorph = 1, soc = 2, verbose = FALSE))
res$ml1 <- list(fit = ml1, seconds = proc.time()[["elapsed"]] - t0,
                durspec = pbd_durspec_mean(c(ml1$b, ml1$lambda_1, ml1$mu_2)),
                loglik_truth = pbd_loglik(c(0.5, 0.05, 0.3, 0.05), pars2 = c(1, 1, 2, 0, "lsoda", 0, 0), brts = brts1))
print(ml1)

# the two networks on the same tree
res$nn1_equal_b <- PBD_NN(tree1, type = "equal_b", model = files["equal_b"], seed = 1, n_draws = 2000)
res$nn1_full <- PBD_NN(tree1, type = "full", model = files["full"], seed = 1, n_draws = 2000)
print(res$nn1_equal_b); print(res$nn1_full)

# ---- 2. a tree with different speciation-initiation rates (b_i = 3 b_g): only the full model fits ------------------------------------------
pars2 <- c(b_g = 0.3, lambda = 0.3, b_i = 0.9, mu_g = 0.05, mu_i = 0.05)
set.seed(2)
sim2 <- pbd_sim_fast(pars2, age = 10)
tree2 <- sim2$tree
res$example2 <- list(pars = pars2, age = 10, seed = 2, newick = ape::write.tree(tree2), tips = length(tree2$tip.label),
                     n_good = sim2$n_good, n_incipient = sim2$n_incipient)
res$nn2_full <- PBD_NN(tree2, type = "full", model = files["full"], seed = 1, n_draws = 2000)
res$nn2_equal_b <- PBD_NN(tree2, type = "equal_b", model = files["equal_b"], seed = 1, n_draws = 2000)
junk <- utils::capture.output(ml2 <- pbd_ML(ape::branching.times(tree2), initparsopt = c(0.5, 0.1, 0.4, 0.1), idparsopt = 1:4, exteq = 0, cond = 1, btorph = 1, soc = 2, verbose = FALSE))
res$ml2 <- list(fit = ml2, durspec = pbd_durspec_mean(c(ml2$b, ml2$lambda_1, ml2$mu_2)))
print(res$nn2_full); print(ml2)

# ---- 3. the validation of the version 1 models (tables of the report of the training run) -------------------------------------------------
if (!is.na(results_dir)) {
  res$validation <- list(full = utils::read.csv(file.path(results_dir, "validation_full.csv")),
                         equal_b = utils::read.csv(file.path(results_dir, "validation_equal_b.csv")),
                         ml_errors = utils::read.csv(file.path(results_dir, "ml_vs_nn_equal_b_errors.csv")),
                         report_lines = readLines(file.path(results_dir, "report.md")))
}
saveRDS(res, out_file, compress = "xz")
cat("written:", out_file, "\n")
