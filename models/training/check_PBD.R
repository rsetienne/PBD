# Does the installed PBD (and treestats) give what the run needs?  Prints OK or WRONG (and exits with code 1).   Rscript check_PBD.R
ok <- TRUE; say <- function(good, msg) { cat(if (good) "OK     " else "WRONG  ", msg, "\n"); if (!good) ok <<- FALSE }
suppressMessages(library(PBD))
v <- as.character(packageVersion("PBD")); say(package_version(v) >= "1.8", paste("PBD version", v, "(1.8 or later needed: the simulator of version 2 of the networks)"))
say(all(c("species_stop", "full_tree") %in% names(formals(pbd_sim_fast))), "pbd_sim_fast() has the arguments of PBD 1.8 (species_stop, full_tree)")
for (f in c("pbd_sim_fast", "pbd_nn_features", "PBD_NN", "pbd_ML")) say(exists(f, asNamespace("PBD")), paste("function", f))
for (f in c("pbd_nn_build_model", "pbd_nn_posterior", "pbd_nn_logp", "pbd_nn_read_member", "pbd_nn_lognormal_prior")) say(exists(f, asNamespace("PBD")), paste("internal function", f))
say(requireNamespace("treestats", quietly = TRUE), paste("treestats", if (requireNamespace("treestats", quietly = TRUE)) as.character(packageVersion("treestats")) else "MISSING"))
# a simulation with a fixed seed: the same tree on every computer (values from the sandbox where the scripts were written)
set.seed(424242); s <- pbd_sim_fast(c(4, 2, 3, 0.4, 0.6), age = 1)
say(s$status == "ok" && s$n_species == 20 && s$n_good == 20 && s$n_incipient == 46 && abs(sum(s$tree$edge.length) - 10.185381997799) < 1e-9,
    paste("simulation with a fixed seed:", s$status, s$n_species, "tips, length", format(sum(s$tree$edge.length), digits = 12), "(expected 20 tips, length 10.185381997799)"))
f <- pbd_nn_features(s$tree)
ref <- c(gamma = -1.0544905070, colless = 3.5263605246, laplace_spectrum_e = 1.6467565939, mntd = 0.5109417462)
say(length(f) == 69 && all(is.finite(f)), paste(length(f), "summary statistics, all finite"))
same_stats <- max(abs(f[names(ref)] - ref)) < 1e-6 && abs(sum(f) - 114.1061598047) < 1e-5
txt <- paste("summary statistics of the test tree (largest difference", signif(max(abs(f[names(ref)] - ref)), 2), "; sum", format(sum(f), digits = 12), ", expected 114.1061598047 with treestats 1.71.13)")
if (as.character(packageVersion("treestats")) == "1.71.13") say(same_stats, txt) else
  cat(if (same_stats) "OK     " else "NOTE   ", txt, if (!same_stats) "\n       treestats is another version than in the sandbox: this is fine as long as the whole run (and later PBD_NN) uses the same version", "\n")
junk <- capture.output(r <- suppressWarnings(pbd_ML(ape::branching.times(s$tree), initparsopt = c(4, 0.4, 2, 0.6), idparsopt = 1:4, exteq = 0, cond = 1, verbose = FALSE)))
say(isTRUE(r$conv == 0) && is.finite(r$loglik), paste("maximum likelihood runs: loglik", round(r$loglik, 4)))
if (ok) cat("OK: the package fits these scripts.\n") else { cat("WRONG: see above. Do not submit anything.\n"); quit(status = 1) }
