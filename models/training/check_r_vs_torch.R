# The log density of the base-R forward pass of PBD against PyTorch, on the 20 test trees of every member of the given model folders.
#   Rscript check_r_vs_torch.R run_v2/models_full run_v2/models_equal_b
suppressMessages(library(PBD))
worst <- 0
for (d in commandArgs(TRUE)) {
  mx <- 0
  for (k in list.files(d, "^member[0-9]+$", full.names = TRUE)) {
    m <- PBD:::pbd_nn_read_member(k); X <- as.matrix(read.table(file.path(k, "test_x.txt"))); Z <- as.matrix(read.table(file.path(k, "test_z.txt"))); lt <- scan(file.path(k, "test_logp_torch.txt"), quiet = TRUE)
    mx <- max(mx, max(abs(PBD:::pbd_nn_logp(m, X, Z) - lt)))
  }
  cat(sprintf("%-28s largest difference of the log density, R against PyTorch: %.2e %s\n", d, mx, if (mx < 1e-4) "OK" else "WRONG"))
  worst <- max(worst, mx)
}
if (worst >= 1e-4) quit(status = 1)
