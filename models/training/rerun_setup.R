# Re-simulation of the draws given up, step 1: choose the draws.
#   Rscript rerun_setup.R <full|equal_b> <data folder of the run (run_v2/data_<model>)> <output .rds> <number of draws, or "all">
# Takes the draws that the simulation gave up at the emergency brake ("many_lineages") or at the time limit ("time_limit") from bad_draws.rds, and
# keeps a random sample of them (with a fixed seed, so the same sample every time).  The draws with no surviving clade are not taken: a higher limit
# on the lineages does not change them.
a <- commandArgs(TRUE); model <- a[1]; datadir <- a[2]; out <- a[3]; n <- a[4]
b <- readRDS(file.path(datadir, "bad_draws.rds"))
b <- b[b[, "status"] %in% c("many_lineages", "time_limit"), , drop = FALSE]
totals <- c(many_lineages = sum(b[, "status"] == "many_lineages"), time_limit = sum(b[, "status"] == "time_limit"))
cat(model, ":", totals[["many_lineages"]], "draws given up at the emergency brake,", totals[["time_limit"]], "at the time limit\n")
if (!identical(n, "all")) {
  n <- as.integer(n)
  set.seed(20261217)
  keep <- sort(c(which(b[, "status"] == "time_limit"),
                 sample(which(b[, "status"] == "many_lineages"), min(n, sum(b[, "status"] == "many_lineages")))))
  b <- b[keep, , drop = FALSE]
}
s <- data.frame(seed = as.numeric(b[, "seed"]), status_before = b[, "status"], secs_before = as.numeric(b[, "secs"]), stringsAsFactors = FALSE)
s$order <- seq_len(nrow(s))
saveRDS(list(model = model, draws = s, rates = b[, setdiff(colnames(b), c("seed", "status", "secs")), drop = FALSE], totals = totals,
             sampled_all = identical(n, "all")), out)
cat(model, ":", nrow(s), "draws chosen for the re-simulation\n")
