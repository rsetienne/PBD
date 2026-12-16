context("PBD_NN")

toy <- function(f) testthat::test_path("nn_toy", f)

test_that("the summary statistics: names, scale and rotation invariance", {
  skip_if_not_installed("treestats", minimum_version = "1.71.13")
  set.seed(1)
  s <- pbd_sim_fast(c(3, 2, 3, 0.3, 0.3), age = 1)
  f <- pbd_nn_features(s$tree)
  expect_equal(names(f), pbd_nn_feature_names())
  expect_equal(length(f), 69)
  expect_true(all(is.finite(f)))
  expect_setequal(pbd_nn_feature_names(), setdiff(treestats::list_statistics(), c("crown_age", "tree_height")))
  tr <- s$tree; tr$edge.length <- tr$edge.length * 7.5
  f2 <- pbd_nn_features(tr)
  expect_equal(attr(f2, "crown_age"), 7.5)
  expect_equal(as.numeric(f), as.numeric(f2), tolerance = 1e-6)
  tr2 <- ape::rotateConstr(tr, rev(tr$tip.label))
  expect_equal(as.numeric(pbd_nn_features(tr2)), as.numeric(f2), tolerance = 1e-8)
  # small rounding of the tip depths is removed; a tree that is clearly not ultrametric is refused
  tr3 <- tr; tr3$edge.length[tr3$edge[, 2] == 1] <- tr3$edge.length[tr3$edge[, 2] == 1] + 1e-6
  expect_equal(as.numeric(pbd_nn_features(tr3)), as.numeric(f2), tolerance = 1e-5)
  tr4 <- tr; tr4$edge.length[tr4$edge[, 2] == 1] <- tr4$edge.length[tr4$edge[, 2] == 1] + 1
  expect_error(pbd_nn_features(tr4), "not ultrametric")
  expect_error(pbd_nn_features(ape::rtree(10)), "ultrametric")
})

test_that("the forward pass of R equals that of PyTorch", {
  m <- PBD:::pbd_nn_read_member(toy("member0_full"))
  X <- as.matrix(utils::read.table(toy("member0_full/test_x.txt")))
  Z <- as.matrix(utils::read.table(toy("member0_full/test_z.txt")))
  lt <- scan(toy("member0_full/test_logp_torch.txt"), quiet = TRUE)
  expect_equal(m$D, 5)
  expect_lt(max(abs(PBD:::pbd_nn_logp(m, X, Z) - lt)), 1e-4)
})

test_that("the posterior draws of the mixture have the density that the network says", {
  model <- readRDS(toy("PBD_NN_equal_b_toy.rds"))
  m <- model$members[[1]]; model1 <- model; model1$members <- list(m)
  x <- matrix(stats::rnorm(69), 1)
  fw <- list(PBD:::pbd_nn_forward(m, x))
  set.seed(5)
  zs <- PBD:::pbd_nn_sample_i(fw, 1, 20000, D = 4)
  # the mean of the draws is the mean of the mixture
  w <- exp(fw[[1]]$lw[1, ]); mu <- fw[[1]]$mu[1, , ]
  expect_equal(colMeans(zs), as.numeric(w %*% mu), tolerance = 0.05)
})

test_that("PBD_NN runs for both models and gives sensible output", {
  skip_if_not_installed("treestats", minimum_version = "1.71.13")
  set.seed(2)
  repeat { s <- pbd_sim_fast(c(4, 2, 4, 0.3, 0.3), age = 1); if (s$status == "ok" && s$n_species >= 10 && s$n_species <= 200) break }
  tr <- s$tree; tr$edge.length <- tr$edge.length * 5
  for (type in c("full", "equal_b")) {
    fit <- suppressWarnings(PBD_NN(tr, type = type, model = toy(paste0("PBD_NN_", type, "_toy.rds")), n_draws = 2000, seed = 1))
    expect_s3_class(fit, "pbd_nn")
    pn <- PBD:::pbd_nn_par_names[[type]]
    expect_equal(colnames(fit$draws), pn)
    expect_equal(nrow(fit$draws), 2000)
    expect_true(all(is.finite(fit$draws)) && all(fit$draws > 0))
    expect_equal(fit$crown_age, 5)
    # rates per unit of time are those per crown age divided by the crown age
    expect_equal(fit$summary$median[match(pn, fit$summary$parameter)] * 5, fit$summary$median_per_crown_age[match(pn, fit$summary$parameter)], tolerance = 1e-10)
    expect_true(all(fit$summary$lower <= fit$summary$median & fit$summary$median <= fit$summary$upper))
    expect_true("durspec_mean" %in% fit$summary$parameter)
    ids <- match("durspec_mean", fit$summary$parameter)
    expect_equal(fit$summary$median_per_crown_age[ids], fit$summary$median[ids] / 5, tolerance = 1e-10)   # a duration: in crown ages
    if (type == "full") { expect_true(fit$prob_bi_gt_bg >= 0 && fit$prob_bi_gt_bg <= 1); expect_true("b_i_over_b_g" %in% fit$summary$parameter) }
    out <- utils::capture.output(print(fit))
    expect_true(any(grepl("PBD_NN", out)))
    expect_identical(summary(fit), fit$summary)
    f <- tempfile(fileext = ".pdf"); grDevices::pdf(f)
    expect_silent(plot(fit)); expect_silent(plot(fit, which = "pairs"))
    grDevices::dev.off(); unlink(f)
    # the same seed gives the same draws
    fit2 <- suppressWarnings(PBD_NN(tr, type = type, model = toy(paste0("PBD_NN_", type, "_toy.rds")), n_draws = 2000, seed = 1))
    expect_equal(fit$draws, fit2$draws)
    # an explicit crown age
    fit3 <- suppressWarnings(PBD_NN(tr, type = type, model = toy(paste0("PBD_NN_", type, "_toy.rds")), n_draws = 2000, seed = 1, crown_age = 10))
    expect_equal(fit3$summary$median[1], fit$summary$median[1] / 2, tolerance = 1e-10)
  }
})

test_that("PBD_NN refuses trees outside the window and wrong models", {
  skip_if_not_installed("treestats", minimum_version = "1.71.13")
  set.seed(9)
  tr <- ape::rcoal(6); tr$edge.length <- tr$edge.length / max(ape::branching.times(tr))
  expect_error(PBD_NN(tr, type = "equal_b", model = toy("PBD_NN_equal_b_toy.rds")), "trained on trees with 10 to 500 tips")
  tr <- ape::rcoal(30)
  expect_error(PBD_NN(tr, type = "full", model = toy("PBD_NN_equal_b_toy.rds")), "trained for type")
  expect_error(PBD_NN(tr, type = "full", model = toy("no_such_file.rds")), "not found")
  d <- tempfile("pbd_models_"); dir.create(d)
  op <- options(PBD.model_dir = d); on.exit(options(op))
  expect_error(PBD_NN(tr, type = "full"), "No trained model for type = 'full'")
  expect_error(PBD_NN(tr, type = "full"), "pbd_nn_download_model", fixed = TRUE)
  file.copy(toy("PBD_NN_full_toy.rds"), file.path(d, "PBD_NN_full_v1.rds"))           # under the name that pbd_nn_download_model uses
  fit <- suppressWarnings(PBD_NN(tr, type = "full", n_draws = 500, seed = 3))
  expect_s3_class(fit, "pbd_nn")
  fit2 <- suppressWarnings(PBD_NN(tr, type = "full", model = toy("PBD_NN_full_toy.rds"), n_draws = 500, seed = 3))
  expect_identical(fit$draws, fit2$draws)
  expect_error(PBD_NN(tr, type = "equal_b"), "No trained model for type = 'equal_b'")
})

test_that("the mean duration of speciation of the draws is that of pbd_durspec_mean", {
  p <- rbind(c(0.5, 0.3, 0.1), c(0, 0.3, 0.1), c(2, 1, 0), c(3, 50, 2))
  expect_equal(PBD:::pbd_nn_durspec_mean(p[, 1], p[, 2], p[, 3]), apply(p, 1, pbd_durspec_mean), tolerance = 1e-10)
})

test_that("the prior and the simulation parameters", {
  pr <- PBD:::pbd_nn_lognormal_prior("full")
  expect_equal(pr$par, c("b_g", "b_i", "lambda", "mu_g", "mu_i"))
  expect_equal(unname(exp(pr$meanlog + 1.96 * pr$sdlog)), unname(pr$U), tolerance = 1e-10)
  expect_equal(PBD:::pbd_nn_sim_pars(c(1, 2, 3, 4, 5), "full"), matrix(c(1, 3, 2, 4, 5), 1))
  expect_equal(PBD:::pbd_nn_sim_pars(c(1, 3, 4, 5), "equal_b"), matrix(c(1, 3, 1, 4, 5), 1))
})

test_that("the corner of the prior with missing training trees (version 2) is recognised and reported", {
  m2 <- list(type = "full", window = c(10L, 1000L), info = list(max_lineages = 3e7))
  reg <- PBD:::pbd_nn_incomplete_region(m2)
  expect_identical(reg$b, "b_i"); expect_equal(reg$b_min, 15); expect_equal(reg$lambda_max, 3e-3)
  m2$type <- "equal_b"; expect_identical(PBD:::pbd_nn_incomplete_region(m2)$b, "b")
  expect_null(PBD:::pbd_nn_incomplete_region(list(type = "full", window = c(10L, 500L), info = list(max_lineages = 2e5))))   # version 1
  expect_null(PBD:::pbd_nn_incomplete_region(list(type = "full", window = c(10L, 1000L), info = list())))
  dr <- cbind(b_g = 1, b_i = c(20, 20, 5, 30), lambda = c(1e-3, 0.1, 1e-4, 2e-3), mu_g = 0.1, mu_i = 0.1)
  expect_equal(PBD:::pbd_nn_share_incomplete(dr, reg), 0.5)
  skip_if_not_installed("treestats", minimum_version = "1.71.13")
  set.seed(4)
  repeat { s <- pbd_sim_fast(c(4, 2, 4, 0.3, 0.3), age = 1); if (s$status == "ok" && s$n_species >= 10 && s$n_species <= 200) break }
  fit <- suppressWarnings(PBD_NN(s$tree, type = "full", model = toy("PBD_NN_full_toy.rds"), n_draws = 200, seed = 1))
  expect_true(is.na(fit$share_incomplete))                            # the toy model has no such corner
  mt <- readRDS(toy("PBD_NN_full_toy.rds")); mt$window <- c(10L, 1000L); mt$info$max_lineages <- 3e7
  fit2 <- suppressWarnings(PBD_NN(s$tree, type = "full", model = mt, n_draws = 200, seed = 1))
  expect_equal(fit2$share_incomplete, mean(fit2$draws[, "b_i"] > 15 & fit2$draws[, "lambda"] < 3e-3))
  expect_identical(any(grepl("training trees are missing", fit2$warnings)), fit2$share_incomplete > 0.05)
})
