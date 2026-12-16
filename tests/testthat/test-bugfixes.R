context("bug fixes of PBD 1.7")

test_that("pbd_ML: mu_2 equals mu_1 with exteq = 1 when mu_1 is fixed", {
  out <- suppressWarnings(utils::capture.output(
    r <- pbd_ML(brts = 1:10, initparsopt = c(0.5, 1), idparsopt = c(1, 3),
                idparsfix = 2, parsfix = 0.05, exteq = 1, verbose = FALSE)
  ))
  expect_equal(r$mu_1, 0.05)
  expect_equal(r$mu_2, r$mu_1)
})

test_that("pbd_LR has a valid default for num_cycles", {
  expect_equal(eval(formals(pbd_LR)$num_cycles), 1)
})

test_that("durations of speciation for instantaneous completion", {
  expect_equal(pbd_durspec_moment(c(0.5, Inf, 0.1), 0), 1)
  expect_equal(pbd_durspec_moment(c(0.5, Inf, 0.1), 1), 0)
  expect_equal(pbd_durspec_var(c(0.5, Inf, 0.1)), 0)
  expect_equal(pbd_durspec_mode(c(0.5, Inf, 0.1)), 0)
  # finite rates are unchanged
  expect_equal(pbd_durspec_moment(c(0.5, 0.3, 0.1), 1),
               pbd_durspec_mean(c(0.5, 0.3, 0.1)), tolerance = 1e-6)
})

test_that("pbd_loglik: conditioning on a lower bound of the number of species for a stem age", {
  br <- c(5, 3, 2, 1)
  p <- c(0.6, 0.1, 0.8, 0.1)
  l_inf <- pbd_loglik(p, pars2 = c(2, 1, 1, 0, "lsoda", 3, Inf), brts = br)
  l_big <- pbd_loglik(p, pars2 = c(2, 1, 1, 0, "lsoda", 3, 3000), brts = br)
  expect_equal(l_inf, l_big, tolerance = 1e-6)
  l_c1 <- pbd_loglik(p, pars2 = c(1, 1, 1, 0, "lsoda", 0, 0), brts = br)
  l_c2 <- pbd_loglik(p, pars2 = c(2, 1, 1, 0, "lsoda", 1, Inf), brts = br)
  expect_equal(l_c1, l_c2)
  # crown age: unchanged
  l_inf <- pbd_loglik(p, pars2 = c(2, 1, 2, 0, "lsoda", 4, Inf), brts = br)
  l_big <- pbd_loglik(p, pars2 = c(2, 1, 2, 0, "lsoda", 4, 3000), brts = br)
  expect_equal(l_inf, l_big, tolerance = 1e-6)
})

test_that("pbd_loglik: time-dependent speciation-initiation rate", {
  br <- c(5, 3, 2, 1)
  p <- c(0.6, 0.1, 0.8, 0.1)
  f <- c(function(t, pars) pars[1] * exp(-pars[5] * t),
         function(t, pars) pars[2], function(t, pars) pars[3], function(t, pars) pars[4])
  # with a zero time coefficient the time-dependent version is the constant one
  expect_silent(l0 <- pbd_loglik(c(p, 0), pars1f = f, pars2 = c(1, 1, 2, 0, "lsoda", 0, 0), brts = br))
  expect_equal(l0, pbd_loglik(p, pars2 = c(1, 1, 2, 0, "lsoda", 0, 0), brts = br))
  # b is evaluated at the nodes (all branching times but the crown age):
  # a change of the rate after the crown age only works through the ODE, never through log(b) of the crown
  l1 <- pbd_loglik(c(p, 0.1), pars1f = f, pars2 = c(1, 1, 2, 0, "lsoda", 0, 0), brts = br)
  expect_true(is.finite(l1))
})

test_that("pbd_brts_density returns its value visibly", {
  expect_true(withVisible(pbd_brts_density(c(0.2, 0.1, 1, 0.1), brts = 1:3))$visible)
})

test_that("checkgood follows the ancestry through incipient parents", {
  # side 2: 2 is the root (incipient daughter of 1), completes at 0.2 (species 5); 3 is born from good 2 at 0.3;
  # 4 is born from incipient 3 at 0.4 (parent -3); 2 and 3 die; 4 is an extant incipient species of species 5
  L <- rbind(c(2, 1, 0, 0.2, 0.9, 5), c(3, 2, 0.3, -1, 0.8, 5), c(4, -3, 0.4, -1, -1, 5))
  expect_equal(PBD:::checkgood(L, si = -4, sg = NULL), 1)
  # the same lineage when 2 never completed: no new species
  L[1, 4] <- -1; L[, 6] <- 1
  expect_equal(PBD:::checkgood(L, si = -4, sg = NULL), 0)
})

test_that("pbd_sim: limitsize also applies to the second crown lineage", {
  set.seed(3)
  for (r in 1:5) {
    s <- pbd_sim(c(3, 0.5, 3, 0, 0), age = 1, limitsize = 15)
    L0 <- s$L0
    k <- which(L0[, 2] == 1 & L0[, 3] == 0)[1]
    expect_true(sum(L0[1:(k - 1), 5] == -1) <= 15)
    expect_true(sum(L0[k:nrow(L0), 5] == -1) <= 15)
  }
})

test_that("pbd_sim works for a stem age, also for a single lineage", {
  set.seed(1)
  s <- pbd_sim(c(0.01, 1, 0.01, 0.01, 0.01), age = 1, soc = 1, add_shortest_and_longest = TRUE)
  expect_equal(length(s$tree$tip.label), 1)
  expect_true(inherits(s$igtree.extant, "simmap"))
  expect_equal(nrow(s$sL_random), 1)
  set.seed(4)
  for (r in 1:30) {
    s <- pbd_sim(c(1, 1, 1, 0.1, 0.1), age = 2, soc = 1, add_shortest_and_longest = TRUE)
    for (tr in list(s$tree, s$stree_random, s$recontree)) {
      if (length(tr$tip.label) > 1) {
        # the root edge is the stem: crown age + stem = stem age
        expect_equal(max(ape::branching.times(tr)) + tr$root.edge, 2, tolerance = 1e-6)
      }
    }
  }
})

test_that("pbd_sim: crown trees keep the crown age and a root edge of 1e-10", {
  set.seed(7)
  for (r in 1:10) {
    s <- pbd_sim(c(1, 1, 1, 0.1, 0.1), age = 2, soc = 2)
    expect_equal(max(ape::branching.times(s$tree)), 2)
    expect_equal(s$tree$root.edge, 1e-10)
  }
})

test_that("pbd_bootstrap uses the initial values of the optimized parameters", {
  out <- utils::capture.output(
    r <- suppressWarnings(pbd_bootstrap(brts = 1:6, initparsopt = c(0.5, 1), idparsopt = c(1, 3),
                                        idparsfix = 2, parsfix = 0.05, exteq = 1, endmc = 2,
                                        plotltt = 0, verbose = FALSE))
  )
  expect_false(any(grepl("should be coherent", out)))
  sim <- r[[3]]
  expect_true(all(sim$mu_1 == 0.05 | sim$conv == -1))
  expect_true(all(sim$mu_2 == sim$mu_1 | sim$conv == -1))
})

test_that("compiled code works in a fresh R session (Rcpp is imported)", {
  skip_on_cran()
  rscript <- file.path(R.home("bin"), "Rscript")
  out <- suppressWarnings(system2(rscript, c("-e", shQuote("cat(PBD::pbd_numspec_vec2()$numspec_tot)")),
                                  stdout = TRUE, stderr = TRUE))
  expect_false(any(grepl("enterRNGScope", out)))
  expect_equal(as.numeric(utils::tail(out, 1)), exp(2), tolerance = 1e-6)
})

test_that("pbd_durspec_quantile ends for p = 1 and checks p", {
  for (pars in list(c(0.5, 0.3, 0.1), c(0.2, 5, 1), c(0.5, 0.3, 2), c(1, 1, 0), c(0, 2, 0.5))) {
    # before 1.7.1 the search for p = 1 (and p close to 1) never ended for some rates
    expect_equal(pbd_durspec_quantile(pars, 1), Inf)
    expect_equal(pbd_durspec_quantile(pars, 0), 0)
    p <- c(0.001, 0.025, 0.5, 0.975, 1 - 1e-12)
    q <- pbd_durspec_quantile(pars, p)
    expect_true(all(is.finite(q)) && all(diff(q) > 0))
    expect_equal(sapply(q, function(x) pbd_durspec_cumdensity(pars, x)), p, tolerance = 1e-10)
    # the cumulative density is the integral of the density
    for (tau in c(0.1, 1, 4)) {
      expect_equal(pbd_durspec_cumdensity(pars, tau),
                   stats::integrate(function(x) pbd_durspec_density(pars, x), 0, tau, rel.tol = 1e-12)$value,
                   tolerance = 1e-9)
    }
    # and it stays 1 for long durations (before 1.7.1 numerical integration gave 0 there)
    expect_equal(pbd_durspec_cumdensity(pars, 1e6 * pbd_durspec_mean(pars)), 1)
  }
  expect_equal(pbd_durspec_quantile(c(0.5, 0.3, 0.1), 0.5), 1.5262047, tolerance = 1e-7)
  # instantaneous completion
  expect_equal(pbd_durspec_quantile(c(0.5, Inf, 0.1), c(0.5, 1)), c(0, 0))
  expect_equal(pbd_durspec_cumdensity(c(0.5, Inf, 0.1), 2), 1)
  for (p in list(-0.1, 1.1, NA, NaN, "0.5", numeric(0))) {
    expect_error(pbd_durspec_quantile(c(0.5, 0.3, 0.1), p), "p must be a probability")
  }
})

test_that("PBD_NN checks an explicit crown_age", {
  tr <- ape::rcoal(30)
  for (ca in list(0, -1, NA, NA_real_, NaN, Inf, -Inf, c(1, 2), numeric(0), "1", TRUE)) {
    expect_error(PBD_NN(tr, type = "equal_b", crown_age = ca,
                        model = testthat::test_path("nn_toy", "PBD_NN_equal_b_toy.rds")),
                 "crown_age must be one finite, positive number")
  }
})

test_that("Suggests in DESCRIPTION asks for the treestats version that pbd_nn_features() needs", {
  d <- gsub("\\s+", " ", read.dcf(system.file("DESCRIPTION", package = "PBD"), fields = "Suggests")[1, 1])
  expect_match(d, paste0("treestats (>= ", PBD:::pbd_nn_min_treestats, ")"), fixed = TRUE)
})
