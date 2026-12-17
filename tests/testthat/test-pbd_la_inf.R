context("an infinite speciation-completion rate: the birth-death model")

test_that("pbd_loglik with lambda_1 = Inf is the birth-death likelihood", {
  brts <- c(5, 4.1, 3.6, 2.9, 2.2, 1.8, 1.1, 0.7, 0.3)
  for (soc in 1:2) for (cond in 0:2) for (btorph in 0:1) for (m in c(0, 2)) {
    a <- pbd_loglik(c(0.5, 0.1, Inf, 0.1), pars2 = c(cond, btorph, soc, 0, "lsoda", 0, 0), brts = brts, missnumspec = m)
    d <- DDD::bd_loglik(c(0.5, 0.1, 0, 0), c(0, cond, btorph, 0, soc), brts, m)
    expect_equal(a, d, tolerance = 1e-6)
  }
  # the limit of large completion rates; mu_2 plays no role
  a <- pbd_loglik(c(0.5, 0.1, Inf, 0.1), pars2 = c(1, 1, 2, 0, "lsoda"), brts = brts)
  expect_equal(a, pbd_loglik(c(0.5, 0.1, 1e6, 0.1), pars2 = c(1, 1, 2, 0, "lsoda"), brts = brts), tolerance = 1e-5)
  expect_equal(a, pbd_loglik(c(0.5, 0.1, Inf, 5), pars2 = c(1, 1, 2, 0, "lsoda"), brts = brts))
  expect_equal(pbd_brts_density(c(0.5, 0.1, Inf, 0.1), brts = brts), pbd_brts_density(c(0.5, 0.1, 1e6, 0.1), brts = brts), tolerance = 1e-5)
})

test_that("pbd_ML with lambda_1 fixed at Inf fits the birth-death model", {
  brts <- c(5, 4.1, 3.6, 2.9, 2.2, 1.8, 1.1, 0.7, 0.3)
  ml <- suppressWarnings(utils::capture.output(r <- pbd_ML(brts, initparsopt = c(0.4, 0.05), idparsopt = 1:2, idparsfix = 3, parsfix = Inf,
                                                            exteq = 1, cond = 1, btorph = 1, soc = 2, verbose = FALSE)))
  expect_equal(r$lambda_1, Inf)
  utils::capture.output(bd <- DDD::bd_ML(brts, initparsopt = c(0.4, 0.05), idparsopt = 1:2, idparsfix = 3:4, parsfix = c(0, 0),
                                         cond = 1, btorph = 1, soc = 2, verbose = FALSE))
  expect_equal(r$loglik, bd$loglik, tolerance = 1e-6)
  expect_equal(r$b, bd$lambda0, tolerance = 1e-3)
})

test_that("pbd_sim_cpp and pbd_numspec_mean with lambda_1 = Inf follow the birth-death model", {
  la <- 0.5; mu <- 0.1; r <- la - mu; age <- 5
  expect_equal(pbd_numspec_mean(c(la, mu, Inf, 0.1), age = age), 2 * (la * exp(r * age) - mu) / r, tolerance = 1e-6)
  set.seed(3)
  d <- unlist(replicate(200, pbd_sim_cpp(c(la, mu, Inf, 0.1), age = age, plotltt = 0)[-1]))
  H <- function(t) r / (la * exp(r * t) - mu)                 # P(node depth > t) of the birth-death coalescent point process
  expect_gt(suppressWarnings(stats::ks.test(d, function(t) (1 - H(t)) / (1 - H(age)))$p.value), 0.001)
})
