context("pbd_sim")

test_that("Default run gives default output", {

  out <- pbd_sim(
    pars = c(2, 0.1, 2, 0, 0),
    age = 1
  )

  testthat::expect_equal(length(out), 13)
  expected_names <- c(
    "tree", "stree_random", "stree_oldest", "stree_youngest", "L",
    "sL_random", "sL_oldest", "sL_youngest", "igtree.extinct",
    "igtree.extant", "recontree", "reconL", "L0"
  )
  testthat::expect_equal(names(out), expected_names)
})

test_that("Run with shortest/longest gives shortest/longest output", {

  out <- pbd_sim(
    pars = c(2, 0.1, 2, 0, 0),
    age = 1,
    add_shortest_and_longest = TRUE)

  testthat::expect_equal(length(out), 17)
  expected_names <- c(
    "tree", "stree_random", "stree_oldest", "stree_youngest", "L", "sL_random",
    "sL_oldest", "sL_youngest", "igtree.extinct", "igtree.extant", "recontree",
    "reconL", "L0", "stree_shortest", "stree_longest", "sL_shortest",
    "sL_longest"
  )
  testthat::expect_equal(names(out), expected_names)
})

test_that("an infinite completion rate gives the birth-death model without protractedness", {
  set.seed(1)
  out <- pbd_sim(pars = c(0.5, Inf, 0.5, 0.1, 0.1), age = 4)
  bt <- function(x) sort(unname(ape::branching.times(x)))
  # every lineage is a species of its own: all trees of the extant species are the same
  testthat::expect_equal(ape::Ntip(out$tree), ape::Ntip(out$stree_random))
  testthat::expect_equal(bt(out$tree), bt(out$stree_random))
  testthat::expect_equal(bt(out$tree), bt(out$recontree))
  testthat::expect_equal(length(unique(out$L[, 6])), nrow(out$L))
  testthat::expect_true(all(out$L[-1, 4] == out$L[-1, 3]))           # completed at birth
  testthat::expect_equal(sum(unlist(lapply(out$igtree.extinct$maps, function(m) m[names(m) == "i"]))), 0)
  testthat::expect_silent(pbd_sim(pars = c(0.5, Inf, 0.5, 0.1, 0.1), age = 3, soc = 1))
  # the number of tips: two crown lineages, each a birth-death process conditioned on survival (mean 2 exp(r t) / P)
  set.seed(2)
  n <- replicate(400, ape::Ntip(pbd_sim(pars = c(0.5, Inf, 2, 0.1, 3), age = 3)$tree))
  r <- 0.4; ps <- r / (0.5 - 0.1 * exp(-r * 3)); m <- 2 * exp(r * 3) / ps
  testthat::expect_lt(abs(mean(n) - m) / (sqrt(2 * (m^2 / 4 - m / 2)) / sqrt(400)), 4)
  testthat::expect_error(pbd_sim(pars = c(Inf, 1, 1, 0.1, 0.1), age = 2), "only the speciation-completion rate")
  testthat::expect_error(pbd_sim(pars = c(1, NA, 1, 0.1, 0.1), age = 2), "5 rates")
})
