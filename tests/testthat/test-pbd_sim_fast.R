context("pbd_sim_fast")

test_that("pbd_sim_fast returns a valid ultrametric tree with the crown at the root", {
  set.seed(42)
  for (r in 1:20) {
    p <- c(stats::runif(1, 0.5, 3), stats::runif(1, 0.2, 5), stats::runif(1, 0.2, 3), stats::runif(1, 0, 0.5), stats::runif(1, 0, 0.5))
    s <- pbd_sim_fast(p, age = 2, max_lineages = 5000)
    if (s$status != "ok") next
    tr <- s$tree
    expect_true(ape::is.binary(tr))
    expect_true(ape::is.ultrametric(tr))
    expect_equal(length(tr$tip.label), s$n_species)
    expect_equal(max(ape::branching.times(tr)), 2)
    expect_equal(tr$root.edge, 0)
    expect_equal(s$n_species, length(s$tip_lineage))
  }
})

test_that("the tree of pbd_sim_fast equals the tree that pbd_sim's code makes of the same lineages", {
  set.seed(10)
  n <- 0
  for (r in 1:60) {
    p <- c(stats::runif(1, 0.5, 3), stats::runif(1, 0.2, 5), stats::runif(1, 0.2, 3), stats::runif(1, 0, 0.6), stats::runif(1, 0, 0.6))
    smp <- sample(c("random", "oldest", "youngest"), 1); cnd <- sample(c("sampled", "pbd_sim"), 1)
    s <- pbd_sim_fast(p, 1.5, sampling = smp, cond = cnd, return_L = TRUE, max_lineages = 3000)
    if (s$status != "ok") next
    L <- s$L; tr <- s$tree
    tr$tip.label <- paste0("S", L[s$tip_lineage, 6], "-", L[s$tip_lineage, 6], "-", s$tip_lineage)
    sL <- L[, 1:6]; sL[, 2] <- abs(sL[, 2])
    nonrep <- setdiff(which(L[, 5] == -1), s$tip_lineage); sL[nonrep, 5] <- 1.5
    ref <- ape::read.tree(text = PBD:::detphy(sL, 1.5))
    labs <- sort(tr$tip.label)
    expect_setequal(ref$tip.label, labs)
    expect_lt(max(abs(ape::cophenetic.phylo(ref)[labs, labs] - ape::cophenetic.phylo(tr)[labs, labs])), 1e-8)
    n <- n + 1
  }
  expect_gt(n, 30)
})

test_that("pbd_sim_fast: representatives, conditioning and limits", {
  set.seed(3)
  s <- pbd_sim_fast(c(2, 1, 1, 0.2, 0.2), age = 2, sampling = "oldest", return_L = TRUE)
  L <- s$L
  # one representative per extant species, and it is the oldest extant member
  ext <- L[L[, "extinction"] == -1, , drop = FALSE]
  expect_equal(s$n_species, length(unique(ext[, "species"])))
  for (k in s$tip_lineage) {
    same <- ext[ext[, "species"] == L[k, "species"], , drop = FALSE]
    expect_equal(unname(L[k, "birth"]), min(same[, "birth"]))
  }
  # both crown lineages have a representative
  expect_setequal(unique(L[s$tip_lineage, "crown_lineage"]), c(1, 2))
  expect_equal(pbd_sim_fast(c(5, 1, 5, 0, 0), age = 3, max_lineages = 100)$status, "too many lineages")
  expect_equal(pbd_sim_fast(c(5, 50, 5, 0, 0), age = 3, max_species = 50)$status, "too many species")
  expect_equal(pbd_sim_fast(c(0.01, 1, 0.01, 5, 5), age = 3, maxtries = 50)$status, "no surviving clade")
  expect_error(pbd_sim_fast(c(1, 1, 1, 0.1), age = 1))
  expect_error(pbd_sim_fast(c(1, 1, 1, 0.1, -1), age = 1))
})

test_that("pbd_sim_fast reproduces a fixed tree for a fixed seed", {
  set.seed(424242)
  s <- pbd_sim_fast(c(4, 2, 3, 0.4, 0.6), age = 1)
  expect_equal(s$n_species, 20)
  expect_equal(s$n_incipient, 46)
  expect_equal(sum(s$tree$edge.length), 10.185381997799, tolerance = 1e-10)
})
