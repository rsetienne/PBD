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

test_that("pbd_sim_fast gives the same tree with and without the full tree, and the full tree agrees with it", {
  set.seed(5)
  n <- 0
  for (r in 1:40) {
    p <- c(stats::runif(1, 0.5, 4), stats::runif(1, 0.1, 5), stats::runif(1, 0.5, 4), stats::runif(1, 0, 1.5), stats::runif(1, 0, 1.5))
    smp <- sample(c("random", "oldest", "youngest"), 1); cnd <- sample(c("sampled", "pbd_sim"), 1)
    set.seed(r); a <- pbd_sim_fast(p, 1.5, smp, cnd, max_lineages = 2e4); u1 <- stats::runif(1)
    set.seed(r); b <- pbd_sim_fast(p, 1.5, smp, cnd, max_lineages = 2e4, full_tree = TRUE, return_L = TRUE); u2 <- stats::runif(1)
    expect_identical(a$status, b$status)
    expect_identical(u1, u2)                                   # the same random numbers were used
    if (a$status != "ok") next
    expect_identical(a$tree, b$tree)
    expect_identical(a$tip_lineage, b$tip_lineage)
    expect_lte(a$n_stored, 2 * (a$n_good + a$n_incipient))      # only living lineages and their branching ancestors are kept
    L <- b$L; ft <- b$full_tree
    expect_s3_class(ft, "simmap")
    expect_equal(length(ft$tip.label), nrow(L))
    expect_equal(sum(ft$mapped.edge), sum(ft$edge.length))
    # every lineage ends at its extinction or at the present
    lin <- as.integer(sub(".*-", "", ft$tip.label))
    depth <- ape::node.depth.edgelength(ft)[seq_along(lin)] + ft$root.edge
    expect_lt(max(abs(depth - ifelse(L[lin, "extinction"] < 0, 1.5, L[lin, "extinction"]))), 1e-8)
    # the incipient part of every tip edge ends at the completion of its lineage
    tipe <- match(seq_along(lin), ft$edge[, 2])
    comp <- L[lin, "completion"]
    gpart <- ft$mapped.edge[tipe, "g"]
    expect_lt(max(abs(gpart - ifelse(comp < 0, 0, pmax(0, pmin(depth - pmax(comp, depth - ft$edge.length[tipe]), ft$edge.length[tipe]))))), 1e-8)
    # the full tree cut down to the representatives is the sampled tree
    keep <- paste0("S", L[a$tip_lineage, "species"], "-", L[a$tip_lineage, "species"], "-", a$tip_lineage)
    if (length(keep) >= 2) {
      tr <- a$tree; tr$tip.label <- keep
      expect_lt(max(abs(ape::cophenetic.phylo(ape::keep.tip(ft, keep))[keep, keep] - ape::cophenetic.phylo(tr)[keep, keep])), 1e-8)
    }
    n <- n + 1
  }
  expect_gt(n, 20)
  # memory: lineages that died without living descendants are not kept
  set.seed(1)
  s <- pbd_sim_fast(c(6, 0.5, 6, 5.5, 5.5), age = 3, return_L = TRUE)
  set.seed(1)
  s2 <- pbd_sim_fast(c(6, 0.5, 6, 5.5, 5.5), age = 3)
  expect_equal(s$status, "ok")
  expect_gt(nrow(s$L), 5 * s2$n_stored)
  expect_error(pbd_sim_fast(c(3, 1, 3, 0.5, 0.5), age = 3, full_tree = TRUE, max_full = 100), "max_full")
})

test_that("the early stop of pbd_sim_fast for too many species does not change the distribution of the accepted trees", {
  # without extinction a crown lineage with more than max_species species ends with more than max_species species, so the
  # early stop at species_stop = max_species is allowed; it often stops attempts that the conditioning would repeat
  one <- function(seed, p, smp, stopat) {
    set.seed(seed)
    s <- pbd_sim_fast(p, 1.2, sampling = smp, max_species = 4, species_stop = stopat)
    c(ok = s$status == "ok", tips = if (s$status == "ok") s$n_species else NA, br = s$big_retries)
  }
  for (smp in c("random", "youngest")) {
    p <- c(0.5, 0.3, 4, 0, 0)
    A <- t(sapply(1:3000, one, p = p, smp = smp, stopat = Inf))
    B <- t(sapply(3001:6000, one, p = p, smp = smp, stopat = 4))
    expect_gt(sum(B[, "br"] > 0), 300)                                       # the decision was needed often
    expect_gt(stats::prop.test(c(sum(A[, "ok"]), sum(B[, "ok"])), c(3000, 3000))$p.value, 0.001)
    expect_gt(suppressWarnings(stats::ks.test(A[A[, "ok"] == 1, "tips"], B[B[, "ok"] == 1, "tips"])$p.value), 0.001)
    expect_lt(sum(B[, "ok"] & B[, "br"] == 0), 0.8 * sum(B[, "ok"]))      # a naive stop would lose many accepted trees
  }
})

test_that("the early rejection of pbd_sim_fast does not change the distribution of the trees", {
  # small thresholds (100 members of species 1 on side 2, 20 expected survivors) so that it acts in a third of the draws
  one <- function(seed, early) {
    set.seed(seed)
    s <- PBD:::pbd_sim_fast_cpp(c(0.2, 0.15, 5, 0.3, 0.3), 1.3, 0L, 0L, Inf, Inf, Inf, 1e5, 0, FALSE, 2e6, FALSE, FALSE, FALSE, early, c(100, 20))
    c(tips = s$tree$n_tips, len = sum(s$tree$edge.length), rej = s$early_rejects, viol = s$early_violations)
  }
  A <- t(sapply(1:3000, one, early = FALSE))
  B <- t(sapply(3001:6000, one, early = TRUE))
  expect_gt(sum(B[, "rej"] > 0), 600)
  expect_equal(sum(B[, "viol"]), 0)
  expect_equal(sum(A[, "rej"]), 0)
  expect_gt(suppressWarnings(stats::ks.test(A[, "tips"], B[, "tips"])$p.value), 0.001)
  expect_gt(suppressWarnings(stats::ks.test(A[, "len"], B[, "len"])$p.value), 0.001)
})

test_that("pbd_sim_fast with an infinite completion rate is the birth-death model", {
  set.seed(1)
  s <- pbd_sim_fast(c(0.5, Inf, 0.5, 0.1, 0.1), age = 4, full_tree = TRUE, return_L = TRUE)
  expect_equal(s$status, "ok")
  expect_equal(s$n_incipient, 0)
  expect_equal(s$n_species, s$n_good)
  expect_true(all(s$L[-1, "completion"] == s$L[-1, "birth"]))
  expect_equal(sum(s$full_tree$mapped.edge[, "i"]), 0)
  # mean number of tips: two crown lineages conditioned on survival
  set.seed(2)
  n <- replicate(4000, pbd_sim_fast(c(0.5, Inf, 2, 0.1, 3), age = 3)$n_species)
  r <- 0.4; ps <- r / (0.5 - 0.1 * exp(-r * 3)); m <- 2 * exp(r * 3) / ps
  expect_lt(abs(mean(n) - m) / (sqrt(2 * (m^2 / 4 - m / 2)) / sqrt(4000)), 4)
  # the early stop (max_species) leaves the distribution of the smaller trees unchanged
  set.seed(3); a <- replicate(3000, { x <- pbd_sim_fast(c(1, Inf, 3, 0.3, 2), age = 3, max_species = 15); if (x$status == "ok") x$n_species else 99 })
  set.seed(4); b <- replicate(3000, pbd_sim_fast(c(1, Inf, 3, 0.3, 2), age = 3)$n_species)
  expect_lt(abs(mean(a <= 15) - mean(b <= 15)) / sqrt(2 * 0.25 / 3000), 4)
  expect_error(pbd_sim_fast(c(1, 1, Inf, 0.1, 0.1), age = 2), "only la can be Inf")
})
