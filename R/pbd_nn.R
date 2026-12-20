# pbd_nn.R
#
# PBD_NN: neural posterior estimation of the parameters of the protracted birth-death model from one tree,
# for the model in which good and incipient species have different speciation-initiation rates ("full": b_g, b_i,
# lambda, mu_g, mu_i) and for the model in which these are equal ("equal_b": b, lambda, mu_g, mu_i; the model
# of pbd_loglik() and pbd_ML()). The design follows BDR_NN of the package BDR.
#
# Everything that a USER needs is written in base R: the trained network is read from a model file (an .rds made
# by pbd_nn_build_model() from the files that the Python training script writes) and evaluated with matrix algebra.
#
# The network: input = the 69 summary statistics of treestats (pbd_nn_features()), standardized; 4 layers of 256
#   units with SiLU activation (the numbers are read from the model file); output = a mixture of M normal
#   distributions on z = ln(theta) (theta = the D rates per crown age), standardized: for every component a weight
#   (log-softmax of M numbers), a mean (D), the diagonal (D, softplus + 1e-3) and the strict lower triangle
#   (D(D-1)/2, row by row) of the Cholesky factor L of the PRECISION matrix P = L L^T. An ensemble of members is an
#   equal mixture.
# The prior: every rate has a lognormal prior, independent of the others; [L, U] is its central 95% interval
#   (meanlog = log(sqrt(L U)), sdlog = log(U / L) / 3.92). The posterior is relative to this prior.

pbd_nn_par_names <- list(full = c("b_g", "b_i", "lambda", "mu_g", "mu_i"),
                         equal_b = c("b", "lambda", "mu_g", "mu_i"))
pbd_nn_par_labels <- list(
  full = c(b_g = "speciation-initiation rate of good species",
           b_i = "speciation-initiation rate of incipient species",
           lambda = "speciation-completion rate",
           mu_g = "extinction rate of good species",
           mu_i = "extinction rate of incipient species"),
  equal_b = c(b = "speciation-initiation rate (good and incipient species)",
              lambda = "speciation-completion rate",
              mu_g = "extinction rate of good species",
              mu_i = "extinction rate of incipient species"))
# A posterior draw is kept only if every ln(rate) is within pbd_nn_prior_box_sd prior standard deviations of the
# centre of the prior (the prior density there is e^-32 = 1e-14 of its maximum), and ln(rate) is never beyond
# +-pbd_nn_z_limit (exp() overflows at 709.8). PBD_NN() warns when more than pbd_nn_outside_warn of the first draws
# fell outside.
pbd_nn_prior_box_sd <- 8
pbd_nn_z_limit <- 700
pbd_nn_outside_warn <- 0.01

# rates of a model in the order of pbd_sim() / pbd_sim_fast(): b_g, la, b_i, mu_g, mu_i (theta: one row or a matrix)
pbd_nn_sim_pars <- function(theta, type) {
  theta <- matrix(theta, ncol = length(pbd_nn_par_names[[type]]))
  if (type == "full") cbind(theta[, 1], theta[, 3], theta[, 2], theta[, 4], theta[, 5])
  else cbind(theta[, 1], theta[, 2], theta[, 1], theta[, 3], theta[, 4])
}

#' The lognormal prior of a PBD_NN model
#'
#' @param type \code{"full"} or \code{"equal_b"}.
#' @param L,U Lower and upper edges of the central 95\% interval of each rate (per crown age), in the order of
#'   the parameters of the model.
#' @return A list with \code{type = "lognormal"}, the parameter names, \code{L}, \code{U}, \code{meanlog} and
#'   \code{sdlog}.
#' @keywords internal
pbd_nn_lognormal_prior <- function(type = c("full", "equal_b"), L = NULL, U = NULL) {
  type <- match.arg(type)
  pn <- pbd_nn_par_names[[type]]
  if (is.null(L)) L <- c(b_g = 1, b_i = 1, b = 1, lambda = 0.1, mu_g = 0.01, mu_i = 0.01)[pn]
  if (is.null(U)) U <- c(b_g = 100, b_i = 100, b = 100, lambda = 100, mu_g = 10, mu_i = 10)[pn]
  stopifnot(length(L) == length(pn), length(U) == length(pn), all(L > 0), all(U > L))
  L <- stats::setNames(as.numeric(L), pn); U <- stats::setNames(as.numeric(U), pn)
  list(type = "lognormal", par = pn, L = L, U = U, meanlog = log(sqrt(L * U)), sdlog = log(U / L) / 3.92)
}

# ---- reading the weights written by the Python training script ----------------------------------------------
pbd_nn_read_member <- function(dir) {
  man <- utils::read.table(file.path(dir, "manifest.txt"), stringsAsFactors = FALSE, fill = TRUE)
  con <- file(file.path(dir, "weights.bin"), "rb"); on.exit(close(con))
  lay <- man[grepl("^(body|head)", man$V1), ]; L <- list()
  for (i in seq_len(nrow(lay))) {
    o <- lay$V2[i]; n <- lay$V3[i]
    W <- matrix(readBin(con, "numeric", o * n, size = 4), o, n, byrow = TRUE); b <- readBin(con, "numeric", o, size = 4)
    L[[i]] <- list(W = W, b = b)
  }
  list(layers = L, D = man$V2[man$V1 == "D"], M = man$V2[man$V1 == "M"])
}
pbd_nn_read_f32 <- function(file) readBin(file, "numeric", file.size(file) / 4, size = 4)

# ---- the forward pass (X: n x inputs matrix of STANDARDIZED features) --------------------------------------
pbd_nn_forward <- function(m, X) {
  H <- X; nl <- length(m$layers)
  for (i in seq_len(nl - 1)) { H <- tcrossprod(H, m$layers[[i]]$W) + rep(m$layers[[i]]$b, each = nrow(H)); H <- H / (1 + exp(-H)) }   # SiLU
  O <- tcrossprod(H, m$layers[[nl]]$W) + rep(m$layers[[nl]]$b, each = nrow(H))
  D <- m$D; M <- m$M; n <- nrow(X)
  lw <- O[, 1:M, drop = FALSE]; mx <- apply(lw, 1, max); lw <- lw - (mx + log(rowSums(exp(lw - mx))))              # log-softmax
  # PyTorch reshape(n, M, k) is row-major (column = m * k + j); R arrays are column-major: build (n, k, M) and swap
  rs <- function(cols, k) aperm(array(O[, cols, drop = FALSE], c(n, k, M)), c(1, 3, 2))
  sp <- function(x) ifelse(x > 20, x, log1p(exp(x)))
  list(lw = lw, mu = rs(M + 1:(M * D), D), dg = sp(rs(M + M * D + 1:(M * D), D)) + 1e-3,
       off = rs(M + 2 * M * D + seq_len(M * D * (D - 1) / 2), D * (D - 1) / 2))
}
pbd_nn_tri <- function(D) list(i = unlist(lapply(2:D, function(i) rep(i, i - 1))), j = unlist(lapply(2:D, function(i) seq_len(i - 1))))   # numpy tril_indices(D, -1)

# log density of the mixture of one member at (x, z): both standardized (n rows)
pbd_nn_logp <- function(m, X, Z) {
  p <- pbd_nn_forward(m, X); D <- m$D; M <- m$M; n <- nrow(X); tri <- pbd_nn_tri(D)
  lg <- matrix(0, n, M)
  for (k in seq_len(M)) {
    r <- Z - matrix(p$mu[, k, ], n, D); dg <- matrix(p$dg[, k, ], n, D); y <- r * dg            # (L^T r)_j = L_jj r_j + sum_{i > j} L_ij r_i
    off <- matrix(p$off[, k, ], n, length(tri$i))
    for (q in seq_along(tri$i)) y[, tri$j[q]] <- y[, tri$j[q]] + off[, q] * r[, tri$i[q]]
    lg[, k] <- -0.5 * D * log(2 * pi) + rowSums(log(dg)) - 0.5 * rowSums(y^2)
  }
  a <- p$lw + lg; mx <- apply(a, 1, max); mx + log(rowSums(exp(a - mx)))
}

# n draws (standardized z scale) from the equal mixture of members, for tree i of the forward-pass results fw
pbd_nn_sample_i <- function(fw, i, n, D) {
  tri <- pbd_nn_tri(D); nm <- length(fw); Zs <- matrix(0, n, D); who <- sample.int(nm, n, replace = TRUE); pos <- 1L
  for (k in seq_len(nm)) {
    nk <- sum(who == k); if (nk == 0) next
    p <- fw[[k]]; comp <- sample.int(ncol(p$lw), nk, replace = TRUE, prob = exp(p$lw[i, ])); out <- matrix(0, nk, D)
    for (c in unique(comp)) {
      id <- which(comp == c); L <- diag(p$dg[i, c, ], D); L[cbind(tri$i, tri$j)] <- p$off[i, c, ]
      out[id, ] <- t(p$mu[i, c, ] + backsolve(t(L), matrix(stats::rnorm(D * length(id)), D)))                  # L^T y = eps
    }
    Zs[pos:(pos + nk - 1), ] <- out; pos <- pos + nk
  }
  Zs[sample.int(n), , drop = FALSE]
}

# ---- the model file -----------------------------------------------------------------------------------------
#' Build the model file of PBD_NN from the output of the Python training script
#'
#' Not needed by users of \code{PBD_NN}. \code{dir} holds the standardization files and the member folders written
#' by \code{train_mdn.py}; \code{ref} is the matrix (trees x statistics) of the features of training trees, used
#' for the warnings about trees outside the training range.
#' @param dir Folder with \code{x_mean.bin}, \code{x_sd.bin}, \code{z_mean.bin}, \code{z_sd.bin} and
#'   \code{member0}, \code{member1}, ...
#' @param type \code{"full"} or \code{"equal_b"}.
#' @param ref Matrix of the features of (a sample of) the training trees.
#' @param prior The prior of the training (\code{pbd_nn_lognormal_prior()}).
#' @param window The range of the number of tips of the training trees (two numbers).
#' @param info A list with information on the training, stored in the model.
#' @param file If not \code{NULL}, the model is saved in this file.
#' @return The model (class \code{pbd_nn_model}).
#' @keywords internal
pbd_nn_build_model <- function(dir, type, ref, prior, window, info = list(), file = NULL) {
  type <- match.arg(type, c("full", "equal_b"))
  members <- list.files(dir, "^member[0-9]+$", full.names = TRUE)
  members <- members[order(as.integer(sub("member", "", basename(members))))]
  mem <- lapply(members, pbd_nn_read_member)
  if (length(mem) == 0) stop("no members in ", dir)
  ref <- as.matrix(ref); nin <- ncol(ref)
  if (ncol(mem[[1]]$layers[[1]]$W) != nin) stop("the trained network has ", ncol(mem[[1]]$layers[[1]]$W), " inputs, but ref has ", nin, " columns")
  if (mem[[1]]$D != length(pbd_nn_par_names[[type]])) stop("the trained network has ", mem[[1]]$D, " outputs, the model '", type, "' has ", length(pbd_nn_par_names[[type]]), " parameters")
  x_mean <- pbd_nn_read_f32(file.path(dir, "x_mean.bin")); x_sd <- pbd_nn_read_f32(file.path(dir, "x_sd.bin"))
  z_mean <- pbd_nn_read_f32(file.path(dir, "z_mean.bin")); z_sd <- pbd_nn_read_f32(file.path(dir, "z_sd.bin"))
  Xs <- sweep(sweep(ref, 2, x_mean), 2, x_sd, "/"); ev <- eigen(stats::cov(Xs), symmetric = TRUE)
  keep <- ev$values > 1e-8 * max(ev$values); V <- ev$vectors[, keep, drop = FALSE]; lam <- ev$values[keep]
  d2 <- rowSums((Xs %*% V)^2 %*% diag(1 / lam, length(lam)))
  fn <- colnames(ref); if (is.null(fn)) fn <- pbd_nn_feature_names()
  model <- list(version = 1L, type = type, par = pbd_nn_par_names[[type]], feature_names = fn,
                x_mean = x_mean, x_sd = x_sd, z_mean = z_mean, z_sd = z_sd, members = mem, prior = prior,
                window = as.integer(window),
                ref = list(min = apply(ref, 2, min), max = apply(ref, 2, max), V = V, lam = lam,
                           thr = unname(stats::quantile(d2, 0.999)), n = nrow(ref)),
                info = utils::modifyList(list(created = as.character(Sys.time()),
                                              package_version = as.character(utils::packageVersion("PBD")),
                                              treestats_version = if (requireNamespace("treestats", quietly = TRUE)) as.character(utils::packageVersion("treestats")) else NA_character_),
                                         info))
  class(model) <- "pbd_nn_model"
  if (!is.null(file)) saveRDS(model, file, compress = "xz")
  model
}

# the model of PBD_NN(): a model object, a file, or (model = NULL) the newest downloaded model in the folder of pbd_nn_model_dir() (R/pbd_nn_download.R)
pbd_nn_load_model <- function(model, type) {
  if (is.null(model)) {
    model <- pbd_nn_find_model(type)
    if (!nzchar(model)) stop(pbd_nn_no_model_message(type), call. = FALSE)
  }
  if (is.character(model)) { if (!file.exists(model)) stop("model file not found: ", model); model <- readRDS(model) }
  if (!inherits(model, "pbd_nn_model")) stop("'model' is not a PBD_NN model (see pbd_nn_build_model)")
  if (model$type != type) stop("the model was trained for type = '", model$type, "', not '", type, "'")
  model
}

# n draws of z = ln(rates per crown age) for tree i of the forward-pass results fw, restricted to the region that
# the prior can reach (+- pbd_nn_prior_box_sd prior sd); attribute share_outside: the share of the first n draws
# that fell outside
pbd_nn_draw_z <- function(model, fw, i, n, max_rounds = 10L) {
  D <- length(model$par)
  unstd <- function(zs) sweep(sweep(zs, 2, model$z_sd, "*"), 2, model$z_mean, "+")
  pr <- model$prior; lo <- pr$meanlog - pbd_nn_prior_box_sd * pr$sdlog; hi <- pr$meanlog + pbd_nn_prior_box_sd * pr$sdlog
  inbox <- function(x) { x[!is.finite(x)] <- Inf; rowSums(x >= rep(lo, each = nrow(x)) & x <= rep(hi, each = nrow(x))) == D }
  z <- unstd(pbd_nn_sample_i(fw, i, n, D)); ok <- inbox(z); share_outside <- mean(!ok); keep <- z[ok, , drop = FALSE]; rounds <- 0L
  while (nrow(keep) < n && rounds < max_rounds) {
    rounds <- rounds + 1L; need <- n - nrow(keep)
    m <- min(ceiling(1.2 * need / max(mean(ok), 0.01)), 100L * n)
    zz <- unstd(pbd_nn_sample_i(fw, i, m, D)); keep <- rbind(keep, zz[inbox(zz), , drop = FALSE])
  }
  if (nrow(keep) < n) {
    fill <- n - nrow(keep)
    if (nrow(keep) > 0L) keep <- rbind(keep, keep[sample.int(nrow(keep), fill, replace = TRUE), , drop = FALSE])
    else { x <- z[sample.int(n, fill, replace = TRUE), , drop = FALSE]; x[is.nan(x)] <- NA
           x <- pmin(pmax(x, rep(lo, each = fill)), rep(hi, each = fill)); x[is.na(x)] <- rep(pr$meanlog, each = fill)[is.na(x)]; keep <- x }
  }
  structure(keep[seq_len(n), , drop = FALSE], share_outside = share_outside)
}

# posterior draws for trees with features F (trees x statistics): a list with one (n_draws x D) matrix of rates per
# crown age per tree; attribute share_outside per matrix
pbd_nn_posterior <- function(model, F, n_draws = 1000) {
  nin <- length(model$x_mean); F <- matrix(F, ncol = nin)
  Xs <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/")
  fw <- lapply(model$members, function(m) pbd_nn_forward(m, Xs))
  lapply(seq_len(nrow(F)), function(i) {
    z <- pbd_nn_draw_z(model, fw, i, n_draws)
    th <- exp(pmin(pmax(z, -pbd_nn_z_limit), pbd_nn_z_limit)); colnames(th) <- model$par
    attr(th, "share_outside") <- attr(z, "share_outside"); th
  })
}

# log density of the ensemble at the true ln(rates) Z (trees x D, natural log, per crown age) for features F:
# the held-out loss of the validation
pbd_nn_ensemble_logq <- function(model, F, Z) {
  Xs <- sweep(sweep(matrix(F, ncol = length(model$x_mean)), 2, model$x_mean), 2, model$x_sd, "/")
  Zs <- sweep(sweep(matrix(Z, ncol = length(model$par)), 2, model$z_mean), 2, model$z_sd, "/")
  lps <- sapply(model$members, function(m) pbd_nn_logp(m, Xs, Zs)); lps <- matrix(lps, nrow = nrow(Xs))
  mx <- apply(lps, 1, max); mx + log(rowSums(exp(lps - mx))) - log(ncol(lps)) - sum(log(model$z_sd))
}

# is a feature outside the range of the training trees? (logical matrix, trees x statistics)
pbd_nn_outside_range <- function(F, ref, tol = 1e-6) {
  F <- matrix(F, ncol = length(ref$min))
  sweep(F, 2, ref$min - tol * pmax(1, abs(ref$min)), "<") | sweep(F, 2, ref$max + tol * pmax(1, abs(ref$max)), ">")
}

# mean duration of speciation for draws (vectorized pbd_durspec_mean_impl): la3 = initiation rate of incipient
# species, la2 = completion rate, mu2 = extinction rate of incipient species
pbd_nn_durspec_mean <- function(la3, la2, mu2) {
  D <- sqrt((la2 + la3)^2 + 2 * (la2 - la3) * mu2 + mu2^2)
  out <- 2 / (D - la2 + la3 - mu2) * log(2 / (1 + (la2 - la3 + mu2) / D))
  small <- (D - la2 + la3 - mu2) < 1e-8 * D            # la3 = 0 or the limit: 1 / (la2 + mu2)
  out[small] <- 1 / (la2[small] + mu2[small])
  out
}

# The corner of the prior in which training trees are missing because their simulation was given up (emergency brake on the number of living
# lineages of pbd_sim_fast), per crown age, or NULL. Version 2 (max_lineages 3e7, window 10-1000): b_i (or b) > 15 and lambda < 0.003 hold 99% of
# the draws given up (71,270 of 100.7 million draws, full; 75,692 of 122.2 million, equal_b) and about 105,000 of the 20 million training trees.
# Re-simulating 500 of them per model with a limit of 200 million lineages: 14 to 18% end in the window, 16 to 18% pass 200 million again, so
# about 10 to 20% of the trees of the corner are missing, nearly all with lambda below 0.001 (none of the 142 re-simulated above). On the missing trees the networks
# overestimate lambda (median factor 2.4; 90% intervals contain the truth for 33 to 38% of them) and underestimate b_i (or b) by about 10%; the
# mean duration of speciation stays reliable (models/training/results_v2: emergency_brake_draws.csv, rerun_summary.txt, network_check.txt).
pbd_nn_incomplete_region <- function(model) {
  i <- model$info
  if (is.null(i$max_lineages) || !isTRUE(all.equal(as.numeric(i$max_lineages), 3e7)) ||
      !identical(as.integer(model$window), c(10L, 1000L))) return(NULL)
  list(b = if (identical(model$type, "full")) "b_i" else "b", b_min = 15, lambda_max = 3e-3, missing = "10 to 20%", brake = 3e7)
}
pbd_nn_share_incomplete <- function(draws, reg) mean(draws[, reg$b] > reg$b_min & draws[, "lambda"] < reg$lambda_max)
pbd_nn_incomplete_warn <- 0.05

#' Neural posterior estimation of the parameters of the protracted birth-death model
#'
#' Estimates the rates of the protracted birth-death model from one reconstructed tree with a trained neural
#' network (neural posterior estimation). The answer is a posterior distribution. Two models can be estimated:
#' \code{type = "full"}, in which good and incipient species have their own speciation-initiation rate (b_g and
#' b_i), and \code{type = "equal_b"}, in which these are the same (b), the model of \code{\link{pbd_loglik}} and
#' \code{\link{pbd_ML}}. Both have a speciation-completion rate (lambda) and extinction rates of good and of
#' incipient species (mu_g, mu_i).
#'
#' The network was trained on trees simulated with \code{\link{pbd_sim_fast}} (the exact protracted process),
#' with rates drawn from the prior of the model file, a crown age of 1 and one random representative per
#' extant species, conditioned on both crown lineages having a representative and on the number of tips being
#' within the window of the model file (10 to 1,000 tips for version 2, 10 to 500 for version 1). Its input is the vector of summary statistics of
#' \code{\link{pbd_nn_features}} (the statistics of \pkg{treestats}). The rates are estimated per crown age and
#' returned per unit of your time (divided by \code{crown_age}).
#'
#' The prior is lognormal for every rate (independent; see the element \code{prior} of the result). Posterior draws
#' are restricted to the region that the prior can reach (8 prior standard deviations of ln(rate) around the
#' centre); \code{share_outside} is the share of the first draws that fell outside, and a warning is given if it is
#' above 1\%.
#'
#' For the models of version 2, training trees are missing in one corner of the prior: where the initiation rate
#' (b_i, or b) is above 15 and the completion rate below 0.003 per crown age, the number of incipient lineages
#' explodes while few species complete, and draws whose simulation reached 30 million living lineages were given
#' up. Re-simulating 500 of these draws per model with a limit of 200 million lineages showed that about 10 to 20\% of the
#' trees of that corner with 10 to 1,000 tips are missing from the training data, nearly all with a completion rate below
#' 0.001 per crown age (none of the 142 re-simulated draws above 0.001 gave such a tree). On the missing trees the network overestimates the completion
#' rate by a factor of about 2.4 (median), with 90\% intervals that contain the true value for only about a third of
#' them, and underestimates the initiation rate by about 10\%; the mean duration of speciation (\code{durspec_mean})
#' remains reliable. Per unit of time the corner is a completion rate below 0.003 divided by the crown age: for a clade
#' of 10 million years, below 0.0003 per million years. \code{share_incomplete} is the share of the posterior draws in
#' that corner, and a warning is given if it is above 5\%.
#'
#' @param phy An ultrametric, binary tree (class \code{phylo}, or a Newick string) with all extant species of the
#'   clade.
#' @param type \code{"full"} or \code{"equal_b"}.
#' @param crown_age Crown age in your time unit: one finite, positive number. Default: the crown age of the tree.
#' @param model The trained model: a file (.rds) or a model object. Default: the model that you downloaded with
#'   \code{\link{pbd_nn_download_model}} (the newest \code{PBD_NN_<type>_v<n>.rds} in the folder of the option \code{PBD.model_dir},
#'   or else in the user data folder of R, \code{tools::R_user_dir("PBD", "data")}). The trained models are not part of the package.
#' @param n_draws Number of posterior draws.
#' @param level Credible level of the intervals.
#' @param seed Optional seed of the random number generator.
#' @param check Warn if the tree is outside what the training covers (number of tips outside the window: an error;
#'   summary statistics outside the range of the training trees, or an unusual combination of them: a warning).
#' @return An object of class \code{pbd_nn}: a list with \code{summary} (median, mean and credible interval of every
#'   rate, per unit of time, and of the mean duration of speciation, \code{durspec_mean}, in units of time; for the full
#'   model also of the ratio b_i / b_g; the column \code{median_per_crown_age} has the medians with the crown age as
#'   the unit of time), \code{prob_bi_gt_bg} (full model: posterior probability that b_i > b_g), \code{draws}
#'   (per crown age), \code{features}, \code{crown_age}, \code{n_tips}, \code{share_outside},
#'   \code{share_incomplete} (\code{NA} for a model without such a corner), \code{warnings}, \code{prior} and \code{type}.
#' @details The trained models (about 5 MB each) are not part of the package. Download a model once with
#'   \code{\link{pbd_nn_download_model}}; \code{PBD_NN} never downloads by itself. Version 2 of the published models was
#'   trained on 20 million trees per model, version 1 on 4 million (see \code{\link{pbd_nn_download_model}}); how to use
#'   them, and the validation of version 2 and a comparison with maximum likelihood, are in the vignette
#'   \code{vignette("PBD", package = "PBD")}.
#' @seealso \code{\link{pbd_nn_download_model}}, \code{\link{pbd_nn_features}}, \code{\link{pbd_sim_fast}}, \code{\link{pbd_ML}}
#' @examples
#' \dontrun{
#' options(PBD.model_dir = "~/PBD_models")      # a folder of your choice
#' pbd_nn_download_model("equal_b")              # once
#' set.seed(1)
#' s <- pbd_sim_fast(c(0.5, 0.3, 0.5, 0.05, 0.05), age = 10)
#' fit <- PBD_NN(s$tree, type = "equal_b")
#' fit
#' plot(fit)
#' }
#' @export PBD_NN
PBD_NN <- function(phy, type = c("full", "equal_b"), crown_age = NULL, model = NULL, n_draws = 10000,
                   level = 0.95, seed = NULL, check = TRUE) {
  type <- match.arg(type)
  if (!is.null(crown_age) && (!is.numeric(crown_age) || length(crown_age) != 1L || !is.finite(crown_age) || crown_age <= 0)) {
    stop("crown_age must be one finite, positive number (the crown age in your time unit), or NULL for the crown age of the tree", call. = FALSE)
  }
  model <- pbd_nn_load_model(model, type)
  if (!is.null(seed)) set.seed(seed)
  warn <- character(0)
  f <- pbd_nn_features(phy, stat_names = model$feature_names)
  S <- attr(f, "n_tips"); ca_tree <- attr(f, "crown_age")
  if (is.null(crown_age)) crown_age <- ca_tree
  if (check) {
    if (S < model$window[1] || S > model$window[2]) {
      stop("the tree has ", S, " tips; the network was trained on trees with ", model$window[1], " to ", model$window[2], " tips", call. = FALSE)
    }
    tv <- model$info$treestats_version
    if (length(tv) == 1 && !is.na(tv) && as.character(utils::packageVersion("treestats")) != tv) {
      warn <- c(warn, paste0("the model was trained with treestats ", tv, "; you have ",
                             as.character(utils::packageVersion("treestats")), ". If a statistic changed, the estimate is not valid."))
    }
    out <- pbd_nn_outside_range(f, model$ref)
    if (any(out)) warn <- c(warn, paste0("summary statistics outside the range of the training trees: ", paste(model$feature_names[out], collapse = ", ")))
    Xs <- (f - model$x_mean) / model$x_sd
    d2 <- sum(((Xs %*% model$ref$V)^2) / model$ref$lam)
    if (d2 > model$ref$thr) warn <- c(warn, "the combination of summary statistics is unusual for the training trees (Mahalanobis distance above the 99.9% quantile)")
  }
  dr <- pbd_nn_posterior(model, matrix(f, 1), n_draws)[[1]]
  share_outside <- attr(dr, "share_outside")
  if (share_outside > pbd_nn_outside_warn) {
    warn <- c(warn, sprintf("%.1f%% of the posterior draws were outside the region that the prior can reach and were replaced; the network may be unreliable for this tree", 100 * share_outside))
  }
  reg <- pbd_nn_incomplete_region(model)
  share_incomplete <- if (is.null(reg)) NA_real_ else pbd_nn_share_incomplete(dr, reg)
  if (check && !is.null(reg) && share_incomplete > pbd_nn_incomplete_warn) {
    warn <- c(warn, sprintf(paste0("%.0f%% of the posterior draws have %s above %g and lambda below %g per crown age, where about %s of the training trees are missing ",
                                   "(their simulation was given up at %g living lineages; nearly all have lambda below 0.001): for such trees the network tends to ",
                                   "overestimate lambda (by a factor of about 2 to 3, with too narrow intervals) and to underestimate %s slightly (by about 10%%); ",
                                   "the mean duration of speciation (durspec_mean) remains reliable"),
                            100 * share_incomplete, reg$b, reg$b_min, reg$lambda_max, reg$missing, reg$brake, reg$b))
  }
  pn <- model$par
  per_time <- dr / crown_age
  if (type == "full") { bi <- per_time[, "b_i"]; bg <- per_time[, "b_g"] } else { bi <- per_time[, "b"] }
  ds <- pbd_nn_durspec_mean(bi, per_time[, "lambda"], per_time[, "mu_i"])
  derived <- cbind(durspec_mean = ds)
  if (type == "full") derived <- cbind(derived, b_i_over_b_g = bi / bg)
  all_draws <- cbind(per_time, derived)
  a <- (1 - level) / 2
  summ <- data.frame(parameter = colnames(all_draws),
                     median = apply(all_draws, 2, stats::median), mean = colMeans(all_draws),
                     lower = apply(all_draws, 2, stats::quantile, a, names = FALSE),
                     upper = apply(all_draws, 2, stats::quantile, 1 - a, names = FALSE),
                     median_per_crown_age = c(apply(dr, 2, stats::median), stats::median(ds / crown_age), if (type == "full") stats::median(bi / bg)),
                     stringsAsFactors = FALSE)
  rownames(summ) <- NULL
  for (w in warn) warning(w, call. = FALSE)
  res <- list(summary = summ, type = type, draws = dr, crown_age = crown_age, n_tips = S, level = level,
              features = f, share_outside = share_outside, share_incomplete = share_incomplete, warnings = warn, prior = model$prior,
              prob_bi_gt_bg = if (type == "full") mean(dr[, "b_i"] > dr[, "b_g"]) else NA_real_,
              model_info = model$info)
  class(res) <- "pbd_nn"
  res
}

#' @export
print.pbd_nn <- function(x, digits = 3, ...) {
  cat("PBD_NN (", x$type, " model): tree with ", x$n_tips, " tips, crown age ", format(x$crown_age, digits = digits), "\n", sep = "")
  cat("posterior median, mean and ", 100 * x$level, "% interval;\nrates per unit of time, durspec_mean (mean duration of speciation) in units of time:\n", sep = "")
  s <- x$summary; s$median_per_crown_age <- NULL
  print(format(s, digits = digits), row.names = FALSE)
  if (x$type == "full") cat("posterior probability that b_i > b_g:", format(x$prob_bi_gt_bg, digits = digits), "\n")
  if (length(x$warnings)) cat("warnings:\n", paste0("  ", x$warnings, collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @export
summary.pbd_nn <- function(object, ...) object$summary

#' @param x A \code{pbd_nn} object.
#' @param which \code{"marginal"} (default): the posterior of each rate (per crown age, on a log scale; histogram) against the prior (dashed line);
#'   \code{"pairs"}: pairs plot of the posterior draws (log10 of the rates per crown age), which shows trade-offs between rates.
#' @param ... Further arguments for plotting.
#' @rdname PBD_NN
#' @export
plot.pbd_nn <- function(x, which = c("marginal", "pairs"), ...) {
  which <- match.arg(which)
  d <- log10(x$draws); pn <- colnames(d)
  if (which == "pairs") {
    graphics::pairs(d, pch = ".", labels = paste0(pn, "\n(log10)"), gap = 0.4, las = 1, cex.labels = 1.2, ...)
    return(invisible(x))
  }
  # one panel per rate, three per row, and the legend in the next free panel
  nc <- min(length(pn), 3); nr <- ceiling((length(pn) + 1) / nc)
  op <- graphics::par(mfrow = c(nr, nc), mar = c(4, 4, 2, 0.8), mgp = c(2.4, 0.7, 0)); on.exit(graphics::par(op))
  pr <- x$prior
  col_post <- grDevices::adjustcolor("#257de0", alpha.f = 0.45)
  for (j in seq_along(pn)) {
    m <- pr$meanlog[j] / log(10); s <- pr$sdlog[j] / log(10)       # the lognormal prior is a normal density on the log10 scale
    rng <- range(m + c(-3.5, 3.5) * s, stats::quantile(d[, j], c(0.001, 0.999)))
    xj <- d[, j][d[, j] >= rng[1] & d[, j] <= rng[2]]
    h <- graphics::hist(xj, breaks = seq(rng[1], rng[2], length.out = 61), plot = FALSE)
    xx <- seq(rng[1], rng[2], length.out = 200)
    graphics::plot(h, freq = FALSE, xlim = rng, ylim = c(0, 1.05 * max(h$density, stats::dnorm(m, m, s))), main = pn[j],
                   xlab = paste(pn[j], "per crown age (log scale)"), ylab = "density", col = col_post, border = "white",
                   xaxt = "n", las = 1, cex.main = 1, ...)
    pbd_log_axis(1, rng)
    graphics::lines(xx, stats::dnorm(xx, m, s), lty = 2, col = "grey30")
  }
  graphics::par(mar = c(0, 0, 0, 0)); graphics::plot.new()
  graphics::legend("left", legend = c("posterior", "prior"), col = c(col_post, "grey30"), pch = c(15, NA), pt.cex = c(2.5, 1),
                   lty = c(NA, 2), bty = "n", inset = 0.05)
  invisible(x)
}

# an axis of a log10 scale, labelled with the values themselves (0.01, 0.1, 1, ...; also 2 and 5 times a power of ten when the range is
# short), or with 10^k for every tick when one of them is below 0.001 or above 1000
pbd_log_axis <- function(side, lim, cex.axis = 0.85) {
  k <- floor(lim[1]):ceiling(lim[2])
  at <- if (diff(lim) < 2.5) sort(c(k, k + log10(2), k + log10(5))) else k
  at <- at[at >= lim[1] - 1e-9 & at <= lim[2] + 1e-9]
  if (diff(lim) >= 2.5 && length(at) > 7) at <- at[at %% 2 == 0]   # every other power of ten
  if (any(abs(at) > 3 + 1e-9)) {
    at <- at[abs(at - round(at)) < 1e-9]
    labs <- as.expression(lapply(round(at), function(e) bquote(10^.(e))))
  } else {
    labs <- vapply(10^at, function(v) format(signif(v, 1), scientific = FALSE, drop0trailing = TRUE, trim = TRUE), "")
  }
  graphics::axis(side, at = at, labels = labs, las = 1, cex.axis = cex.axis)
  invisible(at)
}
