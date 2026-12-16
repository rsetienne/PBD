# The trained models of PBD_NN: where they are looked for and how they are downloaded (since 1.7.1; the same procedure as BDR_NN of the package BDR).
#
# The trained models (about 4.6 MB each) are not part of the package, because a package on CRAN must be small.  They are in the folder `models/` of the
# repository on GitHub (https://github.com/rsetienne/PBD/tree/master/models); the folder is in .Rbuildignore, so `R CMD build` leaves it out of the package.
# pbd_nn_download_model() copies one of them to the computer of the user, but only when the user asks for it:
#   * nothing is downloaded when the package is installed or loaded, in the examples or in the tests;
#   * nothing is written to a folder that the user did not choose: the folder is the argument `dest`, or the option `PBD.model_dir`, or, only in an
#     interactive session and only after a "yes", the user data folder of R (tools::R_user_dir("PBD", "data"));
#   * the default user folder is kept small: when a newer version of a model is saved there, the older versions of that model are removed (a folder that the
#     user chose with `dest` or the option is never cleaned);
#   * the file is first saved in a temporary file and compared with the checksum (md5) that is stored in this package; only a file that agrees is kept;
#   * the address must start with https:// (or be a local folder or a file:// address, for a mirror or for tests); the file is fetched from
#     https://raw.githubusercontent.com/rsetienne/PBD/<branch>/models/<file>;
#   * if there is no internet connection or the file is not there, the function stops with a message that says what to do.

# ---- the list of the models that this version of the package knows ------------------------------------------------------------------------------
# `ref` is the branch of the repository under which the file is looked for first; if it is not found there, the branches in pbd_nn_models_fallback_refs are
# tried (the development branch has the models before they are merged into the main one).  Whatever branch it comes from, a file is kept only if its md5
# agrees with the one in this list, so a branch that moves cannot give a wrong file.
pbd_nn_models <- function() {
  data.frame(type = c("full", "equal_b", "full", "equal_b"), version = c("v1", "v1", "v2", "v2"), ref = "master",
             file = c("PBD_NN_full_v1.rds", "PBD_NN_equal_b_v1.rds", "PBD_NN_full_v2.rds", "PBD_NN_equal_b_v2.rds"),
             md5 = c("0f41373f3cf138a5cdb1fda3e27ecea4", "53467fef44f562c44eac9ca4fb592ea3",
                     "4c35548f7be716c5d00b6a0c0e667f49", "ab6504f8e19b88baa1e7f00833bae0be"),
             size = c(4765492, 4553424, 4775856, 4561464), stringsAsFactors = FALSE)
}
pbd_nn_models_fallback_refs <- "develop"
pbd_nn_models_base_url <- function(ref) paste0("https://raw.githubusercontent.com/rsetienne/PBD/", ref, "/models/")
pbd_nn_version_number <- function(v) as.integer(sub("^v", "", v))

# the folder in which PBD_NN looks for downloaded models (and in which pbd_nn_download_model saves them with the consent of the user):
# the option PBD.model_dir, or else the user data folder of R (R >= 4.0.0), or NULL
pbd_nn_model_dir <- function() {
  opt <- getOption("PBD.model_dir")
  if (!is.null(opt)) {
    if (!is.character(opt) || length(opt) != 1L || is.na(opt) || !nzchar(opt)) stop("the option 'PBD.model_dir' must be one folder name (a character string)", call. = FALSE)
    return(path.expand(opt))
  }
  f <- get0("R_user_dir", envir = asNamespace("tools"), inherits = FALSE, mode = "function")
  if (is.null(f)) NULL else f("PBD", "data")
}

# the file of the model of `type` that PBD_NN uses when `model` is not given: the newest PBD_NN_<type>_v<n>.rds in the folder `dir`; "" if there is none
pbd_nn_find_model <- function(type, dir = pbd_nn_model_dir()) {
  if (is.null(dir) || !dir.exists(dir)) return("")
  pat <- paste0("^PBD_NN_", type, "_v([0-9]+)\\.rds$")
  files <- list.files(dir, pattern = pat)
  if (!length(files)) return("")
  file.path(dir, files[which.max(as.integer(sub(pat, "\\1", files)))])
}

pbd_nn_no_model_message <- function(type, dir = pbd_nn_model_dir()) {
  paste0("No trained model for type = '", type, "' was found",
         if (!is.null(dir)) paste0(" (folder searched: ", dir, ")") else "", ". The trained models are not part of the package (they are about 5 MB each). ",
         "Download the model once with pbd_nn_download_model(\"", type, "\") (see ?pbd_nn_download_model), or give the file of a model with the argument 'model'.")
}

# ---- the download ----------------------------------------------------------------------------------------------------------------------------
#' Download a trained PBD_NN model
#'
#' Copies a trained model of \code{\link{PBD_NN}} from the PBD repository on GitHub to your computer, after you have asked for it, and checks it against
#' the checksum that is stored in the package.
#'
#' @param type \code{"full"} or \code{"equal_b"}: the model, as in \code{\link{PBD_NN}}.
#' @param version The version of the trained model, \code{"v1"} or \code{"v2"}. Default: the newest that this version of the package knows
#'   (\code{"v2"}).
#' @param dest The folder in which the file is saved (it is made if it does not exist). Default: the folder of the option \code{PBD.model_dir}
#'   if it is set; otherwise the user data folder of R, \code{tools::R_user_dir("PBD", "data")}, but only in an interactive session and after you have
#'   answered yes to a question. In a non-interactive session without \code{dest} and without the option the function stops. The user data folder is kept
#'   small: when a newer version of a model is saved there, older versions of that model are removed; a folder that you choose yourself is never cleaned.
#' @param overwrite Replace a file of the same name that is already in \code{dest} but differs from the model of the package.
#' @param quiet If \code{TRUE}, no messages.
#' @param base_url The address of the folder that holds the model files: an address that starts with \code{https://} (or \code{file://}) or the
#'   name of a local folder (for a mirror, or a copy that you made). Default: the folder \code{models} of the repository
#'   \url{https://github.com/rsetienne/PBD} (the file is fetched from \code{raw.githubusercontent.com}, first from the branch \code{master}, and if it is
#'   not there from the branch \code{develop}).
#' @return The name of the saved file, invisibly. \code{\link{PBD_NN}} finds the file by itself if it is in the folder of the option \code{PBD.model_dir}
#'   or in the user data folder; otherwise give it with \code{model =}.
#' @details The trained models (about 5 MB each) are not part of the package, because a package must be small. Nothing is downloaded when the package is
#'   installed or loaded, and \code{\link{PBD_NN}} never downloads by itself; you call this function once. The file is first saved in a temporary
#'   file and compared with the md5 checksum of the package; a file that does not agree is not kept and the function stops. If there is no internet
#'   connection or the file is not found, the function stops with a message that gives the addresses that were tried. The names of the files are
#'   \code{PBD_NN_<type>_<version>.rds}; \code{\link{PBD_NN}} uses the newest version that it finds.
#'
#'   Version 2 (\code{"v2"}, the default) of both models was trained on 20 million trees per model with 10 to 1,000 tips and a wider prior (central
#'   95\% intervals per crown age: initiation rates 0.1 to 100, completion rate 0.001 to 100, extinction rates 0.01 to 10; PBD 1.8.1, treestats
#'   1.71.13). Version 1 (\code{"v1"}) was trained on 4 million trees per model with 10 to 500 tips and initiation rates from 1 and a completion rate
#'   from 0.1 (PBD 1.7). Their validation and a comparison with maximum likelihood are in \code{models/training/results_v2/report.md} and
#'   \code{models/training/results_v1/report.md} of the repository; the vignette \code{vignette("PBD_NN", package = "PBD")} uses version 2.
#'   Version 1 remains available so that analyses made with it can be repeated.
#' @seealso \code{\link{PBD_NN}}
#' @examples
#' \dontrun{
#' # a folder of your choice (nothing is written elsewhere); then PBD_NN finds the model by itself
#' options(PBD.model_dir = file.path(tempdir(), "PBD_models"))
#' pbd_nn_download_model("equal_b")
#' set.seed(1)
#' s <- pbd_sim_fast(c(0.5, 0.3, 0.5, 0.05, 0.05), age = 10)
#' PBD_NN(s$tree, "equal_b")
#' }
#' @export
pbd_nn_download_model <- function(type = c("full", "equal_b"), version = NULL, dest = NULL, overwrite = FALSE, quiet = FALSE, base_url = NULL) {
  type <- match.arg(type)
  reg <- pbd_nn_models(); reg <- reg[reg$type == type, , drop = FALSE]
  if (!is.null(version)) {
    if (!is.character(version) || length(version) != 1L) stop("'version' must be one character string, such as \"v1\"", call. = FALSE)
    known <- reg$version
    reg <- reg[reg$version == version, , drop = FALSE]
    if (!nrow(reg)) stop("no model with version '", version, "' is known for type = '", type, "' (known: ", paste(known, collapse = ", "), ")", call. = FALSE)
  }
  reg <- reg[which.max(pbd_nn_version_number(reg$version)), , drop = FALSE]
  pbd_nn_download(reg, dest = dest, overwrite = overwrite, quiet = quiet, base_url = base_url)
}

# the work of pbd_nn_download_model for one row `reg` of the list of models (separate, so that the tests can use their own list and answers)
pbd_nn_download <- function(reg, dest = NULL, overwrite = FALSE, quiet = FALSE, base_url = NULL,
                            is_interactive = interactive(), ask = function(msg) utils::askYesNo(msg, default = FALSE), fetch = pbd_nn_fetch) {
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) stop("'overwrite' must be TRUE or FALSE", call. = FALSE)
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) stop("'quiet' must be TRUE or FALSE", call. = FALSE)
  default <- is.null(base_url)
  if (!default && (!is.character(base_url) || length(base_url) != 1L || is.na(base_url) || !nzchar(base_url))) stop("'base_url' must be one address or folder name", call. = FALSE)
  if (!default && grepl("^http://", base_url, ignore.case = TRUE)) stop("'base_url' must start with https:// (a plain http address is not accepted), or be a local folder", call. = FALSE)
  bases <- if (default) pbd_nn_models_base_url(unique(c(reg$ref, pbd_nn_models_fallback_refs))) else base_url         # the default: the main branch first, then the development branch
  remote <- grepl("^(https|file)://", bases, ignore.case = TRUE)
  srcs <- ifelse(remote, paste0(sub("/+$", "", bases), "/", reg$file), file.path(path.expand(bases), reg$file)); src <- srcs[1]

  # the folder: chosen by the user (dest, option) or, in an interactive session and after a yes, the default folder of R
  chosen <- !is.null(dest) || !is.null(getOption("PBD.model_dir"))
  if (!is.null(dest)) {
    if (!is.character(dest) || length(dest) != 1L || is.na(dest) || !nzchar(dest)) stop("'dest' must be one folder name (a character string)", call. = FALSE)
    dir <- path.expand(dest)
  } else dir <- pbd_nn_model_dir()
  if (is.null(dir)) stop("the user data folder of R is not available in this version of R: give the folder with 'dest'", call. = FALSE)
  target <- file.path(dir, reg$file)

  # a file that is already there and agrees with the checksum: nothing to do
  if (file.exists(target) && !overwrite) {
    if (identical(unname(tools::md5sum(target)), reg$md5)) {
      if (!quiet) message("The model is already there: ", target)
      return(invisible(target))
    }
    stop("the file ", target, " exists but is not the model of this version of the package (checksum differs); use overwrite = TRUE to replace it", call. = FALSE)
  }
  if (!chosen) {
    if (!is_interactive) stop("'dest' is not given and the option 'PBD.model_dir' is not set: nothing is saved in your user folder without your consent. ",
                              "Give a folder, for example pbd_nn_download_model(\"", reg$type, "\", dest = \"", dir, "\")", call. = FALSE)
    yes <- ask(paste0("Download the trained model '", reg$file, "' (", format(round(reg$size / 1e6, 1), nsmall = 1), " MB) from\n  ", src, "\nand save it in\n  ", dir, "\n(older versions of this model in that folder are removed) ?"))
    if (!isTRUE(yes)) stop("cancelled: nothing was downloaded or saved", call. = FALSE)
  }

  # get the file in a temporary file, check it, and only then put it in the folder; with the default address the next branch is tried when the file is not found or does not agree
  tmp <- tempfile("PBD_NN_model_", fileext = ".rds"); on.exit(unlink(tmp), add = TRUE)
  problems <- character(0); wrong <- FALSE
  for (k in seq_along(srcs)) {
    if (!quiet) message("Getting ", reg$file, " (", format(round(reg$size / 1e6, 1), nsmall = 1), " MB) from ", srcs[k], " ...")
    problem <- fetch(srcs[k], tmp, remote[k], quiet)
    if (is.null(problem) && !identical(unname(tools::md5sum(tmp)), reg$md5)) { problem <- "the file is not the expected model (checksum differs)"; wrong <- TRUE }
    if (is.null(problem)) { src <- srcs[k]; break }
    problems <- c(problems, paste0(srcs[k], ": ", problem)); unlink(tmp)
  }
  if (length(problems) == length(srcs)) {
    if (wrong) stop("the file is not the expected model (checksum differs): it was not saved. Tried: ", paste(problems, collapse = "; "), call. = FALSE)
    stop("the model could not be downloaded. Tried: ", paste(problems, collapse = "; "), ". Check the internet connection (and that the repository is public and the file exists); ",
         "you can also download the file by hand and give it to PBD_NN with 'model =', or point 'base_url' to a folder that holds it.", call. = FALSE)
  }
  if (!dir.exists(dir) && !dir.create(dir, recursive = TRUE, showWarnings = FALSE)) stop("the folder ", dir, " could not be made", call. = FALSE)
  if (!file.copy(tmp, target, overwrite = overwrite) || !identical(unname(tools::md5sum(target)), reg$md5)) {
    if (file.exists(target) && !identical(unname(tools::md5sum(target)), reg$md5)) unlink(target)
    stop("the model could not be saved in ", dir, call. = FALSE)
  }
  if (!chosen) {          # the default user folder of R is kept small and managed by the package: older versions of this model are removed
    pat <- paste0("^PBD_NN_", reg$type, "_v([0-9]+)\\.rds$"); found <- list.files(dir, pattern = pat)
    older <- found[as.integer(sub(pat, "\\1", found)) < pbd_nn_version_number(reg$version)]
    if (length(older)) { unlink(file.path(dir, older)); if (!quiet) message("Removed the older version", if (length(older) > 1L) "s", " of this model: ", paste(older, collapse = ", ")) }
  }
  if (!quiet) {
    searched <- pbd_nn_model_dir()                       # the folder in which PBD_NN looks by itself
    found_by_itself <- !is.null(searched) && identical(normalizePath(dir, mustWork = FALSE), normalizePath(searched, mustWork = FALSE))
    message("Saved: ", target)
    if (!found_by_itself) message("Use it with PBD_NN(tree, \"", reg$type, "\", model = \"", target, "\"), or set options(PBD.model_dir = \"", dir, "\") so that PBD_NN finds it by itself.")
  }
  invisible(target)
}

# copy or download `src` to `file`; NULL if it worked, else a text that says what went wrong
pbd_nn_fetch <- function(src, file, remote, quiet = TRUE) {
  if (!remote) {
    if (!file.exists(src)) return(paste0("file not found: ", src))
    return(if (file.copy(src, file, overwrite = TRUE)) NULL else "the file could not be copied")
  }
  old <- options(timeout = max(600, getOption("timeout"))); on.exit(options(old), add = TRUE)       # 5 MB on a slow line; restored when the function ends
  warn <- character(0)         # download.file warns (for example "HTTP status was '404 Not Found'") and then stops: keep the text for the message
  res <- tryCatch(withCallingHandlers(utils::download.file(src, file, mode = "wb", quiet = quiet),
                                      warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }), error = function(e) e)
  warn <- warn[!grepl("downloaded length", warn, fixed = TRUE)]
  if (inherits(res, "error")) return(paste(unique(c(conditionMessage(res), warn)), collapse = "; "))
  if (!identical(as.integer(res), 0L) || !file.exists(file)) return("the download did not finish")
  NULL
}
