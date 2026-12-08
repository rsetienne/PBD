# Downloading the trained models of PBD_NN (pbd_nn_download_model, since 1.7.1; the procedure of BDR_nn_download_model of the package BDR).  None of these
# tests uses the internet: the "download" is a copy from a local folder or from a file:// address, and every file is written in a temporary folder.  The
# tests never call pbd_nn_download_model() without `dest` (in an interactive session that would ask a question); the choice of the folder is tested with
# pbd_nn_download(), which takes the answers as arguments.

with_options <- function(opts, code) { old <- options(opts); on.exit(options(old)); force(code) }
with_env <- function(var, value, code) { old <- Sys.getenv(var, unset = NA); do.call(Sys.setenv, stats::setNames(list(value), var))
  on.exit(if (is.na(old)) Sys.unsetenv(var) else do.call(Sys.setenv, stats::setNames(list(old), var))); force(code) }
new_dir <- function(prefix = "pbd_dl_") { d <- tempfile(prefix); dir.create(d); d }
# a folder with one fake model file and the row of the list of models that describes it (the download logic does not need a real model)
fake_model <- function(content = "a fake model file", version = "v9", type = "full") {
  src <- new_dir("pbd_src_"); fn <- paste0("PBD_NN_", type, "_", version, ".rds"); f <- file.path(src, fn); writeLines(content, f)
  list(src = src, file = f,
       reg = data.frame(type = type, version = version, ref = paste0("models-", version), file = fn, md5 = unname(tools::md5sum(f)),
                        size = file.size(f), stringsAsFactors = FALSE))
}
file_url <- function(path) paste0("file://", normalizePath(path, winslash = "/"))
count_warnings <- function(expr) { n <- 0L; tryCatch(withCallingHandlers(expr, warning = function(w) { n <<- n + 1L; invokeRestart("muffleWarning") }), error = function(e) NULL); n }

test_that("the list of the models of the package is complete and well formed", {
  reg <- PBD:::pbd_nn_models()
  expect_true(all(c("type", "version", "ref", "file", "md5", "size") %in% names(reg)))
  expect_true(all(grepl("^[0-9a-f]{32}$", reg$md5))); expect_false(anyDuplicated(reg$md5) > 0); expect_false(anyDuplicated(reg$file) > 0)
  expect_identical(reg$file, paste0("PBD_NN_", reg$type, "_", reg$version, ".rds"))
  expect_true(all(grepl("^v[0-9]+$", reg$version))); expect_true(all(nzchar(reg$ref))); expect_true(all(reg$size > 1e6))
  for (v in unique(reg$version)) expect_setequal(reg$type[reg$version == v], c("full", "equal_b"))        # every version has both models
  expect_identical(PBD:::pbd_nn_version_number(c("v1", "v12")), c(1L, 12L))
  expect_identical(PBD:::pbd_nn_models_base_url("master"), "https://raw.githubusercontent.com/rsetienne/PBD/master/models/")
  expect_identical(unique(reg$ref), "master"); expect_identical(PBD:::pbd_nn_models_fallback_refs, "develop")
})

test_that("the folder in which PBD_NN looks for a downloaded model: the option, else the user data folder of R", {
  d <- new_dir(); expect_identical(with_options(list(PBD.model_dir = d), PBD:::pbd_nn_model_dir()), path.expand(d))
  for (bad in list(c("a", "b"), "", NA_character_, 1)) expect_error(with_options(list(PBD.model_dir = bad), PBD:::pbd_nn_model_dir()), "PBD.model_dir")
  u <- with_options(list(PBD.model_dir = NULL), PBD:::pbd_nn_model_dir()); expect_true(is.null(u) || (is.character(u) && length(u) == 1L && grepl("PBD", u)))
})

test_that("pbd_nn_find_model takes the newest version, in numeric order, and ignores other files", {
  d <- new_dir(); expect_identical(PBD:::pbd_nn_find_model("full", d), "")
  expect_identical(PBD:::pbd_nn_find_model("full", file.path(d, "not_there")), ""); expect_identical(PBD:::pbd_nn_find_model("full", NULL), "")
  for (f in c("PBD_NN_full_v2.rds", "PBD_NN_full_v10.rds", "PBD_NN_full_v3.rds", "PBD_NN_equal_b_v4.rds",
              "PBD_NN_full_v3.rds.part", "PBD_NN_full_vX.rds", "PBD_NN_full_production.rds", "other.rds")) writeLines("x", file.path(d, f))
  expect_identical(basename(PBD:::pbd_nn_find_model("full", d)), "PBD_NN_full_v10.rds")      # v10 is newer than v3 (alphabetical order would say v3)
  expect_identical(basename(PBD:::pbd_nn_find_model("equal_b", d)), "PBD_NN_equal_b_v4.rds")
  expect_match(PBD:::pbd_nn_no_model_message("equal_b", dir = NULL), "pbd_nn_download_model(\"equal_b\")", fixed = TRUE)
})

test_that("the folder of the download: dest, or the option (the choices of the user); messages", {
  m <- fake_model()
  dest <- file.path(new_dir(), "a", "b"); dir.create(dest, recursive = TRUE); writeLines("older", file.path(dest, "PBD_NN_full_v8.rds"))
  p <- PBD:::pbd_nn_download(m$reg, dest = dest, base_url = m$src, quiet = TRUE)
  expect_identical(p, file.path(dest, m$reg$file)); expect_identical(unname(tools::md5sum(p)), m$reg$md5)
  expect_true(file.exists(file.path(dest, "PBD_NN_full_v8.rds")))                    # a folder that the user chose is never cleaned
  d2 <- new_dir(); msgs <- character(0)
  with_options(list(PBD.model_dir = NULL), withCallingHandlers(PBD:::pbd_nn_download(m$reg, dest = d2, base_url = m$src), message = function(e) { msgs <<- c(msgs, conditionMessage(e)); invokeRestart("muffleMessage") }))
  expect_true(any(grepl("Getting PBD_NN_full_v9.rds", msgs))); expect_true(any(grepl("Saved:", msgs))); expect_true(any(grepl("options(PBD.model_dir", msgs, fixed = TRUE)))
  # the option set, dest not given: the option is the choice of the user, so no question is asked
  d3 <- new_dir()
  p3 <- with_options(list(PBD.model_dir = d3), PBD:::pbd_nn_download(m$reg, base_url = m$src, quiet = TRUE, is_interactive = TRUE, ask = function(msg) stop("asked")))
  expect_identical(normalizePath(dirname(p3)), normalizePath(d3))
  expect_identical(with_options(list(PBD.model_dir = d3), basename(PBD:::pbd_nn_find_model("full"))), m$reg$file)
})

test_that("neither dest nor the option: only an interactive yes saves in the user data folder of R; non-interactive and a no write nothing", {
  skip_if(is.null(get0("R_user_dir", envir = asNamespace("tools"), inherits = FALSE, mode = "function")), "tools::R_user_dir needs R >= 4.0.0")
  m <- fake_model(); home <- new_dir("pbd_home_")
  with_env("R_USER_DATA_DIR", home, with_options(list(PBD.model_dir = NULL), {
    udir <- PBD:::pbd_nn_model_dir(); expect_true(startsWith(udir, home))
    expect_error(PBD:::pbd_nn_download(m$reg, base_url = m$src, quiet = TRUE, is_interactive = FALSE), "without your consent")
    expect_false(dir.exists(udir))
    q <- NULL; expect_error(PBD:::pbd_nn_download(m$reg, base_url = m$src, quiet = TRUE, is_interactive = TRUE, ask = function(msg) { q <<- msg; FALSE }), "cancelled")
    expect_false(dir.exists(udir)); expect_match(q, m$reg$file, fixed = TRUE); expect_match(q, udir, fixed = TRUE); expect_match(q, "older versions", fixed = TRUE)
    expect_error(PBD:::pbd_nn_download(m$reg, base_url = m$src, quiet = TRUE, is_interactive = TRUE, ask = function(msg) NA), "cancelled")
    expect_false(dir.exists(udir))
    dir.create(udir, recursive = TRUE); keep <- c("PBD_NN_full_v10.rds", "PBD_NN_equal_b_v1.rds", "notes.txt")
    for (f in c("PBD_NN_full_v8.rds", "PBD_NN_full_v2.rds", keep)) writeLines("x", file.path(udir, f))
    msgs <- character(0)
    p <- withCallingHandlers(PBD:::pbd_nn_download(m$reg, base_url = m$src, is_interactive = TRUE, ask = function(msg) TRUE),
                             message = function(e) { msgs <<- c(msgs, conditionMessage(e)); invokeRestart("muffleMessage") })
    expect_identical(p, file.path(udir, m$reg$file)); expect_identical(unname(tools::md5sum(p)), m$reg$md5)
    expect_false(any(file.exists(file.path(udir, c("PBD_NN_full_v8.rds", "PBD_NN_full_v2.rds"))))); expect_true(all(file.exists(file.path(udir, keep))))
    expect_true(any(grepl("Removed the older versions", msgs)))
    expect_identical(basename(PBD:::pbd_nn_find_model("full")), "PBD_NN_full_v10.rds")
  }))
})

test_that("a file that is not what the package expects is refused and leaves nothing behind", {
  m <- fake_model(); bad <- m$reg; bad$md5 <- "00000000000000000000000000000000"
  dest <- file.path(new_dir(), "never_made")
  expect_error(PBD:::pbd_nn_download(bad, dest = dest, base_url = m$src, quiet = TRUE), "checksum differs")
  expect_false(dir.exists(dest))
  expect_error(PBD:::pbd_nn_download(m$reg, dest = dest, base_url = file.path(new_dir(), "no_such_folder"), quiet = TRUE), "could not be downloaded")
  expect_false(dir.exists(dest))
  expect_error(PBD:::pbd_nn_download(m$reg, dest = dest, base_url = "http://example.org/models/", quiet = TRUE), "https")
  expect_error(PBD:::pbd_nn_download(m$reg, dest = c("a", "b"), base_url = m$src), "'dest'")
  expect_error(PBD:::pbd_nn_download(m$reg, dest = dest, base_url = m$src, overwrite = NA), "'overwrite'")
  expect_false(dir.exists(dest))
})

test_that("a file that is already there is recognised and replaced only with overwrite = TRUE", {
  m <- fake_model(); dest <- new_dir(); target <- file.path(dest, m$reg$file)
  PBD:::pbd_nn_download(m$reg, dest = dest, base_url = m$src, quiet = TRUE)
  expect_message(p <- PBD:::pbd_nn_download(m$reg, dest = dest, base_url = file.path(new_dir(), "no_such_folder")), "already there"); expect_identical(p, target)
  writeLines("damaged", target); damaged <- unname(tools::md5sum(target))
  expect_error(PBD:::pbd_nn_download(m$reg, dest = dest, base_url = m$src, quiet = TRUE), "overwrite = TRUE")
  expect_identical(unname(tools::md5sum(target)), damaged)
  PBD:::pbd_nn_download(m$reg, dest = dest, base_url = m$src, quiet = TRUE, overwrite = TRUE)
  expect_identical(unname(tools::md5sum(target)), m$reg$md5)
})

test_that("download from a file:// address, the timeout option is restored, no warning leaks out", {
  skip_on_os("windows")
  m <- fake_model(); dest <- new_dir()
  with_options(list(timeout = 77), {
    p <- PBD:::pbd_nn_download(m$reg, dest = dest, base_url = file_url(m$src), quiet = TRUE)
    expect_identical(unname(tools::md5sum(p)), m$reg$md5); expect_identical(getOption("timeout"), 77)
    gone <- paste0(file_url(new_dir()), "/not_there")
    expect_error(PBD:::pbd_nn_download(m$reg, dest = file.path(new_dir(), "x"), base_url = gone, quiet = TRUE), "could not be downloaded")
    expect_identical(count_warnings(PBD:::pbd_nn_download(m$reg, dest = file.path(new_dir(), "x"), base_url = gone, quiet = TRUE)), 0L)
    expect_identical(getOption("timeout"), 77)
  })
})

test_that("the published models in the folder models/ of the repository are the ones the package expects (only when the repository is there)", {
  reg <- PBD:::pbd_nn_models()
  mdir <- normalizePath(file.path(testthat::test_path(), "..", "..", "models"), mustWork = FALSE)
  skip_if_not(dir.exists(mdir), "the folder models/ of the repository is not here (it is not part of the package)")
  for (i in seq_len(nrow(reg))) {
    f <- file.path(mdir, reg$file[i]); expect_true(file.exists(f))
    expect_identical(unname(tools::md5sum(f)), reg$md5[i]); expect_identical(file.size(f), reg$size[i])
    m <- readRDS(f); expect_s3_class(m, "pbd_nn_model"); expect_identical(m$type, reg$type[i]); expect_length(m$members, 5)
  }
  sums <- utils::read.table(file.path(mdir, "MD5SUMS"), col.names = c("md5", "file"), stringsAsFactors = FALSE)
  expect_identical(sums$md5[match(reg$file, sums$file)], reg$md5)
})
