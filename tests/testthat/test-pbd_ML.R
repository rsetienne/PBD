context("pbd_ML")

test_that("pbd_ML identifies conflicting parameter IDs and values", {
  expect_output(
    equal <- pbd_ML(1:4, 0.3, idparsopt = 3, idparsfix = c(1, 2, 4),
                    parsfix = c(0.4, 0.1, 0.2), exteq = TRUE),
    "With exteq = 1, parameter 4"
  )
  expect_output(
    duplicate <- pbd_ML(1:4, 0.3, idparsopt = 3, idparsfix = c(1, 2, 3),
                        parsfix = c(0.4, 0.1, 0.3)),
    "Duplicate parameter IDs"
  )
  expect_output(
    missing <- pbd_ML(1:4, 0.3, idparsopt = 3, idparsfix = 1, parsfix = 0.4),
    "Missing parameter IDs: 2"
  )
  expect_output(
    initial <- pbd_ML(1:4, c(0.3, 0.4), idparsopt = 3, idparsfix = c(1, 2),
                      parsfix = c(0.4, 0.1)),
    "initparsopt must provide one initial value"
  )
  expect_output(
    fixed <- pbd_ML(1:4, 0.3, idparsopt = 3, idparsfix = c(1, 2), parsfix = 0.4),
    "parsfix must provide one fixed value"
  )
  expect_equal(c(equal$conv, duplicate$conv, missing$conv, initial$conv, fixed$conv),
               rep(-1, 5))
})

test_that("Same likelihood with equivalent conditioning", {
  brts <- 1:10
  initparsopt <- c(4.62,4.34,0.03)

  # pbd_ML will indicate, as warnings, that
  # NAs are produced, as message it will state:
  # Parameter values have been used that cause numerical problems.
  expect_output(
    res1 <- pbd_ML(
        brts = brts, initparsopt = initparsopt,
        exteq = 1,
        cond = 1
    )
  )
  expect_output(
    res2 <- pbd_ML(
        brts = brts, initparsopt = initparsopt,
        exteq = 1,
        cond = 2,
        n_l = 2,
        n_u = Inf
    )
  )
  expect_output(
    res2a <- pbd_ML(
        brts = brts, initparsopt = initparsopt,
        exteq = 1,
        cond = 2,
        n_l = 2,
        n_u = 1000
    )
  )
  expect_equal(res1, res2)
  expect_equal(res2, res2a)
})
