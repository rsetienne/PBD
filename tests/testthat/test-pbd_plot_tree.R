context("pbd_plot_tree")

test_that("pbd_plot_tree draws the trees of pbd_sim_fast and pbd_sim in every style", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  set.seed(2)
  s <- pbd_sim_fast(c(1, 0.5, 1, 0.3, 0.3), age = 3, full_tree = TRUE)
  expect_s3_class(s$full_tree, "pbd_tree")
  expect_s3_class(s$full_tree, "simmap")
  set.seed(43)
  ph <- pbd_sim(c(0.3, 0.2, 0.3, 0.1, 0.1), 15)
  expect_s3_class(ph$igtree.extinct, "pbd_tree")
  expect_s3_class(ph$igtree.extant, "simmap")
  for (tr in list(s$full_tree, ph$igtree.extinct, ph$igtree.extant)) {
    st <- pbd_plot_tree(tr)
    expect_equal(st$col, c(g = "black", i = "gray"))
    st <- pbd_plot_tree(tr, style = "solid-dashed", legend = TRUE)
    expect_equal(st$col, c(g = "black", i = "black"))
    expect_equal(st$lty, c(g = 1, i = 2))
    st <- plot(tr, style = "black-red", show.tip.label = FALSE)    # plot() of a pbd_tree
    expect_equal(st$col, c(g = "black", i = "red"))
  }
  st <- pbd_plot_tree(s$full_tree, style = "solid-dashed", col = c(i = "blue"), lty = c(i = 3))
  expect_equal(st$col, c(g = "black", i = "blue"))
  expect_equal(st$lty, c(g = 1, i = 3))
  expect_silent(pbd_plot_tree(s$tree))                              # an ordinary phylo tree: drawn as good
  expect_silent(pbd_sim_fast(c(1, 0.5, 1, 0.3, 0.3), age = 3, plotit = TRUE, plot_style = "solid-dashed"))
  expect_error(pbd_plot_tree(s$full_tree, style = "blue"))
  expect_error(pbd_plot_tree(s$full_tree, col = c(x = "blue")), "named vector")
  expect_error(pbd_plot_tree(s$full_tree, direction = "upwards"), "rightwards")
  expect_error(pbd_plot_tree(1:3), "phylo")
})
