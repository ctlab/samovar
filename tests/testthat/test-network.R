test_that("a named graph replaces fitted edge scores and preserves generation", {
  ids <- rownames(tealeaves$data)
  graph <- matrix(1, length(ids), length(ids), dimnames = list(ids, ids))
  diag(graph) <- 0
  graph[1, 2] <- graph[2, 1] <- 3
  model <- samovar_preprocess(teatree, network = graph[rev(ids), ids], plot_log = FALSE)
  expect_equal(model$inner_cluster_graph_method[["1"]], graph)
  expect_true(all(is.finite(model$inner_cluster_graph_prob[["1"]])))
  first <- samovar_boil(model, N = 3, seed = 25)$data
  set.seed(777)
  expect_equal(samovar_boil(model, N = 3, seed = 25)$data, first)
  expect_equal(ncol(first), 3L)
  expect_setequal(rownames(first), c(ids, "unclassified"))
  expect_equal(unname(colSums(first)), rep(1, 3))
  fitted <- samovar_preprocess(teatree, plot_log = FALSE, network = function(x) {
    expect_identical(colnames(x), ids)
    graph
  })
  expect_equal(fitted$inner_cluster_graph_method, model$inner_cluster_graph_method)
})

test_that("invalid networks cannot fall back to fitted edges", {
  ids <- c("a", "b")
  g <- matrix(0, 2, 2, dimnames = list(ids, ids))
  expect_error(validate_network(unname(g), ids), "name")
  expect_error(validate_network(g, rev(c("a", "c"))), "name")
  for (x in list(NA, -1, Inf, 1)) {
    g[1, 2] <- x
    expect_error(validate_network(g, ids), "symmetric")
  }
  expect_error(samovar_preprocess(teatree, network = function(x) FALSE), "name")
  expect_error(validate_network(matrix(0), "single"), "two retained")
  expect_error(concotion_pour(concotion, inner_method = "bootstrap", adjacency = g), "glm prediction")
})

test_that("a disconnected graph does not create links", {
  ids <- rownames(tealeaves$data)
  graph <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
  model <- samovar_preprocess(teatree, network = graph, plot_log = FALSE)
  result <- samovar_boil(model, init_sp = ids[1], init_ab = 0.1, seed = 12)$data
  expect_gt(result[ids[1], 1], 0)
  expect_equal(sum(result[ids[-1], 1]), 0)
})

test_that("SPIEC-EASI preserves taxon identity", {
  skip_if_not_installed("SpiecEasi")
  skip_on_cran()
  library(SpiecEasi)
  set.seed(13)
  x <- matrix(rpois(800, 4), 80, 10, dimnames = list(paste0("sample", 1:80), paste0("s", 1:10)))
  model <- samovar_preprocess(table2samovar(t(x)), plot_log = FALSE, network = function(trimmed) {
    matched <- x[rownames(trimmed), colnames(trimmed), drop = FALSE]
    spiec_network(matched, method = "mb", nlambda = 10, lambda.min.ratio = 0.01,
                  pulsar.params = list(rep.num = 5, seed = 12, ncores = 1))
  })
  g <- model$inner_cluster_graph_method[["1"]]
  expect_identical(dimnames(g), rep(list(colnames(x)), 2))
  generated <- samovar_boil(model, N = 2, seed = 12)$data
  expect_equal(unname(colSums(generated)), c(1, 1))
  expect_setequal(rownames(generated), c(colnames(x), "unclassified"))
  expect_error(spiec_network(x / 100), "integer")
})
