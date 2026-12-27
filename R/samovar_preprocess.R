#' @title Preprocess SAMOVAR data
#' @description Wrapper for SAMOVAR preprocess commands
#' @param samovar_data samovar data object
#' @inheritParams teatree_trim
#' @inheritParams tealeaves_pack
#' @inheritParams teabag_brew
#' @param network FALSE for standard clustering, or a symmetric nonnegative
#'   adjacency matrix with zero diagonal and both axes named by retained taxa.
#'   A callback may instead take trimmed samples by
#'   taxa before log transformation and return this matrix. [table2samovar()]
#'   stores proportions. Fit [spiec_network()] separately on raw counts.
#'   At least two taxa must remain. All taxa share one
#'   cluster. Weights order prediction edges, while occurrence probabilities
#'   still come from observations. Unreachable taxa are not predicted.
#' @examples
#' x <- example_samovar_data(n_species = 4, n_samples = 8, seed = 1)
#' ids <- rownames(x$data)
#' g <- matrix(1, length(ids), length(ids), dimnames = list(ids, ids))
#' diag(g) <- 0
#' model <- samovar_preprocess(x, network = g, plot_log = FALSE)
#' samovar_boil(model, N = 2, seed = 7)
#' @inheritParams concotion_pour
#' @param ... Additional arguments, passed
#' @return Build SAMOVAR object
#' @example R/examples/processing.R
#' @export
samovar_preprocess <- function(
    samovar_data,

    #teatree_trim
    metadata_filter = F,
    treshhold_amount = 10^(-5),
    treshhold_samples = 1,
    treshhold_species = 1,
    drop_species = F,
    drop_unclassified = T,

    #tealeaves_pack
    normalization_function = function(x) log10(x + 1),
    plot_log = T,

    #teabag_brew
    dist_function = function(x) dist(x),
    network = F,
    min_cluster_size = 2,
    max_cluster_size = 100,

    #concotion_pour
    inner_method = "glm",
    inter_method = "glm",
    inner_model = "gaussian",
    inter_model = "gaussian",
    probability_calculation = "oriented",
    cluster_connection = "mean",

    #other
    ...
) {
  data <- teatree_trim(
    samovar_data,
    metadata_filter,
    treshhold_amount,
    treshhold_samples,
    treshhold_species,
    drop_species,
    drop_unclassified,
    ...
  )

  custom <- !isFALSE(network)
  if (custom) {
    if (inner_method != "glm" || inter_method != "glm")
      stop("Custom networks require glm prediction")
    if (nrow(data$data) < 2L) stop("Custom networks require at least two retained taxa")
    if (is.function(network)) network <- network(t(as.matrix(data$data)))
    network <- validate_network(network, rownames(data$data))
  }

  data <- tealeaves_pack(
    data,
    normalization_function,
    plot_log,
    ...
    )

  if (custom) {
    data$cluster <- rep("1", nrow(data$data))
    data$cluster_size <- c("1" = nrow(data$data))
  } else {
    data <- teabag_brew(data, dist_function, network, min_cluster_size,
                        max_cluster_size, ...)
  }

  data <- concotion_pour(
    data,
    inner_method,
    inter_method,
    inner_model,
    inter_model,
    probability_calculation,
    cluster_connection,
    ..., adjacency = network
    )

  return(data)
}
