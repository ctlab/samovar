#' Fit a SPIEC-EASI adjacency matrix for samovar_preprocess
#'
#' @param counts Numeric matrix of samples by taxa, before log transformation.
#'   Supply observed counts, not proportions.
#' @param ... Additional arguments for SpiecEasi::spiec.easi, including
#'   pulsar.params for the inference seed and worker count.
#' @details Load SpiecEasi with `library(SpiecEasi)` before calling this
#'   adapter. The model selection backend resolves estimators by name.
#'   For relative-abundance input, fit on matched raw counts separately
#'   and pass the resulting matrix as `network` to [samovar_preprocess()].
#' @examples
#' \dontrun{
#' library(SpiecEasi)
#' # raw_counts has samples in rows and taxa in columns.
#' x <- table2samovar(t(raw_counts))
#' model <- samovar_preprocess(x, network = function(trimmed) {
#'   matched <- raw_counts[rownames(trimmed), colnames(trimmed), drop = FALSE]
#'   spiec_network(matched, method = "mb", pulsar.params = list(seed = 42))
#' })
#' }
#' @return Named symmetric adjacency matrix in taxon order.
#' @export
spiec_network <- function(counts, ...) {
  if (!requireNamespace("SpiecEasi", quietly = TRUE))
    stop("Install SpiecEasi to fit a network")
  if (!"package:SpiecEasi" %in% search())
    stop("Call library(SpiecEasi) before fitting a network")
  if (!is.matrix(counts) || !is.numeric(counts) || is.null(colnames(counts)) ||
      anyDuplicated(colnames(counts)) || any(!is.finite(counts)) ||
      any(counts < 0 | counts != floor(counts)))
    stop("SPIEC-EASI requires finite, nonnegative integer counts with named taxa")
  fit <- SpiecEasi::spiec.easi(counts, ...)
  graph <- as.matrix(SpiecEasi::getRefit(fit))
  if (is.null(dimnames(graph))) dimnames(graph) <- rep(list(colnames(counts)), 2)
  validate_network(graph, colnames(counts))
}

validate_network <- function(graph, taxa) {
  if (length(taxa) < 2L) stop("Custom networks require at least two retained taxa")
  if (inherits(graph, "Matrix")) graph <- as.matrix(graph)
  if (!is.matrix(graph) || !(is.numeric(graph) || is.logical(graph)) ||
      !length(taxa) || anyNA(taxa) || any(!nzchar(taxa)) || anyDuplicated(taxa) ||
      anyDuplicated(rownames(graph)) || anyDuplicated(colnames(graph)) ||
      !setequal(rownames(graph), taxa) || !setequal(colnames(graph), taxa))
    stop("Network rows and columns must uniquely name all retained taxa")
  graph <- graph[taxa, taxa, drop = FALSE]
  if (any(!is.finite(graph)) || any(graph < 0) || any(diag(graph) != 0) ||
      !isSymmetric(graph))
    stop("Network must be finite, nonnegative, symmetric and have a zero diagonal")
  graph
}
