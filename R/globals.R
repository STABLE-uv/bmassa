# Global parameters of the hierarchical models (internal) ----------------------
#
# From version 0.8.0, the fixed contrasts and the levels of the crossed
# effects (stage groups, habitat, source) of a model are its global
# parameters. Their errors have covariance G (tables `globals` and
# `conversion_globals` of the reference); each node has its loadings on them
# (column `globals` of the nodes, semicolon-separated) and the variance of
# its path, and its covariance with that of its parent, given them
# (`path_var_cond`, `parent_cov_cond`). The error of a prediction is that of
# the path given the globals (a tree, drawn from the root down) plus q'g,
# with q the loadings of its node plus one for its own context and contrast:
# its variance is path_var_cond + q'Gq, and two predictions share the globals
# of their model.

# Globals of a model: NULL, or a list with `terms` ("stage adult",
# "contrast copepod_nauplius", "habitat marine", "source kremer2014"),
# their `estimate` and their covariance `G`.
model_globals <- function(globals, model) {
  g <- globals[globals$model == model, , drop = FALSE]
  if (nrow(g) == 0L) {
    return(NULL)
  }
  g <- g[order(g$index), , drop = FALSE]
  G <- do.call(rbind, lapply(strsplit(g$cov, ";", fixed = TRUE), as.numeric))
  if (!identical(dim(G), c(nrow(g), nrow(g)))) {
    abort_internal(sprintf("the covariance of the global parameters of model %s is not square", model))
  }
  list(terms = paste(g$type, g$level), estimate = g$estimate, G = G)
}

# Loadings q of a prediction from node `k`: those of the node plus one for
# each of `terms` (its context and contrast).
prediction_loadings <- function(nodes, k, gm, terms = character(0)) {
  v <- nodes$globals[k]
  if (is.na(v)) {
    abort_internal(sprintf("node %s of model %s has no loadings on the global parameters",
                           nodes$node[k], nodes$model[k]))
  }
  q <- as.numeric(strsplit(v, ";", fixed = TRUE)[[1]])
  if (length(q) != length(gm$terms)) {
    abort_internal(sprintf("node %s of model %s has %d loadings for %d global parameters",
                           nodes$node[k], nodes$model[k], length(q), length(gm$terms)))
  }
  for (t in terms) {
    j <- match(t, gm$terms)
    if (is.na(j)) abort_internal(sprintf("global parameter %s not found in model %s", t, nodes$model[k]))
    q[j] <- q[j] + 1
  }
  q
}

# Variance of the global part of a prediction, q'Gq.
global_var <- function(q, gm) {
  drop(crossprod(q, gm$G %*% q))
}

# Draws of the global part of the errors of a set of predictions (draws by
# predictions; 0 for those of models without globals): the globals of each
# model are drawn once and shared by all its predictions. `model` and `node`
# give the model and node row of each prediction, `terms` (a list) its
# context and contrast terms.
global_errors <- function(nodes, globals, model, node, terms, n_draws) {
  out <- matrix(0, nrow = n_draws, ncol = length(model))
  for (m in unique(model[!is.na(node)])) {
    gm <- model_globals(globals, m)
    if (is.null(gm)) next
    cols <- which(model == m & !is.na(node))
    Q <- vapply(cols, function(i) prediction_loadings(nodes, node[i], gm, terms[[i]]),
                numeric(length(gm$terms)))
    g <- rmvnorm0(n_draws, gm$G)
    out[, cols] <- g %*% matrix(Q, nrow = length(gm$terms))
  }
  out
}

# An estimate made with a version before 0.8.0 has a reference without the
# global parameters, and cannot be drawn or converted with this one.
check_estimate_version <- function(x, arg = "data", call = sys.call(-1)) {
  if (is.null(x$reference$globals) || is.null(x$reference$conversion_globals)) {
    abort_input(sprintf(paste(
      "`%s` was estimated with a version of bmassa before 0.8.0; estimate it again with",
      "estimate_biomass()."), arg), call = call)
  }
  invisible(x)
}
