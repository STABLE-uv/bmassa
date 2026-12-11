# Variance of the parameters of a prediction from node row `nd` (a one-row
# data frame of `nodes` or `conversion_nodes`) of model `m` with the context and
# contrast `terms` (version 0.8.0): the variance of the path given the global
# parameters of the model plus q'Gq.
param_var <- function(nd, m, terms = character(0), globals = get_reference()$globals) {
  g <- globals[globals$model == m, ]
  if (!nrow(g)) return(nd$path_var)
  g <- g[order(g$index), ]
  G <- do.call(rbind, lapply(strsplit(g$cov, ";", fixed = TRUE), as.numeric))
  q <- as.numeric(strsplit(nd$globals, ";", fixed = TRUE)[[1]])
  j <- match(terms, paste(g$type, g$level))
  stopifnot(!anyNA(j))
  q[j] <- q[j] + 1
  nd$path_var_cond + drop(crossprod(q, G %*% q))
}

# Contribution of a conversion step to the log mass, s ln f (version 0.8.0):
# with ln f ~ N(mu, v) on the log scale; with logit f ~ N(mu, v) for the
# fractions, by numerical integration, the variance of s ln f and the shift
# that keeps the mean of f^s.
step_moments <- function(m, mu, v, s = 1, reference = get_reference()) {
  scale <- reference$conversion_models$scale[reference$conversion_models$model == m]
  if (!identical(scale, "logit")) return(list(shift = s * mu, var = v))
  lo <- mu - 12 * sqrt(v)
  hi <- mu + 12 * sqrt(v)
  d <- function(x) stats::dnorm(x, mu, sqrt(v))
  lf <- function(x) stats::plogis(x, log.p = TRUE)
  int <- function(f) stats::integrate(function(x) f(x) * d(x), lo, hi, rel.tol = 1e-11)$value
  m1 <- int(lf)
  var <- int(function(x) lf(x)^2) - m1^2
  list(shift = log(int(function(x) exp(s * lf(x)))) - var / 2, var = var)
}
