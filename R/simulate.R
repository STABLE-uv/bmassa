# Totals of estimates by simulation with shared draws --------------------------

population_effect_levels <- c("shared", "independent")

#' @rdname summarize_biomass
#' @export
summarize_biomass.bmassa_estimate <- function(data, by = "site", level = 0.95, n_draws = 1000,
                                                population_effect = "shared", population_by = NULL,
                                                na_rm = FALSE, seed = NULL, ...) {
  check_dots_empty(...)
  check_estimate_version(data)
  check_by(by)
  check_level(level)
  check_n_draws(n_draws)
  check_choice(population_effect, population_effect_levels)
  check_flag(na_rm)
  check_seed(seed)
  e <- data$estimates
  pop_group <- population_groups(e, population_by, population_effect)
  by_label <- if (is.null(population_by)) NA_character_ else paste(population_by, collapse = ", ")
  check_columns(e, by, arg = "data$estimates")
  result_cols <- c("currency", "biomass_unit", "biomass_mean", "biomass_median", "biomass_lower",
                   "biomass_upper", "level", "interval", "n_rows", "n_estimated", "n_missing",
                   "status", "n_draws", "population_effect", "population_by")
  clash <- intersect(by, result_cols)
  if (length(clash) > 0L) {
    abort_input(sprintf("`by` cannot contain %s, which are columns of the result.",
                        format_items(quote_items(clash), max = Inf)))
  }
  if (nrow(e) == 0L) {
    return(data.frame(e[0, by, drop = FALSE], currency = character(), biomass_unit = character(),
                      biomass_mean = numeric(), biomass_median = numeric(),
                      biomass_lower = numeric(), biomass_upper = numeric(), level = numeric(),
                      interval = character(), n_rows = integer(), n_estimated = integer(),
                      n_missing = integer(), status = character(), n_draws = integer(),
                      population_effect = character(), population_by = character(),
                      stringsAsFactors = FALSE))
  }
  # Groups (C locale order) and, within them, currency and unit.
  key <- make_key(e, by)
  ukey <- unique(key)
  first <- match(ukey, key)
  ord <- do.call(order, c(unname(lapply(e[first, by, drop = FALSE], as_text)), list(method = "radix")))
  ukey <- ukey[ord]
  first <- first[ord]
  group <- match(key, ukey)
  known <- !is.na(e$biomass_mean)
  n_rows <- tabulate(group, nbins = length(ukey))
  n_missing <- tabulate(group[!known], nbins = length(ukey))
  est <- which(known)
  combo <- paste(group[est], e$currency[est], e$biomass_unit[est], sep = "\r")
  ucombo <- unique(combo)
  cfirst <- est[match(ucombo, combo)]
  cid <- match(combo, ucombo)
  # All the rows with a mass are drawn, as in simulate(), so that the same seed
  # gives the same draws; only those with a biomass enter the totals.
  drawn <- which(!is.na(e$ind_mean))
  draws <- if (length(est) == 0L) {
    matrix(numeric(0), nrow = n_draws, ncol = 0L)
  } else if (is.null(seed)) {
    draw_totals(data, est, cid, length(ucombo), n_draws, population_effect, pop_group, drawn)
  } else {
    withr::with_seed(seed, draw_totals(data, est, cid, length(ucombo), n_draws, population_effect,
                                       pop_group, drawn))
  }
  p <- c((1 - level) / 2, 1 - (1 - level) / 2)
  # The expectation of a sum is the sum of the expectations whatever the
  # correlations: the mean of a total is exact, only its quantiles are simulated.
  mean_total <- vapply(split(e$biomass_mean[est], factor(cid, levels = seq_along(ucombo))),
                       sum, numeric(1), USE.NAMES = FALSE)
  res <- data.frame(g = group[cfirst], currency = e$currency[cfirst],
                    biomass_unit = e$biomass_unit[cfirst],
                    biomass_mean = mean_total,
                    biomass_median = apply(draws, 2, stats::median),
                    biomass_lower = apply(draws, 2, stats::quantile, probs = p[1], names = FALSE),
                    biomass_upper = apply(draws, 2, stats::quantile, probs = p[2], names = FALSE),
                    n_estimated = tabulate(cid, nbins = length(ucombo)),
                    stringsAsFactors = FALSE)
  none <- setdiff(seq_along(ukey), res$g)
  if (length(none)) {
    res <- rbind(res, data.frame(g = none, currency = NA_character_, biomass_unit = NA_character_,
                                 biomass_mean = NA_real_, biomass_median = NA_real_,
                                 biomass_lower = NA_real_, biomass_upper = NA_real_,
                                 n_estimated = 0L, stringsAsFactors = FALSE))
  }
  res <- res[order(res$g, res$currency, res$biomass_unit, method = "radix"), ]
  incomplete <- n_missing[res$g] > 0L
  if (!na_rm) {
    res[incomplete, c("biomass_mean", "biomass_median", "biomass_lower", "biomass_upper")] <- NA_real_
  }
  out <- data.frame(e[first[res$g], by, drop = FALSE], currency = res$currency,
                    biomass_unit = res$biomass_unit, biomass_mean = res$biomass_mean,
                    biomass_median = res$biomass_median, biomass_lower = res$biomass_lower,
                    biomass_upper = res$biomass_upper, level = level,
                    interval = ifelse(is.na(res$currency), NA_character_, "prediction"),
                    n_rows = n_rows[res$g], n_estimated = res$n_estimated,
                    n_missing = n_missing[res$g],
                    status = ifelse(incomplete, "incomplete", "complete"),
                    n_draws = as.integer(n_draws), population_effect = population_effect,
                    population_by = by_label, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

# Draws of the totals: a matrix with one row per draw and one column per
# total. `est` are the rows with biomass and `cid` their total; `drawn`, the
# rows whose masses are drawn (`est` and possibly more, which change the draws
# of `est` but not their distribution); `group`, the group of the populations
# of every row (see population_groups()).
draw_totals <- function(x, est, cid, n_totals, n_draws, population_effect, group = NULL,
                        drawn = est) {
  pos <- match(est, drawn)
  if (anyNA(pos)) {
    abort_internal("rows with a biomass but without a drawn mass")
  }
  ld <- draw_log_mass(x, drawn, n_draws, population_effect, group)
  ld <- ld[, pos, drop = FALSE]
  a <- x$estimates$abundance[est]
  totals <- matrix(0, nrow = n_draws, ncol = n_totals)
  for (k in seq_len(n_totals)) {
    cols <- which(cid == k)
    totals[, k] <- exp(ld[, cols, drop = FALSE]) %*% a[cols]
  }
  totals
}

# Draws of the log mean individual mass of the rows `est` (matrix: draws by
# rows), with the errors shared as described in summarize_biomass(). `group`
# is NULL or the group of the populations of every row of the estimates: with
# "shared", the rows of a taxon and stage share their population only within
# a group.
draw_log_mass <- function(x, est, n_draws, population_effect, group = NULL, slope_dev = FALSE) {
  sim <- x$simulation$rows[est, , drop = FALSE]
  keys <- x$simulation$missing_keys[est]
  ref <- x$reference
  nodes <- ref$nodes
  comps <- ref$components
  comp_value <- function(m, l, p) {
    v <- comps$value[comps$model == m & comps$level == l & comps$parameter == p]
    if (length(v)) v else 0
  }
  lwr <- sim$method %in% c("length", "typical_length")
  out <- matrix(sim$eta, nrow = n_draws, ncol = nrow(sim), byrow = TRUE)
  # Deviation of the slope of the length-mass relation of each row in each
  # draw (version 0.8.0: those of its node and of its missing levels), for the
  # measured lengths (step 3b) and for summarize_size().
  dB <- matrix(0, nrow = n_draws, ncol = nrow(sim))
  # 1. Errors of the nodes, from the root down, given the global parameters
  # of their models (step 2); bacterioplankton with a cell volume of its own
  # has no node and no error.
  used <- unique(sim$node[!is.na(sim$node)])
  err <- draw_node_errors(used, nodes, n_draws)
  for (u in used) {
    cols <- which(sim$node == u)
    eu <- err[[as.character(u)]]
    out[, cols] <- out[, cols] + eu[, 1]
    if (ncol(eu) == 2L) {
      out[, cols] <- out[, cols] + eu[, 2] %o% sim$xc[cols]
      dB[, cols] <- dB[, cols] + eu[, 2]
    }
  }
  # 1b. Typical lengths of tadpoles without lengths (version 0.6.0): the
  # errors of the node of the model of typical lengths and of its missing
  # levels, shared like those of the masses, enter the log mass times the
  # slope of the length-mass relation (their part between populations is in
  # `v_population`, step 4).
  tl <- if (is.null(sim$length_node)) integer(0) else which(!is.na(sim$length_node))
  if (length(tl)) {
    err_l <- draw_node_errors(unique(sim$length_node[tl]), nodes, n_draws)
    for (u in unique(sim$length_node[tl])) {
      cols <- tl[sim$length_node[tl] == u]
      out[, cols] <- out[, cols] + err_l[[as.character(u)]][, 1] %o% sim$length_slope[cols]
    }
    lg <- global_errors(nodes, ref$globals, nodes$model[sim$length_node[tl]], sim$length_node[tl],
                        vector("list", length(tl)), n_draws)
    out[, tl] <- out[, tl] + lg * rep(sim$length_slope[tl], each = n_draws)
    lkeys <- x$simulation$length_missing_keys[est]
    if (is.null(lkeys)) lkeys <- vector("list", length(est))
    rows_of_l <- rows_by_key(lkeys)
    for (k in names(rows_of_l)) {
      cols <- rows_of_l[[k]]
      parts <- strsplit(k, "\u001f", fixed = TRUE)[[1]]
      e <- stats::rnorm(n_draws, 0, sqrt(comp_value(parts[1], parts[3], "intercept")))
      out[, cols] <- out[, cols] + e %o% sim$length_slope[cols]
    }
  }
  # 2. Global parameters (version 0.8.0): the stage effects, contrasts and
  # sources of each model, drawn once and shared by its rows; each row takes
  # them through the loadings of its node plus its own stage and contrast, so
  # that the rows of a contrast share one realization of it and the stage
  # effects covary with the paths as in the fit.
  terms <- lapply(seq_len(nrow(sim)), function(i) {
    c(if (!is.na(sim$stage_node[i])) paste("stage", nodes$node[sim$stage_node[i]]),
      if (!is.null(sim$contrast) && !is.na(sim$contrast[i])) paste("contrast", sim$contrast[i]))
  })
  out <- out + global_errors(nodes, ref$globals, sim$model, sim$node, terms, n_draws)
  # 3. Missing levels: one deviation per missing node.
  rows_of <- rows_by_key(keys)
  for (k in names(rows_of)) {
    cols <- rows_of[[k]]
    parts <- strsplit(k, "\u001f", fixed = TRUE)[[1]]
    m <- parts[1]
    l <- parts[3]
    if (lwr[cols[1]]) {
      S <- matrix(c(comp_value(m, l, "intercept"), comp_value(m, l, "intercept_slope"),
                    comp_value(m, l, "intercept_slope"), comp_value(m, l, "slope")), 2L)
      d <- rmvnorm0(n_draws, S)
      out[, cols] <- out[, cols] + d[, 1] + d[, 2] %o% sim$xc[cols]
      dB[, cols] <- dB[, cols] + d[, 2]
    } else {
      out[, cols] <- out[, cols] + stats::rnorm(n_draws, 0, sqrt(comp_value(m, l, "intercept")))
    }
  }
  # 3b. Measured individuals (version 0.8.0): the log of the mean of the
  # masses of their lengths at the slope of each draw, from the log mean mass
  # at the estimated slope (`eta_point`, that of the length of their mean
  # mass, `length_used`).
  mi <- which(lwr & sim$length_basis %in% "individuals" & !is.na(sim$eta_point))
  if (length(mi)) {
    lens <- x$simulation$lengths
    for (k in mi) {
      v <- lens[lens$group == sim$length_group[k], , drop = FALSE]
      u <- log(v$length_mm / sim$length_used[k])
      lw <- outer(dB[, k] + nodes$path_slope[sim$node[k]], u) + rep(log(v$n / sum(v$n)), each = n_draws)
      mx <- apply(lw, 1L, max)
      out[, k] <- out[, k] + (sim$eta_point[k] - sim$eta[k]) + mx + log(rowSums(exp(lw - mx)))
    }
  }
  # 4. Populations (in bacterioplankton, samples: one per row).
  pop <- if (population_effect == "shared") {
    paste(sim$model, sim$taxon_id, sim$stage_used, if (is.null(group)) "" else group[est],
          sep = "\u001f")
  } else {
    as.character(seq_len(nrow(sim)))
  }
  ps <- per_sample_model(sim$model)
  pop[ps] <- paste("sample", sim$row[ps], sep = "\u001f")
  for (p in unique(pop)) {
    cols <- which(pop == p)
    out[, cols] <- out[, cols] + stats::rnorm(n_draws, 0, sqrt(sim$v_population[cols[1]]))
  }
  # 5. A new source or study, one per model (not for the rows without
  # variance between sources, such as bacterioplankton with a cell volume).
  for (m in unique(sim$model)) {
    cols <- which(sim$model == m & sim$v_source > 0)
    if (length(cols) == 0L) next
    out[, cols] <- out[, cols] + stats::rnorm(n_draws, 0, sqrt(sim$v_source[cols[1]]))
  }
  # 6. Currency conversion (convert_currency()): the linear map of the log mass
  # of each row, then the errors of the conversion factors, shared like those
  # of the masses.
  cv <- x$simulation$conversion
  if (!is.null(cv)) {
    out <- out * rep(cv$slope[est], each = n_draws) + rep(cv$shift[est], each = n_draws)
    out <- add_conversion_errors(out, x, est, cv, n_draws, population_effect, group)
  }
  if (slope_dev) {
    attr(out, "slope_dev") <- dB * rep(if (is.null(cv)) 1 else cv$slope[est], each = n_draws)
  }
  out
}

# Errors of the conversion factors of the rows `est`: nodes (along the tree of
# each conversion model), missing levels (one per missing node), population
# (per taxon or per row), and source and habitat (one per conversion model).
# The steps of an inverse conversion enter with the opposite sign. Conventions
# with an uncertainty (amphibians) get the population error and, as the
# source, the error of the mean of their studies; the other conventions and
# the carbon equations of phytoplankton add none. The carbon allometry of
# bacterioplankton (steps "allometry", version 0.7.0) adds the error of its
# parameters, a new source and the deviation of each sample (row).
add_conversion_errors <- function(out, x, est, cv, n_draws, population_effect, group = NULL) {
  add_conversion_errors_joint(list(out), x, est, list(cv), n_draws, population_effect, group)[[1]]
}

# The same for several conversions of the same rows at once (version 0.7.0):
# `outs` and `cvs` hold one matrix (draws by rows `est`, after the linear map)
# and one plan per currency. Each error is drawn once and shared by all the
# currencies whose conversions go through it: the node, missing level,
# population, source and habitat of a conversion model are the same draws in
# every currency that uses the model (for fish, the wet to dry mass factor of
# their dry mass, carbon, nitrogen and phosphorus). With one currency the
# draws are those of add_conversion_errors().
add_conversion_errors_joint <- function(outs, x, est, cvs, n_draws, population_effect, group = NULL) {
  pieces <- lapply(seq_along(cvs), function(j) {
    st <- cvs[[j]]$steps
    keep <- which(st$row %in% est &
                    (st$type %in% c("factor", "allometry") |
                       (st$type == "convention" & (st$v_population > 0 | st$v_source > 0))))
    list(steps = st[keep, , drop = FALSE], keys = cvs[[j]]$missing_keys[keep],
         target = rep(j, length(keep)))
  })
  target <- unlist(lapply(pieces, `[[`, "target"))
  if (length(target) == 0L) {
    return(outs)
  }
  st <- do.call(rbind, lapply(pieces, `[[`, "steps"))
  keys <- unlist(lapply(pieces, `[[`, "keys"), recursive = FALSE)
  cn <- x$reference$conversion_nodes
  cc <- x$reference$conversion_components
  # One column of errors per step, added to the log mass of its row at the end.
  e <- matrix(0, nrow = n_draws, ncol = nrow(st))
  err <- draw_node_errors(unique(st$node[!is.na(st$node)]), cn, n_draws)
  for (k in which(!is.na(st$node))) e[, k] <- err[[as.character(st$node[k])]][, 1]
  # Global parameters of the conversion models (version 0.8.0: the habitat
  # effects), one draw per model shared by the steps of every currency; a
  # step of known habitat adds that of its habitat.
  terms <- lapply(seq_len(nrow(st)), function(k) {
    if (is.na(st$habitat_node[k])) character(0) else paste("habitat", cn$node[st$habitat_node[k]])
  })
  e <- e + global_errors(cn, x$reference$conversion_globals, st$model, st$node, terms, n_draws)
  steps_of <- rows_by_key(keys)
  for (key in names(steps_of)) {
    parts <- strsplit(key, "\u001f", fixed = TRUE)[[1]]
    v <- cc$value[cc$model == parts[1] & cc$level == parts[2] & cc$parameter == "intercept"]
    ks <- steps_of[[key]]
    e[, ks] <- e[, ks] + stats::rnorm(n_draws, 0, sqrt(if (length(v)) v else 0))
  }
  sim <- x$simulation$rows
  pop <- if (population_effect == "shared") {
    paste(st$model, sim$taxon_id[st$row], sim$stage_used[st$row],
          if (is.null(group)) "" else group[st$row], sep = "\u001f")
  } else {
    paste(st$model, st$row, sep = "\u001f")
  }
  ps <- per_sample_model(st$model)
  pop[ps] <- paste(st$model[ps], st$row[ps], sep = "\u001f")
  for (p in unique(pop)) {
    ks <- which(pop == p)
    e[, ks] <- e[, ks] + stats::rnorm(n_draws, 0, sqrt(st$v_population[ks[1]]))
  }
  for (m in unique(st$model)) {
    ks <- which(st$model == m)
    e[, ks] <- e[, ks] + stats::rnorm(n_draws, 0, sqrt(st$v_source[ks[1]])) +
      stats::rnorm(n_draws, 0, sqrt(st$v_habitat[ks[1]]))
  }
  # Parameters of the allometries (version 0.7.0: the carbon of bacterioplankton
  # from its cell volume): one draw of the intercept and the slope per model,
  # shared by its rows, which enter as ln10 a + b ln V at the log volume of
  # each row.
  al <- which(st$type == "allometry")
  if (length(al)) {
    pm <- x$reference$plankton_models
    for (m in unique(st$model[al])) {
      ks <- al[st$model[al] == m]
      r <- pm[paste(pm$group, pm$model) == m, , drop = FALSE]
      if (nrow(r) != 1L) abort_internal(sprintf("plankton model %s not found in the reference", m))
      S <- matrix(c(r$var_intercept, r$cov_intercept_slope, r$cov_intercept_slope, r$var_slope), 2L)
      d <- rmvnorm0(n_draws, S)
      e[, ks] <- e[, ks] + log(10) * d[, 1] + d[, 2] %o% sim$eta[st$row[ks]]
    }
  }
  # A fraction (version 0.8.0) enters as the log of its factor drawn on the
  # logit scale, less its share of the shift already in the log mass, so that
  # the factor stays below 1 in every draw.
  col <- match(st$row, est)
  logit <- st$scale %in% "logit"
  for (k in seq_len(nrow(st))) {
    j <- target[k]
    add <- if (logit[k]) {
      st$sign[k] * stats::plogis(st$eta[k] + e[, k], log.p = TRUE) - st$shift[k]
    } else {
      st$sign[k] * e[, k]
    }
    outs[[j]][, col[k]] <- outs[[j]][, col[k]] + add
  }
  outs
}

# Joint draws of the log mass of the rows `est` in several currencies (version
# 0.7.0): a list with one matrix (draws by rows) per plan of `cvs`. The mass of
# each row in the currency of its model is drawn once, as in draw_log_mass(),
# and then expressed in every currency, with the errors of the conversion
# factors shared as in add_conversion_errors_joint().
draw_log_mass_joint <- function(x, est, n_draws, population_effect, group = NULL, cvs) {
  x$simulation$conversion <- NULL
  ld <- draw_log_mass(x, est, n_draws, population_effect, group)
  outs <- lapply(cvs, function(cv) {
    ld * rep(cv$slope[est], each = n_draws) + rep(cv$shift[est], each = n_draws)
  })
  add_conversion_errors_joint(outs, x, est, cvs, n_draws, population_effect, group)
}

# Models whose variation between populations is that between the samples of
# a data set (version 0.7.0: those of bacterioplankton, the deviation of the
# assemblage of a sample from the mean of its source): drawn once per row,
# whatever `population_effect`.
per_sample_model <- function(model) {
  !is.na(model) & startsWith(model, "bacterioplankton")
}

# For each key of missing levels (in the order of their first appearance), the
# elements of `keys` (a list of character vectors) that contain it.
rows_by_key <- function(keys) {
  all_keys <- unlist(keys)
  if (!length(all_keys)) {
    return(list())
  }
  idx <- rep(seq_along(keys), lengths(keys))
  lapply(split(idx, factor(all_keys, levels = unique(all_keys))), unique)
}

# Errors of the paths of the nodes `used` and of their ancestors, drawn from
# the root down: the error of a node given that of its parent has mean
# K V_p^-1 e_p and covariance V - K V_p^-1 K'. Returns a list of matrices
# (draws by 1 or 2 columns: intercept and slope) named by node row.
draw_node_errors <- function(used, nodes, n_draws) {
  chain <- integer(0)
  for (u in used) {
    cur <- u
    path <- integer(0)
    while (!is.na(cur)) {
      path <- c(cur, path)
      cur <- parent_row(cur, nodes)
    }
    chain <- c(chain, path)
  }
  chain <- unique(chain)
  depth <- vapply(chain, function(k) {
    if (nodes$level[k] == "root") 0L else length(strsplit(nodes$path[k], "|", fixed = TRUE)[[1]])
  }, integer(1))
  chain <- chain[order(depth)]
  err <- list()
  for (k in chain) {
    V <- node_cov(nodes, k)
    p <- parent_row(k, nodes)
    if (is.na(p)) {
      e <- rmvnorm0(n_draws, V)
    } else {
      Vp <- node_cov(nodes, p)
      K <- parent_cov_matrix(nodes, k, ncol(V))
      Vp_inv <- pinv_sym(Vp)
      R <- K %*% Vp_inv
      C <- V - R %*% t(K)
      e <- err[[as.character(p)]] %*% t(R) + rmvnorm0(n_draws, C)
    }
    err[[as.character(k)]] <- e
  }
  err
}

parent_row <- function(k, nodes) {
  if (nodes$level[k] == "root") return(NA_integer_)
  m <- nodes$model[k]
  parent_path <- nodes$parent[k]
  lt <- nodes$length_type[k]
  nxt <- if (is.na(parent_path) || identical(parent_path, "all")) {
    which(nodes$model == m & nodes$level == "root" &
            (if (is.na(lt)) TRUE else nodes$node == lt))
  } else {
    which(nodes$model == m & nodes$path == parent_path & nodes$level %in% main_ranks &
            (if (is.na(lt)) is.na(nodes$length_type) else nodes$length_type %in% lt))
  }
  if (length(nxt) != 1L) {
    abort_internal(sprintf("parent of node %s of model %s not found", nodes$node[k], m))
  }
  nxt
}

# Variances and parent covariances of the paths: those given the global
# parameters of the model (version 0.8.0), which equal the marginal ones in
# models without globals.
node_cov <- function(nodes, k) {
  if (is.na(nodes$path_var_slope[k])) {
    v <- nodes$path_var_cond[k]
    matrix(if (is.na(v)) nodes$path_var[k] else v, 1L)
  } else {
    matrix(c(nodes$path_var[k], nodes$path_cov[k], nodes$path_cov[k], nodes$path_var_slope[k]), 2L)
  }
}

parent_cov_matrix <- function(nodes, k, dim) {
  if (dim == 1L) {
    v <- nodes$parent_cov_cond[k]
    matrix(if (is.na(v)) nodes$parent_cov[k] else v, 1L)
  } else {
    matrix(c(nodes$parent_cov[k], nodes$parent_cov_si[k], nodes$parent_cov_is[k],
             nodes$parent_cov_ss[k]), 2L)
  }
}

# Pseudo-inverse of a small symmetric matrix.
pinv_sym <- function(S) {
  ev <- eigen(S, symmetric = TRUE)
  tol <- max(dim(S)) * max(abs(ev$values)) * .Machine$double.eps * 100
  inv <- ifelse(ev$values > tol, 1 / ev$values, 0)
  ev$vectors %*% (inv * t(ev$vectors))
}

# Draws from a centred normal distribution with covariance S, through the
# lower Cholesky factor of S (chol_psd()), so that a seed gives the same
# draws whatever the BLAS and LAPACK libraries: the vectors of an eigen
# decomposition may change sign between them.
rmvnorm0 <- function(n, S) {
  if (length(S) == 1L) {
    return(matrix(stats::rnorm(n, 0, sqrt(max(S[1], 0))), ncol = 1L))
  }
  matrix(stats::rnorm(n * ncol(S)), nrow = n) %*% t(chol_psd(S))
}

# Lower triangular L with L L' = S, for a symmetric positive semi-definite S,
# by the Cholesky algorithm written in R. A pivot that is not above a small
# tolerance (a variance of zero, or a variable that the earlier ones
# determine; or negative from rounding) gets a column of zeros.
chol_psd <- function(S) {
  k <- nrow(S)
  L <- matrix(0, k, k)
  tol <- k * max(abs(diag(S)), 0) * .Machine$double.eps * 100
  for (j in seq_len(k)) {
    h <- seq_len(j - 1L)
    p <- S[j, j] - sum(L[j, h]^2)
    if (p > tol) {
      L[j, j] <- sqrt(p)
      for (i in seq_len(k - j) + j) L[i, j] <- (S[i, j] - sum(L[i, h] * L[j, h])) / L[j, j]
    }
  }
  L
}

# Draws for other packages -------------------------------------------------------

#' Joint draws of individual masses and biomasses
#'
#' `simulate()` draws, for every row of the result of [estimate_biomass()] (or
#' of [convert_currency()] on it), the mean individual mass of the population
#' and its biomass, with the errors shared between rows as in the totals of
#' [summarize_biomass()]. The draws are meant for models that use the biomass
#' of every taxon, such as the energy fluxes of a food web: compute the
#' quantity of interest in each draw and summarise it over the draws, so that
#' the correlations between rows (the same taxon in several sites, taxa
#' estimated from the same family) are kept. With `currency`, it draws the
#' same rows in several currencies at once (version 0.7.0): each draw has the
#' same masses in all of them and the same conversion factors where their
#' conversions share them, so that the ratio of two currencies in a draw (the
#' carbon or the energy per gram of wet mass, for the composition of the nodes
#' of a food web) carries the uncertainty of the factors.
#'
#' @param object Result of [estimate_biomass()] or [convert_currency()].
#' @param nsim Number of draws (default 1000).
#' @param seed `NULL` (default: the current random state is used) or a whole
#'   number: the draws are then made with that seed and the random state of
#'   the session is restored afterwards (`withr::with_seed()`).
#' @param population_effect How the variation between populations is shared:
#'   `"shared"` (default; one draw per taxon and life stage for all its rows
#'   or, with `population_by`, for its rows of each group) or `"independent"`
#'   (one draw per row). Bacterioplankton takes one draw per row either way
#'   (the variation between the samples of a data set).
#' @param population_by `NULL` (default) or the names of columns of the
#'   abundance table (they are kept in the result) whose values separate
#'   populations, such as a habitat or a region: with
#'   `population_effect = "shared"`, the rows of a taxon and stage with the
#'   same values share their population, and those with different values have
#'   independent ones. Not allowed with `"independent"`; the columns must not
#'   have missing values.
#' @param currency `NULL` (default: the currency of `object`) or the
#'   currencies of joint draws, distinct values among `"wet_mass"`,
#'   `"dry_mass"`, `"afdm"`, `"carbon"`, `"nitrogen"`, `"phosphorus"` and
#'   `"energy"`, converted from the currency of the models of each row as
#'   [convert_currency()] does (with the `habitat` of `object`).
#' @param unit `NULL` (default: mg for masses and J for energy, as in
#'   [convert_currency()]) or, with `currency`, one unit for each currency.
#' @param ... Not used; an error if anything is given.
#' @param x A `bmassa_simulation` object, from `simulate()`.
#' @param row.names,optional Not used (for compatibility with
#'   [as.data.frame()]).
#' @param draws `NULL` (default: all) or the numbers of the draws to return.
#'
#' @return `simulate()` returns an object of class `bmassa_simulation`, a list
#'   with:
#'   * `rows`: a data frame with one row per row of `object`, in the same
#'     order (with `currency`, one block of those rows per currency, in the
#'     order of `currency`): `estimate_row` (the row of `object`, the key that
#'     pairs the currencies of a row), the columns of the abundance table and
#'     `broad_group`, `scientific_name` (if given), `life_stage`, `sex`,
#'     `count_unit`, `method`, `match_level`, `currency`,
#'     `unit`, `biomass_unit`, `ind_mean`, `biomass_mean`, `converted_from`
#'     (after a conversion), `status` and `reason`.
#'   * `ind_mass`: a numeric matrix with one row per row of `rows` and one
#'     column per draw: the mean individual mass of the population, in
#'     `unit`; `NA` for rows without an estimate (or that cannot be converted
#'     to that currency).
#'   * `settings`: `nsim`, `seed`, `population_effect`, `population_by`, the
#'     conversion of `object`, if any, and, with `currency`, the `currency`
#'     and `unit` of the draws.
#'
#'   `as.data.frame()` returns the long table: one row per row and draw (draw
#'   after draw, the rows in their order) with `draw`, the columns of `rows`
#'   except `ind_mean`, `biomass_mean` and `reason`, `ind_mass` and `biomass`
#'   (`abundance` times `ind_mass`, in `biomass_unit`). Zero rows give zero
#'   rows.
#'
#' @details
#' The draws of each row are lognormal with the median and the spread of its
#' prediction interval: the mean, the median and the quantiles of many draws
#' approach `ind_mean`, `ind_median`, `ind_lower` and `ind_upper`. The errors
#' are shared as described in [summarize_biomass()]: nodes of the reference,
#' missing taxonomic levels, life stages, populations, the source and, after a
#' conversion, those of the conversion models. [summarize_biomass()] uses
#' these same draws: with the same `seed`, `n_draws = nsim` and the same
#' `population_effect` and `population_by`, its median and limits are
#' quantiles of the sums of these biomasses.
#'
#' Rows without an estimate get `NA` draws; rows with a mass and a missing
#' abundance get simulated masses and `NA` biomasses.
#'
#' **Joint draws in several currencies.** With `currency`, the mass of each
#' row in the currency of its model is drawn once, and each currency is that
#' mass times its conversion factors in the same draw. A factor used by
#' several currencies has the same error in all of them: the wet to dry mass
#' factor of a fish enters its dry mass, carbon, nitrogen, phosphorus and
#' energy alike, and the nodes, missing levels, populations, sources and
#' habitats of each conversion model are drawn once per draw. The ratio of two
#' currencies of a row in a draw is then the product of the factors that
#' differ between them, and its spread over the draws is the uncertainty of
#' those factors alone: for an invertebrate estimated in dry mass, carbon over
#' wet mass is the dry mass to carbon factor times the inverse of the wet to
#' dry mass factor, whatever its mass. Each currency alone has the
#' distribution of [convert_currency()] in that currency. One warning reports
#' the rows that cannot be converted to some currency (their draws are `NA`;
#' `reason` says why).
#'
#' Biomasses in different units (`biomass_unit`) must not be added up. To add
#' groups sampled per litre and per square metre, as in the nodes of a food
#' web, express all the abundances on the same basis (for instance per
#' mesocosm, with `per = "mesocosm"`) before [estimate_biomass()].
#'
#' **Size.** The long table has `nsim` times as many rows as `object`: use
#' `draws` to take a subset, or work with `ind_mass` directly.
#'
#' @section Assumptions:
#' The abundances are taken as known: the error of the counts is not included.
#' Each row has the mean mass of its population; the spread of sizes within a
#' population is not simulated (with different sizes, the metabolic demand of
#' a population is not its abundance times that of an individual of mean
#' mass). A taxon without lengths has the same distribution of mass in all its
#' rows, so that its differences of biomass between sites or dates come from
#' the abundances.
#'
#' @section Reproducibility:
#' With the same `seed`, the draws are the same on the same platform; other
#' versions of R or other BLAS and LAPACK libraries may give slightly
#' different values.
#'
#' @seealso [summarize_biomass()] for totals with prediction intervals.
#' @importFrom stats simulate
#' @export
#' @examples
#' est <- estimate_biomass(example_survey$abundance, example_survey$taxa,
#'                         example_survey$lengths, bias_correction = "lognormal")
#' wet <- convert_currency(est, to = "wet_mass", unit = "mg")
#' sim <- simulate(wet, nsim = 200, seed = 1)
#' sim
#' d <- as.data.frame(sim, draws = 1:2)
#' head(d[, c("draw", "site", "taxon_id", "ind_mass", "biomass", "biomass_unit")])
#' # Totals of each draw by site and group.
#' tot <- aggregate(biomass ~ draw + site + broad_group + biomass_unit, data = d, FUN = sum)
#' head(tot)
#'
#' # Joint draws in wet mass (g) and carbon (mg): the carbon per gram of wet
#' # mass of every row in every draw, with the uncertainty of the factors.
#' joint <- simulate(est, nsim = 200, seed = 1, currency = c("wet_mass", "carbon"),
#'                   unit = c("g", "mg"))
#' j <- as.data.frame(joint)[, c("draw", "estimate_row", "taxon_id", "currency", "ind_mass")]
#' j <- j[!is.na(j$ind_mass), ]  # rows that reach each currency
#' w <- reshape(j, idvar = c("draw", "estimate_row", "taxon_id"), timevar = "currency",
#'              direction = "wide")
#' w$carbon_mg_per_g <- w$ind_mass.carbon / w$ind_mass.wet_mass
#' # Median and 95 % interval of the content of each taxon over the draws.
#' q <- aggregate(carbon_mg_per_g ~ taxon_id, data = w,
#'                FUN = function(v) stats::quantile(v, c(0.025, 0.5, 0.975)))
#' head(q)
simulate.bmassa_estimate <- function(object, nsim = 1000, seed = NULL,
                                     population_effect = "shared", population_by = NULL,
                                     currency = NULL, unit = NULL, ...) {
  check_dots_empty(...)
  check_estimate_version(object, arg = "object")
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) || nsim < 1 ||
      nsim != round(nsim) || nsim > .Machine$integer.max) {
    abort_input(sprintf("`nsim` must be a whole number of at least 1, not %s.",
                        describe_value(nsim)))
  }
  check_seed(seed)
  check_choice(population_effect, population_effect_levels)
  units <- check_simulation_currency(currency, unit)
  if ("estimate_row" %in% input_columns(object$estimates)) {
    abort_input(paste("The abundance table has a column named 'estimate_row', which the",
                      "simulation adds (the row of the estimate); rename it."))
  }
  nsim <- as.integer(nsim)
  run <- function(f) if (is.null(seed)) f() else withr::with_seed(seed, f())
  settings <- list(nsim = nsim, seed = seed, population_effect = population_effect,
                   population_by = population_by, conversion = object$settings$conversion)
  if (is.null(currency)) {
    e <- object$estimates
    group <- population_groups(e, population_by, population_effect)
    drawn <- which(!is.na(e$ind_mean))
    ind_mass <- matrix(NA_real_, nrow = nrow(e), ncol = nsim)
    if (length(drawn)) {
      ld <- run(function() draw_log_mass(object, drawn, nsim, population_effect, group))
      ind_mass[drawn, ] <- t(exp(ld))
    }
    rows <- data.frame(estimate_row = seq_len(nrow(e)), simulation_rows(e), stringsAsFactors = FALSE)
    return(structure(list(rows = rows, ind_mass = ind_mass, settings = settings),
                     class = "bmassa_simulation"))
  }
  # Joint draws in several currencies (version 0.7.0): each row is drawn once in
  # the currency of its model and expressed in every currency.
  native <- if (is.null(object$native)) object$estimates else object$native
  group <- population_groups(native, population_by, population_effect)
  habitat <- object$settings$conversion$habitat
  plans <- lapply(seq_along(currency), function(j) {
    plan_conversions(native, object$simulation, object$reference, currency[j], habitat, units[j])
  })
  ests <- lapply(seq_along(currency), function(j) {
    apply_conversions(native, plans[[j]], currency[j], object$settings$level)
  })
  cvs <- lapply(plans, `[`, c("steps", "missing_keys", "shift", "slope"))
  n <- nrow(native)
  drawn <- which(!is.na(native$ind_mean))
  ind_mass <- matrix(NA_real_, nrow = n * length(currency), ncol = nsim)
  if (length(drawn)) {
    ld <- run(function() draw_log_mass_joint(object, drawn, nsim, population_effect, group, cvs))
    for (j in seq_along(currency)) {
      ok <- !is.na(ests[[j]]$ind_mean[drawn])
      ind_mass[(j - 1L) * n + drawn[ok], ] <- t(exp(ld[[j]][, ok, drop = FALSE]))
    }
  }
  rows <- do.call(rbind, lapply(ests, function(e) {
    data.frame(estimate_row = seq_len(n), simulation_rows(e), stringsAsFactors = FALSE)
  }))
  rownames(rows) <- NULL
  failed <- vapply(ests, function(e) sum(!is.na(native$ind_mean) & is.na(e$ind_mean)), integer(1))
  if (any(failed > 0L)) {
    warn_not_estimable(sprintf(paste(
      "Rows of the estimate that cannot be converted have no draws in %s; see `reason` in",
      "the `rows` of the result."),
      format_items(sprintf("%s (%d rows)", currency[failed > 0L], failed[failed > 0L]), max = Inf)))
  }
  settings$currency <- currency
  settings$unit <- unname(units)
  structure(list(rows = rows, ind_mass = ind_mass, settings = settings),
            class = "bmassa_simulation")
}

# Currencies and units of joint draws: NULL, or distinct currencies with one
# unit each (default: mg for masses, J for energy).
check_simulation_currency <- function(currency, unit, call = sys.call(-1)) {
  if (is.null(currency)) {
    if (!is.null(unit)) {
      abort_input("`unit` goes with `currency`: give the currencies of the draws too.", call = call)
    }
    return(NULL)
  }
  if (!is.character(currency) || length(currency) == 0L || anyNA(currency) ||
      anyDuplicated(currency) > 0L) {
    abort_input(sprintf("`currency` must be NULL or distinct currencies among %s, not %s.",
                        format_items(quote_items(conversion_targets), max = Inf),
                        describe_value(currency)), call = call)
  }
  bad <- setdiff(currency, conversion_targets)
  if (length(bad) > 0L) {
    abort_input(sprintf("`currency` must be among %s, not %s.",
                        format_items(quote_items(conversion_targets), max = Inf),
                        format_items(quote_items(bad))), call = call)
  }
  if (is.null(unit)) {
    return(vapply(currency, default_unit, character(1), USE.NAMES = FALSE))
  }
  if (!is.character(unit) || length(unit) != length(currency) || anyNA(unit)) {
    abort_input(sprintf("`unit` must be NULL or one unit for each currency (%d), not %s.",
                        length(currency), describe_value(unit)), call = call)
  }
  for (j in seq_along(currency)) {
    ok <- names(if (currency[j] == "energy") energy_unit_J else mass_unit_g)
    if (!unit[j] %in% ok) {
      abort_input(sprintf("The unit of %s must be one of %s, not '%s'.", currency[j],
                          format_items(quote_items(ok), max = Inf), unit[j]), call = call)
    }
  }
  unit
}

#' @rdname simulate.bmassa_estimate
#' @export
as.data.frame.bmassa_simulation <- function(x, row.names = NULL, optional = FALSE, ...,
                                            draws = NULL) {
  check_dots_empty(...)
  nsim <- ncol(x$ind_mass)
  if (is.null(draws)) {
    draws <- seq_len(nsim)
  } else if (!is.numeric(draws) || length(draws) == 0L || anyNA(draws) ||
             any(draws != round(draws)) || any(draws < 1 | draws > nsim)) {
    abort_input(sprintf("`draws` must be NULL or whole numbers between 1 and %d, not %s.",
                        nsim, describe_value(draws)))
  }
  draws <- as.integer(draws)
  r <- x$rows
  keep <- setdiff(names(r), c("ind_mean", "biomass_mean", "reason"))
  clash <- intersect(c("draw", "ind_mass", "biomass"), keep)
  if (length(clash) > 0L) {
    abort_input(sprintf(
      "The abundance table has columns named %s, which the long table adds; rename them.",
      format_items(quote_items(clash), max = Inf)))
  }
  n <- nrow(r)
  out <- data.frame(draw = rep(draws, each = n), r[rep(seq_len(n), times = length(draws)), keep,
                                                     drop = FALSE],
                    stringsAsFactors = FALSE)
  out$ind_mass <- as.vector(x$ind_mass[, draws, drop = FALSE])
  out$biomass <- out$abundance * out$ind_mass
  rownames(out) <- NULL
  out
}

#' @export
print.bmassa_simulation <- function(x, ...) {
  r <- x$rows
  s <- x$settings
  has_mass <- !is.na(x$ind_mass[, 1L])
  n_rows <- if (is.null(r$estimate_row)) nrow(r) else length(unique(r$estimate_row))
  if (is.null(s$currency)) {
    cat(sprintf("<bmassa_simulation> %d draws of the mean individual mass of %d rows (%d with a mass, %d with a biomass)\n",
                s$nsim, nrow(r), sum(has_mass), sum(has_mass & !is.na(r$abundance))))
    if (any(has_mass)) {
      u <- unique(r[has_mass, c("currency", "unit")])
      cat("Currencies: ", paste(sprintf("%s (%s)", u$currency, u$unit), collapse = ", "), "\n",
          sep = "")
    }
  } else {
    cat(sprintf("<bmassa_simulation> %d joint draws of the mean individual mass of %d rows in %d currencies\n",
                s$nsim, n_rows, length(s$currency)))
    for (j in seq_along(s$currency)) {
      k <- (j - 1L) * n_rows + seq_len(n_rows)
      cat(sprintf("  %-10s (%s): %d rows with a mass, %d with a biomass\n", s$currency[j], s$unit[j],
                  sum(has_mass[k]), sum(has_mass[k] & !is.na(r$abundance[k]))))
    }
  }
  pop <- if (s$population_effect == "independent") {
    "one per row"
  } else if (is.null(s$population_by)) {
    "one per taxon and stage, shared by all its rows"
  } else {
    sprintf("one per taxon and stage within each value of %s",
            paste(sprintf("'%s'", s$population_by), collapse = " and "))
  }
  if (s$population_effect != "independent" && "broad_group" %in% names(r) &&
      any(r$broad_group[has_mass] %in% "bacterioplankton")) {
    pop <- paste0(pop, " (bacterioplankton: one per sample)")
  }
  cat("Populations: ", pop, "\n", sep = "")
  cat("as.data.frame() gives one row per row and draw; x$ind_mass holds the masses\n")
  invisible(x)
}

# Columns of the rows of a simulation: those of the abundance table, then those
# that describe the estimate.
simulation_columns <- c("broad_group", "scientific_name", "life_stage", "sex", "count_unit",
                        "method", "match_level", "currency", "unit", "biomass_unit", "ind_mean",
                        "biomass_mean", "converted_from", "status", "reason")

simulation_rows <- function(e) {
  input <- input_columns(e)
  out <- e[, c(input, setdiff(intersect(simulation_columns, names(e)), input)), drop = FALSE]
  rownames(out) <- NULL
  out
}

# Columns of the estimates that came with the abundance table.
input_columns <- function(e) {
  setdiff(names(e), c(estimate_biomass_columns, conversion_columns, "scientific_name"))
}

# Group of the populations of every row (NULL without `population_by`).
population_groups <- function(e, population_by, population_effect, call = sys.call(-1)) {
  if (is.null(population_by)) {
    return(NULL)
  }
  if (!is.character(population_by) || length(population_by) == 0L || anyNA(population_by) ||
      anyDuplicated(population_by) > 0L) {
    abort_input("`population_by` must be NULL or a character vector of distinct column names.",
                call = call)
  }
  if (population_effect != "shared") {
    abort_input(paste("`population_by` sets which rows share a population, so it needs",
                      "`population_effect = \"shared\"`; with \"independent\" every row is",
                      "its own population."), call = call)
  }
  allowed <- setdiff(input_columns(e), "abundance")
  bad <- setdiff(population_by, allowed)
  if (length(bad) > 0L) {
    abort_input(sprintf("`population_by` must name columns of the abundance table (%s), not %s.",
                        format_items(quote_items(allowed), max = 10L),
                        format_items(quote_items(bad))), call = call)
  }
  for (col in population_by) {
    rows <- which(is.na(e[[col]]))
    if (length(rows) > 0L) {
      abort_input(sprintf(paste("Column '%s' of the abundance table (`population_by`) has missing",
                                "values in %s: give every row its population."),
                          col, format_rows(rows)), call = call)
    }
  }
  make_key(e, population_by)
}

check_seed <- function(seed, call = sys.call(-1)) {
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
                           seed != round(seed) || abs(seed) > .Machine$integer.max)) {
    abort_input(sprintf("`seed` must be NULL or a whole number (an integer for set.seed()), not %s.",
                        describe_value(seed)), call = call)
  }
  invisible(seed)
}
