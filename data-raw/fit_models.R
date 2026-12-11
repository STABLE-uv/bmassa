# Hierarchical models of version 0.2.0: fit with lme4 (REML) and export of the tables
#
# Reads data-raw/derived/model_typical.csv and model_lwr.csv (model_data.R) and
# writes, in data-raw/derived/:
#   model_nodes.csv       one row per model and node of the reference (and one
#                         root per model, or per length type): the estimate of
#                         the path from the root to the node (intercept, and
#                         slope in the length-mass models), its variance and its
#                         covariance with the path of the parent node; and the
#                         effect of the node itself
#   model_components.csv  variance components by model and level
#   model_fixed.csv       fixed effects, their covariance and the centre of
#                         the log lengths
#   model_globals.csv     from version 0.8.0, the global parameters of each
#                         model (fixed contrasts and levels of the crossed
#                         effects) and their covariance
#   model_fit_log.md      what was fitted, and diagnostics
# The functions are also used by dev/validation/cross_validation.R (with
# BMASSA_FIT_ONLY_FUNCTIONS=true only the functions are defined).
#
# Model:
# - Typical masses, one model per domain and count unit: y = ln of the typical
#   mass (or biovolume) of a record; a fixed intercept, and in the model of
#   invertebrates fixed contrasts of the copepodites and nauplii of copepods
#   against their adults (column `contrast`); random intercepts for
#   each nested taxonomic level that splits the data; random intercepts of
#   stage group (invertebrates) or habitat (conversion factors), and of
#   source, when the model has two or more sources (a user's data are a new
#   source: what each source takes as the typical mass differs), except in the
#   models of invertebrates and fish (model_options()); random intercepts of
#   population when some populations were sampled more than once (fish of
#   NEON: column `population`; the other records are one population each); the
#   residual is the variation between records of the same species and source
#   (populations, varieties, size classes) or, with the population effect,
#   between the samplings of a population. A new population takes the
#   variance of both.
# - Length-mass relations, one model per domain: three points per equation, at
#   the centres of the thirds of its log length range, and one point per
#   population mean (amphibians); x = ln length centred by length type; fixed
#   intercept and slope by length type; correlated random intercepts and slopes
#   for each nested taxonomic level within length type (an equation informs
#   only the nodes of its own length type; the variance components are shared),
#   with intercepts only at levels where most nodes have points at a single
#   length; random intercepts of equation (variation between populations). No
#   effect of study in the fit, so that each species keeps the level of its own
#   equations; with five or more studies, a second fit with random intercepts
#   of study gives the variance of a new study, taken out of that of equation
#   (study_share()): the variance of a new population is that of the fit
#   without study, and the totals share the part of a new study.
# - Prediction for a taxon: the path of its deepest node in the reference; the
#   variance of the path comes from the joint conditional covariance of fixed
#   and random effects (Henderson's mixed model equations, from the Cholesky
#   factors of lme4), so that the effects of a node and of its ancestors and the
#   fixed effects are not treated as independent. From version 0.8.0 the
#   contexts and contrasts enter through the global parameters of the model
#   (see model_tables()): the variance of a prediction is that of the path
#   given the globals plus q'Gq, with q the loadings of the node plus the
#   context and contrast of the row.
# Natural logs throughout. Packages: lme4 (>= 1.1-35) and Matrix.
#
# Run from the package root, in a UTF-8 locale:  Rscript data-raw/fit_models.R

out_dir <- "data-raw/derived"
levels_all <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")

# Path of each row down to a level: node names are unique within a model.
node_path <- function(d, level) {
  j <- match(level, levels_all)
  do.call(paste, c(unname(as.list(d[levels_all[seq_len(j)]])), sep = "|"))
}
# Lineage of each row from the hierarchy (ref_taxa.csv), with nodes of its own
# below its lowest rank ("Chironomus sp." of a source is a species of its own
# of Chironomus), so that every row has a full path from kingdom to species.
add_lineage <- function(d, rt) {
  k <- match(paste(d$source_id, d$taxon), paste(rt$source_id, rt$taxon))
  lost <- sum(is.na(k))
  d <- d[!is.na(k), , drop = FALSE]
  k <- k[!is.na(k)]
  d$col_id <- rt$col_id[k]
  d$domain <- rt$domain[k]
  d$lowest_rank <- rt$lowest_rank[k]
  for (r in levels_all) d[[r]] <- rt[[r]][k]
  low <- match(d$lowest_rank, levels_all)
  stopifnot(!anyNA(low))
  at_low <- as.matrix(d[levels_all])[cbind(seq_len(nrow(d)), low)]
  for (j in seq_along(levels_all)) {
    m <- low < j
    d[[levels_all[j]]][m] <- paste0(at_low[m], " [", levels_all[j], " not identified; ",
                                    d$source_id[m], ": ", d$taxon[m], "]")
  }
  stopifnot(!anyNA(as.matrix(d[levels_all])))
  attr(d, "lost") <- lost
  d
}
# Scale of a conversion model (version 0.8.0), from its pair or its name
# ("invertebrate dry_mass_to_afdm"): "logit" for the fractions, ratios of a
# part of the organism to a whole that contains it (dry to wet mass, AFDM to
# dry mass, carbon, nitrogen and phosphorus to dry mass or AFDM, and the
# ratios with shell of the molluscs), so that a factor cannot exceed 1; "ln"
# for the energy densities and for the shell-free dry mass over the AFDM with
# shell, which is not a part of it.
conversion_scale <- function(pair) {
  pair <- sub("^[a-z_]+ ", "", pair)
  ifelse(grepl("_to_energy$", pair) | pair %in% "afdm+shell_to_dry_mass", "ln", "logit")
}
# Pseudo-inverse of a symmetric positive semidefinite matrix.
pinv_sym <- function(S) {
  ev <- eigen(S, symmetric = TRUE)
  tol <- max(dim(S)) * max(abs(ev$values), 0) * .Machine$double.eps * 100
  inv <- ifelse(ev$values > tol, 1 / ev$values, 0)
  ev$vectors %*% (inv * t(ev$vectors))
}
# Levels of a fitted model, from its variance components.
model_levels <- function(tabs) intersect(levels_all, tabs$components$level)
# Levels that split the data: more nodes than the level above, and more than one.
split_levels <- function(d) {
  n <- vapply(levels_all, function(l) length(unique(node_path(d, l))), integer(1))
  levels_all[n > 1 & n > c(1L, utils::head(n, -1))]
}
# Points of the length-mass relations.
lwr_points <- function(eq) {
  is_eq <- eq$kind == "equation"
  e <- eq[is_eq, ]
  lo <- log(e$length_min)
  w <- log(e$length_max) - lo
  p_eq <- e[rep(seq_len(nrow(e)), each = 3), ]
  p_eq$point <- rep(1:3, nrow(e))
  p_eq$x <- rep(lo, each = 3) + rep(w, each = 3) * (2 * p_eq$point - 1) / 6
  p_eq$y <- p_eq$ln_a + p_eq$b * p_eq$x
  m <- eq[!is_eq, ]
  m$point <- rep(0L, nrow(m))
  m$x <- log(m$length_mean)
  m$y <- log(m$mass_mean)
  p <- rbind(p_eq, m)
  rownames(p) <- NULL
  p
}
# Model frame: grouping factors (keys) and, for length-mass, the centred lengths.
model_frame <- function(d, type, levels, centre = NULL) {
  if (type == "lwr") {
    lt <- sort(unique(d$length_type))
    if (is.null(centre)) centre <- vapply(lt, function(t) mean(d$x[d$length_type == t]), numeric(1))
    d$xc <- d$x - centre[d$length_type]
    for (t in lt) {
      d[[paste0("i_", t)]] <- as.numeric(d$length_type == t)
      d[[paste0("s_", t)]] <- d[[paste0("i_", t)]] * d$xc
    }
    d$root <- d$length_type
    for (l in levels) d[[paste0("g_", l)]] <- factor(paste(d$length_type, node_path(d, l), sep = "|"))
  } else {
    d$root <- "all"
    for (l in levels) d[[paste0("g_", l)]] <- factor(node_path(d, l))
    # Records without a population of their own are one population each.
    if ("population" %in% names(d)) {
      d$population <- factor(ifelse(is.na(d$population), paste("record", d$record_id), d$population))
    }
    # Fixed contrasts (stages of copepods): one indicator per contrast.
    if ("contrast" %in% names(d)) {
      for (k in sort(unique(stats::na.omit(d$contrast)))) {
        d[[paste0("c_", k)]] <- as.numeric(d$contrast %in% k)
      }
    }
  }
  attr(d, "centre") <- centre
  d
}
# Levels with random slopes: those where at least half of the nodes have
# points at two or more lengths.
slope_levels <- function(d, levels) {
  keep <- vapply(levels, function(l) {
    nx <- tapply(d$x, d[[paste0("g_", l)]], function(z) length(unique(round(z, 8))))
    mean(nx >= 2) >= 0.5
  }, logical(1))
  levels[keep]
}
# Crossed terms of a model.
model_options <- function(d, type) {
  if (type == "lwr") {
    # Study (decision of 2026-11-06): not in the fit. With it, the prediction
    # was for an average study and the species of a single study moved away
    # from their own equations (the rotifers of Ejsmont-Karabin 1.26 times,
    # those of CADSES 1.33-1.37, the bivalves of Coughlan et al. 2021 0.80),
    # with wider intervals and the same coverage in cross-validation. But the
    # equations of a study left out deviate together, so with five or more
    # studies the variance between studies of a second fit is kept as the
    # share of a new study (study_share(); dev/validation/study_effect_lwr.md).
    return(list(study = FALSE, study_share = length(unique(d$study)) >= 5, source = FALSE,
                context = character(0)))
  }
  # Context factors (crossed): stage groups, and habitat of the conversion
  # factors when two or more habitats have 10 or more rows each.
  context <- character(0)
  if ("stage" %in% names(d) && length(unique(d$stage)) > 1) context <- c(context, "stage")
  if ("habitat" %in% names(d) && sum(table(d$habitat) >= 10) >= 2) context <- c(context, "habitat")
  # Source: in the models with two or more sources, except that of
  # invertebrates (decision of 2026-11-05). Its sources specialise in groups of
  # taxa and differ by method (weighings and volumes of rotifers; Moreau et al.
  # 2021 and Hrycik et al. 2024 in the benthos), and a source effect, crossed or
  # within groups of taxa, moved whole groups away from their own data (the
  # rotifers 2 to 4 times above, the species of Moreau 3 to 5 times below)
  # without better intervals. Without it each species keeps the level of its
  # data, the weighings of rotifers are corrected by their contrast, and the
  # cross-validation keeps its coverage with narrower intervals
  # (dev/validation/source_effect_invertebrates.md). Nor in the model of fish
  # (decision of 2026-11-06): its three sources (Iberian streams, a Mekong
  # fishery, the streams and lakes of NEON) share few species, and the source
  # effect put the species of NEON 1.5 times above their own data and those of
  # Arranz et al. (2022) 0.8 times below, with wider intervals and the same
  # coverage in cross-validation (dev/validation/source_effect_fish.md).
  no_source <- c("invertebrate_individual", "fish_individual")
  # Population: when some populations have several records (samplings), so
  # that they are not taken as independent populations.
  pop <- if ("population" %in% names(d)) stats::na.omit(d$population) else character(0)
  list(study = FALSE, source = length(unique(d$source_id)) >= 2 && !any(d$model %in% no_source),
       population = anyDuplicated(pop) > 0, context = context)
}
model_formula <- function(d, type, levels, opt) {
  if (type == "lwr") {
    lt <- sort(unique(d$length_type))
    sl <- slope_levels(d, levels)
    fixed <- paste("0 +", paste(c(paste0("i_", lt), paste0("s_", lt)), collapse = " + "))
    rand <- c(sprintf(ifelse(levels %in% sl, "(1 + xc | g_%s)", "(1 | g_%s)"), levels),
              "(1 | equation_id)", if (opt$study) "(1 | study)")
  } else {
    fixed <- paste(c("1", grep("^c_", names(d), value = TRUE)), collapse = " + ")
    rand <- c(sprintf("(1 | g_%s)", levels), if (opt$source) "(1 | source_id)",
              if (isTRUE(opt$population)) "(1 | population)", sprintf("(1 | %s)", opt$context))
  }
  stats::as.formula(paste("y ~", fixed, "+", paste(rand, collapse = " + ")))
}
# REML fit from the default start of lme4 (relative SDs of the random effects
# at 1, correlations at 0) and from three more starts (relative SDs at 0.1,
# 0.3 and 3): the fit with the lowest REML criterion is kept, and the
# warnings and messages of that fit are passed on. With several variance
# components the criterion can have local optima: from the default start
# alone, the length-mass models of fish and amphibians stopped 62 and 11
# units above the optima reached from other starts (decision of 2026-11-09).
fit_model <- function(d, type, levels, opt) {
  fm <- model_formula(d, type, levels, opt)
  ctrl <- lme4::lmerControl(calc.derivs = FALSE, optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
  run <- function(start) {
    conds <- list()
    fit <- withCallingHandlers(
      lme4::lmer(fm, data = d, REML = TRUE, control = ctrl, start = start),
      warning = function(w) {
        conds[[length(conds) + 1L]] <<- w
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        conds[[length(conds) + 1L]] <<- m
        invokeRestart("muffleMessage")
      })
    list(fit = fit, conds = conds, crit = lme4::REMLcrit(fit))
  }
  best <- run(NULL)
  lower <- lme4::getME(best$fit, "lower")
  for (v in c(0.1, 0.3, 3)) {
    alt <- tryCatch(run(list(theta = ifelse(lower == 0, v, 0))), error = function(e) NULL)
    # Gains below 1e-4 are rounding: the default fit is kept.
    if (!is.null(alt) && alt$crit < best$crit - 1e-4) best <- alt
  }
  for (cnd in best$conds) if (inherits(cnd, "warning")) warning(cnd) else message(cnd)
  best$fit
}
# Share of a new study (length-mass models with five or more studies): the
# variance of the random intercepts of study in a second fit, with the same
# terms plus study, is moved from the component of equation to a component of
# study (at most all of it). The paths and the variance of a new population
# (their sum) stay those of the fit without study; the package draws the
# study part once for all the rows of the model in the totals.
study_share <- function(tabs, d, type, levels, opt) {
  fit_s <- suppressMessages(suppressWarnings(
    fit_model(d, type, levels, utils::modifyList(opt, list(study = TRUE)))))
  vc <- as.data.frame(lme4::VarCorr(fit_s))
  cp <- tabs$components
  k <- which(cp$level == "equation" & cp$quantity == "variance")
  stopifnot(length(k) == 1L, sum(vc$grp == "study") == 1L)
  s2 <- min(vc$vcov[vc$grp == "study"], cp$value[k])
  st <- cp[k, ]
  st$level <- "study"
  st$value <- s2
  st$sd_cor <- sqrt(s2)
  cp$value[k] <- cp$value[k] - s2
  cp$sd_cor[k] <- sqrt(cp$value[k])
  tabs$components <- rbind(cp, st)
  rownames(tabs$components) <- NULL
  attr(tabs, "study_fit") <- c(study = sqrt(vc$vcov[vc$grp == "study"]),
                               equation = sqrt(vc$vcov[vc$grp == "equation_id"]))
  tabs
}

# Tables of a fitted model ------------------------------------------------------------

model_tables <- function(fit, d, model, type, levels) {
  s2 <- stats::sigma(fit)^2
  beta <- lme4::fixef(fit)
  bhat <- lme4::getME(fit, "b")
  cn <- lme4::getME(fit, "cnms")
  gp <- lme4::getME(fit, "Gp")
  fl <- lme4::getME(fit, "flist")
  asg <- attr(fl, "assign")
  q <- length(bhat)
  p <- length(beta)
  # Position in b of a coefficient of a level of a grouping factor.
  bpos <- function(g, key, coef) {
    t <- match(g, names(cn))
    nc <- length(cn[[t]])
    gp[t] + (match(key, levels(fl[[asg[t]]])) - 1L) * nc + match(coef, cn[[t]])
  }
  has_slope <- vapply(levels, function(l) "xc" %in% cn[[paste0("g_", l)]], logical(1))
  # Tree of nodes: roots (one per length type, or one) and the nodes by level.
  keys <- vapply(levels, function(l) as.character(d[[paste0("g_", l)]]), character(nrow(d)))
  keys <- matrix(keys, nrow = nrow(d))
  tree <- list(data.frame(level = "root", key = sort(unique(d$root)), parent = NA_character_,
                          stringsAsFactors = FALSE))
  for (k in seq_along(levels)) {
    u <- unique(data.frame(level = levels[k], key = keys[, k],
                           parent = if (k == 1) d$root else keys[, k - 1], stringsAsFactors = FALSE))
    stopifnot(!anyDuplicated(u$key))
    tree[[k + 1]] <- u
  }
  tree <- do.call(rbind, tree)
  rownames(tree) <- NULL
  tree$root <- tree$key
  for (k in which(tree$level != "root")) tree$root[k] <- tree$root[match(tree$parent[k], tree$key)]
  n_nodes <- nrow(tree)
  slope <- type == "lwr"
  m <- if (slope) 2L * n_nodes else n_nodes
  # Coefficient vectors of each path: random part (in b) and fixed part.
  ci <- integer(0); cj <- integer(0)
  ai <- integer(0); aj <- integer(0)
  for (k in seq_len(n_nodes)) {
    a <- k
    while (tree$level[a] != "root") {
      g <- paste0("g_", tree$level[a])
      ci <- c(ci, bpos(g, tree$key[a], "(Intercept)"))
      cj <- c(cj, k)
      if (slope && has_slope[[tree$level[a]]]) {
        ci <- c(ci, bpos(g, tree$key[a], "xc"))
        cj <- c(cj, n_nodes + k)
      }
      a <- match(tree$parent[a], tree$key)
    }
    if (slope) {
      ai <- c(ai, match(paste0(c("i_", "s_"), tree$root[k]), names(beta)))
      aj <- c(aj, c(k, n_nodes + k))
    } else {
      ai <- c(ai, match("(Intercept)", names(beta)))
      aj <- c(aj, k)
    }
  }
  Cb <- Matrix::sparseMatrix(i = ci, j = cj, x = 1, dims = c(q, m))
  A <- Matrix::sparseMatrix(i = ai, j = aj, x = 1, dims = c(p, m))
  est <- as.vector(Matrix::crossprod(A, beta) + Matrix::crossprod(Cb, bhat))
  # Joint conditional covariance: Var(w'(theta_hat - theta)) = s2 * |M^-1 w|^2,
  # with M = [L 0; RZX' RX'] and w = [P Lambda' c; a] (lme4: L L' =
  # P (Lambda' Z'Z Lambda + I) P', L RZX = P Lambda' Z'X, RX'RX = X'X - RZX'RZX).
  L <- lme4::getME(fit, "L")
  Wu <- lme4::getME(fit, "Lambdat") %*% Cb
  Z1 <- as.matrix(Matrix::solve(L, Matrix::solve(L, Wu, system = "P"), system = "L"))
  RX <- as.matrix(lme4::getME(fit, "RX"))
  RZX <- as.matrix(lme4::getME(fit, "RZX"))
  Z2 <- forwardsolve(t(RX), as.matrix(A) - t(RZX) %*% Z1)
  dotc <- function(i, j) s2 * (colSums(Z1[, i, drop = FALSE] * Z1[, j, drop = FALSE]) +
                                 colSums(Z2[, i, drop = FALSE] * Z2[, j, drop = FALSE]))
  ii <- seq_len(n_nodes)
  par <- match(tree$parent, tree$key)
  pp <- ifelse(is.na(par), ii, par)
  nodes <- data.frame(model = model, level = tree$level, length_type = if (slope) tree$root else NA_character_,
                      node = ifelse(tree$level == "root", tree$key, sub("^.*\\|", "", tree$key)),
                      path = tree$key, parent = tree$parent, stringsAsFactors = FALSE)
  if (slope) nodes$path <- ifelse(tree$level == "root", NA_character_, sub("^[^|]*\\|", "", tree$key))
  if (slope) nodes$parent <- ifelse(tree$level %in% c("root", levels[1]), NA_character_,
                                    sub("^[^|]*\\|", "", tree$parent))
  unit <- if (slope) "equation_id" else "record_id"
  nodes$n_units <- vapply(seq_len(n_nodes), function(k) {
    if (tree$level[k] == "root") return(length(unique(d[[unit]][d$root == tree$key[k]])))
    length(unique(d[[unit]][as.character(d[[paste0("g_", tree$level[k])]]) == tree$key[k]]))
  }, integer(1))
  nodes$path_intercept <- est[ii]
  nodes$path_var <- dotc(ii, ii)
  nodes$parent_cov <- ifelse(is.na(par), NA_real_, dotc(ii, pp))
  # Fixed contrasts (typical models): covariance of each path with each
  # contrast, so that a prediction with a contrast has its exact variance
  # (path + contrast). A contrast has no random part (Z1 = 0).
  for (k in grep("^c_", names(beta), value = TRUE)) {
    z2k <- forwardsolve(t(RX), as.numeric(names(beta) == k))
    nodes[[paste0("contrast_cov_", sub("^c_", "", k))]] <- s2 * colSums(Z2[, ii, drop = FALSE] * z2k)
  }
  if (slope) {
    is_ <- n_nodes + ii
    ps <- n_nodes + pp
    nodes$path_slope <- est[is_]
    nodes$path_var_slope <- dotc(is_, is_)
    nodes$path_cov <- dotc(ii, is_)
    nodes$parent_cov_is <- ifelse(is.na(par), NA_real_, dotc(ii, ps))
    nodes$parent_cov_si <- ifelse(is.na(par), NA_real_, dotc(is_, pp))
    nodes$parent_cov_ss <- ifelse(is.na(par), NA_real_, dotc(is_, ps))
  }
  # Global parameters (version 0.8.0): the fixed contrasts and the levels of
  # the crossed random effects (stage groups, habitat, source). Each record
  # informs the path of a single node, and the other terms (population,
  # equation) are nested in nodes, so given the globals the errors of the
  # paths form a tree. The joint distribution of paths, contexts and contrasts
  # is then: globals with covariance G; each path, its loadings on them
  # (B = C G^-1, C the covariance of the paths with the globals) plus a tree
  # drawn from the root down with the variances and parent covariances given
  # the globals (`path_var_cond`, `parent_cov_cond`). Until version 0.7.1 a
  # context effect was added with its variance given the fixed effects and
  # without its covariance with the path, and the contexts and contrasts were
  # drawn apart from the tree: in the model of invertebrates without lengths,
  # whose stage groups are confounded with the taxonomy, the variance of the
  # parameters of a prediction was about four times too large.
  crossed <- intersect(c("stage", "habitat", "source_id"), names(cn))
  deepest <- if (length(levels)) as.character(d[[paste0("g_", levels[length(levels)])]]) else
    rep("root", nrow(d))
  for (f in setdiff(names(cn), c(paste0("g_", levels), crossed))) {
    if (!f %in% c("population", "equation_id")) {
      stop(sprintf("model %s: term %s is neither nested in the nodes nor a known crossed term", model, f))
    }
    per <- tapply(deepest, as.character(d[[f]]), function(z) length(unique(z)))
    if (any(per > 1L)) stop(sprintf("model %s: levels of %s span several nodes", model, f))
  }
  gt <- data.frame(type = character(0), level = character(0), b = integer(0), a = integer(0),
                   estimate = numeric(0), stringsAsFactors = FALSE)
  for (f in crossed) {
    lv <- levels(fl[[asg[match(f, names(cn))]]])
    gt <- rbind(gt, data.frame(type = if (f == "source_id") "source" else f, level = lv,
                               b = vapply(lv, function(l) as.integer(bpos(f, l, "(Intercept)")), integer(1)),
                               a = NA_integer_, estimate = unname(bhat[vapply(lv, function(l)
                                 as.integer(bpos(f, l, "(Intercept)")), integer(1))]),
                               stringsAsFactors = FALSE))
  }
  ctr <- grep("^c_", names(beta), value = TRUE)
  if (length(ctr)) {
    gt <- rbind(gt, data.frame(type = "contrast", level = sub("^c_", "", ctr), b = NA_integer_,
                               a = match(ctr, names(beta)), estimate = unname(beta[ctr]),
                               stringsAsFactors = FALSE))
  }
  rownames(gt) <- NULL
  n_glob <- nrow(gt)
  if (slope && n_glob > 0L) stop(sprintf("model %s: global parameters in a length-mass model", model))
  nodes$path_var_cond <- nodes$path_var
  nodes$parent_cov_cond <- nodes$parent_cov
  nodes$globals <- NA_character_
  G <- matrix(0, 0, 0)
  if (n_glob > 0L) {
    rb <- which(!is.na(gt$b))
    ra <- which(!is.na(gt$a))
    Cg <- Matrix::sparseMatrix(i = gt$b[rb], j = rb, x = 1, dims = c(q, n_glob))
    Ag <- matrix(0, p, n_glob)
    Ag[cbind(gt$a[ra], ra)] <- 1
    Z1g <- as.matrix(Matrix::solve(L, Matrix::solve(L, lme4::getME(fit, "Lambdat") %*% Cg, system = "P"),
                                   system = "L"))
    Z2g <- forwardsolve(t(RX), Ag - t(RZX) %*% Z1g)
    G <- s2 * (crossprod(Z1g) + crossprod(Z2g))
    Cn <- s2 * (crossprod(Z1[, ii, drop = FALSE], Z1g) + crossprod(Z2[, ii, drop = FALSE], Z2g))
    # G can be singular: a habitat effect whose variance was estimated as 0
    # has errors of 0 (pseudo-inverse).
    B <- Cn %*% pinv_sym(G)
    nodes$path_var_cond <- nodes$path_var - rowSums(B * Cn)
    nodes$parent_cov_cond <- ifelse(is.na(par), NA_real_, nodes$parent_cov - rowSums(B * Cn[pp, , drop = FALSE]))
    nodes$globals <- apply(B, 1, function(z) paste(signif(z, 10), collapse = ";"))
  }
  globals <- data.frame(model = rep(model, n_glob), index = seq_len(n_glob), type = gt$type,
                        level = gt$level, estimate = gt$estimate,
                        cov = vapply(seq_len(n_glob), function(i) paste(signif(G[i, ], 10), collapse = ";"),
                                     character(1)),
                        stringsAsFactors = FALSE)
  # Effect of each node itself (lme4 conditional modes and variances, given
  # the fixed effects).
  re <- lme4::ranef(fit, condVar = TRUE)
  own <- function(k, coef) {
    if (tree$level[k] == "root") {
      j <- if (coef == "(Intercept)") (if (slope) paste0("i_", tree$key[k]) else "(Intercept)") else
        paste0("s_", tree$key[k])
      return(unname(beta[j]))
    }
    g <- paste0("g_", tree$level[k])
    if (!coef %in% names(re[[g]])) return(0)
    re[[g]][tree$key[k], coef]
  }
  nodes$effect <- vapply(seq_len(n_nodes), own, numeric(1), coef = "(Intercept)")
  if (slope) nodes$effect_slope <- vapply(seq_len(n_nodes), own, numeric(1), coef = "xc")
  # Context factors (stage groups, habitat): their effects and the variances
  # of their errors (from G: joint with the fixed effects and the paths; their
  # covariances with the paths are in the loadings of the nodes).
  nodes$effect_var <- NA_real_
  for (cf in intersect(c("stage", "habitat"), names(re))) {
    r <- re[[cf]]
    extra <- data.frame(model = model, level = cf, length_type = NA_character_, node = rownames(r),
                        path = rownames(r), parent = NA_character_,
                        n_units = as.integer(table(d[[cf]])[rownames(r)]), path_intercept = NA_real_,
                        path_var = NA_real_, parent_cov = NA_real_, effect = r[["(Intercept)"]],
                        stringsAsFactors = FALSE)
    extra$effect_var <- diag(G)[match(paste(cf, rownames(r)), paste(gt$type, gt$level))]
    stopifnot(!anyNA(extra$effect_var))
    for (j in setdiff(names(nodes), names(extra))) extra[[j]] <- NA_real_
    extra$globals <- NA_character_
    nodes <- rbind(nodes, extra[, names(nodes)])
  }
  vc <- as.data.frame(lme4::VarCorr(fit))
  comp <- data.frame(model = model, term = vc$grp, var1 = vc$var1, var2 = vc$var2, value = vc$vcov,
                     sd_cor = vc$sdcor, stringsAsFactors = FALSE)
  comp$level <- ifelse(startsWith(comp$term, "g_"), sub("^g_", "", comp$term),
                       ifelse(comp$term == "equation_id", "equation",
                              ifelse(comp$term == "source_id", "source", tolower(comp$term))))
  comp$quantity <- ifelse(!is.na(comp$var2), "covariance", "variance")
  comp$parameter <- ifelse(comp$quantity == "covariance", "intercept_slope",
                           ifelse(comp$var1 %in% "xc", "slope", "intercept"))
  comp <- comp[, c("model", "level", "parameter", "quantity", "value", "sd_cor")]
  V <- as.matrix(stats::vcov(fit))
  fixed <- data.frame(model = model, term = names(beta), estimate = unname(beta),
                      se = sqrt(diag(V)), stringsAsFactors = FALSE)
  fixed$vcov <- vapply(names(beta), function(j) paste(signif(V[j, ], 10), collapse = ";"), character(1))
  centre <- attr(d, "centre")
  fixed$centre <- if (is.null(centre)) NA_real_ else unname(centre[sub("^[is]_", "", names(beta))])
  list(nodes = nodes, components = comp, fixed = fixed, globals = globals)
}

# Prediction for new rows from the tables: deepest node of the reference on
# the path of the row; variance of the estimate of that path, of the levels
# below it that are missing, and of a new population (and of a new source or
# study, when the model has them).
predict_tables <- function(tabs, newdata, type, levels) {
  nodes <- tabs$nodes
  comp <- tabs$components
  getc <- function(level, parameter) {
    v <- comp$value[comp$level == level & comp$parameter == parameter]
    if (length(v)) v else 0
  }
  n <- nrow(newdata)
  slope <- type == "lwr"
  pre <- if (slope) newdata$length_type else rep("all", n)
  nkey <- ifelse(nodes$level == "root", nodes$node,
                 if (slope) paste(nodes$length_type, nodes$path, sep = "|") else nodes$path)
  nkey <- paste(nodes$level, nkey)
  k <- match(paste("root", pre), nkey)
  matched <- rep("root", n)
  for (l in levels) {
    key <- node_path(newdata, l)
    if (slope) key <- paste(pre, key, sep = "|")
    kk <- match(paste(l, key), nkey)
    hit <- !is.na(kk) & matched == c("root", levels)[match(l, levels)]
    k[hit] <- kk[hit]
    matched[hit] <- l
  }
  xc <- if (slope) {
    fx <- tabs$fixed
    newdata$x - fx$centre[match(paste0("i_", newdata$length_type), fx$term)]
  } else rep(0, n)
  eta <- nodes$path_intercept[k]
  gl <- tabs$globals
  n_glob <- if (is.null(gl)) 0L else nrow(gl)
  v_param <- if (n_glob) nodes$path_var_cond[k] else nodes$path_var[k]
  if (slope) {
    eta <- eta + nodes$path_slope[k] * xc
    v_param <- v_param + 2 * xc * nodes$path_cov[k] + xc^2 * nodes$path_var_slope[k]
  }
  # Contexts and contrasts (version 0.8.0): the loadings of the node on the
  # global parameters plus the context and contrast of the row, with the
  # covariance G of the globals. A context level that the fit does not have
  # (a habitat without factors) has no effect and adds the variance of a new
  # level, as in convert_currency().
  v_new <- rep(0, n)
  if (n_glob) {
    G <- do.call(rbind, lapply(strsplit(gl$cov, ";", fixed = TRUE), as.numeric))
    Q <- do.call(rbind, lapply(strsplit(nodes$globals[k], ";", fixed = TRUE), as.numeric))
    term <- paste(gl$type, gl$level)
    for (cf in intersect(c("stage", "habitat"), gl$type)) {
      idx <- match(paste(cf, newdata[[cf]]), term)
      ok <- which(!is.na(idx))
      eta[ok] <- eta[ok] + gl$estimate[idx[ok]]
      Q[cbind(ok, idx[ok])] <- Q[cbind(ok, idx[ok])] + 1
      v_new[is.na(idx)] <- v_new[is.na(idx)] + getc(cf, "intercept")
    }
    w <- if ("contrast" %in% names(newdata)) which(!is.na(newdata$contrast)) else integer(0)
    if (length(w)) {
      idx <- match(paste("contrast", newdata$contrast[w]), term)
      stopifnot(!anyNA(idx))
      eta[w] <- eta[w] + gl$estimate[idx]
      Q[cbind(w, idx)] <- Q[cbind(w, idx)] + 1
    }
    v_param <- v_param + rowSums((Q %*% G) * Q)
  }
  v_missing <- rep(0, n)
  depth <- match(matched, c("root", levels))
  for (j in seq_along(levels)) {
    miss <- depth <= j
    v_missing[miss] <- v_missing[miss] + getc(levels[j], "intercept") +
      if (slope) 2 * xc[miss] * getc(levels[j], "intercept_slope") + xc[miss]^2 * getc(levels[j], "slope") else 0
  }
  v_pop <- getc("residual", "intercept") + getc("equation", "intercept") + getc("study", "intercept") +
    getc("source", "intercept") + getc("population", "intercept") + v_new
  data.frame(eta = eta, v_param = v_param, v_missing = v_missing, v_population = v_pop,
             v_total = v_param + v_missing + v_pop, matched_level = matched,
             stringsAsFactors = FALSE)
}

model_specs <- function(typ, lwr) {
  rbind(data.frame(model = sort(unique(typ$model)), type = "typical", stringsAsFactors = FALSE),
        data.frame(model = sort(unique(lwr$model)), type = "lwr", stringsAsFactors = FALSE))
}
read_model_data <- function() {
  typ <- read.csv(file.path(out_dir, "model_typical.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
  lwr <- read.csv(file.path(out_dir, "model_lwr.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
  # One length-mass model per domain, with all its length types.
  lwr$model <- paste0(lwr$domain, "_lwr")
  list(typ = typ, lwr = lwr)
}
model_rows <- function(dat, model, type) {
  if (type == "typical") dat$typ[dat$typ$model == model, ] else lwr_points(dat$lwr[dat$lwr$model == model, ])
}

if (identical(Sys.getenv("BMASSA_FIT_ONLY_FUNCTIONS"), "true")) {
  message("fit_models.R: functions loaded")
} else {
  dat <- read_model_data()
  log_lines <- c("# Fits of the hierarchical models", "",
                 paste0("Built by `data-raw/fit_models.R` on ", format(Sys.Date()), " (", R.version.string,
                        ", lme4 ", as.character(utils::packageVersion("lme4")), ", REML)."), "")
  say <- function(...) log_lines <<- c(log_lines, sprintf(...))
  out <- list(nodes = list(), components = list(), fixed = list(), globals = list())
  specs <- model_specs(dat$typ, dat$lwr)
  for (i in seq_len(nrow(specs))) {
    m <- specs$model[i]
    type <- specs$type[i]
    d <- model_rows(dat, m, type)
    levels <- split_levels(d)
    opt <- model_options(d, type)
    d <- model_frame(d, type, levels)
    warn <- character(0)
    t0 <- Sys.time()
    fit <- withCallingHandlers(fit_model(d, type, levels, opt),
                               warning = function(w) {
                                 warn <<- c(warn, conditionMessage(w))
                                 invokeRestart("muffleWarning")
                               },
                               message = function(w) {
                                 warn <<- c(warn, trimws(conditionMessage(w)))
                                 invokeRestart("muffleMessage")
                               })
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    tabs <- model_tables(fit, d, m, type, levels)
    if (isTRUE(opt$study_share)) tabs <- study_share(tabs, d, type, levels, opt)
    for (k in names(out)) out[[k]][[m]] <- tabs[[k]]
    say("## %s", m)
    say("")
    say("- %d rows, %d %s; levels: %s%s%s%s%s; fitted in %.1f s; singular: %s%s.", nrow(d),
        length(unique(if (type == "lwr") d$equation_id else d$record_id)),
        if (type == "lwr") "equations and means" else "records", paste(levels, collapse = ", "),
        if (isTRUE(opt$study_share)) sprintf("; share of a new study from a second fit with study (%d studies)",
                                             length(unique(d$study))) else "",
        if (opt$source) "; plus source" else "",
        if (isTRUE(opt$population)) sprintf("; plus population (%d)", length(unique(d$population))) else "",
        paste0(if (length(opt$context)) "; plus ", paste(opt$context, collapse = ", ")), secs,
        lme4::isSingular(fit),
        if (length(warn)) paste0(" (", paste(unique(warn), collapse = "; "), ")") else "")
    if (type == "lwr") say("- Levels with random slopes: %s.", paste(slope_levels(d, levels), collapse = ", "))
    cp <- tabs$components
    v <- cp[cp$quantity == "variance", ]
    say("- Standard deviations (ln): %s.",
        paste(sprintf("%s%s %.3f", v$level, ifelse(v$parameter == "slope", " (slope)", ""), v$sd_cor),
              collapse = "; "))
    if (isTRUE(opt$study_share)) {
      sf <- attr(tabs, "study_fit")
      say("- Fit with study: SD of study %.3f and of equation %.3f; the study part is taken out of the equation SD of the fit without study (%.3f).",
          sf[["study"]], sf[["equation"]], sqrt(sum(v$value[v$level %in% c("equation", "study")])))
    }
    # Spread for a new population by the lowest level known: population terms
    # plus the levels below (x/÷ at 95 %, at the centre of the lengths, without
    # the uncertainty of the estimates).
    vv <- stats::setNames(v$value[v$parameter == "intercept"], v$level[v$parameter == "intercept"])
    pop <- sum(vv[intersect(names(vv), c("residual", "equation", "study", "source", "population"))])
    below <- rev(cumsum(rev(vv[levels])))
    fac <- exp(1.96 * sqrt(pop + c(below[-1], 0)))
    say("- 95 %% factor (x/÷) for a new population by the lowest level known%s: %s.",
        if (type == "lwr") " (at the centre of the lengths)" else "",
        paste(sprintf("%s %.1f", rev(levels), rev(fac)), collapse = ", "))
    say("- Fixed effects: %s.", paste(sprintf("%s %.3f (SE %.3f)", tabs$fixed$term, tabs$fixed$estimate,
                                               tabs$fixed$se), collapse = "; "))
    st <- tabs$nodes[tabs$nodes$level %in% c("stage", "habitat"), ]
    if (nrow(st)) say("- Effects of %s: %s.", paste(unique(st$level), collapse = " and "),
                      paste(sprintf("%s %.2f", st$node, st$effect), collapse = "; "))
    gl <- tabs$globals
    if (nrow(gl)) {
      nd <- tabs$nodes[tabs$nodes$level %in% levels, ]
      say("- Global parameters (drawn jointly with the paths): %s; variance of the paths given them, median %.3f of %.3f.",
          paste(sprintf("%s %s", gl$type, gl$level), collapse = ", "), stats::median(nd$path_var_cond),
          stats::median(nd$path_var))
    }
    say("")
  }
  node_cols <- unique(unlist(lapply(out$nodes, names)))
  nodes <- do.call(rbind, lapply(out$nodes, function(x) {
    for (j in setdiff(node_cols, names(x))) x[[j]] <- NA_real_
    x[, node_cols]
  }))
  components <- do.call(rbind, out$components)
  fixed <- do.call(rbind, out$fixed)
  globals <- do.call(rbind, out$globals)
  rownames(nodes) <- rownames(components) <- rownames(fixed) <- rownames(globals) <- NULL
  write.csv(nodes, file.path(out_dir, "model_nodes.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(components, file.path(out_dir, "model_components.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(fixed, file.path(out_dir, "model_fixed.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(globals, file.path(out_dir, "model_globals.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  writeLines(log_lines, file.path(out_dir, "model_fit_log.md"), useBytes = TRUE)
  cat(log_lines, sep = "\n")
}
