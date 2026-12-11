# Joint errors of paths, contexts and contrasts (version 0.8.0; outside the check)
#
# model_tables() (data-raw/fit_models.R) exports, for each model with global
# parameters (fixed contrasts and levels of crossed effects: stage groups,
# habitat, source), their covariance G, the loadings of each node on them and
# the variances and parent covariances of the paths given them. This script
# refits those models and checks the representation against the full joint
# conditional covariance of the fit (Henderson's equations from the Cholesky
# factors of lme4), for a sample of nodes:
#   - variance of a prediction (path + context + contrast): the formula of the
#     package (path_var_cond + q'Gq) against the exact one;
#   - the tree given the globals: the covariance of two paths implied by the
#     parent covariances given the globals, against the exact conditional one;
#   - covariance between predictions of two nodes with the same context.
# It also gives the variance of the parameters of the predictions of version
# 0.7.1 (path_var + the conditional variance of the context, without their
# covariance) against the exact one.
# Writes dev/validation/joint_errors.md. From the package root:
#   Rscript dev/validation/joint_errors.R  (about 15 minutes)

Sys.setenv(BMASSA_FIT_ONLY_FUNCTIONS = "true")
source("data-raw/fit_models.R")
Sys.unsetenv("BMASSA_FIT_ONLY_FUNCTIONS")
set.seed(20261211)
dat <- read_model_data()
specs <- model_specs(dat$typ, dat$lwr)
specs <- specs[specs$type == "typical", ]

# Exact covariance of linear combinations of the fixed (A, p x m) and random
# (Cb, q x m) effects.
exact_cov <- function(fit, Cb, A) {
  L <- lme4::getME(fit, "L")
  Z1 <- as.matrix(Matrix::solve(L, Matrix::solve(L, lme4::getME(fit, "Lambdat") %*% Cb, system = "P"),
                                system = "L"))
  Z2 <- forwardsolve(t(as.matrix(lme4::getME(fit, "RX"))),
                     A - t(as.matrix(lme4::getME(fit, "RZX"))) %*% Z1)
  stats::sigma(fit)^2 * (crossprod(Z1) + crossprod(Z2))
}

check_model <- function(fit, d, model, levels, label = model) {
  tabs <- model_tables(fit, d, model, "typical", levels)
  gl <- tabs$globals
  nodes <- tabs$nodes
  if (!nrow(gl)) return(NULL)
  beta <- lme4::fixef(fit)
  q <- length(lme4::getME(fit, "b"))
  p <- length(beta)
  cn <- lme4::getME(fit, "cnms")
  gp <- lme4::getME(fit, "Gp")
  fl <- lme4::getME(fit, "flist")
  asg <- attr(fl, "assign")
  bpos <- function(g, key) {
    t <- match(g, names(cn))
    gp[t] + match(key, levels(fl[[asg[t]]]))
  }
  tax <- which(nodes$level %in% c("root", levels))
  pick <- if (length(tax) > 300) c(which(nodes$level == "root"), sample(setdiff(tax, which(nodes$level == "root")), 299)) else tax
  # Columns: the paths of the sampled nodes and their ancestors, then the globals.
  anc <- function(k) {
    out <- k
    while (nodes$level[k] != "root") {
      pa <- nodes$parent[k]
      k <- if (nodes$level[k] == levels[1]) which(nodes$level == "root") else
        which(nodes$path == pa & nodes$level %in% levels)
      stopifnot(length(k) == 1L)
      out <- c(out, k)
    }
    out
  }
  cols <- unique(unlist(lapply(pick, anc)))
  m <- length(cols) + nrow(gl)
  Cb <- Matrix::Matrix(0, q, m, sparse = TRUE)
  A <- matrix(0, p, m)
  for (c in seq_along(cols)) {
    for (k in anc(cols[c])) {
      if (nodes$level[k] == "root") A["(Intercept)" == names(beta), c] <- 1 else
        Cb[bpos(paste0("g_", nodes$level[k]), nodes$path[k]), c] <- 1
    }
  }
  for (g in seq_len(nrow(gl))) {
    c <- length(cols) + g
    if (gl$type[g] == "contrast") A[match(paste0("c_", gl$level[g]), names(beta)), c] <- 1 else
      Cb[bpos(if (gl$type[g] == "source") "source_id" else gl$type[g], gl$level[g]), c] <- 1
  }
  S <- exact_cov(fit, Cb, A)
  ig <- length(cols) + seq_len(nrow(gl))
  G <- do.call(rbind, lapply(strsplit(gl$cov, ";", fixed = TRUE), as.numeric))
  Bn <- function(k) as.numeric(strsplit(nodes$globals[k], ";", fixed = TRUE)[[1]])
  # 1. Variance of predictions: every sampled node with every context level
  # and contrast of the model (and with none).
  ctx <- which(gl$type %in% c("stage", "habitat"))
  ctr <- which(gl$type == "contrast")
  opts <- if (length(ctx)) as.list(ctx) else list(integer(0))
  opts <- c(opts, lapply(ctr, function(k) c(if (length(ctx)) ctx[1], k)))
  dv <- numeric(0)
  old_new <- NULL
  for (c in match(pick, cols)) {
    k <- cols[c]
    for (o in opts) {
      w <- c(c, length(cols) + o)
      exact <- sum(S[w, w])
      qv <- Bn(k)
      qv[o] <- qv[o] + 1
      pkg <- nodes$path_var_cond[k] + drop(crossprod(qv, G %*% qv))
      dv <- c(dv, abs(pkg - exact) / exact)
      # Version 0.7.1, for the contexts of the records of the node.
      if (length(o) == 1L && o %in% ctx && nodes$level[k] != "root" &&
          gl$level[o] %in% d[[gl$type[o]]][as.character(d[[paste0("g_", nodes$level[k])]]) == nodes$path[k]]) {
        rr <- lme4::ranef(fit, condVar = TRUE)[[gl$type[o]]]
        old <- nodes$path_var[k] + attr(rr, "postVar")[1, 1, match(gl$level[o], rownames(rr))]
        old_new <- rbind(old_new, data.frame(level = nodes$level[k], context = gl$level[o], old = old, exact = exact))
      }
    }
  }
  # 2. Tree given the globals: covariance of two paths.
  Sg <- S[seq_along(cols), seq_along(cols)] - S[seq_along(cols), ig] %*% solve(S[ig, ig], S[ig, seq_along(cols)])
  coef <- function(k) {
    if (nodes$level[k] == "root") return(NA_real_)
    pa <- anc(k)[2]
    nodes$parent_cov_cond[k] / nodes$path_var_cond[pa]
  }
  tree_cov <- function(i, j) {
    ai <- anc(i); aj <- anc(j)
    a <- ai[ai %in% aj][1]
    f <- function(ch) prod(vapply(ch[seq_len(match(a, ch) - 1L)], coef, 0))
    f(ai) * f(aj) * nodes$path_var_cond[a]
  }
  sp <- match(pick[nodes$level[pick] != "root"], cols)
  pr <- if (length(sp) > 1) t(utils::combn(sp, 2)) else matrix(integer(0), 0, 2)
  if (nrow(pr) > 2000) pr <- pr[sample(nrow(pr), 2000), ]
  tc <- apply(pr, 1, function(z) tree_cov(cols[z[1]], cols[z[2]]))
  ec <- Sg[pr]
  scale <- sqrt(diag(Sg)[pr[, 1]] * diag(Sg)[pr[, 2]])
  # Version 0.7.1: the tree of the marginal paths (path_var, parent_cov),
  # against the exact marginal covariance of two paths.
  coef_old <- function(k) {
    pa <- anc(k)[2]
    nodes$parent_cov[k] / nodes$path_var[pa]
  }
  tree_old <- function(i, j) {
    ai <- anc(i); aj <- anc(j)
    a <- ai[ai %in% aj][1]
    f <- function(ch) prod(vapply(ch[seq_len(match(a, ch) - 1L)], coef_old, 0))
    f(ai) * f(aj) * nodes$path_var[a]
  }
  to <- apply(pr, 1, function(z) tree_old(cols[z[1]], cols[z[2]]))
  eo <- S[pr]
  so <- sqrt(diag(S)[pr[, 1]] * diag(S)[pr[, 2]])
  old_tree <- sprintf("%.2f (%.2f)", stats::median(abs(to - eo) / so), max(abs(to - eo) / so))
  # 3. Covariance between predictions of two nodes with the same context.
  if (length(ctx)) {
    o <- length(cols) + ctx[1]
    pexact <- S[pr] + S[pr[, 1], o] + S[pr[, 2], o] + S[o, o]
    pimpl <- vapply(seq_len(nrow(pr)), function(r) {
      qi <- Bn(cols[pr[r, 1]]); qj <- Bn(cols[pr[r, 2]])
      qi[ctx[1]] <- qi[ctx[1]] + 1; qj[ctx[1]] <- qj[ctx[1]] + 1
      tc[r] + drop(crossprod(qi, G %*% qj))
    }, 0)
    pscale <- sqrt((diag(S)[pr[, 1]] + 2 * S[pr[, 1], o] + S[o, o]) * (diag(S)[pr[, 2]] + 2 * S[pr[, 2], o] + S[o, o]))
    dp <- max(abs(pimpl - pexact) / pscale)
  } else {
    dp <- NA_real_
  }
  sum_old <- if (!is.null(old_new)) {
    x <- old_new[old_new$level == "species", ]
    if (!nrow(x)) x <- old_new
    sprintf("%.3f (%.3f-%.3f)", stats::median(x$old / x$exact), min(x$old / x$exact), max(x$old / x$exact))
  } else "-"
  data.frame(model = label, globals = paste(unique(gl$type), collapse = ", "), n_globals = nrow(gl),
             nodes = length(pick), max_rel_var = max(dv), pairs = nrow(pr),
             max_rel_tree_cov = if (nrow(pr)) max(abs(tc - ec) / scale) else NA_real_,
             max_rel_pred_cov = dp, old_over_exact = sum_old, old_tree = old_tree, stringsAsFactors = FALSE)
}

res <- list()
for (i in seq_len(nrow(specs))) {
  m <- specs$model[i]
  d <- model_rows(dat, m, "typical")
  levels <- split_levels(d)
  opt <- model_options(d, "typical")
  d <- model_frame(d, "typical", levels)
  fit <- suppressMessages(suppressWarnings(fit_model(d, "typical", levels, opt)))
  res[[m]] <- check_model(fit, d, m, levels)
  message(m, " done")
}

# Conversion models with an effect of habitat: the factors used by each fit
# (conversion_used.csv), refitted as in fit_conversions.R (fractions on the
# logit scale).
rt <- read.csv(file.path(out_dir, "ref_taxa.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
cvd <- read.csv(file.path(out_dir, "conversions.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
used <- read.csv(file.path(out_dir, "conversion_used.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
cur <- function(x, shell) paste0(x, ifelse(shell, "+shell", ""))
cvd$pair <- paste0(cur(cvd$from, cvd$from_shell), "_to_", cur(cvd$to, cvd$to_shell))
for (m in c("invertebrate dry_mass_to_afdm", "invertebrate dry_mass_to_carbon", "fish dry_mass_to_nitrogen")) {
  u <- cvd[match(used$conversion_id[used$model == m], cvd$conversion_id), ]
  y <- log(u$factor)
  lg <- conversion_scale(u$pair) == "logit"
  y[lg] <- stats::qlogis(u$factor[lg])
  d <- data.frame(record_id = u$conversion_id, source_id = u$source_id, taxon = u$taxon, pair = u$pair,
                  habitat = u$habitat, stage = "unspecified", y = y, stringsAsFactors = FALSE)
  d <- add_lineage(d, rt)
  d$model <- m
  levels <- split_levels(d)
  opt <- model_options(d, "typical")
  opt$source <- FALSE
  d <- model_frame(d, "typical", levels)
  fit <- suppressMessages(suppressWarnings(fit_model(d, "typical", levels, opt)))
  res[[m]] <- check_model(fit, d, m, levels)
  message(m, " done")
}
r <- do.call(rbind, res)
rownames(r) <- NULL
fmt <- function(x) ifelse(is.na(x), "-", formatC(x, format = "e", digits = 1))
lines <- c("# Joint errors of paths, contexts and contrasts (version 0.8.0)", "",
           paste0("Generated by `dev/validation/joint_errors.R` on ", format(Sys.Date()), " (", R.version.string,
                  "; *lme4* ", as.character(utils::packageVersion("lme4")), ", Bates et al. 2015, <https://doi.org/10.18637/jss.v067.i01>)."), "",
           paste("For each model with global parameters (fixed contrasts and levels of crossed effects),",
                 "a sample of up to 300 nodes is checked against the full joint conditional covariance of",
                 "the fit. `max_rel_var`: largest relative difference between the variance of a",
                 "prediction (path, context and contrast) by the formula of the package and the exact",
                 "one. `max_rel_tree_cov`: largest difference between the covariance of two paths given",
                 "the globals implied by the tree and the exact one, relative to the geometric mean of",
                 "their variances. `max_rel_pred_cov`: the same for the covariance between predictions",
                 "of two nodes with the same context. `old_over_exact`: variance of the parameters of a",
                 "prediction with a context in version 0.7.1 (variance of the path plus the conditional",
                 "variance of the context, without their covariance) over the exact one, median and",
                 "range over the species nodes sampled, with the contexts of their own records.",
                 "`old_tree`: in version 0.7.1, the covariance of two paths implied by the tree of the",
                 "marginal paths, against the exact one (median and largest absolute difference, relative",
                 "to the geometric mean of their variances)."), "",
           "| model | globals | n | nodes | max_rel_var | pairs | max_rel_tree_cov | max_rel_pred_cov | old_over_exact | old_tree |",
           "|---|---|---|---|---|---|---|---|---|---|",
           sprintf("| %s | %s | %d | %d | %s | %d | %s | %s | %s | %s |", r$model, r$globals, r$n_globals, r$nodes,
                   fmt(r$max_rel_var), r$pairs, fmt(r$max_rel_tree_cov), fmt(r$max_rel_pred_cov), r$old_over_exact,
                   r$old_tree))
writeLines(lines, "dev/validation/joint_errors.md", useBytes = TRUE)
cat(lines, sep = "\n")
