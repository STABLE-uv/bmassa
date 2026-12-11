# Exact variances and covariances of some predictions, for the tests (version 0.8.0)
#
# Refits the model of invertebrates without lengths and the model of
# phytoplankton cells (data-raw/fit_models.R) and computes, from the full joint
# conditional covariance of each fit (Henderson's equations from the Cholesky
# factors of lme4), the variance of the parameters of the predictions of some
# taxa of example_survey (path, stage group and contrast) and the covariance
# between pairs of them. tests/testthat/test-globals.R compares them with the
# reference of the package (R/sysdata.rda), so this must be run again
# whenever the models are refitted. Writes
# tests/testthat/fixtures/joint_exact.rds. From the package root, after
# data-raw/model_tables.R:
#   Rscript dev/validation/joint_exact_fixture.R

pkgload::load_all(".", quiet = TRUE)
Sys.setenv(BMASSA_FIT_ONLY_FUNCTIONS = "true")
bld <- new.env(parent = globalenv())
sys.source("data-raw/fit_models.R", envir = bld)
dat <- bld$read_model_data()
ref <- get_reference()

# Predictions of the package: model, node and terms of each case.
ex <- example_survey
tx <- ex$taxa[match(c("t15", "t13", "t10", "t10", "t11", "t09", "t09", "t09", "t06", "t01", "t05", "t03"),
                    ex$taxa$taxon_id), ]
tx$life_stage <- c(NA, NA, "larva", "pupa", "larva", "adult", "nauplius", "copepodite", NA, NA, NA, NA)
tx$taxon_id <- paste0("k", seq_len(nrow(tx)))
tx$count_unit[tx$broad_group == "phytoplankton"] <- "cell"
ab <- data.frame(site = "a", taxon_id = tx$taxon_id, abundance = 1, per = "L")
e <- estimate_biomass(ab, tx)
s <- e$simulation$rows
stopifnot(all(s$status %in% "estimated" | is.na(s$status)), !anyNA(s$node))
nd <- ref$nodes
cases <- data.frame(id = tx$taxon_id, model = s$model, level = nd$level[s$node], path = nd$path[s$node],
                    node = nd$node[s$node], stringsAsFactors = FALSE)
cases$terms <- vapply(seq_len(nrow(s)), function(i) {
  paste(c(if (!is.na(s$stage_node[i])) paste("stage", nd$node[s$stage_node[i]]),
          if (!is.na(s$contrast[i])) paste("contrast", s$contrast[i])), collapse = ";")
}, character(1))

exact_cov <- function(fit, Cb, A) {
  L <- lme4::getME(fit, "L")
  Z1 <- as.matrix(Matrix::solve(L, Matrix::solve(L, lme4::getME(fit, "Lambdat") %*% Cb, system = "P"),
                                system = "L"))
  Z2 <- forwardsolve(t(as.matrix(lme4::getME(fit, "RX"))),
                     A - t(as.matrix(lme4::getME(fit, "RZX"))) %*% Z1)
  stats::sigma(fit)^2 * (crossprod(Z1) + crossprod(Z2))
}
out <- list()
for (m in unique(cases$model)) {
  d <- bld$model_rows(dat, m, "typical")
  levels <- bld$split_levels(d)
  opt <- bld$model_options(d, "typical")
  d <- bld$model_frame(d, "typical", levels)
  fit <- suppressMessages(suppressWarnings(bld$fit_model(d, "typical", levels, opt)))
  beta <- lme4::fixef(fit)
  cn <- lme4::getME(fit, "cnms")
  gp <- lme4::getME(fit, "Gp")
  fl <- lme4::getME(fit, "flist")
  asg <- attr(fl, "assign")
  bpos <- function(g, key) {
    t <- match(g, names(cn))
    gp[t] + match(key, levels(fl[[asg[t]]]))
  }
  cs <- cases[cases$model == m, ]
  Cb <- Matrix::Matrix(0, length(lme4::getME(fit, "b")), nrow(cs), sparse = TRUE)
  A <- matrix(0, length(beta), nrow(cs))
  for (i in seq_len(nrow(cs))) {
    A["(Intercept)" == names(beta), i] <- 1
    parts <- strsplit(cs$path[i], "|", fixed = TRUE)[[1]]
    for (l in levels[seq_len(match(cs$level[i], levels))]) {
      key <- paste(parts[seq_len(match(l, bld$levels_all))], collapse = "|")
      Cb[bpos(paste0("g_", l), key), i] <- 1
    }
    for (t in strsplit(cs$terms[i], ";", fixed = TRUE)[[1]]) {
      type <- sub(" .*$", "", t)
      lev <- sub("^[a-z]+ ", "", t)
      if (type == "contrast") A[match(paste0("c_", lev), names(beta)), i] <- 1 else
        Cb[bpos(type, lev), i] <- 1
    }
  }
  S <- exact_cov(fit, Cb, A)
  cs$v_exact <- diag(S)
  out[[m]] <- list(cases = cs, cov = S)
}
cases <- do.call(rbind, lapply(out, `[[`, "cases"))
rownames(cases) <- NULL
cov <- lapply(out, function(z) {
  rownames(z$cov) <- colnames(z$cov) <- z$cases$id
  z$cov
})
saveRDS(list(taxa = tx, cases = cases, cov = cov, lme4 = as.character(utils::packageVersion("lme4"))),
        "tests/testthat/fixtures/joint_exact.rds", version = 2)
print(cases[, c("id", "model", "level", "node", "terms", "v_exact")])
