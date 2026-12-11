# Fractions on the logit scale (version 0.8.0) -----------------------------------

ref <- get_reference()

test_that("the mass ratios that are fractions are fitted on the logit scale", {
  cm <- ref$conversion_models
  expect_true(all(cm$scale[cm$to == "energy"] == "ln"))
  expect_true(all(cm$scale[cm$to != "energy"] == "logit"))
})

test_that("a fraction step keeps the mean of the factor and has the variance of its log", {
  for (p in list(c(2, 0.4, 1), c(2, 0.4, -1), c(-0.3, 1.5, 1), c(-4, 0.05, -1), c(0.5, 0, 1))) {
    mu <- p[1]
    v <- p[2]
    s <- p[3]
    got <- logit_step(mu, v, s)
    if (v == 0) {
      expect_equal(got$var, 0)
      expect_equal(got$shift, s * stats::plogis(mu, log.p = TRUE))
      next
    }
    d <- function(x) stats::dnorm(x, mu, sqrt(v))
    lf <- function(x) stats::plogis(x, log.p = TRUE)
    int <- function(f) {
      stats::integrate(function(x) f(x) * d(x), mu - 12 * sqrt(v), mu + 12 * sqrt(v), rel.tol = 1e-11)$value
    }
    var <- int(function(x) lf(x)^2) - int(lf)^2
    expect_equal(got$var, var, tolerance = 1e-8)
    expect_equal(exp(got$shift + got$var / 2), int(function(x) exp(s * lf(x))), tolerance = 1e-8)
  }
})

test_that("joint draws keep the parts below the wholes (AFDM below the dry mass)", {
  ex <- example_survey
  e <- suppressWarnings(estimate_biomass(ex$abundance, ex$taxa, ex$lengths, bias_correction = "lognormal"))
  cur <- c("wet_mass", "dry_mass", "afdm", "carbon", "nitrogen", "phosphorus")
  s <- suppressWarnings(simulate(e, nsim = 2000, seed = 11, currency = cur))
  n <- nrow(e$estimates)
  m <- lapply(seq_along(cur), function(j) s$ind_mass[(j - 1) * n + seq_len(n), , drop = FALSE])
  names(m) <- cur
  below <- function(a, b) {
    ok <- is.finite(a) & is.finite(b)
    any(ok) && all(a[ok] <= b[ok])
  }
  expect_true(below(m$afdm, m$dry_mass))
  expect_true(below(m$dry_mass, m$wet_mass))
  for (el in c("carbon", "nitrogen", "phosphorus")) expect_true(below(m[[el]], m$dry_mass), label = el)
})

test_that("the simulated mean of a mass converted by fractions is its estimated mean", {
  ex <- example_survey
  tx <- ex$taxa[ex$taxa$taxon_id %in% c("t13", "t16"), ]
  ab <- data.frame(site = "a", taxon_id = tx$taxon_id, abundance = 1, per = "L")
  for (to in c("afdm", "carbon")) {
    e <- suppressWarnings(estimate_biomass(ab, tx, currency = to, bias_correction = "none"))
    s <- simulate(e, nsim = 40000, seed = 21)
    sim_mean <- rowMeans(s$ind_mass)
    # Monte Carlo standard error of the mean of a lognormal-like draw.
    se <- apply(s$ind_mass, 1, stats::sd) / sqrt(40000)
    expect_true(all(abs(sim_mean - e$estimates$ind_mean) < 4 * se), label = to)
  }
})
