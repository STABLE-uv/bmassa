# Keys, diagnostics, groups, cache, bases and simulation controls (version 0.8.0)

ex <- example_survey

test_that("a site called \"NA\" is not taken as a missing site, which stands for all", {
  ab <- data.frame(site = c("NA", "B"), taxon_id = "t13", abundance = 10, per = "m2")
  ln <- data.frame(taxon_id = "t13", site = "NA", length_mean = 5, length_unit = "mm",
                   length_type = "body_length")
  e <- estimate_biomass(ab, ex$taxa, ln, bias_correction = "none")$estimates
  expect_equal(e$length_mm[1], 5)
  # The taxa table of the example gives a mean length to t13; B takes it, not
  # the lengths of the site "NA".
  expect_false(identical(e$length_mm[2], 5))
  # A missing site in `lengths` still stands for every site.
  ln$site <- NA
  e2 <- estimate_biomass(ab, ex$taxa, ln, bias_correction = "none")$estimates
  expect_equal(e2$length_mm, c(5, 5))
  # Keys keep NA apart from "NA", and values with the separator apart.
  expect_false(key_part(NA) == key_part("NA"))
  d <- data.frame(a = c("x\u001fy", "x"), b = c("z", "y\u001fz"))
  expect_false(make_key(d, c("a", "b"))[1] == make_key(d, c("a", "b"))[2])
})

test_that("missing and \"NA\" groups are summarised apart", {
  ab <- data.frame(site = c("A", "B"), taxon_id = "t13", abundance = 10, per = "m2",
                   habitat = c(NA_character_, "NA"))
  out <- summarize_biomass(estimate_biomass(ab, ex$taxa), by = "habitat", n_draws = 100, seed = 1)
  expect_equal(nrow(out), 2L)
})

test_that("diagnostics count the rows returned, after the conversion", {
  e <- suppressWarnings(estimate_biomass(ex$abundance, ex$taxa, ex$lengths, bias_correction = "lognormal"))
  expect_equal(e$diagnostics$n_estimated, sum(e$estimates$status == "estimated"))
  for (to in c("dry_mass", "afdm", "phosphorus")) {
    d <- suppressWarnings(convert_currency(e, to = to))
    expect_equal(d$diagnostics$n_estimated, sum(d$estimates$status == "estimated"), label = to)
    expect_equal(sum(d$diagnostics$reasons$Freq), sum(d$estimates$status != "estimated"))
    expect_equal(sum(d$diagnostics$by_method_level$Freq), d$diagnostics$n_estimated)
  }
})

test_that("a classification that contradicts the broad group is not estimated", {
  tx <- data.frame(taxon_id = c("bird", "oak", "minnow"), broad_group = c("fish", "phytoplankton", "zooplankton"),
                   kingdom = c("Animalia", "Plantae", "Animalia"), phylum = c("Chordata", "Tracheophyta", "Chordata"),
                   class = c("Aves", "Magnoliopsida", "Actinopterygii"), order = NA, family = NA,
                   genus = c("Turdus", "Quercus", "Phoxinus"),
                   species = c("Turdus merula", "Quercus robur", "Phoxinus phoxinus"),
                   count_unit = c(NA, "cell", NA))
  ab <- data.frame(site = "A", taxon_id = tx$taxon_id, abundance = 1, per = "L")
  e <- suppressWarnings(estimate_biomass(ab, tx))$estimates
  expect_true(all(e$status == "not_estimated"))
  expect_match(e$reason[1], "class Aves) is not of fish")
  expect_match(e$reason[2], "phylum Tracheophyta) is not of phytoplankton")
  expect_match(e$reason[3], "class Actinopterygii) is not of zooplankton")
  expect_equal(group_conflict(c("fish", "phytoplankton", "phytoplankton", "zooplankton"),
                              c("Animalia", "Bacillati", "Fungi", "Animalia"),
                              c("Chordata", "Cyanobacteriota", "Ascomycota", "Chordata"),
                              c("Actinopterygii", NA, NA, "Appendicularia")),
               c(NA, NA, "kingdom Fungi", NA))
})

test_that("a broken answer of the name-matching service is not kept", {
  skip_if_not_installed("jsonlite")
  url <- "https://example.invalid/bmassa-cache-test"
  if (exists(url, envir = colxr_memory, inherits = FALSE)) rm(list = url, envir = colxr_memory)
  withr::defer(if (exists(url, envir = colxr_memory, inherits = FALSE)) rm(list = url, envir = colxr_memory))
  calls <- 0L
  local_mocked_bindings(colxr_fetch = function(urls, ...) {
    calls <<- calls + 1L
    rep(if (calls == 1L) "<html>temporary outage</html>" else "{}", length(urls))
  })
  expect_error(colxr_json(colxr_get(url)), class = "bmassa_error_network")
  expect_identical(colxr_get(url), "{}")
  expect_equal(calls, 2L)
  # The valid answer is kept: no third query.
  expect_identical(colxr_get(url), "{}")
  expect_equal(calls, 2L)
})

test_that("the size of the sample in `per` is checked", {
  ab <- data.frame(site = "A", taxon_id = "t13", abundance = 10, per = c("bananas", "L"))
  ab$site <- c("A", "B")
  expect_error(estimate_biomass(ab, ex$taxa), class = "bmassa_error_input")
  expect_error(estimate_biomass(ab, ex$taxa), "bananas")
  a <- data.frame(site = "A", abundance = 10, per = "L")
  expect_error(convert_abundance(a, to = "1e999 L"), class = "bmassa_error_input")
  a$per <- "1e-320 mL"
  expect_error(convert_abundance(a, to = "L"), class = "bmassa_error_input")
})

test_that("simulation controls must be finite whole numbers", {
  ab <- data.frame(site = "A", taxon_id = "t13", abundance = 10, per = "m2")
  e <- estimate_biomass(ab, ex$taxa)
  expect_error(simulate(e, nsim = Inf), class = "bmassa_error_input")
  expect_error(simulate(e, nsim = 2, seed = Inf), class = "bmassa_error_input")
  expect_error(simulate(e, nsim = 2, seed = 1.5), class = "bmassa_error_input")
  expect_error(simulate(e, nsim = 2, seed = 3e9), class = "bmassa_error_input")
  expect_error(summarize_biomass(e, n_draws = Inf), class = "bmassa_error_input")
  expect_error(summarize_size(e, n_draws = 1e12), class = "bmassa_error_input")
  expect_s3_class(simulate(e, nsim = 2, seed = -5), "bmassa_simulation")
})

test_that("the mean mass of measured individuals adds up over their lengths", {
  ab <- data.frame(site = "A", taxon_id = "t13", abundance = 1, per = "site")
  ln <- data.frame(taxon_id = "t13", length = c(2, 20), length_unit = "mm", length_type = "body_length")
  est <- function(l) {
    estimate_biomass(ab, ex$taxa, l, currency = "dry_mass", bias_correction = "lognormal")$estimates
  }
  both <- est(ln)
  each <- lapply(1:2, function(i) est(ln[i, , drop = FALSE]))
  expect_equal(length(unique(c(both$match_name, vapply(each, function(x) x$match_name, "")))), 1L)
  expect_equal(both$ind_mean, mean(vapply(each, function(x) x$ind_mean, 0)), tolerance = 1e-10)
  # The draws, with the slope drawn with each length, have that mean.
  e <- estimate_biomass(ab, ex$taxa, ln, currency = "dry_mass", bias_correction = "lognormal")
  s <- simulate(e, nsim = 100000, seed = 2)
  se <- stats::sd(s$ind_mass[1, ]) / sqrt(100000)
  expect_lt(abs(mean(s$ind_mass[1, ]) - e$estimates$ind_mean), 4 * se)
})

test_that("size classes are as uncertain as the slope of the relation", {
  ab <- data.frame(site = "A", taxon_id = "t13", abundance = 1, per = "site")
  ln <- data.frame(taxon_id = "t13", length = c(2, 20), length_unit = "mm", length_type = "body_length")
  e <- estimate_biomass(ab, ex$taxa, ln, currency = "dry_mass", bias_correction = "lognormal")
  cl <- summarize_size(e, size = "length", breaks = 5, n_draws = 2000, seed = 1)$classes
  expect_gt(cl$share_biomass_upper[1] - cl$share_biomass_lower[1], 1e-3)
  # The individuals of each class are counted, not drawn.
  expect_equal(cl$share_individuals_lower, cl$share_individuals_upper)
})

test_that("correlated draws do not depend on the linear algebra library", {
  # A Cholesky factor written in R, not the vectors of an eigen
  # decomposition, whose signs may differ between LAPACK libraries.
  S <- matrix(c(2, 0.6, 0.6, 1), 2)
  expect_equal(chol_psd(S), t(chol(S)), tolerance = 1e-14)
  # Positive semi-definite: rank 2 of 3, and a variance of zero.
  S2 <- tcrossprod(matrix(c(1, 2, 3, 0.5, -1, 2), 3))
  expect_equal(tcrossprod(chol_psd(S2)), S2, tolerance = 1e-12)
  expect_equal(chol_psd(diag(c(1, 0, 4))), diag(c(1, 0, 2)))
  set.seed(5)
  a <- rmvnorm0(4, S)
  set.seed(5)
  expect_equal(a, matrix(stats::rnorm(8), 4) %*% chol(S), tolerance = 1e-14)
  # The covariances of the globals of the reference.
  gl <- get_reference()$globals
  for (m in unique(gl$model)) {
    G <- do.call(rbind, lapply(strsplit(gl$cov[gl$model == m], ";", fixed = TRUE), as.numeric))
    expect_equal(tcrossprod(chol_psd(G)), G, tolerance = 1e-12)
  }
})
