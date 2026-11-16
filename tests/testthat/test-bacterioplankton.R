# Bacterioplankton (version 0.7.0) ----------------------------------------------------

ref <- get_reference()
pm <- ref$plankton_models
bp <- function(m) pm[pm$group == "bacterioplankton" & pm$model == m, ]
cv <- bp("cell_volume")
cb <- bp("carbon_volume")
cn <- bp("c_to_n")
cp <- bp("c_to_p")
z <- stats::qnorm(0.975)
tau2_v <- cv$var_intercept + cv$sd_source^2 + cv$sd_residual^2
ln10 <- log(10)
# Variance of the parameters of the carbon allometry at ln V = lv.
v_par_c <- function(lv) ln10^2 * cb$var_intercept + lv^2 * cb$var_slope + 2 * ln10 * lv * cb$cov_intercept_slope
v_new_c <- ln10^2 * (cb$sd_source^2 + cb$sd_residual^2)

bact_taxa <- data.frame(
  taxon_id = c("bac", "arc", "pse", "cya", "alg"), broad_group = "bacterioplankton",
  kingdom = c("Bacteria", "Archaea", "Pseudomonadati", "Bacillati", "Plantae"),
  phylum = c(NA, NA, "Pseudomonadota", "Cyanobacteriota", "Chlorophyta"),
  class = NA, order = NA, family = NA, genus = NA, species = NA)
bact_ab <- data.frame(site = rep(c("s1", "s2"), each = 5), taxon_id = rep(bact_taxa$taxon_id, 2),
                      abundance = 2e6, per = "mL",
                      cell_volume_um3 = c(rep(NA, 5), 0.05, NA, 1.2, NA, NA))
bact_est <- suppressWarnings(estimate_biomass(bact_ab, bact_taxa, unit = "pg"))

test_that("taxa and cell volumes of bacterioplankton are checked", {
  cls <- "bmassa_error_input"
  one <- bact_taxa[1, ]
  ab1 <- bact_ab[1, c("site", "taxon_id", "abundance", "per")]
  expect_error(estimate_biomass(ab1, transform(one, count_unit = "individual")), "counted in cells",
               class = cls)
  expect_error(estimate_biomass(ab1, transform(one, life_stage = "adult")), "no `life_stage`",
               class = cls)
  e <- estimate_biomass(ab1, transform(one, count_unit = "cell"))
  expect_equal(e$estimates$count_unit, "cell")
  expect_equal(as.data.frame(bact_est)$count_unit, rep("cell", 10))
  for (v in c(0, -0.1)) {
    expect_error(estimate_biomass(transform(ab1, cell_volume_um3 = v), one), "cell_volume_um3",
                 class = cls)
  }
  # A cell volume only for bacterioplankton.
  ex <- example_survey
  ab <- transform(ex$abundance[1:2, ], cell_volume_um3 = c(0.1, NA))
  expect_error(estimate_biomass(ab, ex$taxa), "not bacterioplankton", class = cls)
  expect_silent(suppressWarnings(estimate_biomass(transform(ex$abundance[1:2, ], cell_volume_um3 = NA_real_),
                                                  ex$taxa)))
})

test_that("the typical cell volume gives biovolume and wet mass (hand calculation)", {
  e <- as.data.frame(bact_est)
  typ <- which(e$taxon_id == "bac" & e$site == "s1")
  expect_equal(e$model[typ], "bacterioplankton_cell")
  expect_equal(c(e$method[typ], e$match_level[typ], e$match_name[typ]), c("typical", "root", "all"))
  expect_equal(e$n_reference[typ], cv$n_values)
  expect_equal(e$sources[typ], cv$sources)
  expect_equal(e$uncertainty[typ], "parameter; between_sample; between_source")
  # Wet mass in pg: 1 um3 is 1 pg at 1 g/cm3.
  expect_equal(c(e$currency[typ], e$unit[typ]), c("wet_mass", "pg"))
  expect_equal(e$ind_median[typ], exp(cv$intercept))
  expect_equal(e$ind_mean[typ], exp(cv$intercept + tau2_v / 2))
  expect_equal(e$ind_upper[typ], exp(cv$intercept + z * sqrt(tau2_v)))
  expect_equal(e$biomass_mean[typ], 2e6 * e$ind_mean[typ])
  expect_equal(e$biomass_unit[typ], "pg/mL")
  expect_match(e$conversion[typ], "density 1 g/cm3")
  expect_match(e$note[typ], "buoyant density of cultured bacteria is 1.09-1.13")
  # A typical cell of 0.081 um3, 81 fg (prokaryote_log.md).
  expect_equal(round(1000 * e$ind_median[typ], 1), 80.9)
  # Archaea and groups of bacteria: the same estimate, noted as extrapolations.
  arc <- which(e$taxon_id == "arc" & e$site == "s1")
  pse <- which(e$taxon_id == "pse" & e$site == "s1")
  expect_equal(e$ind_median[c(arc, pse)], rep(e$ind_median[typ], 2))
  expect_match(e$note[arc], "^archaea: .*extrapolated to archaea counted apart")
  expect_match(e$note[pse], "^a group of bacteria \\(phylum Pseudomonadota\\)")
  # The native estimate in biovolume.
  nat <- bact_est$native
  expect_equal(c(nat$currency[typ], nat$unit[typ]), c("biovolume", "um3"))
  expect_equal(nat$ind_median[typ], exp(cv$intercept))
})

test_that("a cell volume of the sample is taken as known", {
  e <- as.data.frame(bact_est)
  g <- which(e$taxon_id == "bac" & e$site == "s2")
  expect_equal(c(e$method[g], e$uncertainty[g]), c("cell_volume", "none"))
  expect_equal(c(e$ind_median[g], e$ind_mean[g], e$ind_lower[g], e$ind_upper[g]), rep(0.05, 4))
  expect_true(is.na(e$match_level[g]) && is.na(e$sources[g]))
  expect_match(e$note[g], "mean cell volume of the sample given \\(0.05 um3\\), taken as known")
  expect_output(print(bact_est), "2 from cell volumes")
})

test_that("cyanobacteria, eukaryotes and lengths are not estimated as bacterioplankton", {
  e <- as.data.frame(bact_est)
  expect_equal(unique(e$status[e$taxon_id %in% c("cya", "alg")]), "not_estimated")
  expect_match(e$reason[e$taxon_id == "cya"][1], "cyanobacteria are phytoplankton")
  expect_match(e$reason[e$taxon_id == "alg"][1], "not of the kingdom Plantae")
  ln <- data.frame(taxon_id = "bac", length_mean = 1, length_unit = "um", length_type = "body_length")
  el <- suppressWarnings(estimate_biomass(bact_ab[1, 1:4], bact_taxa[1, ], ln))
  expect_equal(el$estimates$status, "not_estimated")
  expect_match(el$estimates$reason, "not from lengths")
})

test_that("carbon, nitrogen and phosphorus come from the cell volume (hand calculation)", {
  ec <- as.data.frame(convert_currency(bact_est, "carbon", unit = "pg"))
  typ <- which(ec$taxon_id == "bac" & ec$site == "s1")
  g <- which(ec$taxon_id == "bac" & ec$site == "s2")
  big <- which(ec$taxon_id == "pse" & ec$site == "s2")
  # ln C (pg) = ln10 a - ln 1000 + b ln V.
  eta_t <- ln10 * cb$intercept - log(1000) + cb$slope * cv$intercept
  tau2_t <- cb$slope^2 * tau2_v + v_par_c(cv$intercept) + v_new_c
  expect_equal(ec$ind_median[typ], exp(eta_t))
  expect_equal(ec$ind_mean[typ], exp(eta_t + tau2_t / 2))
  expect_equal(ec$ind_lower[typ], exp(eta_t - z * sqrt(tau2_t)))
  eta_g <- ln10 * cb$intercept - log(1000) + cb$slope * log(0.05)
  tau2_g <- v_par_c(log(0.05)) + v_new_c
  expect_equal(ec$ind_median[g], exp(eta_g))
  expect_equal(ec$ind_upper[g], exp(eta_g + z * sqrt(tau2_g)))
  expect_equal(ec$uncertainty[g], "conversion")
  expect_equal(ec$uncertainty[typ], "parameter; between_sample; between_source; conversion")
  expect_match(ec$conversion[typ], "log10 C \\(fg\\) = 2.270 \\+ 0.715 log10 V")
  expect_equal(ec$conversion_sources[typ], cb$sources)
  # 31 fg of carbon in a typical cell (prokaryote_log.md); 1.2 um3 is outside
  # the volumes of the allometry.
  expect_equal(round(1000 * ec$ind_median[typ], 1), 30.9)
  expect_match(ec$note[big], "outside the volumes of the carbon-volume model .*extrapolated")
  expect_false(grepl("outside the volumes", ec$note[g]))
  # Nitrogen and phosphorus: ln X = ln C + ln(M_X / M_C) - ln r.
  for (el in c("nitrogen", "phosphorus")) {
    r <- if (el == "nitrogen") cn else cp
    molar <- if (el == "nitrogen") 14.007 / 12.011 else 30.974 / 12.011
    ex <- as.data.frame(convert_currency(bact_est, el, unit = "pg"))
    eta <- eta_t + log(molar) - r$intercept
    tau2 <- tau2_t + r$var_intercept + r$sd_source^2 + r$sd_residual^2
    expect_equal(ex$ind_median[typ], exp(eta))
    expect_equal(ex$ind_mean[typ], exp(eta + tau2 / 2))
    expect_match(ex$conversion[typ], sprintf("carbon->%s: molar C:%s of bacterioplankton", el,
                                             if (el == "nitrogen") "N" else "P"))
    expect_setequal(strsplit(ex$conversion_sources[typ], ";")[[1]],
                    unique(c(strsplit(cb$sources, ";")[[1]], strsplit(r$sources, ";")[[1]])))
  }
  # 6.9 fg of nitrogen and 1.6 fg of phosphorus in a typical cell.
  en <- as.data.frame(convert_currency(bact_est, "nitrogen", unit = "pg"))
  ep <- as.data.frame(convert_currency(bact_est, "phosphorus", unit = "pg"))
  expect_equal(round(1000 * c(en$ind_median[typ], ep$ind_median[typ]), c(2, 3)), c(6.89, 1.618))
  # No dry mass, AFDM or energy.
  for (cur in c("dry_mass", "afdm", "energy")) {
    ed <- suppressWarnings(as.data.frame(convert_currency(bact_est, cur)))
    expect_equal(unique(ed$status[ed$taxon_id == "bac"]), "not_estimated")
    expect_match(ed$reason[typ], "no conversion from biovolume to .* for bacterioplankton")
  }
  # The default currency of estimate_biomass() and cite_sources().
  e_mg <- suppressWarnings(estimate_biomass(bact_ab, bact_taxa, currency = "phosphorus"))
  cs <- cite_sources(e_mg)
  expect_true(all(c(strsplit(cv$sources, ";")[[1]], strsplit(cb$sources, ";")[[1]],
                    strsplit(cp$sources, ";")[[1]]) %in% cs$source_id))
})

test_that("draws of bacterioplankton share the data set and not the samples", {
  ab <- data.frame(site = paste0("s", 1:4), taxon_id = "bac", abundance = 1e6, per = "mL",
                   cell_volume_um3 = c(NA, NA, NA, 0.1))
  e <- estimate_biomass(ab, bact_taxa[1, ], unit = "pg")
  s <- simulate(e, nsim = 20000, seed = 11)
  L <- log(t(s$ind_mass))
  expect_equal(apply(L[, 1:3], 2, var), rep(tau2_v, 3), tolerance = 0.05)
  # The parameter and the new source are shared by the samples, the deviation
  # of each sample is its own.
  expect_equal(stats::cov(L[, 1], L[, 2]), cv$var_intercept + cv$sd_source^2, tolerance = 0.06)
  expect_equal(stats::var(L[, 1] - L[, 2]), 2 * cv$sd_residual^2, tolerance = 0.05)
  # The cell volume given has no error.
  expect_true(all(L[, 4] == log(0.1)))
  # The same draws with independent populations: one per sample anyway.
  s2 <- simulate(e, nsim = 200, seed = 3, population_effect = "independent")
  expect_identical(s2$ind_mass, simulate(e, nsim = 200, seed = 3)$ind_mass)
  expect_output(print(s), "bacterioplankton: one per sample")
  # In carbon, the allometry adds its parameters (shared, at the volume of each
  # row), a new source (shared) and the deviation of each sample.
  ec <- convert_currency(e, "carbon", unit = "pg")
  sc <- simulate(ec, nsim = 20000, seed = 12)
  Lc <- log(t(sc$ind_mass))
  tau2_t <- cb$slope^2 * tau2_v + v_par_c(cv$intercept) + v_new_c
  expect_equal(stats::var(Lc[, 1]), tau2_t, tolerance = 0.05)
  expect_equal(stats::var(Lc[, 4]), v_par_c(log(0.1)) + v_new_c, tolerance = 0.05)
  shared <- ln10^2 * cb$var_intercept + ln10 * (cv$intercept + log(0.1)) * cb$cov_intercept_slope +
    cv$intercept * log(0.1) * cb$var_slope + ln10^2 * cb$sd_source^2
  expect_equal(stats::cov(Lc[, 1], Lc[, 4]), shared, tolerance = 0.08)
  # Totals: the mean is exact.
  tot <- summarize_biomass(ec, by = "taxon_id", n_draws = 500, seed = 1)
  expect_equal(tot$biomass_mean, sum(as.data.frame(ec)$biomass_mean))
  # Joint draws of wet mass and carbon: the volume is shared.
  sj <- simulate(e, nsim = 20000, seed = 13, currency = c("wet_mass", "carbon"), unit = c("pg", "pg"))
  Lj <- log(t(sj$ind_mass))
  expect_equal(stats::cov(Lj[, 1], Lj[, 5]), cb$slope * tau2_v, tolerance = 0.05)
  expect_equal(stats::var(Lj[, 5]), tau2_t, tolerance = 0.05)
  expect_true(all(Lj[, 4] == log(0.1)))
})

test_that("check_coverage() gives the factor of the typical cell volume", {
  cov <- check_coverage(bact_taxa)
  d <- as.data.frame(cov)
  expect_equal(d$status, c(rep("estimable", 3), rep("not_estimable", 2)))
  expect_equal(d$factor[1:3], rep(exp(z * sqrt(tau2_v)), 3))
  expect_equal(d$count_unit, rep("cell", 5))
  expect_output(print(cov), "bacterioplankton +typical +root 3, not estimable 2")
})

test_that("standardize_taxa() gives the domain of a prokaryote as its kingdom", {
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("curl")
  # Answers built for this test in the format of the GBIF API (version 2): a
  # name of the rank of domain, a genus of bacteria and a eukaryote.
  usage <- function(key, name, rank, cls) {
    sprintf(paste0('{"usage":{"key":"%s","canonicalName":"%s","rank":"%s","status":"ACCEPTED"},',
                   '"classification":[%s],"diagnostics":{"matchType":"EXACT","confidence":99}}'),
            key, name, rank, paste(sprintf('{"key":"k%d","name":"%s","rank":"%s"}', seq_along(cls),
                                           cls, names(cls)), collapse = ","))
  }
  answers <- c(
    Bacteria = usage("B1", "Bacteria", "DOMAIN", c(DOMAIN = "Bacteria")),
    Limnohabitans = usage("L1", "Limnohabitans", "GENUS",
                          c(DOMAIN = "Bacteria", KINGDOM = "Pseudomonadati", PHYLUM = "Pseudomonadota",
                            CLASS = "Betaproteobacteria", ORDER = "Burkholderiales",
                            FAMILY = "Comamonadaceae", GENUS = "Limnohabitans")),
    Daphnia = usage("D1", "Daphnia", "GENUS",
                    c(KINGDOM = "Animalia", PHYLUM = "Arthropoda", CLASS = "Branchiopoda",
                      ORDER = "Diplostraca", FAMILY = "Daphniidae", GENUS = "Daphnia")))
  forget <- function() rm(list = ls(colxr_memory, all.names = TRUE), envir = colxr_memory)
  forget()
  withr::defer(forget())
  local_mocked_bindings(colxr_fetch = function(urls, ...) {
    vapply(urls, function(u) {
      if (grepl("/metadata", u, fixed = TRUE)) {
        return('{"mainIndex":{"datasetAlias":"COL26.10 XR"}}')
      }
      nm <- utils::URLdecode(sub("^.*scientificName=([^&]+).*$", "\\1", u))
      if (nm %in% names(answers)) answers[[nm]] else '{"diagnostics":{"matchType":"NONE"}}'
    }, character(1), USE.NAMES = FALSE)
  })
  tx <- data.frame(taxon_id = c("a", "b", "c"), broad_group = "bacterioplankton",
                   scientific_name = c("Bacteria", "Limnohabitans", "Daphnia"))
  expect_warning(s <- standardize_taxa(tx, quiet = TRUE), "1 of 3 names were not found",
                 class = "bmassa_warning_not_estimable")
  expect_equal(s$kingdom[1:2], c("Bacteria", "Pseudomonadati"))
  expect_true(all(is.na(unlist(s[1, c("phylum", "class", "order", "family", "genus", "species")]))))
  expect_equal(c(s$col_rank[1], s$genus[2], s$match_type[3]), c("domain", "Limnohabitans", "none"))
  # The result goes to estimate_biomass(): a whole assemblage and a group.
  e <- as.data.frame(suppressWarnings(estimate_biomass(
    data.frame(site = "s1", taxon_id = c("a", "b"), abundance = 1, per = "mL"), s[1:2, ])))
  expect_equal(e$status, c("estimated", "estimated"))
  expect_true(is.na(e$note[1]) || !grepl("group of bacteria", e$note[1]))
  expect_match(e$note[2], "group of bacteria \\(genus Limnohabitans\\)")
})
