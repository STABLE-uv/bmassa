# Reference tables of the hierarchical models -----------------------------------

#' Reference tables of the hierarchical models
#'
#' `get_reference()` returns the tables from which [estimate_biomass()]
#' predicts and [convert_currency()] converts: the hierarchical models fitted
#' to the reference data of the package, one per domain and kind of data,
#' the models of the conversion factors between currencies, and the sources of
#' those data. Use it to inspect what a prediction rests on.
#'
#' @return A list of class `bmassa_reference` with these data frames (and a
#'   list):
#'   * `models`: one row per model, with `model`, `domain` (`"phytoplankton"`,
#'     `"bacterioplankton"`, `"invertebrate"`, `"fish"`, `"amphibian"`,
#'     `"amphibian_larva"` (tadpoles)), `kind` (`"typical"`, masses without lengths, `"lwr"`,
#'     length-mass relations, or `"typical_length"`, the typical total length
#'     of tadpoles, which [estimate_biomass()] uses for tadpoles without
#'     lengths), `count_unit`, `life_stage` (the stage of the data, if only
#'     one), `currency` (`"length"` for typical lengths), `unit` (`"um3"`,
#'     `"mg"`, `"g"`, or `"mm"` for typical lengths), `levels` (taxonomic
#'     levels of the model, comma-separated, from the highest; empty for
#'     `"bacterioplankton_cell"`, the typical cell volume of bacterioplankton,
#'     whose only node is the root) and, for
#'     typical lengths, `length_type`, `length_cv` (the typical coefficient
#'     of variation of the lengths within a population, for the mean mass)
#'     and `lwr_model` (the length-mass model their lengths go to).
#'   * `lwr_types`: one row per length-mass model and length type, with
#'     `centre` (mean ln length, mm, of the data), `length_min` and
#'     `length_max` (mm), and `sigma_ind`, the median residual standard
#'     deviation (ln) of the length-mass equations fitted from individual
#'     data, used by `bias_correction = "lognormal"` (`n_sigma` equations).
#'   * `nodes`: one row per node of each model: `level` (`"root"`, a
#'     taxonomic level, or `"stage"`), `length_type` (length-mass models),
#'     `node` (name), `col_id` (identifier of the name at that rank in the
#'     Catalogue of Life eXtended Release), `path` and `parent` (names from
#'     the kingdom down, separated by `|`), `n_units` (records or equations
#'     below the node),
#'     `sources`, `length_min` and `length_max` (mm; range of lengths of the
#'     equations below the node), the estimate of the path from the root to
#'     the node (`path_intercept`; `path_slope` in length-mass models, the
#'     slope of ln mass on ln length), its conditional variances and
#'     covariance (`path_var`, `path_var_slope`, `path_cov`), the covariances
#'     with the path of the parent (`parent_cov`, `parent_cov_is`,
#'     `parent_cov_si`, `parent_cov_ss`), the variance of the path and its
#'     covariance with that of the parent given the global parameters of the
#'     model (`path_var_cond`, `parent_cov_cond`; equal to `path_var` and
#'     `parent_cov` in models without them), the loadings of the path on
#'     those parameters (`globals`, semicolon-separated, in the order of
#'     `index` in `globals`), the effect of the node itself (`effect`,
#'     `effect_slope`; for stage effects, `effect_var`, the variance of their
#'     error), and, in the model of invertebrates without lengths, the
#'     covariance of the path with the fixed contrasts of copepodites and
#'     nauplii (`contrast_cov_copepod_copepodite`,
#'     `contrast_cov_copepod_nauplius`; also `contrast_cov_rotifer_weighing`
#'     and `contrast_cov_moreau_benthos`, not used in predictions).
#'   * `components`: variance components (`value`, natural logs) by `model`,
#'     `level` (taxonomic levels, `"equation"`, `"study"`, `"source"`,
#'     `"population"` (fish without lengths and typical lengths of tadpoles:
#'     between populations, the residual being between samplings of a
#'     population), `"stage"`,
#'     `"residual"`) and `parameter` (`"intercept"`, `"slope"`,
#'     `"intercept_slope"`). In the length-mass model of invertebrates,
#'     `"study"` is the variance of a new study, from a second fit with an
#'     effect of study, and `"equation"` the rest of the variance between
#'     equations of the fit without it (the paths come from that fit).
#'   * `globals`: the global parameters of each model that has them (version
#'     0.8.0): the fixed contrasts of the model of invertebrates without
#'     lengths and the levels of its stage groups, and the sources of the
#'     models with an effect of source. One row per parameter, with `model`,
#'     `index`, `type` (`"stage"`, `"contrast"`, `"source"`, `"habitat"`),
#'     `level`, `estimate` and `cov`, its row of their covariance
#'     (semicolon-separated): their errors are drawn jointly with the paths
#'     of the nodes, as in the fit.
#'   * `fixed`: fixed effects by model, with standard errors and covariances
#'     (intercepts and slopes by length type; in the model of invertebrates
#'     without lengths, the contrasts `c_copepod_copepodite` and
#'     `c_copepod_nauplius` against adult copepods, `c_rotifer_weighing`,
#'     direct weighings of rotifers against masses from volumes, and
#'     `c_moreau_benthos`, the benthic records of Moreau et al. (2021), masses
#'     of individual prey, against means of field populations; the masses
#'     from volumes and the population means are the ones predicted).
#'   * `conversion_models`: one row per model of the conversion factors (ln
#'     of the ratio between two currencies of the same organisms), with
#'     `model`, `domain` (`"invertebrate"`, `"fish"` or `"amphibian_larva"`,
#'     tadpoles), `from` and `to`
#'     (currencies), `levels`, `context` (`"habitat"` when the model has a
#'     crossed effect of habitat, otherwise empty) and `scale` (`"logit"` for
#'     the fractions, whose factor stays below 1, and `"ln"` for the energy
#'     densities; version 0.8.0).
#'   * `conversion_nodes`, `conversion_components`, `conversion_fixed`,
#'     `conversion_globals`: as `nodes`, `components`, `fixed` and
#'     `globals`, for the conversion models; the nodes of level `"habitat"`
#'     hold the habitat effects, which are the global parameters of the
#'     models that have them.
#'   * `carbon_equations`: the carbon-volume equations of Menden-Deuer and
#'     Lessard (2000, Table 4) for diatoms and the other protists, with the
#'     95 % confidence intervals of their coefficients.
#'   * `plankton_models`: the models of plankton without taxonomy (version
#'     0.7.0), one row per `group` and `model`: for `"bacterioplankton"`
#'     (bacteria and archaea together), `"cell_volume"` (mean cell volume of
#'     whole assemblages, ln um3), `"carbon_volume"` (carbon per cell, log10
#'     fg, against the cell volume, log10 um3), `"c_to_n"` and `"c_to_p"`
#'     (molar ratios, ln); for `"phytoplankton"`, `"c_to_n"` and `"c_to_p"`
#'     (molar ratios of lake seston, ln). Columns: `scale` (`"ln"` or
#'     `"log10"`), `y_unit` and `x_unit`, `intercept` and `slope` with their
#'     variances and covariance (`var_intercept`, `var_slope`,
#'     `cov_intercept_slope`), the standard deviations between sources
#'     (`sd_source`) and within them (`sd_residual`), `n_values`,
#'     `n_sources`, the range of the data (`x_min`, `x_max`, `y_min`,
#'     `y_max`), `singular` (`TRUE` when the deviation between sources was
#'     estimated as 0) and `sources`.
#'   * `colonial_genera`: genera of phytoplankton that Kremer et al. (2014)
#'     found counted in colonies or filaments in their data sources; their
#'     natural units in the reference are often single cells or small groups,
#'     which [estimate_biomass()] notes.
#'   * `sources`: `source_id`, `citation`, `doi`, `licence`.
#'   * `info`: versions (`data_version`, `col_release` of the Catalogue of
#'     Life eXtended Release used for the taxonomy, `fitted_on`,
#'     `conversions_fitted_on`, `plankton_fitted_on`, and `lme4`, the version
#'     of *lme4* used).
#'
#' @details
#' The models were fitted outside the package (`data-raw/fit_models.R`,
#' `data-raw/fit_conversions.R`, `data-raw/prokaryotes.R` and
#' `data-raw/seston.R` in the source repository) with the R package *lme4* (Bates et al. 2015) by REML: masses
#' (or biovolumes) without lengths, and conversion factors, with nested random
#' intercepts by taxonomic level, length-mass relations with random intercepts
#' and slopes by level within length type, from three points of each
#' published or fitted equation inside its range of lengths, and the plankton
#' models with a random intercept of the source. The estimate and variance of each path come from the
#' joint conditional distribution of the fixed and random effects, so the
#' effects of a node and of its ancestors are not treated as independent.
#' The stage groups, habitats and sources are crossed with the taxonomy, so
#' their effects and the fixed contrasts (the global parameters) covary with
#' the paths: the variance of a prediction is that of its path given them
#' (`path_var_cond`) plus \eqn{q'Gq}{q'Gq}, with \eqn{G}{G} their covariance
#' and \eqn{q}{q} the loadings of the node plus the stage, habitat or
#' contrast of the prediction, and the simulations draw them once per model,
#' shared by its rows, and the paths from the root down given them. This
#' reproduces the joint distribution of the fit (checked in
#' `dev/validation/joint_errors.md` of the source repository).
#' Records identified above species have nodes of their own in the fit, which
#' are not kept here because no user taxon can match them.
#' @references Bates D, Mächler M, Bolker B, Walker S (2015). Fitting linear
#'   mixed-effects models using *lme4*. *Journal of Statistical Software*
#'   67(1), 1-48. \doi{10.18637/jss.v067.i01}
#'
#' @export
#' @examples
#' ref <- get_reference()
#' ref
#' ref$models[, c("model", "kind", "currency", "unit", "levels")]
#' head(ref$nodes[ref$nodes$level == "genus", c("model", "node", "n_units", "sources")])
get_reference <- function() {
  structure(ref_tables, class = "bmassa_reference")
}

#' @export
print.bmassa_reference <- function(x, ...) {
  cat("<bmassa_reference> ", x$info$data_version, ": ", nrow(x$models), " models fitted on ",
      x$info$fitted_on, " (lme4 ", x$info$lme4, "); taxonomy of the ", x$info$col_release,
      "\n", sep = "")
  n <- x$nodes[x$nodes$level %in% rank_levels, ]
  for (i in seq_len(nrow(x$models))) {
    m <- x$models[i, ]
    nm <- n[n$model == m$model, ]
    sp <- nm[nm$level == "species", ]
    cat(sprintf("  %-27s %-7s %-9s %-3s  %4d species, %4d genera; %s\n", m$model, m$kind, m$currency,
                m$unit, nrow(sp), sum(nm$level == "genus"),
                paste(sort(unique(unlist(strsplit(nm$sources, ";")))), collapse = ", ")))
  }
  cm <- x$conversion_models
  if (!is.null(cm) && nrow(cm)) {
    cat("Conversion models (fitted on ", x$info$conversions_fitted_on, "):\n", sep = "")
    cn <- x$conversion_nodes
    for (i in seq_len(nrow(cm))) {
      nm <- cn[cn$model == cm$model[i] & cn$level %in% rank_levels, ]
      cat(sprintf("  %-34s %4d species; %s\n", cm$model[i], sum(nm$level == "species"),
                  paste(sort(unique(unlist(strsplit(nm$sources, ";")))), collapse = ", ")))
    }
    cat("Carbon of phytoplankton cells: Menden-Deuer and Lessard (2000), diatoms and other protists\n")
  }
  pm <- x$plankton_models
  if (!is.null(pm) && nrow(pm)) {
    cat("Plankton models (fitted on ", x$info$plankton_fitted_on, "):\n", sep = "")
    cat(sprintf("  %-34s %4d values, %2d sources\n", paste(pm$group, pm$model), pm$n_values,
                pm$n_sources), sep = "")
  }
  invisible(x)
}

# Reference given to a function: the default one or an object of the same
# class.
check_reference <- function(reference, arg = "reference", call = sys.call(-1)) {
  if (!inherits(reference, "bmassa_reference")) {
    abort_input(sprintf(
      "`%s` must be the result of get_reference(), not %s.", arg, describe_value(reference)
    ), call = call)
  }
  if (is.null(reference$globals) || is.null(reference$conversion_globals)) {
    abort_input(sprintf(paste(
      "`%s` comes from a version of bmassa before 0.8.0 (it has no global parameters of the",
      "models); use get_reference()."), arg), call = call)
  }
  invisible(reference)
}
