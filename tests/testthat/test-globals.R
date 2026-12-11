# Joint errors of paths, stage groups, contrasts and sources (version 0.8.0) ----

ref <- get_reference()
# Exact variances and covariances of the parameters of some predictions, from
# the full joint covariance of the fits (dev/validation/joint_exact_fixture.R).
fx <- readRDS(test_path("fixtures", "joint_exact.rds"))
native_of <- function(x) {
  x$estimates <- x$native
  x$native <- NULL
  x$simulation$conversion <- NULL
  x$settings$conversion <- NULL
  x
}
ab_of <- function(tx) data.frame(site = "a", taxon_id = tx$taxon_id, abundance = 1, per = "L")

test_that("the models with crossed effects have global parameters with a valid covariance", {
  expect_setequal(unique(ref$globals$model),
                  c("amphibian_adult", "invertebrate_individual", "phytoplankton_cell",
                    "phytoplankton_natural_unit"))
  inv <- ref$globals[ref$globals$model == "invertebrate_individual", ]
  expect_setequal(paste(inv$type, inv$level),
                  c(paste("stage", c("adult", "larva", "non_insect", "pupa", "unspecified")),
                    paste("contrast", c("copepod_copepodite", "copepod_nauplius", "moreau_benthos",
                                        "rotifer_weighing"))))
  expect_setequal(unique(ref$conversion_globals$type), "habitat")
  for (g in list(ref$globals, ref$conversion_globals)) {
    for (m in unique(g$model)) {
      gm <- model_globals(g, m)
      expect_equal(gm$G, t(gm$G), tolerance = 1e-12)
      expect_gte(min(eigen(gm$G, symmetric = TRUE, only.values = TRUE)$values), -1e-12)
    }
  }
  # The stage effects and their variances are those of the globals.
  st <- ref$nodes[ref$nodes$level == "stage", ]
  gm <- model_globals(ref$globals, "invertebrate_individual")
  k <- match(paste("stage", st$node), gm$terms)
  expect_equal(st$effect, gm$estimate[k])
  expect_equal(st$effect_var, diag(gm$G)[k])
  # Conditioning on the globals does not increase the variance of a path.
  for (n in list(ref$nodes, ref$conversion_nodes)) {
    n <- n[!is.na(n$path_var_cond), ]
    expect_true(all(n$path_var_cond >= -1e-12 & n$path_var_cond <= n$path_var * (1 + 1e-10)))
  }
})

test_that("the variance of a prediction is that of the full fit (path, stage group and contrast)", {
  e <- estimate_biomass(ab_of(fx$taxa), fx$taxa)
  s <- e$simulation$rows
  expect_equal(s$model, fx$cases$model)
  expect_equal(ref$nodes$node[s$node], fx$cases$node)
  expect_equal(s$v_param, fx$cases$v_exact, tolerance = 1e-8)
  # The stage group of the other invertebrates is confounded with their
  # taxonomy: adding its variance to that of the path, as version 0.7.1 did,
  # gave a variance several times too large.
  i <- which(fx$cases$terms == "stage non_insect")
  st <- ref$nodes[ref$nodes$model == "invertebrate_individual" & ref$nodes$level == "stage" &
                    ref$nodes$node == "non_insect", ]
  old <- ref$nodes$path_var[s$node[i]] + st$effect_var
  expect_true(all(old > 1.5 * fx$cases$v_exact[i]))
})

test_that("simulated predictions have the joint covariance of the fit", {
  r <- ref
  # Only the errors of the parameters: no variance between populations,
  # sources or missing levels.
  r$components$value[r$components$model %in% names(fx$cov)] <- 0
  e <- native_of(estimate_biomass(ab_of(fx$taxa), fx$taxa, reference = r))
  n_draws <- 40000
  ld <- withr::with_seed(11, draw_log_mass(e, seq_len(nrow(fx$taxa)), n_draws, "shared"))
  for (m in names(fx$cov)) {
    ids <- fx$cases$id[fx$cases$model == m]
    k <- match(ids, fx$taxa$taxon_id)
    emp <- stats::cov(ld[, k])
    ex <- fx$cov[[m]][ids, ids]
    se <- sqrt((outer(diag(ex), diag(ex)) + ex^2) / n_draws)
    expect_true(all(abs(emp - ex) < 5 * se), label = m)
  }
})

test_that("the rows of a contrast share one realization of it", {
  nd <- ref$nodes
  sp <- which(nd$model == "invertebrate_individual" & nd$level == "species" &
                grepl("|Copepoda|", nd$path, fixed = TRUE))[1:2]
  lin <- strsplit(nd$path[sp], "|", fixed = TRUE)
  tx <- as.data.frame(do.call(rbind, lin), stringsAsFactors = FALSE)
  names(tx) <- main_ranks
  tx <- tx[rep(1:2, each = 2), ]
  tx$broad_group <- "zooplankton"
  tx$life_stage <- rep(c("adult", "nauplius"), 2)
  tx$taxon_id <- c("a_ad", "a_na", "b_ad", "b_na")
  r <- ref
  r$components$value[r$components$model == "invertebrate_individual"] <- 0
  e <- estimate_biomass(ab_of(tx), tx, currency = "dry_mass", reference = r)
  s <- simulate(e, nsim = 2000, seed = 117)
  c1 <- log(s$ind_mass[2, ] / s$ind_mass[1, ])
  c2 <- log(s$ind_mass[4, ] / s$ind_mass[3, ])
  # The ratio of nauplii to adults is the same fixed contrast in both
  # species: equal in every draw, and uncertain.
  expect_lt(max(abs(c1 - c2)), 1e-10)
  expect_gt(stats::sd(c1), 0.5)
})

test_that("a conversion with a known habitat draws the habitat jointly with the path", {
  tx <- example_survey$taxa[example_survey$taxa$taxon_id == "t16", ]
  ab <- data.frame(site = "a", taxon_id = "t16", abundance = 1, per = "L")
  e <- suppressWarnings(estimate_biomass(ab, tx, currency = "dry_mass", bias_correction = "none"))
  e <- convert_currency(e, to = "carbon", habitat = "freshwater")
  tau2 <- 2 * log(e$estimates$ind_mean / e$estimates$ind_median)
  s <- simulate(e, nsim = 40000, seed = 4)
  v <- stats::var(log(s$ind_mass[1, ]))
  expect_equal(v, tau2, tolerance = 5 * sqrt(2 / 40000))
  st <- e$simulation$conversion$steps
  expect_true(nrow(st) >= 1L && all(ref$conversion_nodes$node[st$habitat_node] %in% "freshwater"))
})

test_that("references and estimates from before version 0.8.0 are refused", {
  tx <- fx$taxa[1, ]
  old <- ref
  old$globals <- NULL
  expect_error(estimate_biomass(ab_of(tx), tx, reference = old), class = "bmassa_error_input")
  e <- estimate_biomass(ab_of(tx), tx)
  e$reference$globals <- NULL
  expect_error(simulate(e, nsim = 2), class = "bmassa_error_input")
  expect_error(summarize_biomass(e), class = "bmassa_error_input")
  expect_error(summarize_size(e), class = "bmassa_error_input")
  expect_error(convert_currency(e, to = "carbon"), class = "bmassa_error_input")
})
