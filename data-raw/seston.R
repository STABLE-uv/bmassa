# Molar C:N and C:P of lake seston, for the nitrogen and phosphorus of
# phytoplankton (version 0.7.0)
#
# Reads the seston of standing waters of the Limno-STOICH database (Corman et
# al. 2026; release of 2025-12-11, package edi.2231.2 of the Environmental Data
# Initiative; LimnoSTOICH2026/ under BMASSA_DATABASES) and fits a model of its
# molar C:N and one of its molar C:P, each with a random intercept of the data
# source of the database (`Id.Source`: a data set or an article, whose samples
# share methods and lakes). The package converts the carbon of phytoplankton
# to nitrogen and phosphorus with them (decision of the maintainer of
# 2026-11-16): phytoplankton is taken to have the composition of the seston of
# lakes, which in their pelagic zone is mostly phytoplankton, with detritus,
# bacteria and small zooplankton (the rows of the package say so).
# Rules (decisions of 2026-11-16):
#   - type "Seston" of lakes, reservoirs and ponds (`EcosystemType.Site`): the
#     seston of streams, rivers, wetlands and coastal waters, often mostly
#     detritus, is not read;
#   - the molar ratios as given or, when not given, from the concentrations of
#     carbon, nitrogen and phosphorus (ug/L or % of dry mass) of the record;
#   - left out: the historical survey of the lakes of Wisconsin of Birge and
#     Juday (1900-1943), entered as "plankton" without its methods, whose C:N
#     (median 15.6) is far above that of the other sources and which would
#     hold 41 % of the C:N values; ratios that are not positive and finite;
#     and ratios more than 4 robust standard deviations from the median of
#     the others (ln scale, |ln r - median| / (1.4826 MAD) > 4), as in the
#     screening of energy densities of fit_conversions.R.
# The records are samples (dates, depths and stations of a lake); each is a
# value of the model.
#
# Writes, in data-raw/derived/:
#   seston_values.csv  one row per record and ratio: data source (Id.Source),
#                      site, ecosystem, trophic status, ratio (molar),
#                      use_in_model and, when not used, why
#   seston_models.csv  one row per model (c_to_n, c_to_p), with the columns of
#                      prokaryote_models.csv (prokaryotes.R)
#   seston_log.md      what was fitted, and diagnostics
# Run from the package root, in a UTF-8 locale:
#   Rscript data-raw/seston.R  (R package lme4, Bates et al. 2015)

source("data-raw/sources.R")
reg <- read_sources()
out_dir <- "data-raw/derived"

log_lines <- c("# Molar C:N and C:P of lake seston (phytoplankton)", "",
               paste0("Built by `data-raw/seston.R` on ", format(Sys.Date()), " (", R.version.string,
                      ", lme4 ", as.character(utils::packageVersion("lme4")), ", REML)."), "")
say <- function(...) log_lines <<- c(log_lines, sprintf(...))
counts <- function(x) {
  t <- table(x)
  paste(sprintf("%s %d", names(t), as.integer(t)), collapse = ", ")
}

ls_file <- "LimnoSTOICH2026/STOICH_Release_Full_Join_20251211_shortened_notes.csv"
stopifnot(use_source("corman2026", reg))
lim <- read.csv(source_files("corman2026", reg)[[ls_file]], stringsAsFactors = FALSE, check.names = FALSE,
                encoding = "UTF-8", na.strings = c("", "NA"), colClasses = "character")
oc <- function(x) paste0(x, ".OrganismStoichiometry")
standing <- c("Lake", "Reservoir", "Pond")
ses <- lim[lim[[oc("Type")]] %in% "Seston", ]
n_seston <- nrow(ses)
ses <- ses[ses$EcosystemType.Site %in% standing, ]
stopifnot(!anyDuplicated(ses[[oc("Id")]]))
say("## Data")
say("")
say("- Seston records of Limno-STOICH: %d; of lakes, reservoirs and ponds: %d of %d data sources (%s).",
    n_seston, nrow(ses), length(unique(ses$Id.Source)), counts(ses$EcosystemType.Site))

num <- function(x) suppressWarnings(as.numeric(x))
conc <- function(el, units) {
  v <- num(ses[[oc(paste0(el, "Mean"))]])
  v[!ses[[oc(paste0(el, "Units"))]] %in% units | v == 999999999] <- NA_real_
  v
}
cu <- ses[[oc("CarbonUnits")]]
same_basis <- function(other) {
  (cu %in% "ugC_L" & ses[[oc(paste0(other, "Units"))]] %in% c("ugN_L", "ugP_L")) |
    (cu %in% "percent_dm" & ses[[oc(paste0(other, "Units"))]] %in% "percent_dm")
}
C <- conc("Carbon", c("ugC_L", "percent_dm"))
N <- conc("Nitrogen", c("ugN_L", "percent_dm"))
P <- conc("Phosphorus", c("ugP_L", "percent_dm"))
ratio <- function(given, other, mass, basis) {
  r <- num(given)
  from_conc <- is.na(r) & basis & !is.na(C) & !is.na(other)
  r[from_conc] <- (C[from_conc] / 12.011) / (other[from_conc] / mass)
  list(value = r, from_conc = from_conc)
}
rn <- ratio(ses[[oc("CarbonToNitrogenRatio")]], N, 14.007, same_basis("Nitrogen"))
rp <- ratio(ses[[oc("CarbonToPhosphorusRatio")]], P, 30.974, same_basis("Phosphorus"))
src_label <- paste0(ses$Id.Source, ": ", ses$FirstAuthor.Source, " (", ses$YearPublished.Source, ")")
historical <- ses$Id.Source == "185"
stopifnot(all(grepl("^historical birge", ses$Title.Source[historical])))
values <- do.call(rbind, lapply(list(c_to_n = rn, c_to_p = rp), function(r) {
  k <- which(!is.na(r$value))
  data.frame(source = ses$Id.Source[k], source_label = src_label[k], site = ses$Id.Site[k],
             ecosystem = ses$EcosystemType.Site[k], trophic_status = ses$TrophicStatus.SampleEvent[k],
             y = r$value[k], from_concentrations = r$from_conc[k], stringsAsFactors = FALSE)
}))
values$model <- sub("\\..*", "", rownames(values))
rownames(values) <- NULL
values$why <- ifelse(values$source == "185",
                     "historical survey of Birge and Juday (1900-1943), plankton without methods",
              ifelse(!is.finite(values$y) | values$y <= 0, "ratio not positive and finite", NA_character_))
# Robust screening of the ln ratios, by model, against the values kept so far.
for (m in unique(values$model)) {
  k <- which(values$model == m & is.na(values$why))
  l <- log(values$y[k])
  z <- abs(l - stats::median(l)) / (1.4826 * stats::mad(l, constant = 1))
  values$why[k[z > 4]] <- "more than 4 robust standard deviations from the median"
}
values$use_in_model <- is.na(values$why)
used <- values[values$use_in_model, ]
for (m in c("c_to_n", "c_to_p")) {
  v <- values[values$model == m, ]
  u <- used[used$model == m, ]
  say("- `%s`: %d values (%d from the concentrations of the record), %d used, of %d data sources; not used: %s; range used %.1f-%.1f.",
      m, nrow(v), sum(v$from_concentrations), nrow(u), length(unique(u$source)),
      if (any(!v$use_in_model)) counts(v$why[!v$use_in_model]) else "none", min(u$y), max(u$y))
}
say("")

# Fits ---------------------------------------------------------------------------------------
ctrl <- lme4::lmerControl(optimizer = "bobyqa")
q95 <- stats::qnorm(0.975)
models <- list()
say("## Models")
say("")
for (m in c("c_to_n", "c_to_p")) {
  d <- used[used$model == m, ]
  fit <- lme4::lmer(log(y) ~ 1 + (1 | source), data = d, REML = TRUE, control = ctrl)
  vc <- as.data.frame(lme4::VarCorr(fit))
  b <- lme4::fixef(fit)[[1]]
  v <- as.matrix(stats::vcov(fit))[1, 1]
  s_src <- vc$sdcor[vc$grp == "source"]
  s_res <- vc$sdcor[vc$grp == "Residual"]
  models[[m]] <- data.frame(model = m, scale = "ln", y_unit = "mol_per_mol", x_unit = NA_character_,
                            intercept = b, slope = NA_real_, var_intercept = v, var_slope = NA_real_,
                            cov_intercept_slope = NA_real_, sd_source = s_src, sd_residual = s_res,
                            n_values = nrow(d), n_sources = length(unique(d$source)),
                            x_min = NA_real_, x_max = NA_real_, y_min = min(d$y), y_max = max(d$y),
                            singular = lme4::isSingular(fit), sources = "corman2026",
                            stringsAsFactors = FALSE)
  s_new <- sqrt(v + s_src^2 + s_res^2)
  say("- **%s**: %d samples of %d data sources; ln ratio: intercept %.3f (SE %.3f); SD between sources %.3f, within them %.3f%s; median %.1f, a new sample of a new data set: 95 %% %.1f-%.1f.",
      m, nrow(d), length(unique(d$source)), b, sqrt(v), s_src, s_res,
      if (lme4::isSingular(fit)) " (singular fit)" else "", exp(b), exp(b - q95 * s_new), exp(b + q95 * s_new))
  # Checks, not in the models: trophic status and kind of water body.
  dt <- d[d$trophic_status %in% c("Oligotrophic", "Eutrophic"), ]
  if (length(unique(dt$trophic_status)) == 2L && length(unique(dt$source)) > 2L) {
    ft <- lme4::lmer(log(y) ~ trophic_status + (1 | source), data = dt, REML = TRUE, control = ctrl)
    say("  Check: oligotrophic against eutrophic x%.2f (SE ln %.2f; %d and %d samples, where given); not in the model.",
        exp(lme4::fixef(ft)[[2]]), sqrt(stats::vcov(ft)[2, 2]), sum(dt$trophic_status == "Oligotrophic"),
        sum(dt$trophic_status == "Eutrophic"))
  }
  say("  Data sources (samples): %s.", counts(d$source_label))
}
say("")
models <- do.call(rbind, models)
rownames(models) <- NULL
say("## Typical composition")
say("")
say("- Median molar C:N %.1f and C:P %.1f: per mg of carbon, %.3f mg of nitrogen and %.4f mg of phosphorus.",
    exp(models$intercept[1]), exp(models$intercept[2]), 14.007 / 12.011 / exp(models$intercept[1]),
    30.974 / 12.011 / exp(models$intercept[2]))

write.csv(values[, c("model", "source", "source_label", "site", "ecosystem", "trophic_status", "y",
                     "from_concentrations", "use_in_model", "why")],
          file.path(out_dir, "seston_values.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(models, file.path(out_dir, "seston_models.csv"), row.names = FALSE, fileEncoding = "UTF-8")
writeLines(log_lines, file.path(out_dir, "seston_log.md"), useBytes = TRUE)
cat(log_lines, sep = "\n")
