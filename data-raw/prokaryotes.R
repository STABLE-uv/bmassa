# Models of freshwater bacterioplankton (version 0.7.0)
#
# Reads the compilation of the cell volumes and elemental composition of
# bacterioplankton of 2026-11-12 to 2026-11-16 (Prokaryotes2026/ under
# BMASSA_DATABASES): six tables with the same 51 columns, three of mean cell
# volumes of natural freshwater assemblages (*_cell_volumes.csv) and three of
# cell volumes, carbon, nitrogen and phosphorus per cell and C:N and C:P
# ratios of natural assemblages and cultures of any water
# (*_cell_elements.csv; cultures have ecosystem "laboratory", with the water
# of origin in habitat and locality). Bacteria and archaea are taken
# together. Four models, each with a random intercept of the source (one
# publication: its samples share fixation, stain, sizing and calibration, so
# the differences between sources are mostly differences of method, which a
# user's data set shares too):
#   cell_volume    ln of the mean cell volume (µm3) of whole assemblages of
#                  natural freshwater bacterioplankton
#   carbon_volume  log10 of the carbon per cell (fg) against log10 of the
#                  cell volume (µm3), from both measured on the same sample,
#                  natural or cultured, of any water
#   c_to_n         ln of the molar C:N ratio, natural or cultured, of any water
#   c_to_p         ln of the molar C:P ratio, natural or cultured, of any water
# Freshwater does not differ from the other waters in any of the three
# element models (checked below), so none has an effect of habitat.
# Rules (decisions of 2026-11-16):
#   - volumes measured by epifluorescence microscopy (manual or by image
#     analysis) and given as means of cells or of samples; volumes by
#     electron microscopy, or by a method not stated, medians and other single
#     values are not used. For carbon_volume, one volume per sample: from
#     photographs or image analysis when the sample also has one measured with
#     an eyepiece;
#   - cell_volume uses whole assemblages only, not the cells of a
#     phylogenetic group (FISH or CARD-FISH probes), the aerobic anoxygenic
#     phototrophs or a morphotype;
#   - carbon per volume of at most 600 fg C per µm3 (below);
#   - carbon_volume and the ratios leave out reference strains and samples
#     whose organic carbon was mostly that of phytoplankton, and, of
#     Chrzanowski et al. (1996), the bulk fraction below 1 µm, which includes
#     microdetritus (the composition of the new bacterial biomass of the same
#     incubations is used); mass ratios are converted to molar ratios;
#   - values of the same sample (several methods of the paper) are averaged
#     on the log scale.
# Upper limit of the carbon per volume: the densest cells of Bratbak and
# Dundas (1984: dry matter up to 57 % of the wet mass, carbon up to 50 % of
# the dry mass, buoyant density up to 1.13 g/cm3) hold about 330 fg C per µm3
# of living cell, and fixation can shrink cells to about half their volume,
# so more than 600 fg C per µm3 of fixed cell is taken as an error of
# measurement. The pairs kept reach 560 fg C per µm3 and those left out start
# at 730, so any limit in between leaves out the same pairs (checked below).
# Sources excluded in the registry are not read; the rules leave out all
# their values too (checked below).
#
# Writes, in data-raw/derived/:
#   prokaryote_values.csv  one row per model and value (a sample, or a mean
#                          of samples as given): source, sample, habitat,
#                          ecosystem, x (cell volume, µm3, for carbon_volume),
#                          y (the response, in the unit of the model),
#                          use_in_model and, when not used, why
#   prokaryote_models.csv  one row per model: fixed effects (intercept and
#                          slope) with their variances and covariance,
#                          standard deviations between sources and within
#                          them (residual), on the scale of the model; the
#                          values and sources used and their range
#   prokaryote_log.md      what was fitted, and diagnostics
# Run from the package root, in a UTF-8 locale:
#   Rscript data-raw/prokaryotes.R  (R package lme4, Bates et al. 2015)

source("data-raw/sources.R")
reg <- read_sources()
out_dir <- "data-raw/derived"

log_lines <- c("# Models of freshwater bacterioplankton", "",
               paste0("Built by `data-raw/prokaryotes.R` on ", format(Sys.Date()), " (", R.version.string,
                      ", lme4 ", as.character(utils::packageVersion("lme4")), ", REML)."), "")
say <- function(...) log_lines <<- c(log_lines, sprintf(...))
counts <- function(x) {
  t <- table(x)
  paste(sprintf("%s %d", names(t), as.integer(t)), collapse = ", ")
}

# Sources ----------------------------------------------------------------------------------
pro_ids <- c(
  "10.1002/lno.12252" = "bayer2023", "10.1128/aem.51.6.1199-1204.1986" = "bjornsen1986",
  "10.3354/ame015025" = "bouvy1998", "10.3354/ame023013" = "bouvy2000",
  "10.1128/aem.48.4.755-757.1984" = "bratbak1984", "10.1128/aem.49.6.1488-1493.1985" = "bratbak1985",
  "10.4319/lo.2001.46.1.0108" = "carlsson2001", "10.3354/ame011119" = "chrzanowski1996",
  "10.3354/ame010015" = "fagerbakke1996", "10.1371/journal.pone.0124035" = "fauteux2015",
  "10.1128/aem.00733-07" = "felip2007", "10.1128/aem.64.9.3352-3358.1998" = "fukuda1998",
  "10.1590/s0001-37652001000100005" = "furtado2001", "10.1038/ismej.2015.34" = "godwin2015",
  "10.4081/jlimnol.2012.e10" = "hernandezaviles2012", "10.1023/a:1003453709384" = "jugnia1998",
  "10.1371/journal.pone.0058209" = "kasalicky2013", "10.1128/aem.00493-19" = "khachikyan2019",
  "10.1023/a:1020324629396" = "klammer2002", "10.1111/j.1574-6941.1994.tb00068.x" = "kroer1994",
  "10.1128/aem.53.6.1298-1303.1987" = "lee1987", "10.1128/aem.64.2.688-694.1998" = "lofererkrossbacher1998",
  "10.1590/bjb.2014.0081" = "mansano2014", "10.1126/sciadv.aba1799" = "meador2020",
  "10.1186/s40168-018-0563-8" = "mehrshad2018", "10.1590/s2179-975x6117" = "meira2017",
  "10.1128/aem.52.1.28-32.1986" = "nagata1986", "10.1023/a:1003971516725" = "nakano2000",
  "10.3390/w13162297" = "papale2021", "10.3354/ame010255" = "pernthaler1996",
  "10.1128/aem.63.12.4778-4783.1997" = "pernthaler1997", "10.3354/ame01269" = "posch2009",
  "10.1038/ismej.2015.55" = "salcher2015", "10.3354/ame022043" = "simek2000",
  "10.1111/1462-2920.15846" = "simek2022", "10.1264/jsme2.11.11" = "tani1996",
  "10.1007/bf00170109" = "vrba1996b", "10.1128/aem.68.6.2965-2971.2002" = "vrede2002",
  "10.3354/ame015103" = "weinbauer1998", "10.1139/f99-187" = "weisse2000")
# Sources without a DOI in the compilation, by the start of their citation.
pro_cit <- c("Andersson, E., Karlsson" = "andersson2006", "Hakspiel Segura" = "hakspiel2005",
             "Schiaffino, M.R." = "schiaffino2012", "Świątecki, A." = "swiatecki2007",
             "Vrba, J., Kopáček" = "vrba1996a", "Wille, A." = "wille1999")
stopifnot(all(c(pro_ids, pro_cit) %in% reg$source_id),
          identical(tolower(sub("^https://doi.org/", "", reg$doi[match(pro_ids, reg$source_id)])),
                    names(pro_ids)))

# Tables -----------------------------------------------------------------------------------
pro_files <- paste0("Prokaryotes2026/bmassa_block_", c("f", "f_pdfs", "f2"), "_cell_",
                    rep(c("volumes", "elements"), each = 3), ".csv")
usable <- use_source(reg$source_id, reg)
listed <- strsplit(ifelse(is.na(reg$files), "", reg$files), ";", fixed = TRUE)
read_table <- function(f) {
  id <- reg$source_id[usable & vapply(listed, function(z) f %in% z, logical(1))]
  if (!length(id)) return(NULL)
  x <- read.csv(source_files(id[1], reg)[[f]], colClasses = "character", check.names = FALSE,
                encoding = "UTF-8", na.strings = "")
  x$table <- if (grepl("_cell_volumes", f)) "volumes" else "elements"
  x
}
x <- do.call(rbind, lapply(pro_files, read_table))
stopifnot(all(x$digitized == "no"), !anyNA(x$sample_link))
x$source_id <- unname(pro_ids[tolower(x$doi)])
for (k in names(pro_cit)) x$source_id[is.na(x$doi) & startsWith(x$citation, k)] <- pro_cit[[k]]
if (anyNA(x$source_id)) {
  stop("Rows of an unknown source: ", paste(unique(x$citation[is.na(x$source_id)]), collapse = "; "))
}
x$value <- as.numeric(x$value)
vt <- x$table == "volumes"
stopifnot(all(x$assemblage[vt] == "natural"), all(x$habitat[vt] == "freshwater"),
          all(x$value_unit[x$quantity == "cell_volume"] == "um3"),
          all(x$value_unit[x$quantity == "carbon_per_cell"] == "fg_per_cell"),
          all(x$ratio_basis[x$quantity %in% c("c_to_n", "c_to_p")] %in% c("molar", "mass")),
          all(is.finite(x$value)), all(x$value > 0 | !x$quantity %in% c("cell_volume", "carbon_per_cell")))
read_it <- use_source(x$source_id, reg)
n_rows <- nrow(x)
say("## Data")
say("")
say("- %d rows of %d sources in the six tables; not read (sources excluded in the registry): %s.",
    n_rows, length(unique(x$source_id)), counts(x$source_id[!read_it]))

# Rules --------------------------------------------------------------------------------------
c_max <- 600
epifluorescence <- !is.na(x$sizing_method) & grepl("epifluorescence", x$sizing_method)
mean_value <- x$statistic %in% c("mean_of_cells", "mean_of_samples")
by_image <- epifluorescence & grepl("photograph|image", x$sizing_method)
not_bacterial_c <- grepl("do not use for bacterial carbon", x$notes, fixed = TRUE)
reference <- x$assemblage %in% "reference_strain"
x$habitat[is.na(x$habitat)] <- "not stated"
sizing_why <- ifelse(is.na(x$sizing_method), "volume by a method not stated",
                     paste0("volume by ", sub(" .*", "", x$sizing_method), ", not epifluorescence microscopy"))

# Mean cell volumes of whole assemblages.
nm <- x$name_as_given
part <- ifelse(grepl("R-BT|Beta|LD28|CL500|Actinobacteria", nm),
               "cells of a phylogenetic group only (FISH or CARD-FISH)",
        ifelse(grepl("AAP", nm), "aerobic anoxygenic phototrophs only",
        ifelse(grepl("cocc|bacilli|vibrio|ilament|small rod", nm), "cells of a morphotype only",
        ifelse(x$source_id == "pernthaler1997" & nm == "Bacteria",
               "cells detected with the probe EUB, which overlap the DAPI-stained cells", NA_character_))))
cv <- x[vt & x$quantity == "cell_volume", ]
i <- which(vt & x$quantity == "cell_volume")
cv$why <- ifelse(!is.na(part[i]), part[i],
          ifelse(!epifluorescence[i], sizing_why[i],
          ifelse(!mean_value[i], paste0("statistic ", x$statistic[i], ", not a mean"), NA_character_)))
values <- list()
values$cell_volume <- data.frame(model = "cell_volume", source_id = cv$source_id, sample = cv$sample_link,
                                 habitat = cv$habitat, ecosystem = cv$ecosystem, sizing = cv$sizing_method,
                                 x = NA_real_, y = cv$value, why = cv$why, stringsAsFactors = FALSE)

# Samples of the tables of elements: one volume (epifluorescence, by photographs or
# image analysis first) and the geometric mean of the values of each quantity.
el <- x[!vt, ]
el$ok_volume <- epifluorescence[!vt]
el$by_image <- by_image[!vt]
el$sizing_why <- sizing_why[!vt]
# The volumes by epifluorescence of the sources read are all means.
stopifnot(all(mean_value[!vt][el$quantity == "cell_volume" & el$ok_volume & read_it[!vt]]))
bulk <- x$source_id == "chrzanowski1996" & !grepl("New biomass", x$table_or_figure, fixed = TRUE)
el$why_row <- ifelse(reference[!vt], "reference strain",
              ifelse(not_bacterial_c[!vt], "organic carbon mostly of phytoplankton",
              ifelse(bulk[!vt], "bulk fraction below 1 µm with microdetritus (its new biomass is used)",
                     NA_character_)))
gm <- function(z) exp(mean(log(z)))
sample_values <- function(q, molar = FALSE) {
  d <- el[el$quantity == q, ]
  if (molar) {
    w <- if (q == "c_to_n") 14.007 / 12.011 else 30.974 / 12.011
    d$value <- ifelse(d$ratio_basis == "mass", d$value * w, d$value)
  }
  s <- split(d, d$sample_link)
  data.frame(sample = names(s),
             source_id = vapply(s, function(z) z$source_id[1], ""),
             habitat = vapply(s, function(z) z$habitat[1], ""),
             ecosystem = vapply(s, function(z) z$ecosystem[1], ""),
             y = vapply(s, function(z) gm(if (all(!is.na(z$why_row))) z$value else z$value[is.na(z$why_row)]), 0),
             why = vapply(s, function(z) if (all(!is.na(z$why_row))) z$why_row[1] else NA_character_, ""),
             stringsAsFactors = FALSE, row.names = NULL)
}
cpc <- sample_values("carbon_per_cell")
vol <- el[el$quantity == "cell_volume", ]
vol <- vol[order(vol$sample_link, !vol$ok_volume, !vol$by_image), ]
vol <- vol[!duplicated(vol$sample_link), ]
k <- match(cpc$sample, vol$sample_link)
cpc$x <- vol$value[k]
cpc$sizing <- vol$sizing_method[k]
cpc$why[is.na(cpc$why) & is.na(k)] <- "no cell volume in the sample"
bad <- is.na(cpc$why) & !vol$ok_volume[k]
cpc$why[bad] <- vol$sizing_why[k][bad]
c_why <- sprintf("carbon per volume above %d fg C per µm3", c_max)
cpc$why[is.na(cpc$why) & cpc$y / cpc$x > c_max] <- c_why
values$carbon_volume <- data.frame(model = "carbon_volume",
                                   cpc[, c("source_id", "sample", "habitat", "ecosystem", "sizing", "x", "y", "why")],
                                   stringsAsFactors = FALSE)
ratios <- list(c_to_n = sample_values("c_to_n", molar = TRUE), c_to_p = sample_values("c_to_p", molar = TRUE))
for (q in names(ratios)) {
  values[[q]] <- data.frame(model = q, ratios[[q]][, c("source_id", "sample", "habitat", "ecosystem")],
                            sizing = NA_character_, x = NA_real_, y = ratios[[q]]$y, why = ratios[[q]]$why,
                            stringsAsFactors = FALSE)
}
values <- do.call(rbind, values)
rownames(values) <- NULL
values$status <- reg$status[match(values$source_id, reg$source_id)]
values$read <- use_source(values$source_id, reg)
# The rules leave out every value of the sources excluded in the registry.
stopifnot(!any(is.na(values$why) & values$status == "excluded"))
values <- values[values$read, ]
values$use_in_model <- is.na(values$why)
used <- values[values$use_in_model, ]
# Every source included in the registry for these models gives values to
# them, except Bratbak and Dundas (1984), the basis of the carbon limit.
pro_included <- setdiff(reg$source_id[reg$status == "included" & !is.na(reg$files) &
                                        grepl("Prokaryotes2026/", reg$files, fixed = TRUE)], "bratbak1984")
stopifnot(setequal(unique(used$source_id), pro_included[use_source(pro_included, reg)]))

# The carbon limit: Bratbak and Dundas (1984), and the gap in the data around it.
bd <- x[x$source_id == "bratbak1984", ]
c_living <- max(bd$value[bd$quantity == "dry_mass_percent_wm"]) / 100 *
  max(bd$value[bd$quantity == "carbon_percent_dm"]) / 100 * max(bd$value[bd$quantity == "buoyant_density"]) * 1000
cv_ratio <- values$y / values$x
kept_cv <- cv_ratio[values$model == "carbon_volume" & values$use_in_model]
left_cv <- cv_ratio[values$model == "carbon_volume" & values$why %in% c_why]
stopifnot(max(kept_cv) < c_max, min(left_cv) > c_max)

for (m in unique(values$model)) {
  w <- values$why[values$model == m & !values$use_in_model]
  say("- `%s`: %d values (a sample, or a mean of samples as given), %d used, of %d sources; not used: %s.",
      m, sum(values$model == m), sum(used$model == m), length(unique(used$source_id[used$model == m])),
      if (length(w)) counts(w) else "none")
}
say("- Upper limit of the carbon per volume: %d fg C per µm3. The densest cells of Bratbak and Dundas (1984) hold %.0f fg C per µm3 of living cell (twice that if fixation halves their volume); the pairs kept reach %.0f fg C per µm3 and those left out start at %.0f.",
    c_max, c_living, max(kept_cv), min(left_cv))
say("")

# Fits ---------------------------------------------------------------------------------------
ctrl <- lme4::lmerControl(optimizer = "bobyqa")
fit_lmm <- function(formula, d) lme4::lmer(formula, data = d, REML = TRUE, control = ctrl)
vc_sd <- function(fit) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  c(source = vc$sdcor[vc$grp == "source_id"], residual = vc$sdcor[vc$grp == "Residual"])
}
model_row <- function(name, fit, d, scale, y_unit, x_unit) {
  b <- lme4::fixef(fit)
  V <- as.matrix(stats::vcov(fit))
  s <- vc_sd(fit)
  has_slope <- !is.na(x_unit)
  data.frame(model = name, scale = scale, y_unit = y_unit, x_unit = x_unit,
             intercept = b[[1]], slope = if (has_slope) b[[2]] else NA_real_,
             var_intercept = V[1, 1], var_slope = if (has_slope) V[2, 2] else NA_real_,
             cov_intercept_slope = if (has_slope) V[1, 2] else NA_real_,
             sd_source = s[["source"]], sd_residual = s[["residual"]],
             n_values = nrow(d), n_sources = length(unique(d$source_id)),
             x_min = if (has_slope) min(d$x) else NA_real_, x_max = if (has_slope) max(d$x) else NA_real_,
             y_min = min(d$y), y_max = max(d$y),
             singular = lme4::isSingular(fit),
             sources = paste(sort(unique(d$source_id)), collapse = ";"), stringsAsFactors = FALSE)
}
q95 <- stats::qnorm(0.975)
new_sample <- function(r) sqrt(r$var_intercept + r$sd_source^2 + r$sd_residual^2)

# 1. Typical cell volume.
d1 <- used[used$model == "cell_volume", ]
f1 <- fit_lmm(log(y) ~ 1 + (1 | source_id), d1)
m1 <- model_row("cell_volume", f1, d1, "ln", "um3", NA_character_)
say("## Typical cell volume (`cell_volume`)")
say("")
say("- %d mean cell volumes of whole assemblages of %d sources (%s).", m1$n_values, m1$n_sources, counts(d1$source_id))
say("- ln volume: intercept %.3f (SE %.3f); SD between sources %.3f, within them %.3f. Median %.3f µm3 (95 %% CI %.3f-%.3f); a new sample of a new data set: 95 %% %.3f-%.3f µm3 (range of the data %.3f-%.3f).",
    m1$intercept, sqrt(m1$var_intercept), m1$sd_source, m1$sd_residual, exp(m1$intercept),
    exp(m1$intercept - q95 * sqrt(m1$var_intercept)), exp(m1$intercept + q95 * sqrt(m1$var_intercept)),
    exp(m1$intercept - q95 * new_sample(m1)), exp(m1$intercept + q95 * new_sample(m1)), m1$y_min, m1$y_max)
d1$image <- grepl("image", d1$sizing)
fi <- fit_lmm(log(y) ~ image + (1 | source_id), d1)
say("- Check: volumes by image analysis against manual sizing x%.2f (SE ln %.2f; %d and %d values); ecosystems: %s.",
    exp(lme4::fixef(fi)[[2]]), sqrt(stats::vcov(fi)[2, 2]), sum(d1$image), sum(!d1$image), counts(d1$ecosystem))
say("")

# 2. Carbon per cell from the cell volume.
d2 <- used[used$model == "carbon_volume", ]
f2 <- fit_lmm(log10(y) ~ log10(x) + (1 | source_id), d2)
m2 <- model_row("carbon_volume", f2, d2, "log10", "fg", "um3")
say("## Carbon per cell from the cell volume (`carbon_volume`)")
say("")
say("- %d pairs of %d sources (%s); habitats: %s.", m2$n_values, m2$n_sources, counts(d2$source_id), counts(d2$habitat))
say("- log10 C (fg) = %.3f + %.3f log10 V (µm3) (SE %.3f and %.3f, correlation %.2f); SD (log10) between sources %.3f, residual %.3f; volumes %.3f-%.3f µm3.",
    m2$intercept, m2$slope, sqrt(m2$var_intercept), sqrt(m2$var_slope),
    m2$cov_intercept_slope / sqrt(m2$var_intercept * m2$var_slope), m2$sd_source, m2$sd_residual, m2$x_min, m2$x_max)
fh <- fit_lmm(log10(y) ~ log10(x) + I(habitat == "freshwater") + (1 | source_id), d2)
say("- Check: freshwater against other waters x%.2f (SE log10 %.2f); not in the model.",
    10^lme4::fixef(fh)[[3]], sqrt(stats::vcov(fh)[3, 3]))
say("")

# 3. C:N and C:P.
d3 <- used[used$model == "c_to_n", ]
f3 <- fit_lmm(log(y) ~ 1 + (1 | source_id), d3)
m3 <- model_row("c_to_n", f3, d3, "ln", "mol_per_mol", NA_character_)
d4 <- used[used$model == "c_to_p", ]
f4 <- fit_lmm(log(y) ~ 1 + (1 | source_id), d4)
m4 <- model_row("c_to_p", f4, d4, "ln", "mol_per_mol", NA_character_)
say("## Molar C:N and C:P (`c_to_n`, `c_to_p`)")
say("")
for (r in list(list(m3, d3), list(m4, d4))) {
  m <- r[[1]]
  d <- r[[2]]
  say("- **%s**: %d samples of %d sources (%s); habitats: %s; ln ratio: intercept %.3f (SE %.3f); SD between sources %.3f, within them %.3f%s; median %.1f, a new sample of a new data set: 95 %% %.1f-%.1f.",
      m$model, m$n_values, m$n_sources, counts(d$source_id), counts(d$habitat),
      m$intercept, sqrt(m$var_intercept), m$sd_source, m$sd_residual, if (m$singular) " (singular fit)" else "",
      exp(m$intercept), exp(m$intercept - q95 * new_sample(m)), exp(m$intercept + q95 * new_sample(m)))
}
fh3 <- fit_lmm(log(y) ~ I(habitat == "freshwater") + (1 | source_id), d3)
fh4 <- fit_lmm(log(y) ~ I(habitat == "freshwater") + (1 | source_id), d4)
say("- Check: freshwater against other waters C:N x%.2f (SE ln %.2f), C:P x%.2f (SE ln %.2f); not in the models.",
    exp(lme4::fixef(fh3)[[2]]), sqrt(stats::vcov(fh3)[2, 2]), exp(lme4::fixef(fh4)[[2]]), sqrt(stats::vcov(fh4)[2, 2]))
with_bulk <- function(q) {
  r <- ratios[[q]]
  r <- r[use_source(r$source_id, reg) & (is.na(r$why) | grepl("^bulk fraction", r$why)), ]
  stats::setNames(exp(lme4::fixef(fit_lmm(log(y) ~ 1 + (1 | source_id), r))[[1]]), q)
}
say("- Check: with the bulk fraction of Chrzanowski et al. (1996) as well, the median C:N would be %.1f and the median C:P %.1f.",
    with_bulk("c_to_n"), with_bulk("c_to_p"))
say("")

# 4. A typical cell.
v_typ <- exp(m1$intercept)
c_typ <- 10^(m2$intercept + m2$slope * log10(v_typ))
say("## A typical cell")
say("")
say("- %.3f µm3 (wet mass %.0f fg at 1 g/cm3), %.1f fg C, %.2f fg N and %.3f fg P (medians, without the variation between samples).",
    v_typ, v_typ * 1000, c_typ, c_typ / exp(m3$intercept) * 14.007 / 12.011,
    c_typ / exp(m4$intercept) * 30.974 / 12.011)
sing <- c(m1$model, m2$model, m3$model, m4$model)[c(m1$singular, m2$singular, m3$singular, m4$singular)]
say("- Singular fits (SD between sources estimated as 0): %s.",
    if (length(sing)) paste(sing, collapse = ", ") else "none")

models <- rbind(m1, m2, m3, m4)
models$sources[models$model == "carbon_volume"] <-
  paste(sort(c(strsplit(models$sources[models$model == "carbon_volume"], ";")[[1]], "bratbak1984")), collapse = ";")
values <- values[, c("model", "source_id", "sample", "habitat", "ecosystem", "sizing", "x", "y", "use_in_model", "why")]
write.csv(values, file.path(out_dir, "prokaryote_values.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(models, file.path(out_dir, "prokaryote_models.csv"), row.names = FALSE, fileEncoding = "UTF-8")
writeLines(log_lines, file.path(out_dir, "prokaryote_log.md"), useBytes = TRUE)
cat(log_lines, sep = "\n")
