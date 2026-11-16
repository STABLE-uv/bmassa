# Cross-validation of the plankton models (version 0.7.0; outside the check)
#
# The models of bacterioplankton (data-raw/prokaryotes.R: typical cell volume,
# carbon per cell from the cell volume, molar C:N and C:P) and those of the
# molar C:N and C:P of lake seston for phytoplankton (data-raw/seston.R)
# predict a new sample of a new data set. Each source is left out in turn:
# the model is fitted to the others as in those scripts (REML, random
# intercept of the source) and every value of the source left out is
# predicted as a new sample of a new source, with mean eta (the fixed part;
# for the carbon, at the volume of the sample) and variance v_total, the
# variance of the fixed part plus those between sources and between the
# samples of a source. All in natural logs: z = (ln y - eta) / sqrt(v_total);
# coverage of the 50, 90 and 95 % intervals, bias and median absolute error,
# by model and by source left out.
# Reads data-raw/derived/prokaryote_values.csv and seston_values.csv (the
# values used by the fits); writes dev/validation/plankton_cross_validation.csv
# (one row per value) and dev/validation/plankton_cross_validation.md.
# From the package root: Rscript dev/validation/plankton_cross_validation.R
# (package lme4; about a minute)

pv <- read.csv("data-raw/derived/prokaryote_values.csv", stringsAsFactors = FALSE, encoding = "UTF-8")
sv <- read.csv("data-raw/derived/seston_values.csv", stringsAsFactors = FALSE, encoding = "UTF-8")
pm_b <- read.csv("data-raw/derived/prokaryote_models.csv", stringsAsFactors = FALSE, encoding = "UTF-8")
pm_s <- read.csv("data-raw/derived/seston_models.csv", stringsAsFactors = FALSE, encoding = "UTF-8")
pv <- pv[pv$use_in_model, ]
sv <- sv[sv$use_in_model, ]
data <- rbind(
  data.frame(group = "bacterioplankton", model = pv$model, source = pv$source_id, x = pv$x, y = pv$y,
             stringsAsFactors = FALSE),
  data.frame(group = "phytoplankton", model = sv$model, source = as.character(sv$source), x = NA_real_,
             y = sv$y, stringsAsFactors = FALSE))
# The values are those of the fitted models.
n_fit <- c(stats::setNames(pm_b$n_values, paste("bacterioplankton", pm_b$model)),
           stats::setNames(pm_s$n_values, paste("phytoplankton", pm_s$model)))
n_dat <- table(paste(data$group, data$model))
stopifnot(setequal(names(n_fit), names(n_dat)), all(n_fit[names(n_dat)] == n_dat))

ctrl <- lme4::lmerControl(optimizer = "bobyqa")
ln10 <- log(10)
loso <- function(d) {
  allometry <- !all(is.na(d$x))
  out <- list()
  for (s in sort(unique(d$source))) {
    train <- d[d$source != s, ]
    test <- d[d$source == s, ]
    fit <- if (allometry) {
      lme4::lmer(log10(y) ~ log10(x) + (1 | source), data = train, REML = TRUE, control = ctrl)
    } else {
      lme4::lmer(log(y) ~ 1 + (1 | source), data = train, REML = TRUE, control = ctrl)
    }
    b <- lme4::fixef(fit)
    V <- as.matrix(stats::vcov(fit))
    vc <- as.data.frame(lme4::VarCorr(fit))
    v_new <- vc$vcov[vc$grp == "source"] + vc$vcov[vc$grp == "Residual"]
    if (allometry) {
      lx <- log10(test$x)
      eta <- ln10 * (b[[1]] + b[[2]] * lx)
      v_total <- ln10^2 * (V[1, 1] + lx^2 * V[2, 2] + 2 * lx * V[1, 2] + v_new)
    } else {
      eta <- rep(b[[1]], nrow(test))
      v_total <- rep(V[1, 1] + v_new, nrow(test))
    }
    out[[s]] <- data.frame(group = test$group, model = test$model, source = s, n_train_sources =
                             length(unique(train$source)), y = log(test$y), eta = eta,
                           v_total = v_total, singular = lme4::isSingular(fit),
                           stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
res <- do.call(rbind, lapply(split(data, list(data$group, data$model), drop = TRUE), loso))
rownames(res) <- NULL
res$z <- (res$y - res$eta) / sqrt(res$v_total)
write.csv(res, "dev/validation/plankton_cross_validation.csv", row.names = FALSE, fileEncoding = "UTF-8")

summ <- function(x) {
  data.frame(n = nrow(x), sources = length(unique(x$source)),
             cov50 = mean(abs(x$z) < stats::qnorm(0.75)), cov90 = mean(abs(x$z) < stats::qnorm(0.95)),
             cov95 = mean(abs(x$z) < stats::qnorm(0.975)), z_mean = mean(x$z), z_sd = stats::sd(x$z),
             bias = mean(x$y - x$eta), mdae = stats::median(abs(x$y - x$eta)),
             factor95 = stats::median(exp(stats::qnorm(0.975) * sqrt(x$v_total))),
             singular_fits = length(unique(x$source[x$singular])))
}
overall <- do.call(rbind, lapply(split(res, list(res$group, res$model), drop = TRUE), function(x)
  cbind(x[1, c("group", "model")], summ(x))))
by_source <- do.call(rbind, lapply(split(res, list(res$group, res$model, res$source), drop = TRUE),
                                   function(x) cbind(x[1, c("group", "model", "source")], summ(x))))
by_source <- by_source[order(by_source$group, by_source$model, by_source$cov95, by_source$source), ]
# The data sources of Limno-STOICH are numbers; the bacterioplankton models
# carry the identifiers of the registry.
fmt <- function(x) {
  for (j in c("cov50", "cov90", "cov95")) x[[j]] <- sprintf("%.0f %%", 100 * x[[j]])
  for (j in c("z_mean", "z_sd", "bias", "mdae")) x[[j]] <- sprintf("%.2f", x[[j]])
  x$factor95 <- sprintf("%.1f", x$factor95)
  x
}
md_table <- function(x) {
  c(paste0("| ", paste(names(x), collapse = " | "), " |"),
    paste0("|", paste(rep("---|", ncol(x)), collapse = "")),
    apply(x, 1, function(z) paste0("| ", paste(trimws(z), collapse = " | "), " |")))
}
bs <- by_source[by_source$cov95 < 0.9, c("group", "model", "source", "n", "cov95", "bias", "z_mean")]
bs$cov95 <- sprintf("%.0f %%", 100 * bs$cov95)
for (j in c("bias", "z_mean")) bs[[j]] <- sprintf("%.2f", bs[[j]])
lines <- c(
  paste0("# Cross-validation of the plankton models (version ",
         read.dcf("DESCRIPTION", fields = "Version")[1, 1], ")"), "",
  paste0("Generated by `dev/validation/plankton_cross_validation.R` on ", format(Sys.Date()), " (",
         R.version.string, "; *lme4* ", as.character(utils::packageVersion("lme4")), ")."), "",
  paste("Each source left out in turn; its values predicted as new samples of a new source by the",
        "model fitted to the other sources (REML, random intercept of the source), in natural logs.",
        "`cov50`, `cov90`, `cov95`: proportion of the values inside the 50, 90 and 95 % prediction",
        "intervals; `z_sd`: standard deviation of z (1 if the variance is well calibrated); `bias` and",
        "`mdae`: mean of ln y − η and median of |ln y − η|; `factor95`: median of the ×/÷ factor of",
        "the 95 % interval; `singular_fits`: fits without a source whose variance between sources",
        "was estimated as 0."), "",
  "## Overall", "", md_table(fmt(overall)), "",
  "## Sources with less than 90 % of their values inside the 95 % intervals", "",
  if (nrow(bs)) md_table(bs) else "None.", "")
writeLines(lines, "dev/validation/plankton_cross_validation.md", useBytes = TRUE)
cat(lines, sep = "\n")
