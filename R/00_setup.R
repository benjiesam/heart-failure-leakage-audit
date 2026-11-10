## 00_setup.R -----------------------------------------------------------------
## Paths, plotting defaults, the data loader and small helpers shared by the
## analysis scripts.
##
## Dependencies: base R plus `survival`, `splines` and `MASS`, all of which ship
## with every R installation. No CRAN downloads.

suppressPackageStartupMessages({
  library(survival)
  library(splines)
  library(MASS)
})

ROOT <- normalizePath(".", mustWork = TRUE)
if (!dir.exists(file.path(ROOT, "R")))
  stop("Run this from the project root, the directory that contains R/ and data/.")

DATA_RAW <- file.path(ROOT, "data", "raw")
DIR_FIG  <- file.path(ROOT, "outputs", "figures")
DIR_TAB  <- file.path(ROOT, "outputs", "tables")
for (d in c(DIR_FIG, DIR_TAB)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## Colour slots, shared with the author's other repositories. Three categorical
## hues checked for colour-vision-deficiency separation; grey carries context.
COL_PRIMARY   <- "#2a78d6"   # blue    : survivors / honest analysis
COL_SECONDARY <- "#eb6834"   # orange  : deaths / leaked analysis
COL_TERTIARY  <- "#1baf7a"   # aqua    : third series
COL_INK       <- "#0b0b0b"
COL_MUTED     <- "#52514e"
COL_GRID      <- "#dedcd5"
COL_SURFACE   <- "#fcfcfb"

alpha <- function(col, a) adjustcolor(col, alpha.f = a)

open_png <- function(file, width = 1800, height = 1200, res = 180) {
  png(file.path(DIR_FIG, file), width = width, height = height, res = res,
      bg = COL_SURFACE)
  par(mar = c(4.2, 4.6, 3.0, 1.4), mgp = c(2.6, 0.6, 0), tcl = -0.25,
      col.axis = COL_MUTED, col.lab = COL_INK, col.main = COL_INK,
      family = "sans", cex.main = 1.05, font.main = 1, las = 1)
  invisible(NULL)
}

grid_behind <- function(h = TRUE, v = FALSE) {
  if (h) abline(h = axTicks(2), col = COL_GRID, lwd = 0.8)
  if (v) abline(v = axTicks(1), col = COL_GRID, lwd = 0.8)
}

axis_pair <- function(xlab = NULL, ylab = NULL, xat = NULL, xlabels = TRUE,
                      yat = NULL, ylabels = TRUE) {
  if (is.null(xat)) axis(1, col = COL_GRID, col.ticks = COL_GRID, lwd = 0.8)
  else axis(1, at = xat, labels = xlabels, col = COL_GRID, col.ticks = COL_GRID, lwd = 0.8)
  if (is.null(yat)) axis(2, col = COL_GRID, col.ticks = COL_GRID, lwd = 0.8)
  else axis(2, at = yat, labels = ylabels, col = COL_GRID, col.ticks = COL_GRID, lwd = 0.8)
  title(xlab = xlab, ylab = ylab)
}

write_table <- function(x, file) {
  path <- file.path(DIR_TAB, file)
  write.csv(x, path, row.names = FALSE)
  message("  wrote ", file, " (", nrow(x), " rows)")
  invisible(path)
}

## ---- Data --------------------------------------------------------------------

load_hf <- function() {
  d <- read.csv(file.path(DATA_RAW, "heart_failure_clinical_records_dataset.csv"))
  stopifnot(nrow(d) == 299, ncol(d) == 13, !anyNA(d))
  names(d)[names(d) == "DEATH_EVENT"] <- "death"
  d$id <- seq_len(nrow(d))
  d
}

## The suspected imputation markers, established in 01_audit.R.
## Platelets: 263358.03 is the mean of the other 274 values to the cent.
## CPK: 582 is the column mean rounded to an integer.
## Creatinine: 1.18 and 1.83 are the survivor and non-survivor means of the
## observed values, truncated to two decimals; no other creatinine value except
## one 0.75 carries two decimals.
IMP_PLATELETS  <- 263358.03
IMP_CPK        <- 582
IMP_CREAT_SURV <- 1.18
IMP_CREAT_DEAD <- 1.83

flag_imputed <- function(d) {
  d$imp_platelets <- d$platelets == IMP_PLATELETS
  d$imp_cpk       <- d$creatinine_phosphokinase == IMP_CPK
  d$imp_creat     <- d$serum_creatinine %in% c(IMP_CREAT_SURV, IMP_CREAT_DEAD)
  d
}

## ---- Metrics -----------------------------------------------------------------

## AUC as the Mann-Whitney probability that a random case outscores a random
## non-case, ties counted as one half.
auc <- function(score, y) {
  r <- rank(score)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

## Harrell's C for a Cox linear predictor (higher = higher risk).
harrell_c <- function(time, status, lp) {
  unname(concordance(Surv(time, status) ~ lp, reverse = TRUE)$concordance)
}

## Repeated stratified K-fold cross-validated AUC for a logistic model.
## `prep` is applied inside each fold to the training and test data, so any
## fold-dependent preprocessing (for example re-imputation) cannot see the test
## outcomes.
cv_auc <- function(d, formula, K = 10, reps = 50, seed = 2015, prep = NULL) {
  set.seed(seed)
  out <- numeric(reps)
  y <- d$death
  for (r in seq_len(reps)) {
    fold <- integer(nrow(d))
    for (cls in 0:1) {
      idx <- which(y == cls)
      fold[idx] <- sample(rep_len(seq_len(K), length(idx)))
    }
    pred <- numeric(nrow(d))
    for (k in seq_len(K)) {
      tr <- d[fold != k, ]; te <- d[fold == k, ]
      if (!is.null(prep)) { pp <- prep(tr, te); tr <- pp$train; te <- pp$test }
      fit <- suppressWarnings(glm(formula, data = tr, family = binomial))
      pred[fold == k] <- predict(fit, newdata = te, type = "link")
    }
    out[r] <- auc(pred, y)
  }
  c(mean = mean(out), lo = unname(quantile(out, 0.025)), hi = unname(quantile(out, 0.975)))
}

fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
