## 04_survival_model.R --------------------------------------------------------
## The analysis the data actually supports: time to death, with censoring
## handled as censoring, and with the suspected imputations treated as what
## they are, missing values.
##
## WHY OUTCOME INFORMATION BELONGS IN THE IMPUTATION MODEL, AND THE FILE IS STILL WRONG
##
## It is tempting to conclude that the original sin was letting the outcome near
## the imputation. It was not. A proper imputation model for a survival analysis
## should include the event indicator and the Nelson-Aalen cumulative hazard
## (White and Royston, 2009); leaving them out biases the covariate's hazard
## ratio towards the null. What went wrong in the file is that the outcome was
## used deterministically: every imputed survivor got exactly the survivor mean,
## with no draw from the conditional distribution and no between-imputation
## variance. That manufactures certainty, and the certainty is about the outcome.
##
## So the imputation below does use the outcome, but stochastically, by chained
## Bayesian linear regression with parameter and residual draws, repeated M times
## and pooled with Rubin's rules. It is written out in full rather than called
## from a package so that each step is visible.

source(file.path("R", "00_setup.R"))

d <- readRDS(file.path(DIR_TAB, "hf_flagged.rds"))

## ---- Analysis scale -------------------------------------------------------------
to_model <- function(x) data.frame(
  time = x$time, death = x$death,
  age10    = x$age / 10,
  ef5      = x$ejection_fraction / 5,
  log2_cr  = log2(x$serum_creatinine),
  na5      = x$serum_sodium / 5,
  anaemia  = x$anaemia,
  hbp      = x$high_blood_pressure,
  log2_cpk = log2(x$creatinine_phosphokinase),
  plt100   = x$platelets / 1e5,
  male     = x$sex,
  smoking  = x$smoking,
  diabetes = x$diabetes)

COVARS <- c("age10", "ef5", "log2_cr", "na5", "anaemia", "hbp", "log2_cpk",
            "plt100", "male", "smoking", "diabetes")
LABELS <- c(age10 = "Age, per 10 years", ef5 = "Ejection fraction, per 5 points",
            log2_cr = "Serum creatinine, per doubling", na5 = "Serum sodium, per 5 mEq/L",
            anaemia = "Anaemia", hbp = "High blood pressure",
            log2_cpk = "CPK, per doubling", plt100 = "Platelets, per 100,000/mL",
            male = "Male sex", smoking = "Smoking", diabetes = "Diabetes")
f_cox <- as.formula(paste("Surv(time, death) ~", paste(COVARS, collapse = " + ")))

given <- to_model(d)

## Suspected imputations become missing.
m0 <- given
m0$log2_cr[d$imp_creat]      <- NA
m0$log2_cpk[d$imp_cpk]       <- NA
m0$plt100[d$imp_platelets]   <- NA
miss <- c("log2_cr", "log2_cpk", "plt100")
message(sprintf("[1] Set to missing: creatinine %d, CPK %d, platelets %d; complete cases %d of %d.",
                sum(is.na(m0$log2_cr)), sum(is.na(m0$log2_cpk)), sum(is.na(m0$plt100)),
                sum(complete.cases(m0)), nrow(m0)))

## Nelson-Aalen cumulative hazard at each patient's own time.
na_fit <- survfit(Surv(time, death) ~ 1, data = m0, ctype = 1)
H <- stepfun(na_fit$time, c(0, na_fit$cumhaz))
m0$H <- H(m0$time)

## ---- Chained Bayesian linear-regression imputation --------------------------------
draw_lm <- function(y, X, obs) {
  Xo <- X[obs, , drop = FALSE]; yo <- y[obs]
  fit <- lm.fit(Xo, yo)
  df  <- nrow(Xo) - ncol(Xo)
  s2  <- sum(fit$residuals^2) / df
  s2_star <- s2 * df / rchisq(1, df)
  XtX_inv <- chol2inv(qr.R(fit$qr))
  b_star  <- mvrnorm(1, fit$coefficients, s2_star * XtX_inv)
  X[!obs, , drop = FALSE] %*% b_star + rnorm(sum(!obs), 0, sqrt(s2_star))
}

impute_once <- function(dat, iters = 15) {
  x <- dat
  R <- lapply(miss, function(v) !is.na(dat[[v]])); names(R) <- miss
  for (v in miss) x[[v]][!R[[v]]] <- mean(x[[v]], na.rm = TRUE)
  for (it in seq_len(iters)) for (v in miss) {
    preds <- c(setdiff(COVARS, v), "death", "H")
    X <- cbind(1, as.matrix(x[, preds]))
    x[[v]][!R[[v]]] <- draw_lm(x[[v]], X, R[[v]])
  }
  x$H <- NULL
  x
}

M <- 40
set.seed(2015)
imps <- lapply(seq_len(M), function(i) impute_once(m0))
saveRDS(list(imps = imps, given = given, f_cox = f_cox, covars = COVARS, labels = LABELS),
        file.path(DIR_TAB, "imputations.rds"))

## Sanity: imputed creatinine should look like measured creatinine, not like
## two spikes.
imp_cr <- unlist(lapply(imps, function(x) 2^x$log2_cr[d$imp_creat]))
message(sprintf("    Imputed creatinine across %d imputations: median %.2f, IQR %.2f-%.2f, %d distinct values.",
                M, median(imp_cr), quantile(imp_cr, 0.25), quantile(imp_cr, 0.75),
                length(unique(round(imp_cr, 4)))))

## ---- Rubin's rules -------------------------------------------------------------------
pool <- function(fits) {
  Q <- sapply(fits, coef); U <- lapply(fits, vcov)
  qbar <- rowMeans(Q)
  ubar <- Reduce(`+`, U) / length(fits)
  b    <- apply(Q, 1, var)
  tvar <- diag(ubar) + (1 + 1 / length(fits)) * b
  r    <- (1 + 1 / length(fits)) * b / diag(ubar)
  dfr  <- (length(fits) - 1) * (1 + 1 / r)^2
  se   <- sqrt(tvar)
  data.frame(term = names(qbar), est = qbar, se = se,
             lo = qbar - qt(0.975, dfr) * se, hi = qbar + qt(0.975, dfr) * se,
             p = 2 * pt(-abs(qbar / se), dfr),
             fmi = (r + 2 / (dfr + 3)) / (r + 1), row.names = NULL)
}

fit_given <- coxph(f_cox, data = given)
fit_cc    <- coxph(f_cox, data = m0[complete.cases(m0), ])
fits_mi   <- lapply(imps, function(x) coxph(f_cox, data = x, model = TRUE))
pooled    <- pool(fits_mi)

tidy <- function(fit, label) {
  s <- summary(fit)$coefficients; ci <- confint(fit)
  data.frame(term = rownames(s), est = s[, "coef"], se = s[, "se(coef)"],
             lo = ci[, 1], hi = ci[, 2], p = s[, "Pr(>|z|)"], fmi = NA, row.names = NULL,
             analysis = label)
}
pooled$analysis <- sprintf("multiple imputation (M = %d)", M)
hr <- rbind(tidy(fit_given, "as supplied"),
            tidy(fit_cc, sprintf("complete cases (n = %d)", fit_cc$n)),
            pooled)
hr$label <- LABELS[hr$term]
hr$HR <- exp(hr$est); hr$HR_lo <- exp(hr$lo); hr$HR_hi <- exp(hr$hi)
write_table(hr[, c("analysis", "term", "label", "HR", "HR_lo", "HR_hi", "p", "fmi")],
            "04_cox_hazard_ratios.csv")

message("[2] Hazard ratios (95% CI):")
for (tm in COVARS) {
  r <- hr[hr$term == tm, ]
  message(sprintf("    %-34s given %s   cc %s   MI %s", LABELS[tm],
                  sprintf("%.2f (%.2f-%.2f)", r$HR[1], r$HR_lo[1], r$HR_hi[1]),
                  sprintf("%.2f (%.2f-%.2f)", r$HR[2], r$HR_lo[2], r$HR_hi[2]),
                  sprintf("%.2f (%.2f-%.2f)", r$HR[3], r$HR_lo[3], r$HR_hi[3])))
}

## ---- Proportional hazards ---------------------------------------------------------------
## Checked on every imputed dataset; the share of imputations rejecting at 5% is
## reported along with the median p-value, so one lucky imputation cannot decide it.
zph_p <- sapply(fits_mi, function(f) cox.zph(f, transform = "km")$table[, "p"])
zph_tab <- data.frame(term = rownames(zph_p), label = c(LABELS, GLOBAL = "Global test")[rownames(zph_p)],
                      median_p = apply(zph_p, 1, median),
                      share_p_below_0.05 = rowMeans(zph_p < 0.05), row.names = NULL)
write_table(zph_tab, "04_proportional_hazards.csv")
message("[3] Proportional hazards (Schoenfeld residuals, KM time scale), median p across imputations:")
for (i in seq_len(nrow(zph_tab)))
  message(sprintf("    %-34s %.3f  (rejected in %3.0f%% of imputations)",
                  zph_tab$label[i], zph_tab$median_p[i], 100 * zph_tab$share_p_below_0.05[i]))

## Ejection fraction as a time-varying effect, following up the PH diagnostic.
## Split at day 30 and let the EF coefficient differ before and after.
tv <- lapply(imps, function(x) {
  x$id <- seq_len(nrow(x))
  s <- survSplit(Surv(time, death) ~ ., data = x, cut = 30, episode = "period")
  s$ef5_early <- s$ef5 * (s$period == 1); s$ef5_late <- s$ef5 * (s$period == 2)
  coxph(as.formula(paste("Surv(tstart, time, death) ~",
                         paste(c(setdiff(COVARS, "ef5"), "ef5_early", "ef5_late"), collapse = " + "))),
        data = s)
})
tvp <- pool(tv)
tvp <- tvp[tvp$term %in% c("ef5_early", "ef5_late"), ]
tvp$HR <- exp(tvp$est); tvp$HR_lo <- exp(tvp$lo); tvp$HR_hi <- exp(tvp$hi)
tvp$period <- c("days 0-30", "after day 30")
write_table(tvp[, c("period", "HR", "HR_lo", "HR_hi", "p")], "04_ejection_fraction_by_period.csv")
message(sprintf("[4] EF HR per 5 points: days 0-30 %.2f (%.2f-%.2f); after day 30 %.2f (%.2f-%.2f).",
                tvp$HR[1], tvp$HR_lo[1], tvp$HR_hi[1], tvp$HR[2], tvp$HR_lo[2], tvp$HR_hi[2]))

## ---- Figure 6: hazard ratios under three treatments of the imputations ----------------------
open_png("06_hazard_ratios.png", width = 1800, height = 1350)
par(mar = c(4.4, 15.5, 3.0, 1.4))
ord <- rev(COVARS)
an <- unique(hr$analysis)
cols <- c(COL_SECONDARY, COL_MUTED, COL_PRIMARY)
off <- c(0.22, 0, -0.22)
xl <- log(c(0.35, 4))
plot(NA, xlim = xl, ylim = c(-0.2, length(ord) + 0.5), axes = FALSE, xlab = "", ylab = "",
     main = "Cox model hazard ratios: as supplied, complete cases, multiple imputation")
xt <- c(0.5, 0.75, 1, 1.5, 2, 3)
segments(log(xt), 0.5, log(xt), length(ord) + 0.5, col = COL_GRID, lwd = 0.8)
segments(0, 0.5, 0, length(ord) + 0.5, col = COL_INK, lwd = 1)
for (k in seq_along(an)) {
  r <- hr[hr$analysis == an[k], ]
  r <- r[match(ord, r$term), ]
  yy <- seq_along(ord) + off[k]
  segments(pmax(log(r$HR_lo), xl[1]), yy, pmin(log(r$HR_hi), xl[2]), yy, col = cols[k], lwd = 1.6)
  points(log(r$HR), yy, pch = c(15, 17, 16)[k], col = cols[k], cex = 1)
}
axis(1, at = log(xt), labels = xt, col = COL_GRID, col.ticks = COL_GRID)
axis(2, at = seq_along(ord), labels = LABELS[ord], tick = FALSE, col.axis = COL_INK)
title(xlab = "Hazard ratio (log scale)")
legend(x = mean(xl), y = 0.05, xjust = 0.5, yjust = 0.5, horiz = TRUE, bty = "n", cex = 0.8,
       legend = an, col = cols, pch = c(15, 17, 16), lwd = 1.6,
       text.width = strwidth(an, cex = 0.8) * 1.08, x.intersp = 0.6, seg.len = 1.2)
dev.off()

saveRDS(list(hr = hr, zph = zph_tab, tv = tvp, M = M), file.path(DIR_TAB, "cox.rds"))
