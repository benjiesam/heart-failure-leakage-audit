## 02_followup_leak.R ---------------------------------------------------------
## The `time` column is not a clinical measurement. It is the number of days a
## patient was followed, and follow-up ended either at death or at censoring.
## A patient who died on day 10 has time = 10 because they died on day 10.
##
## Used as a predictor of DEATH_EVENT it therefore predicts the outcome with the
## outcome. This script measures how much apparent skill that buys, and then
## looks at the second problem hiding in the same column: a binary DEATH_EVENT
## treats every censored patient as a survivor, however briefly they were seen.

source(file.path("R", "00_setup.R"))

d <- readRDS(file.path(DIR_TAB, "hf_flagged.rds"))
res <- list()

## ---- 1. What the column looks like ------------------------------------------------
q_dead <- quantile(d$time[d$death == 1], c(0.25, 0.5, 0.75))
q_cens <- quantile(d$time[d$death == 0], c(0.25, 0.5, 0.75))
message(sprintf("[1] Median follow-up: deaths %.1f days (IQR %.1f-%.1f), censored %.1f days (IQR %.1f-%.1f).",
                q_dead[2], q_dead[1], q_dead[3], q_cens[2], q_cens[1], q_cens[3]))

## Reverse Kaplan-Meier: the conventional estimate of potential follow-up.
rkm <- survfit(Surv(time, 1 - death) ~ 1, data = d)
res$median_followup_reverse_km <- unname(summary(rkm)$table["median"])
message(sprintf("    Reverse Kaplan-Meier median follow-up: %d days.", res$median_followup_reverse_km))

## ---- 2. How much skill does `time` lend? ---------------------------------------------
## Repeated stratified 10-fold cross-validation, 50 repeats. Logistic models on
## DEATH_EVENT, the way this file is usually used.
base_vars <- c("age", "anaemia", "creatinine_phosphokinase", "diabetes",
               "ejection_fraction", "high_blood_pressure", "platelets",
               "serum_creatinine", "serum_sodium", "sex", "smoking")
f_time  <- death ~ time
f_base  <- as.formula(paste("death ~", paste(base_vars, collapse = " + ")))
f_both  <- as.formula(paste("death ~", paste(c(base_vars, "time"), collapse = " + ")))

cv <- rbind(
  "follow-up time only"                  = cv_auc(d, f_time),
  "11 clinical variables"                = cv_auc(d, f_base),
  "11 clinical variables + follow-up time" = cv_auc(d, f_both))
cv_tab <- data.frame(model = rownames(cv), cv_auc = cv[, "mean"],
                     lo_2.5 = cv[, "lo"], hi_97.5 = cv[, "hi"], row.names = NULL)
write_table(cv_tab, "02_cv_auc_time.csv")
for (i in seq_len(nrow(cv_tab)))
  message(sprintf("[2] %-40s CV AUC %.3f", cv_tab$model[i], cv_tab$cv_auc[i]))

## The coefficient that gets misread as a finding.
fit_both <- glm(f_both, data = d, family = binomial)
or_time_30 <- exp(30 * coef(fit_both)["time"])
res$or_per_30_days <- unname(or_time_30)
message(sprintf("    In the full model, each extra 30 days of follow-up 'cuts the odds of death' by a factor of %.2f.",
                or_time_30))

## ---- 3. Censored is not survived -------------------------------------------------------
## Under the Kaplan-Meier estimate, a patient censored on day c who was still
## alive then would have died by the end of follow-up (day tau) with probability
## 1 - S(tau) / S(c). Summing that over the censored patients estimates how many
## of the file's "survivors" are deaths that follow-up did not last long enough
## to see.
km  <- survfit(Surv(time, death) ~ 1, data = d)
S   <- stepfun(km$time, c(1, km$surv))
tau <- max(d$time)
cens <- d$time[d$death == 0]
p_hidden <- 1 - S(tau) / S(cens)
res$hidden_deaths <- sum(p_hidden)
res$censored_before_90 <- sum(cens < 90)
res$km_surv_tau <- S(tau)
res$km_surv_90 <- S(90); res$km_surv_180 <- S(180)

message(sprintf("[3] %d of %d censored patients were followed for under 90 days.",
                sum(cens < 90), length(cens)))
message(sprintf("    KM survival: %.3f at 90 days, %.3f at 180 days, %.3f at %d days.",
                S(90), S(180), S(tau), tau))
message(sprintf("    Expected deaths hidden among the %d 'survivors' had all been followed to day %d: %.1f.",
                length(cens), tau, sum(p_hidden)))
message(sprintf("    The binary label records %d deaths; the KM estimate of cumulative mortality implies %.1f.",
                sum(d$death), nrow(d) * (1 - S(tau))))

surv_tab <- data.frame(
  quantity = c("deaths recorded", "censored ('survived')", "censored before day 90",
               "KM survival at 90 days", "KM survival at 180 days",
               sprintf("KM survival at %d days", tau),
               "expected unseen deaths among censored",
               "reverse-KM median follow-up (days)"),
  value = c(sum(d$death), length(cens), sum(cens < 90), S(90), S(180), S(tau),
            sum(p_hidden), res$median_followup_reverse_km))
write_table(surv_tab, "02_censoring_summary.csv")

saveRDS(res, file.path(DIR_TAB, "followup.rds"))

## ---- Figure 3: follow-up time by outcome -------------------------------------------------
open_png("03_followup_by_outcome.png", width = 1800, height = 1100)
par(mar = c(4.4, 8.2, 3.0, 1.4))
set.seed(11)
yy <- ifelse(d$death == 1, 1, 2) + runif(nrow(d), -0.25, 0.25)
plot(NA, xlim = c(0, 290), ylim = c(0.5, 2.6), axes = FALSE, xlab = "", ylab = "",
     main = "Deaths end follow-up early, so follow-up time 'predicts' death")
abline(v = seq(0, 280, 40), col = COL_GRID, lwd = 0.8)
cols <- ifelse(d$death == 1, COL_SECONDARY, COL_PRIMARY)
points(d$time, yy, pch = 16, cex = 0.85, col = alpha(cols, 0.75))
segments(q_dead[2], 0.62, q_dead[2], 1.38, col = COL_INK, lwd = 2)
segments(q_cens[2], 1.62, q_cens[2], 2.38, col = COL_INK, lwd = 2)
text(q_dead[2], 0.55, sprintf("median %d days", round(q_dead[2])), cex = 0.8, col = COL_INK)
text(q_cens[2], 2.47, sprintf("median %d days", round(q_cens[2])), cex = 0.8, col = COL_INK)
rect(0, 1.62, 90, 2.38, border = COL_INK, lty = 3)
text(45, 2.47, sprintf("%d censored before day 90,\nlabelled 'survived'", sum(cens < 90)),
     cex = 0.75, col = COL_MUTED)
axis(1, at = seq(0, 280, 40), col = COL_GRID, col.ticks = COL_GRID)
axis(2, at = 1:2, labels = c("Died", "Censored\n('survived')"), tick = FALSE,
     col.axis = COL_INK)
title(xlab = "Follow-up time recorded in the `time` column (days)")
dev.off()

## ---- Figure 4: Kaplan-Meier with the binary view overlaid --------------------------------------
open_png("04_kaplan_meier.png", width = 1800, height = 1150)
par(mar = c(6.2, 4.6, 3.0, 1.4))
at <- seq(0, 280, 40)
plot(NA, xlim = c(0, 290), ylim = c(0.4, 1), axes = FALSE, xlab = "", ylab = "",
     main = "Survival after admission with heart failure (Kaplan-Meier, 95% CI)")
grid_behind()
lines(km$time, km$upper, type = "s", col = alpha(COL_PRIMARY, 0.45), lty = 3)
lines(km$time, km$lower, type = "s", col = alpha(COL_PRIMARY, 0.45), lty = 3)
lines(km, conf.int = FALSE, col = COL_PRIMARY, lwd = 2, mark.time = TRUE, mark = "|", cex = 0.6)
abline(h = 1 - mean(d$death), col = COL_SECONDARY, lty = 2, lwd = 1.6)
text(4, 1 - mean(d$death) - 0.028, adj = 0, col = COL_SECONDARY, cex = 0.8,
     sprintf("Binary label: %.1f%% 'survived'", 100 * (1 - mean(d$death))))
text(tau, S(tau) - 0.04, sprintf("KM at day %d: %.1f%%", tau, 100 * S(tau)), adj = 1,
     col = COL_PRIMARY, cex = 0.8)
axis_pair(xlab = "Days since start of follow-up", ylab = "Probability alive", xat = at)
nr <- summary(km, times = at, extend = TRUE)$n.risk
mtext("At risk", side = 1, line = 4.0, at = -28, adj = 0, cex = 0.75, col = COL_MUTED)
mtext(nr, side = 1, line = 4.0, at = at, cex = 0.75, col = COL_MUTED)
dev.off()
