## 05_validation.R ------------------------------------------------------------
## How good is the honest model, honestly?
##
## Internal validation of the multiply-imputed Cox model by Harrell's bootstrap:
## refit on each bootstrap sample, measure discrimination on the bootstrap
## sample and on the original data, and subtract the average gap (the optimism)
## from the apparent performance. The calibration slope comes from the same
## loop: regress the original-data outcome on the bootstrap model's linear
## predictor. A slope below 1 means the model's predictions are too extreme and
## would need shrinking before use.
##
## The bootstrap runs inside each of several imputed datasets and the results
## are averaged, so the validation sees the imputation uncertainty too.

source(file.path("R", "00_setup.R"))

im <- readRDS(file.path(DIR_TAB, "imputations.rds"))
imps <- im$imps; f_cox <- im$f_cox

N_IMP <- 10
B     <- 200
set.seed(31)

one_imp <- function(x) {
  fit <- coxph(f_cox, data = x)
  app <- harrell_c(x$time, x$death, predict(fit, type = "lp"))
  opt <- slope <- numeric(B)
  for (b in seq_len(B)) {
    xb <- x[sample(nrow(x), replace = TRUE), ]
    fb <- coxph(f_cox, data = xb)
    c_boot <- harrell_c(xb$time, xb$death, predict(fb, type = "lp"))
    lp_o   <- predict(fb, newdata = x, type = "lp")
    c_orig <- harrell_c(x$time, x$death, lp_o)
    opt[b]   <- c_boot - c_orig
    slope[b] <- coef(coxph(Surv(time, death) ~ lp_o, data = cbind(x, lp_o = lp_o)))
  }
  c(apparent = app, optimism = mean(opt), corrected = app - mean(opt),
    slope = mean(slope))
}

val <- t(sapply(imps[seq_len(N_IMP)], one_imp))
summ <- colMeans(val)
val_tab <- data.frame(statistic = c("apparent Harrell's C", "optimism", "optimism-corrected Harrell's C",
                                    "bootstrap calibration slope"),
                      mean_over_imputations = summ,
                      min = apply(val, 2, min), max = apply(val, 2, max), row.names = NULL)
write_table(val_tab, "05_internal_validation.csv")
message(sprintf("[1] Cox model, %d imputations x %d bootstraps: apparent C %.3f, optimism %.3f, corrected C %.3f, calibration slope %.2f.",
                N_IMP, B, summ["apparent"], summ["optimism"], summ["corrected"], summ["slope"]))

## The same internal validation on the file as supplied, for comparison.
given_val <- one_imp(im$given)
message(sprintf("    As supplied: apparent C %.3f, corrected C %.3f, calibration slope %.2f.",
                given_val["apparent"], given_val["corrected"], given_val["slope"]))

## ---- The scoreboard -------------------------------------------------------------------
t2 <- read.csv(file.path(DIR_TAB, "02_cv_auc_time.csv"))
t3 <- read.csv(file.path(DIR_TAB, "03_cv_auc_creatinine.csv"))
board <- rbind(
  data.frame(setup = c("Follow-up time alone", "11 clinical variables + follow-up time"),
             metric = "CV AUC", estimate = t2$cv_auc[c(1, 3)], lo = t2$lo_2.5[c(1, 3)],
             hi = t2$hi_97.5[c(1, 3)], leak = "follow-up time"),
  data.frame(setup = c("Creatinine + EF, as supplied", "11 clinical variables, as supplied"),
             metric = "CV AUC", estimate = t3$cv_auc[c(1, 3)], lo = t3$lo_2.5[c(1, 3)],
             hi = t3$hi_97.5[c(1, 3)], leak = "creatinine imputation"),
  data.frame(setup = c("Creatinine + EF, imputation blinded", "11 clinical variables, imputation blinded"),
             metric = "CV AUC", estimate = t3$cv_auc[c(2, 4)], lo = t3$lo_2.5[c(2, 4)],
             hi = t3$hi_97.5[c(2, 4)], leak = "none"),
  data.frame(setup = "Cox model, multiple imputation", metric = "Harrell's C, optimism-corrected",
             estimate = summ["corrected"], lo = min(val[, "corrected"]), hi = max(val[, "corrected"]),
             leak = "none"))
rownames(board) <- NULL
write_table(board, "05_scoreboard.csv")

saveRDS(list(val = val_tab, given = given_val, board = board), file.path(DIR_TAB, "validation.rds"))

## ---- Figure 7: the scoreboard --------------------------------------------------------------
open_png("07_scoreboard.png", width = 1800, height = 1100)
par(mar = c(4.4, 19, 3.0, 1.4))
o <- rev(seq_len(nrow(board)))
lc <- c("follow-up time" = COL_SECONDARY, "creatinine imputation" = COL_TERTIARY,
        "none" = COL_PRIMARY)
plot(NA, xlim = c(0.65, 0.92), ylim = c(0.5, nrow(board) + 0.5), axes = FALSE, xlab = "", ylab = "",
     main = "Apparent skill, by what the model was allowed to see")
abline(v = seq(0.65, 0.9, 0.05), col = COL_GRID, lwd = 0.8)
yy <- seq_len(nrow(board))
segments(board$lo[o], yy, board$hi[o], yy, col = lc[board$leak[o]], lwd = 2)
points(board$estimate[o], yy, pch = ifelse(board$metric[o] == "CV AUC", 16, 18),
       cex = ifelse(board$metric[o] == "CV AUC", 1.3, 1.8), col = lc[board$leak[o]])
text(board$estimate[o], yy + 0.3, fmt(board$estimate[o]), cex = 0.75, col = COL_INK)
axis(1, at = seq(0.65, 0.9, 0.05), col = COL_GRID, col.ticks = COL_GRID)
axis(2, at = yy, labels = board$setup[o], tick = FALSE, col.axis = COL_INK)
title(xlab = "Circle: cross-validated AUC, death yes/no.   Diamond: Harrell's C, time to death.")
legend("bottomright", bty = "n", cex = 0.8, title = "Leak present", title.adj = 0,
       legend = c("Follow-up time", "Outcome-dependent imputation", "Neither"),
       col = lc, lwd = 2, pch = 16)
dev.off()
