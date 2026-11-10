## 01_audit.R -----------------------------------------------------------------
## Find the values that were never measured.
##
## The file has no missing values, which for 299 routine clinical records is
## itself suspicious. Three columns contain a value repeated far more often than
## the rest of the column would allow, and each repeated value turns out to be a
## summary statistic of the column it sits in. Those are imputations.
##
## Two of them are harmless in kind (a single column mean). The third is not:
## serum creatinine was filled with the mean of the patient's own outcome group,
## so the outcome was written into a predictor before anyone fitted a model.

source(file.path("R", "00_setup.R"))

d <- flag_imputed(load_hf())
audit <- list()

## ---- 1. Overview --------------------------------------------------------------
message(sprintf("[1] %d patients, %d deaths (%.1f%%), follow-up %d to %d days.",
                nrow(d), sum(d$death), 100 * mean(d$death), min(d$time), max(d$time)))

## ---- 2. Heavily repeated values ------------------------------------------------
cont <- c("age", "creatinine_phosphokinase", "ejection_fraction", "platelets",
          "serum_creatinine", "serum_sodium")
reps <- do.call(rbind, lapply(cont, function(v) {
  tb <- sort(table(d[[v]]), decreasing = TRUE)
  data.frame(variable = v, top_value = names(tb)[1], top_count = as.integer(tb[1]),
             second_count = as.integer(tb[2]), distinct_values = length(tb))
}))
write_table(reps, "01_repeated_values.csv")

## ---- 3. Each suspect value against a summary of its own column -------------------
others_mean <- function(x, flag) mean(x[!flag])

plt_mean <- others_mean(d$platelets, d$imp_platelets)
cpk_mean <- mean(d$creatinine_phosphokinase)
cr_obs   <- !d$imp_creat
cr_surv  <- mean(d$serum_creatinine[cr_obs & d$death == 0])
cr_dead  <- mean(d$serum_creatinine[cr_obs & d$death == 1])

## Number of decimal places carried by each creatinine value.
n_dec <- function(x) nchar(sub("^[^.]*\\.?", "", format(x, scientific = FALSE,
                                                        drop0trailing = TRUE)))
cr_dec <- vapply(d$serum_creatinine, n_dec, integer(1))
two_dec_values <- sort(unique(d$serum_creatinine[cr_dec == 2]))

tab_imp <- function(flag) c(n = sum(flag), survived = sum(flag & d$death == 0),
                            died = sum(flag & d$death == 1))

evidence <- data.frame(
  variable = c("platelets", "creatinine_phosphokinase", "serum_creatinine",
               "serum_creatinine"),
  value    = c(IMP_PLATELETS, IMP_CPK, IMP_CREAT_SURV, IMP_CREAT_DEAD),
  rbind(tab_imp(d$imp_platelets), tab_imp(d$imp_cpk),
        tab_imp(d$serum_creatinine == IMP_CREAT_SURV),
        tab_imp(d$serum_creatinine == IMP_CREAT_DEAD)),
  matches = c(sprintf("mean of the other 274 values = %.4f", plt_mean),
              sprintf("column mean = %.2f", cpk_mean),
              sprintf("mean of observed values in survivors = %.4f", cr_surv),
              sprintf("mean of observed values in non-survivors = %.4f", cr_dead)),
  stringsAsFactors = FALSE)
write_table(evidence, "01_imputation_evidence.csv")

message(sprintf("[3] Platelets %.2f appears %d times; mean of the rest is %.4f.",
                IMP_PLATELETS, sum(d$imp_platelets), plt_mean))
message(sprintf("    CPK %d appears %d times; column mean %.2f.",
                IMP_CPK, sum(d$imp_cpk), cpk_mean))
message(sprintf("    Creatinine: only %s carry two decimals. 1.18 x %d (all survived), 1.83 x %d (all died).",
                paste(two_dec_values, collapse = ", "),
                sum(d$serum_creatinine == IMP_CREAT_SURV),
                sum(d$serum_creatinine == IMP_CREAT_DEAD)))
message(sprintf("    Observed creatinine means: survivors %.4f, non-survivors %.4f.", cr_surv, cr_dead))

## ---- 4. Is the creatinine imputation outcome-dependent? ---------------------------
## Exact test on the 19 imputed records: is the imputed value independent of
## the outcome? Under independence, a perfect split this clean is very unlikely.
ft <- fisher.test(table(d$serum_creatinine[d$imp_creat], d$death[d$imp_creat]))
audit$creat_fisher_p <- ft$p.value
message(sprintf("[4] Fisher exact test, imputed value vs outcome (n = %d): p = %.1e.",
                sum(d$imp_creat), ft$p.value))

## The same check for the two outcome-blind imputations, for contrast.
contrast <- data.frame(
  marker = c("platelets imputed", "CPK imputed", "creatinine imputed"),
  deaths_among_imputed = c(mean(d$death[d$imp_platelets]), mean(d$death[d$imp_cpk]),
                           mean(d$death[d$imp_creat])),
  deaths_among_observed = c(mean(d$death[!d$imp_platelets]), mean(d$death[!d$imp_cpk]),
                            mean(d$death[!d$imp_creat])),
  fisher_p_marker_vs_death = c(
    fisher.test(table(d$imp_platelets, d$death))$p.value,
    fisher.test(table(d$imp_cpk, d$death))$p.value,
    fisher.test(table(d$imp_creat, d$death))$p.value),
  fisher_p_value_vs_death = c(NA, NA, ft$p.value))
write_table(contrast, "01_imputation_vs_outcome.csv")

## ---- 5. Co-occurrence -------------------------------------------------------------
d$n_markers <- d$imp_platelets + d$imp_cpk + d$imp_creat
pattern <- as.data.frame(table(platelets = d$imp_platelets, cpk = d$imp_cpk,
                               creatinine = d$imp_creat))
pattern <- pattern[pattern$Freq > 0, ]
write_table(pattern, "01_imputation_patterns.csv")
message(sprintf("[5] %d records carry at least one marker; %d carry all three.",
                sum(d$n_markers > 0), sum(d$n_markers == 3)))

## Sodium travels with the creatinine imputations (137 with 1.18, 134 with 1.83)
## but 134 does not reproduce any obvious summary, so it is reported, not acted on.
sod <- table(creatinine = d$serum_creatinine[d$imp_creat], sodium = d$serum_sodium[d$imp_creat])
message("    Sodium among creatinine-imputed records:")
print(sod)

saveRDS(d, file.path(DIR_TAB, "hf_flagged.rds"))

## ---- Figure 1: creatinine by outcome, imputed values exposed -------------------------
open_png("01_creatinine_imputation.png", width = 1800, height = 1250)
set.seed(7)
grp <- d$death + 1
x <- grp + runif(nrow(d), -0.22, 0.22)
y <- log(d$serum_creatinine)
yt <- c(0.5, 0.75, 1, 1.5, 2, 3, 5, 9)
plot(NA, xlim = c(0.4, 2.6), ylim = log(c(0.48, 10)), axes = FALSE, xlab = "", ylab = "",
     main = "Serum creatinine was imputed with the mean of each patient's own outcome group")
abline(h = log(yt), col = COL_GRID, lwd = 0.8)
obs <- !d$imp_creat
points(x[obs], y[obs], pch = 16, cex = 0.8, col = alpha(COL_MUTED, 0.45))
imp_col <- ifelse(d$death == 1, COL_SECONDARY, COL_PRIMARY)
points(x[!obs], y[!obs], pch = 21, cex = 1.25, bg = imp_col[!obs], col = COL_INK, lwd = 0.6)
segments(0.72, log(cr_surv), 1.28, log(cr_surv), col = COL_PRIMARY, lwd = 1.6, lty = 2)
segments(1.72, log(cr_dead), 2.28, log(cr_dead), col = COL_SECONDARY, lwd = 1.6, lty = 2)
text(1.31, log(IMP_CREAT_SURV), sprintf("1.18 x %d\nall survived", sum(d$serum_creatinine == IMP_CREAT_SURV)),
     adj = 0, cex = 0.8, col = COL_PRIMARY)
text(2.31, log(IMP_CREAT_DEAD), sprintf("1.83 x %d\nall died", sum(d$serum_creatinine == IMP_CREAT_DEAD)),
     adj = 0, cex = 0.8, col = COL_SECONDARY)
axis_pair(xlab = "", ylab = "Serum creatinine, mg/dL (log scale)",
          xat = 1:2, xlabels = c(sprintf("Survived (n = %d)", sum(d$death == 0)),
                                 sprintf("Died (n = %d)", sum(d$death == 1))),
          yat = log(yt), ylabels = yt)
legend("topleft", bty = "n", cex = 0.8,
       legend = c("Measured value", "Imputed value", "Mean of measured values in group"),
       pch = c(16, 21, NA), lty = c(NA, NA, 2), pt.bg = c(NA, "white", NA),
       col = c(alpha(COL_MUTED, 0.6), COL_INK, COL_MUTED))
dev.off()

## ---- Figure 2: where the imputations sit -----------------------------------------------
open_png("02_imputation_map.png", width = 1800, height = 1000)
par(mar = c(4.2, 9.5, 3.0, 1.4))
o <- order(d$death, d$time)
rows <- list(
  "Platelets"  = d$imp_platelets[o],
  "CPK"        = d$imp_cpk[o],
  "Creatinine" = d$imp_creat[o],
  "Outcome"    = rep(TRUE, nrow(d)))
plot(NA, xlim = c(0.5, nrow(d) + 0.5), ylim = c(0.5, 4.5), axes = FALSE, xlab = "", ylab = "",
     main = "Imputed values by record (records sorted by outcome, then follow-up time)")
for (j in seq_along(rows)) {
  yy <- 5 - j
  if (names(rows)[j] == "Outcome") {
    col <- ifelse(d$death[o] == 1, COL_SECONDARY, COL_PRIMARY)
  } else {
    col <- ifelse(rows[[j]], COL_INK, alpha(COL_GRID, 0.6))
  }
  rect(seq_len(nrow(d)) - 0.5, yy - 0.38, seq_len(nrow(d)) + 0.5, yy + 0.38, col = col, border = NA)
}
axis(2, at = 4:1, labels = names(rows), tick = FALSE, col.axis = COL_INK)
nsurv <- sum(d$death == 0)
abline(v = nsurv + 0.5, col = COL_INK, lwd = 1)
mtext(c("Survived", "Died"), side = 1, line = 0.6, at = c(nsurv / 2, nsurv + sum(d$death) / 2),
      col = c(COL_PRIMARY, COL_SECONDARY), cex = 0.9)
mtext("Black tile = value judged to be imputed", side = 1, line = 2.2, cex = 0.8, col = COL_MUTED)
dev.off()

saveRDS(audit, file.path(DIR_TAB, "audit.rds"))
