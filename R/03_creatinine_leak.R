## 03_creatinine_leak.R -------------------------------------------------------
## How much does the outcome-dependent creatinine imputation flatter a model?
##
## Only 19 of 299 records are affected, so the honest expectation is a small
## effect on whole-sample discrimination and a large one on those 19 records.
## Both are measured. The comparison model is the two-variable logistic model
## (serum creatinine and ejection fraction) that this dataset is best known for,
## plus the full eleven-variable model.
##
## The repair has to be outcome-blind and has to happen inside each training
## fold: the 19 values are set to missing and refilled with the median of the
## observed creatinine in that fold's training data, for both training and test
## records. Nothing about a test record's outcome reaches its predictor.

source(file.path("R", "00_setup.R"))

d <- readRDS(file.path(DIR_TAB, "hf_flagged.rds"))

base_vars <- c("age", "anaemia", "creatinine_phosphokinase", "diabetes",
               "ejection_fraction", "high_blood_pressure", "platelets",
               "serum_creatinine", "serum_sodium", "sex", "smoking")
f_two  <- death ~ serum_creatinine + ejection_fraction
f_full <- as.formula(paste("death ~", paste(base_vars, collapse = " + ")))

blind_prep <- function(tr, te) {
  fill <- median(tr$serum_creatinine[!tr$imp_creat])
  tr$serum_creatinine[tr$imp_creat] <- fill
  te$serum_creatinine[te$imp_creat] <- fill
  list(train = tr, test = te)
}

cv <- rbind(
  "creatinine + EF, as supplied"            = cv_auc(d, f_two),
  "creatinine + EF, imputation blinded"     = cv_auc(d, f_two,  prep = blind_prep),
  "11 clinical variables, as supplied"      = cv_auc(d, f_full),
  "11 clinical variables, imputation blinded" = cv_auc(d, f_full, prep = blind_prep))
cv_tab <- data.frame(model = rownames(cv), cv_auc = cv[, "mean"],
                     lo_2.5 = cv[, "lo"], hi_97.5 = cv[, "hi"], row.names = NULL)
write_table(cv_tab, "03_cv_auc_creatinine.csv")
for (i in seq_len(nrow(cv_tab)))
  message(sprintf("[1] %-44s CV AUC %.3f", cv_tab$model[i], cv_tab$cv_auc[i]))

## ---- Where the leak bites: the 19 records themselves -------------------------------
## Fit the two-variable model on everything and look at how the 19 imputed
## records are ranked, as supplied and after blinding.
fit_given <- glm(f_two, data = d, family = binomial)
db <- d; db$serum_creatinine[db$imp_creat] <- median(d$serum_creatinine[!d$imp_creat])
fit_blind <- glm(f_two, data = db, family = binomial)

i19 <- d$imp_creat
auc19_given <- auc(predict(fit_given)[i19], d$death[i19])
auc19_blind <- auc(predict(fit_blind, newdata = db)[i19], d$death[i19])
message(sprintf("[2] Among the 19 imputed records: AUC %.3f as supplied, %.3f blinded.",
                auc19_given, auc19_blind))

coef_tab <- data.frame(
  data = c("as supplied", "imputation blinded"),
  or_per_1mgdl_creatinine = exp(c(coef(fit_given)["serum_creatinine"],
                                  coef(fit_blind)["serum_creatinine"])),
  or_per_5pt_ejection_fraction = exp(5 * c(coef(fit_given)["ejection_fraction"],
                                           coef(fit_blind)["ejection_fraction"])),
  auc_among_19_imputed = c(auc19_given, auc19_blind))
write_table(coef_tab, "03_two_variable_model.csv")

## ---- What a leak of this kind can do at scale ---------------------------------------
## The effect here is bounded by the 6% of records affected. The same mechanism
## applied to a larger share of records is simulated by drawing records at
## random, setting their creatinine to their own outcome group's mean, and
## re-estimating cross-validated AUC. This turns "small here" into a statement
## about the mechanism rather than about this one file.
set.seed(99)
obs <- d[!d$imp_creat, ]
gm  <- tapply(obs$serum_creatinine, obs$death, mean)
shares <- c(0, 0.05, 0.10, 0.20, 0.30, 0.50)
sim <- do.call(rbind, lapply(shares, function(s) {
  vals <- replicate(20, {
    x <- obs
    k <- sample(nrow(x), round(s * nrow(x)))
    x$serum_creatinine[k] <- gm[as.character(x$death[k])]
    cv_auc(x, f_two, K = 10, reps = 5, seed = sample.int(1e6, 1))["mean"]
  })
  data.frame(share_imputed = s, cv_auc = mean(vals),
             lo = unname(quantile(vals, 0.1)), hi = unname(quantile(vals, 0.9)))
}))
write_table(sim, "03_leak_dose_response.csv")
message("[3] Outcome-dependent imputation, dose-response on the two-variable model:")
for (i in seq_len(nrow(sim)))
  message(sprintf("    %3.0f%% of records imputed by outcome group: CV AUC %.3f",
                  100 * sim$share_imputed[i], sim$cv_auc[i]))

saveRDS(list(cv = cv_tab, coef = coef_tab, sim = sim), file.path(DIR_TAB, "creatinine.rds"))

## ---- Figure 5: dose-response -----------------------------------------------------------
open_png("05_leak_dose_response.png", width = 1800, height = 1150)
plot(NA, xlim = c(0, 0.52), ylim = c(0.65, 0.9), axes = FALSE, xlab = "", ylab = "",
     main = "Outcome-group mean imputation inflates AUC in proportion to how much is imputed")
grid_behind()
polygon(c(sim$share_imputed, rev(sim$share_imputed)), c(sim$lo, rev(sim$hi)),
        col = alpha(COL_SECONDARY, 0.18), border = NA)
lines(sim$share_imputed, sim$cv_auc, col = COL_SECONDARY, lwd = 2.2, type = "b", pch = 16)
here <- mean(d$imp_creat)
abline(v = here, col = COL_INK, lty = 3)
text(here + 0.008, 0.885, sprintf("this file: %.1f%% of records", 100 * here), adj = 0,
     cex = 0.8, col = COL_INK)
abline(h = sim$cv_auc[1], col = COL_PRIMARY, lty = 2)
text(0.51, sim$cv_auc[1] - 0.01, "no leak (measured records only)", adj = 1,
     cex = 0.8, col = COL_PRIMARY)
legend("bottomright", inset = c(0.01, 0.02), bty = "n", cex = 0.8, fill = alpha(COL_SECONDARY, 0.18),
       border = NA, legend = "middle 80% of 20 simulated leaks")
axis_pair(xlab = "Share of records whose creatinine is replaced by its outcome-group mean",
          ylab = "Cross-validated AUC, creatinine + ejection fraction",
          xat = shares, xlabels = paste0(100 * shares, "%"))
dev.off()
