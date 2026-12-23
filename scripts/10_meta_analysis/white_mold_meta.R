# Case 9: random-effects meta-analysis of the yield-incidence slope, 35 white-mold trials
# Run from the repo root: Rscript scripts/10_meta_analysis/white_mold_meta.R
suppressMessages({library(metafor); library(lme4)})
d <- read.csv("data/raw/lehner.soybeanmold.csv")
d$study <- factor(d$study)

# %% 1. Naive: one regression over all 382 rows (mixes between- and within-trial)
naive <- lm(yield ~ mold, data = d)
cat("== Naive pooled slope (kg/ha per 1% incidence)\n"); print(round(coef(summary(naive))[2, ], 3))

# %% 2. Stage 1: one slope per trial, with its SE
per <- do.call(rbind, lapply(split(d, d$study), function(s) {
  f <- lm(yield ~ mold, data = s)
  data.frame(study = s$study[1], n = nrow(s), b = coef(f)[2], se = coef(summary(f))[2, 2],
             inc_check = s$mold[s$trt == "T01"], yld_check = s$yield[s$trt == "T01"],
             region = s$region[1], year = s$year[1], elev = s$elev[1])
}))
cat("\n== Per-trial slopes: summary\n"); print(summary(per$b))
cat("Trials with slope > 0:", sum(per$b > 0), "of", nrow(per), "\n")

# %% 3. Stage 2: random-effects model b_i = mu + u_i + e_i, u ~ N(0, tau^2), e ~ N(0, se_i^2)
re <- rma(yi = b, sei = se, data = per, method = "REML")
print(re)
cat("\n== mu with 95% CI and 95% prediction interval (where a NEW trial's true slope falls)\n")
print(predict(re))

# Fixed-effect (tau = 0) for comparison: weights 1/se^2 instead of 1/(se^2 + tau^2)
fe <- rma(yi = b, sei = se, data = per, method = "FE")
cat(sprintf("\nFixed-effect mu = %.2f (SE %.2f) vs random-effects mu = %.2f (SE %.2f)\n",
            coef(fe), fe$se, coef(re), re$se))

# %% 4. Moderators: does a trial feature explain tau^2?
cat("\n== Moderators (QM test, and share of tau^2 explained)\n")
for (m in c("inc_check", "yld_check", "region", "factor(year)", "elev")) {
  r <- rma(yi = b, sei = se, mods = as.formula(paste("~", m)), data = per, method = "REML")
  cat(sprintf("%-14s QM p = %.3f   tau2 %.0f -> %.0f   R2 = %5.1f%%\n",
              m, r$QMp, re$tau2, r$tau2, r$R2))
}
r_inc <- rma(yi = b, sei = se, mods = ~ inc_check, data = per, method = "REML")
cat("\n== Slope vs check incidence\n"); print(round(coef(summary(r_inc)), 3))
r_yld <- rma(yi = b, sei = se, mods = ~ yld_check, data = per, method = "REML")
cat("\n== Slope vs check yield\n"); print(round(coef(summary(r_yld)), 3))

# %% 5. One-stage check: the same question as one mixed model on all rows
# yield in t/ha so intercept and slope SDs are on similar scales (kg/ha did not converge cleanly)
one <- lmer(I(yield / 1000) ~ mold + (mold | study), data = d)
cat("\n== One-stage lmer(yield_t ~ mold + (mold | study)); x1000 = kg/ha\n")
cs <- coef(summary(one)); cs[, 1:2] <- cs[, 1:2] * 1000; print(round(cs, 2)); print(VarCorr(one), comp = "Std.Dev.")

# %% 6. Figures
dir.create("figures", showWarnings = FALSE)
png("figures/10_meta_lines.png", width = 1100, height = 520, res = 120)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
plot(d$mold, d$yield, pch = 16, cex = .5, col = "grey60",
     xlab = "Incidence (%)", ylab = "Yield (kg/ha)", main = "Per-trial lines vs naive (red)")
for (s in split(d, d$study)) { f <- lm(yield ~ mold, s); lines(range(s$mold), predict(f, data.frame(mold = range(s$mold))), col = "steelblue") }
abline(naive, col = "firebrick", lwd = 3)
plot(per$inc_check, per$b, pch = 16, ylim = range(per$b - 2*per$se, per$b + 2*per$se),
     xlab = "Check incidence (%)", ylab = "Slope (kg/ha per 1%)", main = "Slope vs disease pressure")
arrows(per$inc_check, per$b - 1.96*per$se, per$inc_check, per$b + 1.96*per$se, angle = 90, code = 3, length = .02, col = "grey50")
abline(h = coef(re), lty = 2); abline(h = 0, col = "grey80")
xs <- seq(min(per$inc_check), max(per$inc_check), length = 50)
lines(xs, predict(r_inc, newmods = xs)$pred, col = "firebrick", lwd = 2)
dev.off()
png("figures/10_meta_forest.png", width = 800, height = 1000, res = 120)
forest(re, slab = per$study, order = "obs", xlab = "Slope (kg/ha per 1% incidence)", header = "Trial")
dev.off()

# %% 7. Does the line bend within trials? (would explain flatter slopes as saturation)
suppressMessages(library(mgcv))
q1 <- lmer(I(yield/1000) ~ mold + (mold | study), data = d, REML = FALSE)
q2 <- update(q1, . ~ . + I(mold^2))               # c > 0 = flattens at high incidence
cat("\n== Quadratic term (LRT)\n"); print(anova(q1, q2))
g <- gam(yield ~ s(mold) + s(study, bs = "re") + s(mold, study, bs = "re"), data = d, method = "REML")
cat("\n== GAM smooth of incidence (edf ~ 1 = straight)\n"); print(summary(g)$s.table[1, , drop = FALSE])
d$res <- resid(lm(yield ~ study * mold, d))        # leftovers after each trial's own straight line
png("figures/10_meta_curvature.png", width = 800, height = 550, res = 120)
plot(d$mold, d$res, pch = 16, cex = .6, col = "grey50", xlab = "Incidence (%)",
     ylab = "Yield minus own trial line (kg/ha)", main = "Leftovers after each trial straight line")
abline(h = 0); lines(lowess(d$mold, d$res, f = .5), col = "firebrick", lwd = 2)
dev.off()
