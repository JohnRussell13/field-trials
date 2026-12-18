# Run from the repo root: Rscript scripts/02_latin_square/alex_scratch.R
library(emmeans)

d <- read.csv("data/raw/goulden.latin.csv")
for (v in c("row", "col", "trt")) d[[v]] <- factor(d[[v]])   # categories, not numbers

m <- lm(yield ~ row + col + trt, data = d)
print(anova(m))
cat("MS_resid =", sigma(m)^2, "  t_crit =", qt(0.975, df.residual(m)), "\n")

emm <- emmeans(m, ~ trt)
# print(emm)                                          # means + CI
# print(pairs(emm, adjust = "none"))                  # 10 plain t-tests (LSD)
# print(pairs(emm))                                   # Tukey
print(contrast(emm, "trt.vs.ctrl", ref = "E"))      # Dunnett vs E
pwpm(emm)
