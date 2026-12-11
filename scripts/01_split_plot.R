# Same analysis as 01_split_plot.py, in R.
# Run from the repo root: Rscript scripts/01_split_plot.R
suppressMessages(library(lmerTest))     # lme4 + correct df and p-values for mixed models

d <- read.csv("data/raw/yates.oats.csv")
d$nitro <- factor(d$nitro)              # categorical, like C(nitro) in Python
d$patch <- interaction(d$block, d$gen)  # 18 main plots (block + variety)
contrasts(d$nitro) <- contr.sum(4)      # same as C(nitro, Sum) in Python

# 1. Naive: every cell independent (Python: smf.ols + anova_lm)
m_ols <- lm(yield ~ block + gen * nitro, data = d)
cat("\n--- OLS (wrong for gen) ---\n"); print(anova(m_ols))

# 2. Split-plot: patch as a random effect (Python: smf.mixedlm(..., groups="patch"))
m_mm <- lmer(yield ~ block + gen * nitro + (1 | patch), data = d)
cat("\n--- Mixed model, Kenward-Roger df ---\n"); print(anova(m_mm, ddf = "Kenward-Roger"))

# 3. Variance components (Python: mm.cov_re.iloc[0,0], mm.scale)
vc <- as.data.frame(VarCorr(m_mm))
s2_w <- vc$vcov[vc$grp == "patch"]; s2_e <- vc$vcov[vc$grp == "Residual"]
cat(sprintf("\npatch variance = %.1f, residual variance = %.1f\n", s2_w, s2_e))

# 4. Cohen's d, variety pairs, total SD of one cell
sd_tot <- sqrt(s2_w + s2_e)
g <- tapply(d$yield, d$gen, mean)
cat(sprintf("Marvellous - Victory: d = %.2f\n", (g["Marvellous"] - g["Victory"]) / sd_tot))
cat(sprintf("GoldenRain - Victory: d = %.2f\n", (g["GoldenRain"] - g["Victory"]) / sd_tot))
