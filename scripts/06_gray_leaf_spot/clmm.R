# Case 5: ordinal model. y is not a measured %, it is one of 9 visual classes
# (0, 1, 10, 20, 30, 40, 60, 80, 95 %). Treat it as an ordered factor: order known, distances not.
# clmm = cumulative link mixed model (package ordinal). Logit link: one latent "disease" scale,
# cut into 9 classes by 8 thresholds; genotype effects shift a plot along that scale.
suppressMessages(library(ordinal))
d <- read.csv("data/raw/acorsi.grayleafspot.csv")
d$y[d$y == 0] <- 0.0001                          # the stray 0 = same "no disease" class
d$ys <- factor(d$y, ordered = TRUE)              # 9 ordered classes
for (v in c("gen", "env", "rep")) d[[v]] <- factor(d[[v]])
print(table(d$ys))

mc  <- clmm(ys ~ 1 + (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen), data = d)
print(summary(mc))                               # SDs on the latent logit scale + 8 thresholds

# LRT for gen (ML; halve p for a variance)
mc0 <- clmm(ys ~ 1 + (1 | env) + (1 | env:rep) + (1 | env:gen), data = d)
# anova(mc0, mc) fails for clmm here ("Unable to evaluate models"), so the LRT by hand:
lrt <- as.numeric(2 * (logLik(mc) - logLik(mc0)))
cat("\nLRT gen: chisq =", round(lrt, 1), " df = 1  p (halved) =", signif(pchisq(lrt, 1, lower.tail = FALSE) / 2, 2), "\n")
# Scale note: in a logit clmm the plot noise is FIXED at the logistic variance pi^2/3 (SD 1.81),
# so SDs are bigger than in the other models; compare RATIOS (e.g. gen/env:gen), not raw SDs.

g <- ranef(mc)$gen                               # BLUPs; negative = less disease
cat("\n== 5 most resistant ==\n"); print(round(head(g[order(g[, 1]), , drop = FALSE], 5), 2))
