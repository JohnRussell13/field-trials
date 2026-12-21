# Case 5: ordered beta. One model on [0, 1]: exact zeros are part of the scale (plain beta needs (0, 1)).
suppressMessages({library(lme4); library(glmmTMB)})
d <- read.csv("data/raw/acorsi.grayleafspot.csv")
d$y0 <- ifelse(d$y <= 0.001, 0, d$y)            # undo the 0.0001 hack: no disease = 0
for (v in c("gen", "env", "rep")) d[[v]] <- factor(d[[v]])

# %% (1) Ordered beta (glmmTMB family ordbeta): y may be exactly 0 or 1
mo <- glmmTMB(y0 ~ (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen),
              family = ordbeta(), data = d)
cat("\n== Ordered beta: SDs (logit scale) ==\n"); print(VarCorr(mo))


# %% Genotype ranking
g <- ranef(mo)$cond$gen
cat("\n== 5 most resistant ==\n"); print(round(head(g[order(g[, 1]), , drop = FALSE], 5), 2))
