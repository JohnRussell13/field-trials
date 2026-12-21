# Case 5: gray leaf spot on maize. 9 farms (env) x 2 blocks (rep) x 36 genotypes, one plot each.
# y = proportion of leaf area diseased. 41% of plots have no disease (stored as 0.0001).
# Hurdle (two-part) model:
#   part 1: diseased yes/no, all plots          -> binomial glmer
#   part 2: how much, diseased plots only       -> (a) beta glmmTMB, (b) logit(y) + gaussian lmer
suppressMessages({library(lmerTest); library(glmmTMB)})
d <- read.csv("data/raw/acorsi.grayleafspot.csv")
d$yd <- as.integer(d$y > 0.001)          # 1 = diseased
p <- subset(d, y > 0.001)                # diseased plots only (382 rows)
p$ly <- qlogis(p$y)                      # logit(y); qlogis = quantile fn of the logistic distribution

# %% Part 1: diseased yes/no
m1  <- glmer(yd ~ (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen), family = binomial, data = d)
m10 <- update(m1, . ~ . - (1 | gen))
cat("\n== Part 1 (binomial): LRT for gen ==\n"); print(anova(m10, m1))

# %% Part 2a: beta on the diseased plots
mb  <- glmmTMB(y ~ (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen), family = beta_family(), data = p)
mb0 <- update(mb, . ~ . - (1 | gen))
cat("\n== Part 2a (beta): LRT for gen ==\n"); print(anova(mb0, mb))

# %% Part 2b: logit(y) + gaussian. Three ways to test gen:
ml  <- lmer(ly ~ (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen), data = p)
ml0 <- update(ml, . ~ . - (1 | gen))
cat("\n== Part 2b (logit): anova(ml0, ml), default = refits both with ML ==\n"); print(anova(ml0, ml))
cat("\n== Part 2b (logit): anova(..., refit = FALSE) = keeps REML ==\n");      print(anova(ml0, ml, refit = FALSE))
cat("\n== Part 2b (logit): ranova (REML LRT per random term) ==\n");           print(ranova(ml))

# %% Comparing the two part-2 models
# VarCorr(m) = variance components: a list with one entry per random term.
#   attr(x, "stddev") pulls the SD out of each entry; sapply does that for every term.
#   glmmTMB keeps them under $cond (the conditional model).
sd_of <- function(vc) sapply(vc, function(x) attr(x, "stddev"))
sdb <- sd_of(VarCorr(mb)$cond)
sdl <- sd_of(VarCorr(ml))
terms <- names(sdl)
cat("\n== SDs on the logit scale ==\n")
print(round(data.frame(beta = sdb[terms], logit = sdl[terms], row.names = sub("\\..*", "", terms)), 3))
cat("logit residual SD =", round(sigma(ml), 3), "\n")
cat("beta precision phi =", round(sigma(mb), 2), " (beta has no residual SD)\n")

# ranef(m) = BLUPs: one deviation per level of each random term. $gen = the genotype table.
rb <- ranef(mb)$cond$gen                    # glmmTMB: $cond again
rl <- ranef(ml)$gen
g  <- data.frame(gen = rownames(rl), logit = rl[, 1], beta = rb[rownames(rl), 1])
cat("\n== Genotype BLUPs (logit scale), 5 most resistant by logit model ==\n")
print(head(g[order(g$logit), ], 5), row.names = FALSE)
cat("correlation of the two BLUP rankings (Spearman):",
    round(cor(g$logit, g$beta, method = "spearman"), 3), "\n")
