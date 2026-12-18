# Case 3: omer.sorghum, 6 env (2 loc x 3 yr) x 4 rep x 18 gen, RCBD in each env
suppressMessages({library(lmerTest); library(emmeans)})
d <- read.csv("data/raw/omer.sorghum.csv")
for (v in c("env", "rep", "gen")) d[[v]] <- factor(d[[v]])

m <- lmer(yield ~ gen + (1 | env/rep) + (1 | env:gen), data = d)

print(VarCorr(m), comp = "Variance")                    # variance components
print(anova(m, ddf = "Kenward-Roger"))                  # F test for gen, KR df

emm <- emmeans(m, ~ gen)
print(pwpm(emm))
# print(summary(pairs(emm)))                         # one pair, to see SE and df
