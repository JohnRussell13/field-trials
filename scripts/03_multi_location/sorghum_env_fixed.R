# What happens to env:gen when env is fixed? Three models, same data.
suppressMessages(library(lmerTest))
d <- read.csv("data/raw/omer.sorghum.csv")
for (v in c("env", "rep", "gen")) d[[v]] <- factor(d[[v]])

cat("\n(1) env random, env:gen random (original)\n")
m1 <- lmer(yield ~ gen + (1 | env/rep) + (1 | env:gen), data = d)
print(anova(m1, ddf = "Kenward-Roger"))

cat("\n(2) env FIXED (soft choice), env:gen still random (envs still sampled)\n")
m2 <- lmer(yield ~ gen + env + (1 | env:rep) + (1 | env:gen), data = d)
print(anova(m2, ddf = "Kenward-Roger"))

cat("\n(3) env FIXED because claim = these 6 envs only: env:gen becomes a fixed treatment interaction\n")
m3 <- lmer(yield ~ gen * env + (1 | env:rep), data = d)
print(anova(m3, ddf = "Kenward-Roger"))
