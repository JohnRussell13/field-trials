# Berkson, dating version: "the attractive ones are never nice".
# 1000 people you met. True looks and niceness are UNRELATED (cor 0).
# Stage 1 (first meeting): one noisy rating of looks and of niceness, for EVERYONE.
# Selection: you date someone only if looks1 + nice1 > 1.5 (good-looking OR nice enough).
# Stage 2 (dating): 3 more noisy ratings of each, only for the people you dated.
suppressMessages(library(lme4))
set.seed(1)
n <- 1000
looks <- rnorm(n); nice <- rnorm(n)                    # true values, cor 0
s1 <- data.frame(person = 1:n, stage = 1,
                 looks = looks + rnorm(n), nice = nice + rnorm(n))
dated <- s1$person[s1$looks + s1$nice > 1.5]
s2 <- do.call(rbind, lapply(1:3, function(k) data.frame(person = dated, stage = 2,
                 looks = looks[dated] + rnorm(length(dated)),
                 nice  = nice[dated]  + rnorm(length(dated)))))
cat("met:", n, " dated:", length(dated), "\n")

# long format: one row per (person, trait, rating)
long <- function(d) rbind(data.frame(person = d$person, stage = d$stage, trait = "looks", y = d$looks),
                          data.frame(person = d$person, stage = d$stage, trait = "nice",  y = d$nice))
# (0 + trait | person) = each person gets a true looks AND a true niceness; lmer estimates their correlation
fit <- function(d) {
  m <- lmer(y ~ trait + (0 + trait | person), data = long(d))
  attr(VarCorr(m)$person, "correlation")[1, 2]
}
cat("cor(true looks, true niceness) estimated from:\n")
cat("  stage 2 only (people you dated):  ", round(fit(s2), 2), "\n")
cat("  stage 1 + stage 2 together:       ", round(fit(rbind(s1, s2)), 2), "\n")
