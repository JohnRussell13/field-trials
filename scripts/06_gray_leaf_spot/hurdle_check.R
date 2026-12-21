# Is "hurdle part 1 and part 2 rank genotypes differently" (real data: Spearman ~0.71) real biology,
# or would we see it even if ONE process drives both infection and severity?
# Check: simulate data from the fitted ordered-beta model (one genotype effect for everything),
# refit both hurdle parts on each simulated dataset, record the part1-part2 ranking correlation.
suppressMessages({library(lme4); library(glmmTMB)})
d <- read.csv("data/raw/acorsi.grayleafspot.csv")
for (v in c("gen", "env", "rep")) d[[v]] <- factor(d[[v]])
d$y0 <- ifelse(d$y <= 0.001, 0, d$y)
R <- "(1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen)"
fm <- function(lhs) as.formula(paste(lhs, "~", R))

hurdle_cor <- function(y) {
  s <- d; s$y0 <- y; s$yd <- as.integer(y > 0)
  b1 <- ranef(glmer(fm("yd"), family = binomial, data = s))$gen
  p  <- subset(s, yd == 1)
  b2 <- ranef(glmmTMB(fm("y0"), family = beta_family(), data = p))$cond$gen
  cor(b1[levels(d$gen), 1], b2[levels(d$gen), 1], method = "spearman")
}
cat("real data: part1 vs part2 Spearman =", round(hurdle_cor(d$y0), 2), "\n")

mo <- glmmTMB(fm("y0"), family = ordbeta(), data = d)        # ONE process
set.seed(1)
sims <- simulate(mo, nsim = 40)                                # new data, random effects redrawn
r <- suppressMessages(suppressWarnings(sapply(sims, hurdle_cor)))
cat("simulated (one process): median", round(median(r), 2),
    " 90% range", paste(round(quantile(r, c(.05, .95)), 2), collapse = " to "), "\n")
cat("share of simulations with correlation <= real:", mean(r <= hurdle_cor(d$y0)), "\n")
