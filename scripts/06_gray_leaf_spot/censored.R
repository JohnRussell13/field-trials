# Case 5: censored model. A zero means "true severity below what the eye sees" (< 1%), not exactly 0.
suppressMessages({library(lme4); library(glmmTMB); library(MCMCglmm)})
d <- read.csv("data/raw/acorsi.grayleafspot.csv")
d$y0 <- ifelse(d$y <= 0.001, 0, d$y)            # undo the 0.0001 hack: no disease = 0
for (v in c("gen", "env", "rep")) d[[v]] <- factor(d[[v]])

# %% (2) Censored, on the logit scale.
# Each plot gives an INTERVAL for its true logit severity:
#   diseased plot (y = 20%):  [logit(0.2), logit(0.2)]   -> observed exactly
#   zero plot:                (-Inf, logit(0.01)]        -> only "below 1%" is known
limit <- qlogis(0.01)                           # detection limit = lowest class (1%): an ASSUMPTION
d$lo <- ifelse(d$y0 == 0, -Inf,  qlogis(d$y0))
d$hi <- ifelse(d$y0 == 0, limit, qlogis(d$y0))

# MCMCglmm = Bayesian mixed models fitted by MCMC (Markov chain Monte Carlo: draws many
# plausible parameter sets; the estimate is their average). family "cengaussian" = censored normal.
# Response = cbind(lower, upper). Priors: weak (parameter-expanded) on each variance.
pG <- list(V = 1, nu = 1, alpha.mu = 0, alpha.V = 1000)
prior <- list(R = list(V = 1, nu = 0.002), G = list(G1 = pG, G2 = pG, G3 = pG, G4 = pG))
set.seed(1)
mc <- MCMCglmm(cbind(lo, hi) ~ 1, random = ~ gen + env + env:rep + env:gen,
               family = "cengaussian", data = d, prior = prior, pr = TRUE,
               nitt = 30000, burnin = 5000, thin = 25, verbose = FALSE)
cat("\n== Censored: SDs (posterior mean of each variance, then sqrt) ==\n")
print(round(sqrt(colMeans(mc$VCV)), 3))

# %% Naive comparison: the 0.0001 hack, logit(y) + gaussian on ALL plots
mn <- lmer(qlogis(pmax(y, 1e-4)) ~ (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen), data = d)
cat("\n== Naive (zeros = 0.0001, logit, gaussian): SDs ==\n"); print(VarCorr(mn))

# %% Do they rank genotypes the same way?
gb_n <- ranef(mn)$gen[, 1];      names(gb_n) <- rownames(ranef(mn)$gen)
sol  <- colMeans(mc$Sol)                         # posterior means; gen effects are named "gen.G01" ...
gb_c <- sol[grep("^gen\\.", names(sol))]; names(gb_c) <- sub("^gen\\.", "", names(gb_c))
g <- data.frame(censored = gb_c, naive = gb_n[names(gb_c)])
cat("\n== Spearman correlations of genotype rankings ==\n"); print(round(cor(g, method = "spearman"), 3))
cat("\n== 5 most resistant (censored) ==\n"); print(round(head(g[order(g$censored), ], 5), 2))

# %% MCMC check: effective sample size per variance (want a few hundred+; 1000 draws were kept)
cat("\n== Effective sample size of the censored variances ==\n"); print(round(effectiveSize(mc$VCV)))
