# Case 5 summary: fit every model once, compare genotype rankings (BLUPs, negative = less disease).
suppressMessages({library(lme4); library(glmmTMB); library(MCMCglmm); library(ordinal)})
d <- read.csv("data/raw/acorsi.grayleafspot.csv")
for (v in c("gen", "env", "rep")) d[[v]] <- factor(d[[v]])
d$y0 <- ifelse(d$y <= 0.001, 0, d$y)
d$yd <- as.integer(d$y0 > 0)
d$ys <- factor(ifelse(d$y0 == 0, 0, d$y0), ordered = TRUE)
p <- subset(d, yd == 1); p$ly <- qlogis(p$y)
R <- "(1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen)"
fm <- function(lhs) as.formula(paste(lhs, "~", R))
gen_blup <- function(re) setNames(re[, 1], rownames(re))

b <- list()
b$hurdle1_binom <- gen_blup(ranef(glmer(fm("yd"), family = binomial, data = d))$gen)
b$hurdle2_beta  <- gen_blup(ranef(glmmTMB(fm("y"), family = beta_family(), data = p))$cond$gen)
b$hurdle2_logit <- gen_blup(ranef(lmer(fm("ly"), data = p))$gen)
b$ordbeta       <- gen_blup(ranef(glmmTMB(fm("y0"), family = ordbeta(), data = d))$cond$gen)
b$naive_1e4     <- gen_blup(ranef(lmer(fm("qlogis(pmax(y, 1e-4))"), data = d))$gen)
b$clmm          <- gen_blup(ranef(clmm(fm("ys"), data = d))$gen)
d$lo <- ifelse(d$y0 == 0, -Inf, qlogis(d$y0)); d$hi <- ifelse(d$y0 == 0, qlogis(0.01), qlogis(d$y0))
pG <- list(V = 1, nu = 1, alpha.mu = 0, alpha.V = 1000)
set.seed(1)
mc <- MCMCglmm(cbind(lo, hi) ~ 1, random = ~ gen + env + env:rep + env:gen, family = "cengaussian",
               data = d, pr = TRUE, verbose = FALSE, nitt = 30000, burnin = 5000, thin = 25,
               prior = list(R = list(V = 1, nu = 0.002), G = list(G1 = pG, G2 = pG, G3 = pG, G4 = pG)))
s <- colMeans(mc$Sol); s <- s[grep("^gen\\.", names(s))]; names(s) <- sub("^gen\\.", "", names(s))
b$censored <- s

g <- as.data.frame(lapply(b, function(x) x[levels(d$gen)]), row.names = levels(d$gen))
cat("== Spearman correlation of genotype rankings ==\n"); print(round(cor(g, method = "spearman"), 2))
cat("\n== Top 5 (most resistant) per model ==\n")
print(sapply(g, function(x) rownames(g)[order(x)][1:5]))
