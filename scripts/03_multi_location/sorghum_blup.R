# Case 3, BLUP version: gen RANDOM -> predicted yield of each variety in a NEW environment
suppressMessages(library(lmerTest))
d <- read.csv("data/raw/omer.sorghum.csv")
for (v in c("env", "rep", "gen")) d[[v]] <- factor(d[[v]])

# %% Model: same as sorghum.R, but gen moved from fixed to random
mr <- lmer(yield ~ 1 + (1 | gen) + (1 | env/rep) + (1 | env:gen), data = d)
print(VarCorr(mr), comp = "Variance")

# %% Test: is sigma2_gen > 0?  (likelihood-ratio test per random term; halve p for variances)
print(ranova(mr))

# %% k (shrinkage = heritability), by hand from the variance components
s <- setNames(as.data.frame(VarCorr(mr))$vcov, as.data.frame(VarCorr(mr))$grp)
E <- 6; R <- 4
k <- s["gen"] / (s["gen"] + s["env:gen"] / E + s["Residual"] / (E * R))
cat(sprintf("\nk = %.3f\n", k))

# %% BLUE (raw variety mean) vs BLUP (mu + k * (mean - mu)), sorted by BLUP
mu   <- fixef(mr)[1]                                  # overall mean
blue <- tapply(d$yield, d$gen, mean)                  # raw mean per variety (balanced: = BLUE)
blup <- mu + ranef(mr)$gen[names(blue), 1]            # ranef = k * (mean - mu), already shrunk
out  <- data.frame(gen = names(blue), BLUE = round(blue), BLUP = round(blup))
print(out[order(-out$BLUP), ], row.names = FALSE)
