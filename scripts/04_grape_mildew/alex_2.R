# Case 4: downy mildew on grapes (hughes.grapes), your attempt
# Run from ~/field-trials:  Rscript scripts/04_grape_mildew/alex_grapes.R
suppressMessages({library(lmerTest); library(emmeans); library(glmmTMB)})
d <- read.csv("data/raw/hughes.grapes.csv")   # 270 rows, one per shoot
for (v in c("block", "trt", "vine", "shoot")) d[[v]] <- factor(d[[v]])



m <- glmmTMB(cbind(diseased, total - diseased) ~ trt + block + (1 | block:trt) + (1 | block:trt:vine),
                family = betabinomial, data = d)
print(pwpm(emmeans(m, ~ trt)))

cat("----- MODEL EFFICACY -----\n")
emm_r <- emmeans(m, ~ trt, type = "response")
print(contrast(emm_r, "trt.vs.ctrl", ref = 1))

# Abbott from the model: ratio of PROPORTIONS (not odds) -> regrid to log scale first
#   CI is built on log scale: log(ratio) +- Dunnett z_crit * SE, then exp -> asymmetric
rat <- confint(contrast(regrid(emm_r, transform = "log"), "trt.vs.ctrl", ref = 1))
print(rat)
eff <- data.frame(contrast = rat$contrast,
                  efficacy = round(100 * (1 - rat$ratio), 1),
                  lower    = round(100 * (1 - rat$asymp.UCL), 1),   # CI flips: 1 - upper
                  upper    = round(100 * (1 - rat$asymp.LCL), 1))
print(eff, row.names = FALSE)

cat("----- OVERDISPERSION -----\n")
p <- fitted(m); n <- d$total; phi <- sigma(m)
v <- n * p * (1 - p) * (1 + (n - 1) / (phi + 1))     # beta-binomial variance
sum(((d$diseased - n * p) / sqrt(v))^2) / df.residual(m)
