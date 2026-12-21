# Case 4: downy mildew on grapes (hughes.grapes), your attempt
# Run from ~/field-trials:  Rscript scripts/04_grape_mildew/alex_grapes.R
suppressMessages({library(lmerTest); library(emmeans)})
d <- read.csv("data/raw/hughes.grapes.csv")   # 270 rows, one per shoot
for (v in c("block", "trt", "vine", "shoot")) d[[v]] <- factor(d[[v]])

print(head(d))

cat("----- BAD VERSION -----\n")
d$ratio <- d$diseased / d$total
m <- lmer(ratio ~ trt + block + (1 | block:trt) + (1 | block:trt:vine), data = d)
r  <- residuals(m)
em <- summary(emmeans(m, ~ trt))                # CI per treatment from the model
tab <- data.frame(trt      = levels(d$trt),
                  mean     = tapply(d$ratio, d$trt, mean),   # raw mean ratio
                  sd_resid = tapply(r, d$trt, sd),           # spread of residuals
                  zeros    = tapply(d$ratio == 0, d$trt, mean),   # share of shoots with 0
                  lower    = em$lower.CL,
                  upper    = em$upper.CL)
print(tab, digits = 2, row.names = FALSE)

cat("----- GOOD VERSION -----\n")

m <- glmer(cbind(diseased, total - diseased) ~ trt + block + (1 | block:trt) + (1 | block:trt:vine),
           family = binomial, data = d)

print(anova(m))

emm <- emmeans(m, ~ trt)
print(pwpm(emm))

cat("----- ABBOTT -----\n")
p <- with(d, tapply(diseased, trt, sum) / tapply(total, trt, sum))   # proportion diseased per trt
round((1 - p / p["T1"]) * 100, 1)[2:6]                                    # Abbott vs control T1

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
r <- residuals(m, type = "pearson")
sum(r^2) / df.residual(m)
