# Case 7: eelworm cysts before/after soil fumigation (Rothamsted 1935) - Abbott vs Henderson-Tilton
# Run from the repo root: Rscript scripts/08_eelworms/henderson_tilton.R
suppressMessages(library(glmmTMB))

d <- read.csv("data/raw/cochran.eelworms.csv")
d$trt   <- relevel(factor(ifelse(d$fumigant == "Con", "Con", paste0(d$fumigant, d$dose))), "Con")
d$block <- factor(d$block)
d$plot  <- factor(paste(d$row, d$col))                         # unique per plot
trts <- setdiff(levels(d$trt), "Con")

# %% 1. Formulas on group means
m  <- aggregate(cbind(initial, final) ~ trt, data = d, FUN = mean)
C  <- m[m$trt == "Con", ]
m$abbott <- 100 * (1 - m$final / C$final)
m$ht     <- 100 * (1 - (m$final * C$initial) / (m$initial * C$final))
cat("== efficacy % from means\n"); print(m[m$trt != "Con", ], row.names = FALSE, digits = 3)

# %% 2. Models (negative binomial, log link); efficacy = 1 - exp(coef), with Wald CI
eff <- function(fit, label) {
  ci <- confint(fit, parm = paste0("trt", trts), method = "wald")
  data.frame(model = label, trt = trts,
             eff = round(100 * (1 - exp(ci[, 3])), 1),
             lo  = round(100 * (1 - exp(ci[, 2])), 1),        # upper ratio -> lower efficacy
             hi  = round(100 * (1 - exp(ci[, 1])), 1))
}
mAbb <- glmmTMB(final ~ trt + block,                               data = d, family = nbinom2)
mOff <- glmmTMB(final ~ trt + block + offset(log(initial)),        data = d, family = nbinom2)
mCov <- glmmTMB(final ~ trt + block + log(initial),                data = d, family = nbinom2)

L <- reshape(d[, c("plot", "block", "trt", "initial", "final")], direction = "long",
             varying = c("initial", "final"), v.names = "count", timevar = "time",
             times = c("before", "after"), idvar = "plot")
L$time <- relevel(factor(L$time), "before")
mLong <- glmmTMB(count ~ trt * time + block + (1 | plot), data = L, family = nbinom2)
ciL <- confint(mLong, parm = paste0("trt", trts, ":timeafter"), method = "wald")
effL <- data.frame(model = "A long trt:time", trt = trts,
                   eff = round(100 * (1 - exp(ciL[, 3])), 1),
                   lo = round(100 * (1 - exp(ciL[, 2])), 1), hi = round(100 * (1 - exp(ciL[, 1])), 1))

res <- rbind(eff(mAbb, "Abbott model"), eff(mOff, "B offset"), eff(mCov, "C covariate"), effL)
cat("\n== efficacy % (95% CI) from models\n")
print(reshape(res[, c("model", "trt", "eff")], idvar = "trt", timevar = "model", direction = "wide"), row.names = FALSE)
cat("\nCIs:\n"); print(res, row.names = FALSE)

# %% 3. The slope on log(initial): is HT's "proportional" assumption OK?
b <- confint(mCov, parm = "log(initial)", method = "wald")
cat(sprintf("\nslope of log(initial): %.2f  (95%% CI %.2f to %.2f)\n", b[3], b[1], b[2]))
cat("AIC  offset (b = 1):", round(AIC(mOff), 1), "  covariate (b free):", round(AIC(mCov), 1),
    "  no initial:", round(AIC(mAbb), 1), "\n")
cat("NB dispersion (theta), covariate model:", round(sigma(mCov), 1), "\n")
cat("cor(log initial, log final):", round(cor(log(d$initial), log(d$final)), 2), "\n")

# %% 4. Figure: final vs initial on log scales, control line slope 1 vs fitted
png("figures/08_eelworms.png", width = 800, height = 600)
cols <- c(Con = "black", Car = "darkorange", Chl = "grey50", Cym = "steelblue", See = "darkgreen")
plot(d$initial, d$final, log = "xy", pch = ifelse(d$dose == 2, 17, 16), col = cols[d$fumigant],
     xlab = "cysts before (March, log scale)", ylab = "cysts after (October, log scale)",
     main = "Eelworm cysts: final vs initial (triangles = dose 2)")
x <- seq(min(d$initial), max(d$initial), length = 50)
k <- mean(log(d$final[d$trt == "Con"]) - log(d$initial[d$trt == "Con"]))
lines(x, exp(k) * x, lty = 2)                                       # control, slope 1 (HT)
legend("topleft", c(names(cols), "control growth, slope 1"), col = c(cols, "black"),
       pch = c(rep(16, 5), NA), lty = c(rep(NA, 5), 2))
invisible(dev.off())
