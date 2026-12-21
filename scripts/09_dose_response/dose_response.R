# Case 8: dose-response of two herbicides on white mustard (drc::S.alba)
# Run from the repo root: Rscript scripts/09_dose_response/dose_response.R
suppressMessages(library(drc))
d <- read.csv("data/raw/S.alba.csv")
d$Herbicide <- factor(d$Herbicide)

# %% 1. Three nested curves: what is shared between the herbicides?
# Parameter order in LL.4 is b (slope), c (floor), d (top), e (ED50)
m_sep <- drm(DryMatter ~ Dose, Herbicide, data = d, fct = LL.4())          # all 4 separate
m_cd  <- drm(DryMatter ~ Dose, Herbicide, data = d, fct = LL.4(),
             pmodels = data.frame(d$Herbicide, 1, 1, d$Herbicide))         # c, d shared
m_par <- drm(DryMatter ~ Dose, Herbicide, data = d, fct = LL.4(),
             pmodels = data.frame(1, 1, 1, d$Herbicide))                   # b, c, d shared = parallel
cat("\n== All separate\n");           print(coef(summary(m_sep)))
cat("\n== c, d shared\n");            print(coef(summary(m_cd)))
cat("\n== Parallel (only e differs)\n"); print(coef(summary(m_par)))

cat("\n== F-tests between nested curves\n")
cat("-- separate c, d vs shared c, d:\n"); print(anova(m_cd, m_sep))
cat("-- separate b vs shared b (given shared c, d):\n"); print(anova(m_par, m_cd))

# %% 2. Does the curve fit at all? ANOVA (dose as factor) is the saturated model
cat("\n== Lack of fit: curve (c,d shared) vs dose-as-factor ANOVA\n")
print(modelFit(m_cd))

# %% 3. ED50: relative (halfway d->c) vs absolute (y = d/2)
# In drc, type = "absolute" takes a response VALUE, not a percent: ask for y = d/2
cat("\n== ED50 relative (y halfway between d and c)\n")
print(ED(m_cd, 50, interval = "delta", display = FALSE))
half_d <- coef(m_cd)[grep("^d:", names(coef(m_cd)))] / 2
cat(sprintf("\n== ED50 absolute (y = d/2 = %.2f g)\n", half_d))
print(ED(m_cd, half_d, interval = "delta", type = "absolute", display = FALSE))

# %% 4. Relative potency at 10/50/90% effect: constant only if curves are parallel
cat("\n== Potency ratio ED(Bentazone)/ED(Glyphosate), c,d-shared model (< 1 = bentazone needs less)\n")
for (p in c(10, 50, 90)) print(EDcomp(m_cd, c(p, p), interval = "delta", display = FALSE))
cat("\n== Same, parallel model\n")
for (p in c(10, 50, 90)) print(EDcomp(m_par, c(p, p), interval = "delta", display = FALSE))

# %% 5. Spread by dose: is the noise the same along the curve? (nls assumes so)
cat("\n== SD of dry matter by dose\n")
print(round(tapply(d$DryMatter, list(d$Dose, d$Herbicide), sd), 2))

# %% 6. Figure: data + fitted curves (log dose axis; dose 0 drawn at the left edge)
dir.create("figures", showWarnings = FALSE)
png("figures/09_dose_response.png", width = 900, height = 600, res = 120)
plot(m_cd, type = "all", log = "x", col = c("firebrick", "steelblue"), pch = c(16, 17),
     xlab = "Dose (g/ha, log scale)", ylab = "Dry matter (g/pot)",
     main = "S. alba: c,d shared, b and e separate", legendPos = c(400, 4))
ed <- ED(m_cd, 50, display = FALSE)[, 1]
# ED rows are Bentazone, Glyphosate; drc drew Glyphosate red and Bentazone blue (data order)
abline(v = ed, col = c("steelblue", "firebrick"), lty = 2)
dev.off()
