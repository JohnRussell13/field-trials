# Run from the repo root: Rscript scripts/02_latin_square/alex_scratch.R
library(emmeans)

d <- read.csv("data/raw/gomez.multilocsplitplot.csv")
for (v in c("nitro")) d[[v]] <- factor(d[[v]])   # categories, not numbers

m <- lm(yield ~ loc/rep + nitro*gen, data = d)
print(anova(m))

# emm <- emmeans(m, ~ trt)
# print(emm)                                          # means + CI
# print(pairs(emm, adjust = "none"))                  # 10 plain t-tests (LSD)
# print(pairs(emm))                                   # Tukey
# print(contrast(emm, "trt.vs.ctrl", ref = "E"))      # Dunnett vs E
# pwpm(emm)
