# Latin square on goulden.latin: fit, means, Tukey, Dunnett -> CSVs for Python.
# Run from the repo root: Rscript scripts/02_latin_square/rust.R  (rust.py runs it for you)
suppressMessages(library(emmeans))

d <- read.csv("data/raw/goulden.latin.csv")
for (v in c("row", "col", "trt")) d[[v]] <- factor(d[[v]])   # categories, not numbers

m <- lm(yield ~ row + col + trt, data = d)                    # row, col = blocks in 2 directions
print(anova(m))
cat("MS_resid =", sigma(m)^2, "  t_crit =", qt(0.975, df.residual(m)), "\n")

emm <- emmeans(m, ~ trt)                                       # mean per trt, averaged over row/col
tukey <- pairs(emm)                                            # all 10 pairs, Tukey-corrected
dunnett <- contrast(emm, "trt.vs.ctrl", ref = "E")             # A..D vs untreated E

print(emm); print(tukey); print(confint(dunnett))

dir.create("data/derived", showWarnings = FALSE)
write.csv(as.data.frame(emm), "data/derived/goulden_emmeans.csv", row.names = FALSE)
write.csv(as.data.frame(tukey), "data/derived/goulden_tukey.csv", row.names = FALSE)
write.csv(as.data.frame(confint(dunnett)), "data/derived/goulden_dunnett.csv", row.names = FALSE)
