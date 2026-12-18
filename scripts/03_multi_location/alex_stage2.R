# Stage 2, your attempt. Run from ~/field-trials:  Rscript scripts/03_multi_location/alex_stage2.R
suppressMessages(library(lmerTest))
st1 <- read.csv("data/derived/sorghum_stage1.csv")   # 108 rows: env, gen, mean, se (+ sigma, df_res)
print(head(st1))

# TODO: replace ... with your stage-2 model, using these columns
#   outcome: mean     fixed: gen     random: env, env:gen     weights = ... (built from se)
m2 <- lmer(mean ~ gen + (1 | env), data = st1, weights = 1/se^2)

print(VarCorr(m2), comp = "Variance")
print(anova(m2, ddf = "Kenward-Roger"))
