# Case 3, two-stage analysis of omer.sorghum
# Stage 1: one RCBD per environment -> 18 variety means (BLUEs) + SE, each env with its OWN sigma^2
# Stage 2: combine the 6 x 18 = 108 means, weighted by 1/SE^2 (next)
suppressMessages(library(emmeans))
d <- read.csv("data/raw/omer.sorghum.csv")
for (v in c("env", "rep", "gen")) d[[v]] <- factor(d[[v]])

# %% Stage 1: per environment, yield ~ gen + rep (rep fixed: only 4 levels)
st1 <- do.call(rbind, lapply(levels(d$env), function(e) {
  m <- lm(yield ~ gen + rep, data = d[d$env == e, ])   # 72 plots, residual df 51
  em <- summary(emmeans(m, ~ gen))                     # variety means + SE in this env
  data.frame(env = e, gen = em$gen, mean = em$emmean, se = em$SE,
             sigma = sigma(m), df_res = df.residual(m))
}))

# %% Per-environment noise: one row per env
print(unique(st1[, c("env", "sigma", "df_res")]), digits = 3, row.names = FALSE)
cat("SE of one variety mean = sigma / sqrt(4 reps); first rows:\n")
print(head(st1), digits = 4, row.names = FALSE)

dir.create("data/derived", showWarnings = FALSE)
write.csv(st1, "data/derived/sorghum_stage1.csv", row.names = FALSE)

# %% Stage 2: the 108 means from stage 1 are now the data (one row per env x gen)
#   mean_ij = mu + gen_i + env_j + ge_ij + e_ij
#     ge_ij ~ N(0, s2_ge)   G x E, UNKNOWN -> estimated
#     e_ij  ~ N(0, se_ij^2) stage-1 noise, KNOWN -> passed in as V
suppressMessages(library(metafor))   # meta-analysis package: estimates with known SEs
s2 <- rma.mv(yi     = mean,                       # outcome: the stage-1 means
             V      = se^2,                       # known variance of each mean (from stage 1)
             mods   = ~ gen,                      # fixed: variety  -> BLUEs
             random = list(~ 1 | env,             # random: environment
                           ~ 1 | interaction(env, gen)),  # random: G x E, one value per row
             data = st1, test = "t")              # t/F tests instead of z/chi2
cat("\n--- Stage 2 variance components ---\n")
print(data.frame(term = c("env", "env:gen"), variance = round(s2$sigma2)))
cat("\n--- F test for gen ---\n"); print(anova(s2))

# %% What each row's total noise is, and how much each env counts
s2_ge <- s2$sigma2[2]
w <- aggregate(se ~ env, data = st1, FUN = mean)                  # one row per env
w$var_row <- s2_ge + w$se^2                                       # total noise of one row
w$weight_rel <- round((1 / w$var_row) / max(1 / w$var_row), 2)   # 1 = counts most
print(w, digits = 3, row.names = FALSE)
