# Case 3, two-stage BLUP: stage-1 means (each env its own sigma^2) + gen RANDOM in stage 2
# Needs data/derived/sorghum_stage1.csv from sorghum_2stage.R
suppressMessages(library(metafor))
st1 <- read.csv("data/derived/sorghum_stage1.csv")

# %% Stage 2 with gen random: no mods (only the overall mean is fixed)
s2r <- rma.mv(yi = mean, V = se^2,
              random = list(~ 1 | gen, ~ 1 | env, ~ 1 | interaction(env, gen)),
              data = st1, test = "t")
print(data.frame(term = c("gen", "env", "env:gen"), variance = round(s2r$sigma2)))

# %% BLUP per variety = overall mean + shrunk deviation; next to the plain mean over envs
mu   <- coef(s2r)[1]
re   <- ranef(s2r)$gen                                # BLUP deviations, rownames = gen
raw  <- tapply(st1$mean, st1$gen, mean)               # unweighted mean over the 6 envs
out  <- data.frame(gen = names(raw), mean = round(raw), BLUP = round(mu + re[names(raw), "intrcpt"]))
print(out[order(-out$BLUP), ], row.names = FALSE)
