# Case 6b: potato late blight, all 11 years (1983-2005, one site, Pukekohe NZ)
# Run from the repo root: Rscript scripts/07_potato_blight/audpc_11y.R
suppressMessages({library(lme4); library(lmerTest)})

d <- read.csv("data/raw/lee.potatoblight.csv")
d <- d[!is.na(d$y), ]                              # 1997 flood plots + a few missing scores
d$date <- as.Date(d$date)
d$sev  <- 9 - pmax(d$y, 1)                         # ASSUMPTION: score 0 (only last dates 2003/05) = dead = 1
d$env  <- factor(d$year)

# %% 1. Normalised AUDPC per plot = mean severity over that plot's scored span (0 = healthy, 8 = dead)
naudpc <- function(t, y) { o <- order(t); t <- as.numeric(t[o]); y <- y[o]
  sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2) / (max(t) - min(t)) }
p <- do.call(rbind, lapply(split(d, list(d$year, d$rep, d$gen), drop = TRUE), function(s)
  data.frame(env = s$env[1], rep = s$rep[1], gen = s$gen[1], n = nrow(s), y = naudpc(s$date, s$sev))))
cat("plots with < 2 scores dropped:", sum(p$n < 2), "\n"); p <- p[p$n >= 2, ]
p$gen <- factor(p$gen)
ny <- tapply(p$env, p$gen, function(x) length(unique(x)))
cat("plots", nrow(p), " gens", nlevels(p$gen), " gens in 1 year:", sum(ny == 1), "\n")
cat("mean normalised AUDPC by year:\n"); print(round(tapply(p$y, p$env, mean), 2))

# %% 2. Gen fixed (BLUE) and gen random (BLUP)
f <- lmer(y ~ 0 + gen + (1 | env) + (1 | env:rep) + (1 | env:gen), data = p)
r <- lmer(y ~ 1 + (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen), data = p)
sd_tab <- function(m) { v <- as.data.frame(VarCorr(m)); setNames(round(v$sdcor, 3), v$grp) }
cat("\n== SDs, gen fixed:\n");  print(sd_tab(f))
cat("== SDs, gen random:\n");   print(sd_tab(r))
cat("\n== gen F-test (gen fixed)\n"); print(anova(f))

# %% 3. BLUE vs BLUP per variety
blue <- fixef(f)[paste0("gen", levels(p$gen))]    # 0 + gen: each coefficient is a gen BLUE
g <- data.frame(gen = levels(p$gen), years = as.integer(ny[levels(p$gen)]),
                blue = blue, blup = fixef(r)[1] + ranef(r)$gen[levels(p$gen), 1])
cat("\nSpearman BLUE vs BLUP, all gens:", round(cor(g$blue, g$blup, method = "spearman"), 3), "\n")
for (k in c(10, 20)) {
  tb <- head(g[order(g$blue), ], k); tp <- head(g[order(g$blup), ], k)
  cat(sprintf("top %d (low disease): 1-year gens BLUE %d, BLUP %d; overlap %d\n",
      k, sum(tb$years == 1), sum(tp$years == 1), length(intersect(tb$gen, tp$gen)))) }
cat("\n== top 10 by BLUE\n"); print(head(g[order(g$blue), ], 10), row.names = FALSE, digits = 3)
cat("\n== top 10 by BLUP\n"); print(head(g[order(g$blup), ], 10), row.names = FALSE, digits = 3)
cat("\n== long-term checks\n"); print(g[g$gen %in% c("I.HARDY", "RUA", "R.BURBANK", "R.RASCAL"), ], row.names = FALSE, digits = 3)

# shrinkage by years tested: spread of BLUP vs BLUE
cat("\nSD of estimates by years tested (BLUE, BLUP):\n")
print(round(sapply(split(g, pmin(g$years, 3)), function(s) c(n = nrow(s), blue = sd(s$blue), blup = sd(s$blup))), 3))

# %% 4. Final ranking: BLUP (selection from a breeding programme, 233 gens seen once)
g <- g[order(g$blup), ]
dir.create("data/derived", showWarnings = FALSE)
write.csv(g, "data/derived/potato_blight_blup_11y.csv", row.names = FALSE)
cat("\nBLUP ranking written to data/derived/potato_blight_blup_11y.csv\n")

# %% 5. Floor check: are the all-9 lines resistant, or did the blight miss them?
#    Compare each plot of 2070(50)/(54) with its neighbours (8-neighbourhood) on the last date.
raw <- read.csv("data/raw/lee.potatoblight.csv"); raw$date <- as.Date(raw$date)
for (yr in c(1985, 1987)) {
  s <- raw[raw$year == yr & raw$date == max(raw$date[raw$year == yr]), ]
  for (i in which(s$gen %in% c("2070(50)", "2070(54)"))) {
    nb <- s[abs(s$row - s$row[i]) <= 1 & abs(s$col - s$col[i]) <= 1 &
            !(s$row == s$row[i] & s$col == s$col[i]), ]
    cat(sprintf("%d %-9s rep %d  own %d  neighbours mean %.1f  min %d\n",
                yr, s$gen[i], s$rep[i], s$y[i], mean(nb$y), min(nb$y)))
  }
}
