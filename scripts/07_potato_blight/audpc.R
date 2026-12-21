# Case 6: potato late blight 1983 - repeated scores per plot -> AUDPC
# Run from the repo root: Rscript scripts/07_potato_blight/audpc.R
suppressMessages({library(lme4); library(lmerTest)})

d <- read.csv("data/raw/lee.potatoblight.csv")
d <- subset(d, year == 1983)
d$date <- as.Date(d$date)
d$day  <- as.numeric(d$date - min(d$date))      # days since first scoring
d$sev  <- 9 - d$y                               # flip: 0 = healthy, 8 = dead
d$gen  <- factor(d$gen); d$rep <- factor(d$rep)
d$plot <- interaction(d$rep, d$gen)             # = rep:gen
cat("rows", nrow(d), " plots", nlevels(droplevels(d$plot)), " dates", length(unique(d$day)), "\n")

# %% 1. AUDPC per plot: trapezoids between scoring dates
audpc <- function(t, y) { o <- order(t); t <- t[o]; y <- y[o]
  sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2) }
p <- do.call(rbind, lapply(split(d, d$plot, drop = TRUE), function(s)
  data.frame(gen = s$gen[1], rep = s$rep[1],
             audpc = audpc(s$day, s$sev),
             last  = s$sev[which.max(s$day)])))
cat("\nAUDPC range", range(p$audpc), " (max possible", 8 * max(d$day), ")\n")

# %% 2. The right model: one number per plot, RCBD
m <- lmer(audpc ~ gen + (1 | rep), data = p)
cat("\n== audpc ~ gen + (1|rep), 100 rows\n"); print(anova(m))

# %% 3. What goes wrong on the 1000 raw rows
m_bad  <- lmer(sev ~ gen * day + (1 | rep), data = d)               # each score = a plot
m_plot <- lmer(sev ~ gen * day + (1 | rep) + (1 | rep:gen), data = d) # plot term added
cat("\n== raw rows, NO plot term (pseudo-replication)\n"); print(anova(m_bad))
cat("\n== raw rows, WITH (1|rep:gen)\n"); print(anova(m_plot))

# %% 4. Ranking: AUDPC vs last score (gen means)
g <- aggregate(cbind(audpc, last) ~ gen, data = p, FUN = mean)
g <- g[order(g$audpc), ]
cat("\n== gen means (sorted by AUDPC, low = resistant)\n"); print(g, row.names = FALSE, digits = 3)
cat("\nSpearman AUDPC vs last score:", round(cor(g$audpc, g$last, method = "spearman"), 3), "\n")
cat("distinct last-score means:", length(unique(round(g$last, 2))), "of", nrow(g), "\n")

# %% 5. Figure: disease progress curves, one line per variety
mc <- aggregate(sev ~ gen + day, data = d, FUN = mean)
png("figures/07_blight_curves.png", width = 900, height = 600)
plot(NA, xlim = range(mc$day), ylim = c(0, 8), xlab = "days since first scoring",
     ylab = "severity (9 - score)", main = "Blight progress 1983, mean of 5 reps per variety")
top <- head(g$gen, 3); bot <- tail(g$gen, 3)
for (k in levels(mc$gen)) { s <- mc[mc$gen == k, ]
  col <- if (k %in% top) "darkgreen" else if (k %in% bot) "red" else "grey60"
  lines(s$day, s$sev, col = col, lwd = ifelse(col == "grey60", 1, 2.5)) }
legend("topleft", c("3 lowest AUDPC", "3 highest AUDPC", "others"),
       col = c("darkgreen", "red", "grey60"), lwd = c(2.5, 2.5, 1))
invisible(dev.off())

# %% 6. Row-column layout: 10x10 field, each rep = 2 rows x 10 cols, columns run through all reps
lay <- unique(d[, c("rep", "gen", "row", "col")])
p <- merge(p, lay, by = c("rep", "gen"))
p$row <- factor(p$row); p$col <- factor(p$col)
cat("\nmax times a gen appears in one column:", max(table(p$gen, p$col)), "(1 = latinized)\n")
m_rc <- lmer(audpc ~ gen + (1 | rep) + (1 | row) + (1 | col), data = p)
cat("\n== audpc ~ gen + (1|rep) + (1|row) + (1|col)\n"); print(VarCorr(m_rc)); print(anova(m_rc))
cat("\nLRT for row+col together (REML, halve p as boundary approx):\n")
print(anova(m, m_rc, refit = FALSE))
cat("SED of gen means:", round(mean(sqrt(diag(vcov(m))[-1])), 1), "(RCBD) vs",
    round(mean(sqrt(diag(vcov(m_rc))[-1])), 1), "(row-col)\n")

# %% 7. BLUP version: gen random on AUDPC
mb <- lmer(audpc ~ 1 + (1 | gen) + (1 | rep) + (1 | row) + (1 | col), data = p)
cat("\n== BLUP model\n"); print(VarCorr(mb))
blup <- ranef(mb)$gen[levels(p$gen), 1]
blue <- tapply(p$audpc, p$gen, mean)[levels(p$gen)]   # balanced: gen BLUEs = gen means
cat("Spearman BLUP vs BLUE ranking:", round(cor(blup, blue, method = "spearman"), 3), "\n")
