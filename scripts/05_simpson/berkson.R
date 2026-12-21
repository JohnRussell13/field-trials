# Berkson's paradox: dummy product pipeline.
# 500 candidate products; efficacy and crop safety are UNRELATED (drawn independently).
# Only products strong enough OR safe enough (sum above a cut) advance to late-stage trials.
set.seed(1)
d <- data.frame(efficacy = rnorm(500), safety = rnorm(500))
d$advanced <- d$efficacy + d$safety > 1

cat("all candidates:   cor =", round(cor(d$efficacy, d$safety), 2), "  n =", nrow(d), "\n")
late <- d[d$advanced, ]
cat("late-stage only:  cor =", round(cor(late$efficacy, late$safety), 2), "  n =", nrow(late), "\n")

png("figures/05_berkson.png", 700, 500)
plot(d$efficacy, d$safety, col = ifelse(d$advanced, "red", "grey"), pch = 19,
     xlab = "efficacy", ylab = "crop safety", main = "red = advanced to late stage")
abline(lm(safety ~ efficacy, data = late), col = "red", lwd = 2)
dev.off()
