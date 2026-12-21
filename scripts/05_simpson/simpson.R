# Simpson's paradox: dummy fungicide trial on 2 farms.
# Truth: A has less severity than B on EVERY farm (A-B = -10 at H, -3 at L).
# But A was put mostly on the heavy-disease farm H.
set.seed(1)
d <- data.frame(
  site    = c(rep("H", 8), rep("L", 2), rep("H", 2), rep("L", 8)),
  product = c(rep("A", 10), rep("B", 10)),
  mean    = c(rep(30, 8), rep(5, 2), rep(40, 2), rep(8, 8))   # true severity %
)
d$sev <- d$mean + rnorm(20, 0, 2)                              # plot noise
print(table(d$product, d$site))

cat("\n--- BAD model: sev ~ product (ignores site) ---\n")
print(coef(summary(lm(sev ~ product, data = d))))

cat("\n--- GOOD model: sev ~ product + site ---\n")
print(coef(summary(lm(sev ~ product + site, data = d))))
