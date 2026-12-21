cat("\n----- PART 1 -----\n")
library(lme4)

d <- read.csv("data/raw/acorsi.grayleafspot.csv")
d$yd <- as.integer(d$y > 0.001)   # TRUE/FALSE -> 1/0

m <- glmer(yd ~ (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen),
           family = binomial, data = d)

# print(VarCorr(m))

m0 <- update(m, . ~ . - (1 | gen))   # same model, minus the gen term
anova(m0, m)                          # LRT: does gen improve the fit?

# print(help('isSingular'))

cat("\n----- PART 2 -----\n")
library(glmmTMB)

p <- subset(d, y > 0.001)   # diseased plots only

# (a) beta on the raw proportion (the logit is the link inside the model)
mb <- glmmTMB(y ~ (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen),
              family = beta_family(), data = p)

print(VarCorr(mb))

# (b) your version: logit-transform y, then gaussian
ml <- lmer(qlogis(y) ~ (1 | gen) + (1 | env) + (1 | env:rep) + (1 | env:gen), data = p)


print(VarCorr(ml))
