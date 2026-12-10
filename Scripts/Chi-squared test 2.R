

source("Scripts/helper.R")

# Some test to explore the helper function
library(gamlss)
library(DiscreteDists)
library(fitdistrplus)

y <- rNBI(n=1000, mu=2, sigma=0.5)
y <- rDMOLBE(n=1000, mu=2, sigma=0.5)

manual_object <- make_manual_fitdist(
  data     = y,
  distname = "DMOLBE",
  estimate = c(mu=2.01, sigma=0.53),
  discrete = TRUE
)

gof <- gofstat(manual_object)
gof[c("chisq", "chisqpvalue")]


fit <- gof <- NULL
fit <- fitdist(y, "DMOLBE", start=list(mu=0.5, sigma=0.5))
fit
gof <- gofstat(fit, discrete=TRUE)
gof[c("chisq", "chisqpvalue")]

