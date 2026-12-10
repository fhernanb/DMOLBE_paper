
# Example 1 ---------------------------------------------------------------

# Data Set I (death due to coronavirus in China). The first data set is the number
# of deaths due to coronavirus in China from 23 January to 28 March.
# The data sets used in the paper was collected from 2020 year. The data set
# is reported in https://www.worldometers.info/coronavirus/country/china/.
# The data are:

y <- c(8, 16, 15, 24, 26, 26, 38, 43, 46, 45, 57, 64, 65, 73, 
       73, 86, 89, 97, 108, 97, 146, 121, 143, 142, 105, 98, 
       136, 114, 118, 109, 97, 150, 71, 52, 29, 44, 47, 35, 
       42, 31, 38, 31, 30, 28, 27, 22, 17, 22, 11, 7, 13, 10, 
       14, 13, 11, 8, 3, 7, 6, 9, 7, 4, 6, 5, 3, 5)

# Fitting the model
library(DiscreteDists)
library(gamlss)

mod1 <- gamlss(y~1, sigma.fo=~1, family=DMOLBE,
               control=gamlss.control(n.cyc=500))

summary(mod1)

# Extracting the fitted values for mu and sigma
# using the inverse link function
mu_hat <- exp(coef(mod1, what="mu"))
mu_hat
sigma_hat <- exp(coef(mod1, what="sigma"))
sigma_hat

# Some measures
logLik(mod1)
AIC(mod1)
AIC(mod1, k=log(length(y)))

# Competitive models
mod12 <- gamlss(y~1, sigma.fo=~1, family=PO)
exp(coef(mod12, what="mu"))
logLik(mod12)
AIC(mod12)

mod13 <- gamlss(y~1, sigma.fo=~1, family=DBH,
                control=gamlss.control(n.cyc=50))
inv_logit <- function(x) exp(x) / (1+exp(x))
inv_logit(coef(mod13, what="mu"))
logLik(mod13)
AIC(mod13)

mod14 <- gamlss(y~1, sigma.fo=~1, family=COMPO2,
                control=gamlss.control(n.cyc = 1000))
exp(coef(mod14, what="mu"))
coef(mod14, what="sigma")
logLik(mod14)
AIC(mod14)

mod15 <- gamlss(y~1, sigma.fo=~1, family=NBI)
exp(coef(mod15, what="mu"))
exp(coef(mod15, what="sigma"))
logLik(mod15)
AIC(mod15)

mod16 <- gamlss(y~1, sigma.fo=~1, family=ZIP)
exp(coef(mod16, what="mu"))
inv_logit(coef(mod16, what="sigma"))
logLik(mod16)
AIC(mod16)

# Worm plots
source("Scripts/my_wp.R")

pdf("Figs/wp_app1.pdf", height=6, width=7)
par(mfrow=c(2, 3))
my_wp(mod1, ylim.all=4, main="DMOLBE")
my_wp(mod12, ylim.all=4, main="PO")
my_wp(mod13, ylim.all=4, main="DBH")
my_wp(mod14, ylim.all=4, main="COMPO2")
my_wp(mod15, ylim.all=4, main="NBI")
my_wp(mod16, ylim.all=4, main="ZIP")
dev.off()

# Comparisons

pdf("Figs/cdf_app1.pdf", height=6, width=6)

emp_cumulative <- ecdf(y)
plot(emp_cumulative, 
     xlab="y", ylab="Cdf",
     main="Cdf for application 1")

prob_hat <- pDMOLBE(q=sort(y), mu=mu_hat, sigma=sigma_hat)
points(x=sort(y), y=prob_hat, col="orange", pch=1)

prob_hat <- pCOMPO2(q=sort(y), 
                 mu=exp(coef(mod14, what="mu")),
                 sigma=coef(mod14, what="sigma"))
points(x=sort(y), y=prob_hat, col="blue3", pch=1)

prob_hat <- pNBI(q=sort(y), 
                 mu=exp(coef(mod15, what="mu")),
                 sigma=exp(coef(mod15, what="sigma")))
points(x=sort(y), y=prob_hat, col="red", pch=1)

legend("bottomright", bty="n", pch=c(19, 1, 1, 1),
       legend=c("Empirical", "DMOLBE", "COMPO2", "NBI"),
       lty=1, col=c("black", "orange", "blue3", "red"))

dev.off()


# Example 2 ---------------------------------------------------------------

# Data Set II (daily death due to coronavirus in Pakistan). The second data
# set is the daily deaths due to coronavirus in Pakistan from 18 March
# to 30 June. The data sets used in the paper was collected from 2020 year.
# The data is reported in
# https://www.worldometers.info/coronavirus/country/Pakistan.
# The data are:

y <- c(1, 6, 6, 4, 4, 4, 1, 20, 5, 2, 3, 15, 17, 7, 8, 25, 
       8, 25, 11, 25, 16, 16, 12, 11, 20, 31, 42, 32, 23, 
       17, 19, 38, 50, 21, 14, 37, 23, 47, 31, 24, 9, 64, 
       39, 30, 36, 46, 32, 50, 34, 32, 34, 30, 28, 35, 57, 
       78, 88, 60, 78, 67, 82, 68, 97, 67, 65, 105, 83, 
       101, 107, 88, 178, 110, 136, 118, 136, 153, 119, 
       89, 105, 60, 148, 59, 73, 83, 49, 137, 91)

# Fitting the model
library(DiscreteDists)
library(gamlss)

mod2 <- gamlss(y~1, sigma.fo=~1, family=DMOLBE,
               control=gamlss.control(n.cyc=500))

summary(mod2)

# Extracting the fitted values for mu and sigma
# using the inverse link function
mu_hat <- exp(coef(mod2, what="mu"))
mu_hat
sigma_hat <- exp(coef(mod2, what="sigma"))
sigma_hat

# Some measures
logLik(mod2)
AIC(mod2)
AIC(mod2, k=log(length(y)))

# Competitive models
mod22 <- gamlss(y~1, sigma.fo=~1, family=PO)
exp(coef(mod22, what="mu"))
logLik(mod22)
AIC(mod22)

mod23 <- gamlss(y~1, sigma.fo=~1, family=DBH,
                control=gamlss.control(n.cyc=50))
inv_logit <- function(x) exp(x) / (1+exp(x))
inv_logit(coef(mod23, what="mu"))
logLik(mod23)
AIC(mod23)

mod24 <- gamlss(y~1, sigma.fo=~1, family=COMPO2,
                control=gamlss.control(n.cyc = 1000))
exp(coef(mod24, what="mu"))
coef(mod24, what="sigma")
logLik(mod24)
AIC(mod24)

mod25 <- gamlss(y~1, sigma.fo=~1, family=NBI)
exp(coef(mod25, what="mu"))
exp(coef(mod25, what="sigma"))
logLik(mod25)
AIC(mod25)

mod26 <- gamlss(y~1, sigma.fo=~1, family=ZIP)
exp(coef(mod26, what="mu"))
inv_logit(coef(mod26, what="sigma"))
logLik(mod26)
AIC(mod26)

# Worm plots
source("Scripts/my_wp.R")

pdf("Figs/wp_app2.pdf", height=6, width=7)
par(mfrow=c(2, 3))
my_wp(mod2, ylim.all=4, main="DMOLBE")
my_wp(mod22, ylim.all=4, main="PO")
my_wp(mod23, ylim.all=4, main="DBH")
my_wp(mod24, ylim.all=4, main="COMPO2")
my_wp(mod25, ylim.all=4, main="NBI")
my_wp(mod26, ylim.all=4, main="ZIP")
dev.off()

# Comparisons

pdf("Figs/cdf_app2.pdf", height=6, width=6)

emp_cumulative <- ecdf(y)
plot(emp_cumulative, 
     xlab="y", ylab="Cdf",
     main="Cdf for application 2")

prob_hat <- pDMOLBE(q=sort(y), mu=mu_hat, sigma=sigma_hat)
points(x=sort(y), y=prob_hat, col="orange", pch=1)

prob_hat <- pCOMPO2(q=sort(y), 
                    mu=exp(coef(mod24, what="mu")),
                    sigma=coef(mod24, what="sigma"))
points(x=sort(y), y=prob_hat, col="blue3", pch=1)

prob_hat <- pNBI(q=sort(y), 
                 mu=exp(coef(mod25, what="mu")),
                 sigma=exp(coef(mod25, what="sigma")))
points(x=sort(y), y=prob_hat, col="red", pch=1)

legend("bottomright", bty="n", pch=c(19, 1, 1, 1),
       legend=c("Empirical", "DMOLBE", "COMPO2", "NBI"),
       lty=1, col=c("black", "orange", "blue3", "red"))

dev.off()
