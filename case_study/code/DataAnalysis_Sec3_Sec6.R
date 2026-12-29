######### Code #################################################################
#
#
#   Filename  :	DataAnalysis_Sec3_Sec6.R
#
#   Project   : Generalised M-quantile random-effects model for discrete  
#               response: an application to the number of visits to  
#               physicians.
#
#   Authors   : Francesco Schirripa Spagnolo, Vincenzo Mauro and 
#               Nicola Salvati      
#
#   contact   : francesco.schirripa@ec.unipi.it
#
#   R Version : R version 3.6.2 (2019-12-12)
#
#   Description: This file replicates the results obtained in Section 3 and 
#                Section 6 of the manuscript using a pseudo dataset.
################################################################################

rm(list = ls())
require(MASS)
require(nlme)
require(Matrix)
library(lme4)
library(xtable)
# Load the Health Conditions and Appeal to Medicare Survey (HCAMS)-------------
# These are pseudo-data obtained from the original HCAMS 99/00 The data contains
# the variables described in Section 3 The two outcome variables are: GV (generic
# visits) and SV (specialized visits) the HDs identifiers is stored in the
# variable 'Distretti'
load("../case_study/data/simHCAMS9900.RData")
data <- data[order(data$Distretti), ]
# -----------------------------------------------------------------------------

# GLMMS fitting----------------------------------------------------------------
# built a covariate matrix with first intercept in the first column
XXX <- as.matrix(cbind(1, data[, 2:8]))
# GLMM model fitted on number of generic visits (GV)
mod_gen <- glmer(GV ~ XXX - 1 + (1 | Distretti), data = data, family = poisson)
# GLMM model fitted number on number of visits to specialised doctors (SV)
mod_spec <- glmer(SV ~ XXX - 1 + (1 | Distretti), data = data, family = poisson)

# function to obtain 'p-value stars' as in the manuscript tables
stars.pval <- function(p.value) {
  unclass(symnum(p.value, corr = FALSE, na = FALSE, cutpoints = c(0, 0.01, 0.05, 
                                                                  0.1, 1), symbols = c("***", "**", "*", " ")))
}

# Table 1----------------------------------------------------------------
var.name <- c("Intecept", "Age 70-74", "Age 75-79", "Age 80-84", "Age >84", "Gender", 
              "Region Toscana", "Region Umbria", "sigma2_u")
results.gen <- as.data.frame(summary(mod_gen)[[10]])
results.spec <- as.data.frame(summary(mod_spec)[[10]])
Table1 <- data.frame(beta_gv = round(as.numeric(fixef(mod_gen)), 3), p.spec = stars.pval(results.gen$`Pr(>|z|)`), 
                     beta_sv = round(as.numeric(fixef(mod_spec)), 3), p.gen = stars.pval(results.spec$`Pr(>|z|)`))
sigma.u = c(round(as.numeric(VarCorr(mod_gen)), 3), round(as.numeric(VarCorr(mod_spec)), 3))
Table1 <- rbind(Table1, c(sigma.u[1], "", sigma.u[2], ""))
row.names(Table1) <- var.name
# save results in .tex format
print(xtable(Table1, digits = 3, caption = "Table 4"), file = "Table4.tex", include.rownames = T)
print(Table1)

# residuals analysis exctract residuals for plots
re_gen = (c(ranef(mod_gen)$Distretti))
re_gen1 <- as.numeric(re_gen$`(Intercept)`)
re_gen.std <- (re_gen1 - mean(re_gen1))/sd(re_gen1)
re_spec = (c(ranef(mod_spec)$Distretti))
re_spec1 <- as.numeric(re_spec$`(Intercept)`)
re_spec.std <- (re_spec1 - mean(re_spec1))/sd(re_spec1)
e.gen <- (residuals(mod_gen))/sqrt(fitted(mod_gen))
e.spec <- (residuals(mod_spec))/sqrt(fitted(mod_spec))

# Figure 1----------------------------------------------------------------
par(mfrow = c(1, 2))
qqnorm(re_gen.std, main = "")
qqline(re_gen.std)
qqnorm(re_spec.std, main = "")
qqline(re_spec.std)
# save Figure 1
postscript(file = "qqnorm.eps", paper = "a4", width = 8, height = 8, horizontal = F)
par(mfrow = c(1, 2))
qqnorm(re_gen.std, main = "")
qqline(re_gen.std)
qqnorm(re_spec.std, main = "")
qqline(re_spec.std)
dev.off()

# Figure 2----------------------------------------------------------------
boxplot(e.gen ~ data$Distretti, ylim = c(-8, 8), xlab = "Health District", ylab = "Pearson Residuals", 
        main = "")
abline(h = 2, lty = "dashed")
abline(h = 0)
abline(h = -2, lty = "dashed")

boxplot(e.spec ~ data$Distretti, ylim = c(-8, 8), xlab = "Health District", ylab = "Pearson Residuals", 
        main = "")
abline(h = 2, lty = "dashed")
abline(h = 0)
abline(h = -2, lty = "dashed")

# save Figure 2
postscript(file = "boxplot.eps", paper = "a4", width = 8, height = 8, horizontal = F)
par(mfrow = c(1, 2))
boxplot(e.gen ~ data$Distretti, ylim = c(-8, 8), xlab = "Health District", ylab = "Pearson Residuals", 
        main = "")
abline(h = 2, lty = "dashed")
abline(h = 0)
abline(h = -2, lty = "dashed")

boxplot(e.spec ~ data$Distretti, ylim = c(-8, 8), xlab = "Health District", ylab = "Pearson Residuals", 
        main = "")
abline(h = 2, lty = "dashed")
abline(h = 0)
abline(h = -2, lty = "dashed")
dev.off()

# Figure 3----------------------------------------------------------------
plot(fitted(mod_gen), residuals(mod_gen), xlab = "Predicted Number of Generic Visits", 
     ylab = "Residuals", main = "")
abline(h = 0)
plot(fitted(mod_spec), residuals(mod_spec), xlab = "Predicted Number of Specialized Visits", 
     ylab = "Residuals", main = "")
abline(h = 0)

# save Figure 3
postscript(file = "fitted.eps", paper = "a4", width = 8, height = 8, horizontal = F)
par(mfrow = c(1, 2))
plot(fitted(mod_gen), residuals(mod_gen), xlab = "Predicted Number of Generic Visits", 
     ylab = "Residuals", main = "")
abline(h = 0)
plot(fitted(mod_spec), residuals(mod_spec), xlab = "Predicted Number of Specialized Visits", 
     ylab = "Residuals", main = "")
abline(h = 0)
dev.off()


# G-MQRE fitting----------------------------------------------------------------
# G-MQRE
m <- length(unique(data$Distretti))
groups <- rep(1:m, as.numeric(table(data$Distretti)))
GV <- data$GV
SV <- data$SV
# function to fit the G-MQRE model proposed in Section 4
source("GMQRE_2L_poisson.R")
# function to select the tuning constant for betas as explained in Section 4.4
source("opt_c_beta_function.R")


# Stability of the estimates (Table 4) Models at q=0.50
gmqre50_GEN_c16 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.5, k = 1.345, 
                               k_v = 1.6, k.ini = 1)
save(gmqre50_GEN_c16, file = "gmqre_GEN_q50_sel_c_kv1.6.RData")

gmqre50_GEN_c3 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.5, k = 1.345, 
                              k_v = 3, k.ini = 1)
save(gmqre50_GEN_c3, file = "gmqre_GEN_q50_sel_c_kv3.RData")

gmqre50_GEN_c4 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.5, k = 1.345, 
                              k_v = 4, k.ini = 1)
save(gmqre50_GEN_c4, file = "gmqre_GEN_q50_sel_c_kv4.RData")

gmqre50_GEN_c100 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.5, k = 1.345, 
                                k_v = 4, k.ini = 1)
save(gmqre50_GEN_c100, file = "gmqre_GEN_q50_sel_c_kv100.RData")

# Models at q=0.75
gmqre75_GEN_c16 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.75, k = 1.345, 
                               k_v = 1.6, k.ini = 1)
save(gmqre75_GEN_c16, file = "gmqre_GEN_q75_sel_c_kv1.6.RData")

gmqre75_GEN_c3 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.75, k = 1.345, 
                              k_v = 3, k.ini = 1)
save(gmqre75_GEN_c3, file = "gmqre_GEN_q75_sel_c_kv3.RData")

gmqre75_GEN_c4 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.75, k = 1.345, 
                              k_v = 4, k.ini = 1)
save(gmqre75_GEN_c4, file = "gmqre_GEN_q75_sel_c_kv4.RData")

gmqre75_GEN_c100 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.75, k = 1.345, 
                                k_v = 4, k.ini = 1)
save(gmqre75_GEN_c100, file = "gmqre_GEN_q75_sel_c_kv100.RData")

# Models at q=0.90
gmqre90_GEN_c16 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.9, k = 1.345, 
                               k_v = 1.6, k.ini = 1)
save(gmqre90_GEN_c16, file = "gmqre_GEN_q90_sel_c_kv1.6.RData")

gmqre90_GEN_c3 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.9, k = 1.345, 
                              k_v = 3, k.ini = 1)
save(gmqre90_GEN_c3, file = "gmqre_GEN_q90_sel_c_kv3.RData")

gmqre90_GEN_c4 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.9, k = 1.345, 
                              k_v = 4, k.ini = 1)
save(gmqre90_GEN_c4, file = "gmqre_GEN_q90_sel_c_kv4.RData")

gmqre90_GEN_c100 = tun_function(y = GV, x = XXX, group = groups, qtl = 0.9, k = 1.345, 
                                k_v = 4, k.ini = 1)
save(gmqre90_GEN_c100, file = "gmqre_GEN_q90_sel_c_kv100.RData")

# vectors with optimal tuning constant at the three quantiles
c50 <- c(gmqre50_GEN_c100$c_opt, gmqre50_GEN_c4$c_opt, gmqre50_GEN_c3$c_opt, gmqre50_GEN_c16$c_opt)

c75 <- c(gmqre75_GEN_c100$c_opt, gmqre75_GEN_c4$c_opt, gmqre75_GEN_c3$c_opt, gmqre75_GEN_c16$c_opt)

c90 <- c(gmqre90_GEN_c100$c_opt, gmqre90_GEN_c4$c_opt, gmqre90_GEN_c3$c_opt, gmqre90_GEN_c16$c_opt)

# Table 4----------------------------------------------------------------
Table4 <- as.data.frame(rbind(c50, c75, c90))
colnames(Table4) <- c("c=100", "c=4", "c=3", "c=1.6")
rownames(Table4) <- c("q=0.50", "q=0.75", "q=0.90")
# save results in tex format
print(xtable(Table4, digits = 3, caption = "Table 4"), file = "Table4.tex", include.rownames = T)
print(Table4)


# Final models
# G-MQRE on GV q=0.5
gmqre50_gen = tun_function(y = GV, x = XXX, group = groups, qtl = 0.5, k = 1.345, 
                           k_v = 100)
save(gmqre50_gen, file = "gmqre50_gen.RData")
# q=0.75
gmqre75_gen = tun_function(y = GV, x = XXX, group = groups, qtl = 0.75, k = 1.345, 
                           k_v = 100)
save(gmqre75_gen, file = "gmqre75_gen.RData")
# q=0.90
gmqre90_gen = tun_function(y = SV, x = XXX, group = groups, qtl = 0.9, k = 1.345, 
                           k_v = 100)
save(gmqre90_gen, file = "gmqre90_gen.RData")

# G-MQRE on SV q=0.50
gmqre50_spec = tun_function(y = SV, x = XXX, group = groups, qtl = 0.5, k = 1.345, 
                            k_v = 100)
save(gmqre50_spec, file = "gmqre50_spec.RData")
# q=0.75
gmqre75_spec = tun_function(y = SV, x = XXX, group = groups, qtl = 0.75, k = 1.345, 
                            k_v = 100)
save(gmqre75_spec, file = "gmqre75_spec.RData")
# q=0.90
gmqre90_spec = tun_function(y = GV, x = XXX, group = groups, qtl = 0.9, k = 1.345, 
                            k_v = 100)
save(gmqre90_spec, file = "gmqre90_spec.RData")

# Table 5----------------------------------------------------------------
Table5 <- data.frame(beta50_gv = round(gmqre50_gen$Model$fixed$Beta, 3), p.gen50 = stars.pval(gmqre50_gen$Model$fixed$p_value), 
                     beta75_gv = round(gmqre75_gen$Model$fixed$Beta, 3), p.gen75 = stars.pval(gmqre75_gen$Model$fixed$p_value), 
                     beta90_gv = round(gmqre90_gen$Model$fixed$Beta, 3), p.gen90 = stars.pval(gmqre90_gen$Model$fixed$p_value), 
                     beta50_sv = round(gmqre50_spec$Model$fixed$Beta, 3), p.spec50 = stars.pval(gmqre50_spec$Model$fixed$p_value), 
                     beta75_sv = round(gmqre75_spec$Model$fixed$Beta, 3), p.spec75 = stars.pval(gmqre75_spec$Model$fixed$p_value), 
                     beta90_sv = round(gmqre90_spec$Model$fixed$Beta, 3), p.spec90 = stars.pval(gmqre90_spec$Model$fixed$p_value))
sigma.u.q = c(round(gmqre50_gen$Model$sigma.u, 3), 
              round(gmqre75_gen$Model$sigma.u, 3), 
              round(gmqre90_gen$Model$sigma.u, 3), 
              round(gmqre50_spec$Model$sigma.u, 3), 
              round(gmqre75_spec$Model$sigma.u, 3), 
              round(gmqre90_spec$Model$sigma.u, 3))
Table5 <- rbind(Table5, c(sigma.u.q[1], "", sigma.u.q[2], "", sigma.u.q[3], "", sigma.u.q[4], 
                          "", sigma.u.q[5], "", sigma.u.q[6], ""))
row.names(Table5) <- var.name

print(xtable(Table5, digits = 3, caption = "Table 5"), file = "Table5.tex", include.rownames = T)
print(Table5)