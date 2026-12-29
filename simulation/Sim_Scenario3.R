######### Simulations G-MQRE (Section 5) - Scenario 3 #####################
#
#
#   Filename  :	Sim_Scenario3.R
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
#   Description: contains the code lines to run to obtain the simulation 
#                results of Scenario 3 (see Section 5)
################################################################################

rm(list = ls(all = TRUE))
if (!require("MASS")) install.packages("MASS")
library("MASS")
if (!require("Matrix")) install.packages("Matrix")
library("Matrix")
if (!require("lme4")) install.packages("lme4")
library("lme4")
if (!require("sampling")) install.packages("sampling")
library("sampling")
if (!require("doParallel")) install.packages("doParallel")
library("doParallel")
if (!require("nlme")) install.packages("nlme")
library("nlme")
if (!require("lqmm")) install.packages("lqmm")
library("lqmm")
if (!require("xtable")) install.packages("xtable")
library("xtable")

# function for G-MQRE
source("GMQRE_2L_poisson.R")
# function for G-MQ
source("glm.mq.poisson.R")

start_time <- Sys.time()

# set simulation parameters
# numer of simulations (reduce this number to obtain results faster)
NoSim = 500
# number of clusters
m <- 50
# number of observations
Nj <- rep(100, m)
N <- sum(Nj)
# group id
group <- rep(1:m, Nj)
# variance of random effects
sigma2u = 0.25
# regression coefficients
b0 <- 0.5
b1 <- 0.5
# degree of contamination in count data and random effects
out.e = 0.10
out.u = 0.05

# this is the function to perform simulation
fun <- function(h) {
  
  # stored variables----------------------
  # qr jittering (population values)
  beta_0.50_POP <- rep(0, NoSim)
  beta_1.50_POP <- rep(0, NoSim)
  beta_0.75_POP <- rep(0, NoSim)
  beta_1.75_POP <- rep(0, NoSim)
  beta_0.90_POP <- rep(0, NoSim)
  beta_1.90_POP <- rep(0, NoSim)
  # sample values
  beta_0.50 <- rep(0, NoSim)
  beta_1.50 <- rep(0, NoSim)
  se_beta0.50 <- rep(0, NoSim)
  se_beta1.50 <- rep(0, NoSim)
  sigma2_u.50 <- rep(0, NoSim)
  beta_0.glmm <- rep(0, NoSim)
  beta_1.glmm <- rep(0, NoSim)
  sigma2_u.glmm <- rep(0, NoSim)
  beta_0.75 <- rep(0, NoSim)
  beta_1.75 <- rep(0, NoSim)
  se_beta0.75 <- rep(0, NoSim)
  se_beta1.75 <- rep(0, NoSim)
  sigma2_u.75 <- rep(0, NoSim)
  beta_0.90 <- rep(0, NoSim)
  beta_1.90 <- rep(0, NoSim)
  se_beta0.90 <- rep(0, NoSim)
  se_beta1.90 <- rep(0, NoSim)
  sigma2_u.90 <- rep(0, NoSim)
  beta0_mq50 = rep(0, NoSim)
  beta0_mq75 = rep(0, NoSim)
  beta0_mq90 = rep(0, NoSim)
  beta1_mq50 = rep(0, NoSim)
  beta1_mq75 = rep(0, NoSim)
  beta1_mq90 = rep(0, NoSim)
  #----------------------
  
  # Data generation-------------------- 
  u.out <- rbinom(m, 1, prob = out.u)
  uj <- (1 - u.out) * rnorm(m, 0, sqrt(sigma2u)) + u.out * rnorm(m, 0.8, sqrt(1.5))  
  X <- rnorm(N, 0, 1)
  uj <- rep(uj, Nj)
  mu <- exp(b0 + b1 * X + uj)
  y.out <- rbinom(N, 1, prob = out.e)
  y <- (1 - y.out) * rpois(N, mu) + y.out * rpois(N, (mu + 5))
  x.cov = cbind(1, X)
  population <- data.frame(id = group, y = y, x = X)
  nh <- rep(20, m)
  st = sampling:::strata(population, stratanames = c("id"), size = c(nh), method = "srswor")
  sample <- sampling:::getdata(population, st)
  y.s = sample$y
  x.cov.s = cbind(1, sample$x)
  group.s = sample$Stratum
  
  # QR Jittering
  qr50 <- lqmm:::lqm.counts(y ~ X, tau = 0.5, B = 1)
  qr75 <- lqmm:::lqm.counts(y ~ X, tau = 0.75, B = 1)
  qr90 <- lqmm:::lqm.counts(y ~ X, tau = 0.9, B = 1)
  
  beta_0.50_POP <- (as.numeric(coef(qr50))[1])
  beta_1.50_POP <- (as.numeric(coef(qr50))[2])
  beta_0.75_POP <- (as.numeric(coef(qr75))[1])
  beta_1.75_POP <- (as.numeric(coef(qr75))[2])
  beta_0.90_POP <- (as.numeric(coef(qr90))[1])
  beta_1.90_POP <- (as.numeric(coef(qr90))[2])
  
  # SAMPLE G-MQRE q=0.50
  gmqre50 <- GMQRE_2L(y = y.s, x = x.cov.s, group = group.s, qtl = 0.5, tol = 1e-06, 
                      maxit = 100, k = 1.6, k_v = 1.6)
  
  beta_0.50 = (gmqre50$fixed$Beta[1])
  beta_1.50 = (gmqre50$fixed$Beta[2])
  se_beta0.50 = (gmqre50$fixed$Std.Error[1])
  se_beta1.50 = (gmqre50$fixed$Std.Error[2])
  sigma2_u.50 = (gmqre50$sigma.u)
  
  # GLMM
  glmm <- glmer(y.s ~ x.cov.s - 1 + (1 | group.s), family = "poisson")
  beta_0.glmm <- as.numeric(fixef(glmm)[1])
  beta_1.glmm <- as.numeric(fixef(glmm)[2])
  sigma2_u.glmm <- as.numeric(VarCorr(glmm))
  
  
  # G MQRE q=0.75
  gmqre75 <- GMQRE_2L(y = y.s, x = x.cov.s, group = group.s, qtl = 0.75, tol = 1e-06, 
                      maxit = 100, k = 1.6, k_v = 1.6)
  
  beta_0.75 = (gmqre75$fixed$Beta[1])
  beta_1.75 = (gmqre75$fixed$Beta[2])
  se_beta0.75 = (gmqre75$fixed$Std.Error[1])
  se_beta1.75 = (gmqre75$fixed$Std.Error[2])
  sigma2_u.75 = (gmqre75$sigma.u)
  
  
  # G MQRE q=0.90
  gmqre90 <- GMQRE_2L(y = y.s, x = x.cov.s, group = group.s, qtl = 0.9, tol = 1e-06, 
                      maxit = 100, k = 1.6, k_v = 1.6)
  
  beta_0.90 = (gmqre90$fixed$Beta[1])
  beta_1.90 = (gmqre90$fixed$Beta[2])
  se_beta0.90 = (gmqre90$fixed$Std.Error[1])
  se_beta1.90 = (gmqre90$fixed$Std.Error[2])
  sigma2_u.90 = (gmqre90$sigma.u)
  
  
  # MQ
  MQ.50 <- glm.mq.poisson(y = y.s, x = x.cov.s, q = 0.5, k = 1.6)
  MQ.75 <- glm.mq.poisson(y = y.s, x = x.cov.s, q = 0.75, k = 1.6)
  MQ.90 <- glm.mq.poisson(y = y.s, x = x.cov.s, q = 0.9, k = 1.6)
  
  beta0_mq50 <- MQ.50$coefficients[1]
  beta1_mq50 <- MQ.50$coefficients[2]
  beta0_mq75 <- MQ.75$coefficients[1]
  beta1_mq75 <- MQ.75$coefficients[2]
  beta0_mq90 <- MQ.90$coefficients[1]
  beta1_mq90 <- MQ.90$coefficients[2]
  
  
  #-------------------------------
  # saved result in a list
  #-------------------------------
  list(beta_0.50_POP = beta_0.50_POP, beta_1.50_POP = beta_1.50_POP, beta_0.75_POP = beta_0.75_POP, 
       beta_1.75_POP = beta_1.75_POP, beta_0.90_POP = beta_0.90_POP, beta_1.90_POP = beta_1.90_POP, 
       beta_0.50 = beta_0.50, beta_1.50 = beta_1.50, se_beta0.50 = se_beta0.50, se_beta1.50 = se_beta1.50, 
       sigma2_u.50 = sigma2_u.50, beta_0.glmm = beta_0.glmm, beta_1.glmm = beta_1.glmm, 
       sigma2_u.glmm = sigma2_u.glmm, beta_0.75 = beta_0.75, beta_1.75 = beta_1.75, 
       se_beta0.75 = se_beta0.75, se_beta1.75 = se_beta1.75, sigma2_u.75 = sigma2_u.75, 
       beta_0.90 = beta_0.90, beta_1.90 = beta_1.90, se_beta0.90 = se_beta0.90, se_beta1.90 = se_beta1.90, 
       sigma2_u.90 = sigma2_u.90, beta0_mq50 = beta0_mq50, beta0_mq75 = beta0_mq75, 
       beta0_mq90 = beta0_mq90, beta1_mq50 = beta1_mq50, beta1_mq75 = beta1_mq75, 
       beta1_mq90 = beta1_mq90)
  
  #-------------------------------
  
}

# run simulation function using multiple cores
numCores <- detectCores()-1
cl1 <- makeCluster(numCores, type = "FORK")
registerDoParallel(cl1, cores = numCores)
out1 = foreach(h = 1:NoSim, .errorhandling = "remove") %dopar% {
  set.seed(h)
  fun(h)
}
stopCluster(cl1)
end_time <- Sys.time()
TIME = end_time - start_time


NoSim = length(out1)

#----------------------
# create null elements
#----------------------
beta_0.50_POP <- rep(0, NoSim)
beta_1.50_POP <- rep(0, NoSim)

beta_0.75_POP <- rep(0, NoSim)
beta_1.75_POP <- rep(0, NoSim)

beta_0.90_POP <- rep(0, NoSim)
beta_1.90_POP <- rep(0, NoSim)

beta_0.50 <- rep(0, NoSim)
beta_1.50 <- rep(0, NoSim)
se_beta0.50 <- rep(0, NoSim)
se_beta1.50 <- rep(0, NoSim)
sigma2_u.50 <- rep(0, NoSim)

beta_0.glmm <- rep(0, NoSim)
beta_1.glmm <- rep(0, NoSim)
sigma2_u.glmm <- rep(0, NoSim)

beta_0.75 <- rep(0, NoSim)
beta_1.75 <- rep(0, NoSim)
se_beta0.75 <- rep(0, NoSim)
se_beta1.75 <- rep(0, NoSim)
sigma2_u.75 <- rep(0, NoSim)

beta_0.90 <- rep(0, NoSim)
beta_1.90 <- rep(0, NoSim)
se_beta0.90 <- rep(0, NoSim)
se_beta1.90 <- rep(0, NoSim)
sigma2_u.90 <- rep(0, NoSim)

beta0_mq50 = rep(0, NoSim)
beta0_mq75 = rep(0, NoSim)
beta0_mq90 = rep(0, NoSim)
beta1_mq50 = rep(0, NoSim)
beta1_mq75 = rep(0, NoSim)
beta1_mq90 = rep(0, NoSim)
#----------------------
# results in objects
for (ii in 1:NoSim) {
  beta_0.50_POP[ii] <- out1[[ii]]$beta_0.50_POP
  beta_1.50_POP[ii] <- out1[[ii]]$beta_1.50_POP
  beta_0.75_POP[ii] <- out1[[ii]]$beta_0.75_POP
  beta_1.75_POP[ii] <- out1[[ii]]$beta_1.75_POP
  beta_0.90_POP[ii] <- out1[[ii]]$beta_0.90_POP
  beta_1.90_POP[ii] <- out1[[ii]]$beta_1.90_POP
  beta_0.50[ii] <- out1[[ii]]$beta_0.50
  beta_1.50[ii] <- out1[[ii]]$beta_1.50
  se_beta0.50[ii] <- out1[[ii]]$se_beta0.50
  se_beta1.50[ii] <- out1[[ii]]$se_beta1.50
  sigma2_u.50[ii] <- out1[[ii]]$sigma2_u.50
  beta_0.glmm[ii] <- out1[[ii]]$beta_0.glmm
  beta_1.glmm[ii] <- out1[[ii]]$beta_1.glmm
  sigma2_u.glmm[ii] <- out1[[ii]]$sigma2_u.glmm
  beta_0.75[ii] <- out1[[ii]]$beta_0.75
  beta_1.75[ii] <- out1[[ii]]$beta_1.75
  se_beta0.75[ii] <- out1[[ii]]$se_beta0.75
  se_beta1.75[ii] <- out1[[ii]]$se_beta1.75
  sigma2_u.75[ii] <- out1[[ii]]$sigma2_u.75
  beta_0.90[ii] <- out1[[ii]]$beta_0.90
  beta_1.90[ii] <- out1[[ii]]$beta_1.90
  se_beta0.90[ii] <- out1[[ii]]$se_beta0.90
  se_beta1.90[ii] <- out1[[ii]]$se_beta1.90
  sigma2_u.90[ii] <- out1[[ii]]$sigma2_u.90
  beta0_mq50[ii] <- out1[[ii]]$beta0_mq50
  beta0_mq75[ii] <- out1[[ii]]$beta0_mq75
  beta0_mq90[ii] <- out1[[ii]]$beta0_mq90
  beta1_mq50[ii] <- out1[[ii]]$beta1_mq50
  beta1_mq75[ii] <- out1[[ii]]$beta1_mq75
  beta1_mq90[ii] <- out1[[ii]]$beta1_mq90
}

# save results in a file
save(list = ls(all.names = TRUE), file = "Sim_GMQRE_Scenario3.RData", envir = .GlobalEnv)

# simulation analysis-------------------- 
# true values jittered population data
b0.50 <- 0.5
b0.75 <- mean(beta_0.75_POP)
b0.90 <- mean(beta_0.90_POP)
b1 <- 0.5

# EFFICIENCY--------------------------------------- MQ
s2.mq_b0.50 = sum((beta0_mq50 - mean(beta0_mq50))^2)/length(beta0_mq50)
s2.mq_b1.50 = sum((beta1_mq50 - mean(beta1_mq50))^2)/length(beta1_mq50)
s2.mq_b0.75 = sum((beta0_mq75 - mean(beta0_mq75))^2)/length(beta0_mq75)
s2.mq_b1.75 = sum((beta1_mq75 - mean(beta1_mq75))^2)/length(beta1_mq75)
s2.mq_b0.90 = sum((beta0_mq90 - mean(beta0_mq90))^2)/length(beta0_mq90)
s2.mq_b1.90 = sum((beta1_mq90 - mean(beta1_mq90))^2)/length(beta1_mq90)

# GMQRE
s2.mqre_b0.50 = sum((beta_0.50 - mean(beta_0.50))^2)/length(beta_0.50)
s2.mqre_b1.50 = sum((beta_1.50 - mean(beta_1.50))^2)/length(beta_1.50)
s2.mqre_b0.75 = sum((beta_0.75 - mean(beta_0.75))^2)/length(beta_0.75)
s2.mqre_b1.75 = sum((beta_1.75 - mean(beta_1.75))^2)/length(beta_1.75)
s2.mqre_b0.90 = sum((beta_0.90 - mean(beta_0.90))^2)/length(beta_0.90)
s2.mqre_b1.90 = sum((beta_1.90 - mean(beta_1.90))^2)/length(beta_1.90)

# GLMM
s2.glmm_b0 = sum((beta_0.glmm - mean(beta_0.glmm))^2)/length(beta_0.glmm)
s2.glmm_b1 = sum((beta_1.glmm - mean(beta_1.glmm))^2)/length(beta_1.glmm)
# Bias---------------------------------------
# G MQRE c=1.345
G_MQRE=rbind(c(round(mean(beta_0.50),3), 
               round(mean(beta_0.50-b0.50),3),
               round((s2.mqre_b0.50/s2.mq_b0.50),3),
               round(mean(beta_1.50),3), 
               round(mean(beta_1.50-b1),3),
               round((s2.mqre_b1.50/s2.mq_b1.50),3)),
             c(round(mean(beta_0.75),3), 
               round(mean(beta_0.75-mean(beta_0.75_POP)),3),
               round((s2.mqre_b0.75/s2.mq_b0.75),3),
               round(mean(beta_1.75),3), 
               round(mean(beta_1.75-b1),3),
               round((s2.mqre_b1.75/s2.mq_b1.75),3)),
             c(round(mean(beta_0.90),3), 
               round(mean(beta_0.90-mean(beta_0.90_POP)),3),
               round((s2.mqre_b0.90/s2.mq_b0.90),3),
               round(mean(beta_1.90),3), 
               round(mean(beta_1.90-b1),3),
               round((s2.mqre_b1.90/s2.mq_b1.90),3)))

rownames(G_MQRE)=c("q=0.50", "q=0.75", "q=0.90")

MQ=rbind(c(round(mean(beta0_mq50),3), 
           round(mean(beta0_mq50-b0.50),3),1,
           round(mean(beta1_mq50),3), 
           round(mean(beta1_mq50-b1),3),1),
         c(round(mean(beta0_mq75),3), 
           round(mean(beta0_mq75-mean(beta_0.75_POP)),3),1,
           round(mean(beta1_mq75),3), 
           round(mean(beta1_mq75-b1),3),1),
         c(round(mean(beta0_mq90),3), 
           round(mean(beta0_mq90-mean(beta_0.90_POP)),3),1,
           round(mean(beta1_mq90),3), 
           round(mean(beta1_mq90-b1),3),1))
rownames(MQ)=c("q=0.50", "q=0.75", "q=0.90")

GLMM=cbind(round(mean(beta_0.glmm),3), 
           round(mean(beta_0.glmm-b0.50),3),
           round(s2.glmm_b0/s2.mq_b0.50,3),
           round(mean(beta_1.glmm),3), 
           round(mean(beta_1.glmm-b1),3),
           round(s2.glmm_b1/s2.mq_b1.50,3))
rownames(GLMM)=c("q=0.50")
# Table 2 - Scenario 1--------------------------------------------
Table2.Sce3 <- rbind(G_MQRE, MQ, GLMM)
colnames(Table2.Sce3) <- c("beta0", "ARB", "EFF", "beta1", "ARB", "EFF")
print(xtable(Table2.Sce3, digits = 3, caption = "Table2.Sce3"), file = "Table2.Sce3.tex", include.rownames = F)
print(Table2.Sce3)
