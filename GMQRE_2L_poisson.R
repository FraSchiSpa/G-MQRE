GMQRE_2L <- function(y, x, group, qtl, tol = 1e-06, maxit = 100, k = 100, k_v = 100) {
  
  require(MASS)
  require(nlme)
  require(Matrix)
  library(lme4)
  
  my.psi <- function(u, q, k) {
    sm <- median(abs(u))/0.6745
    w <- psi.huber(u/sm, k)
    ww <- 2 * (1 - q) * w
    ww[u > 0] <- 2 * q * w[u > 0]
    w <- ww
    w * u
  }
  
  der.psi <- function(u, q, k) {
    sm <- median(abs(u))/0.6745
    u <- u/sm
    der.psi <- ifelse(abs(u) <= k, 1, 0)
    ww <- 2 * (1 - q) * der.psi
    ww[u > 0] <- 2 * q * der.psi[u > 0]
    w <- ww
    w
  }
  
  
  
  n = length(y)
  ni = table(group)
  m = length(ni)
  areanumber = m
  p = ncol(x)
  gg = unique(group)
  
  z = matrix(0, n, m)
  kk = 0
  for (j in 1:m) {
    for (i in 1:ni[j]) {
      kk = kk + 1
      z[kk, j] = 1
    }
  }
  
  mod <- glmer(y ~ x - 1 + (1 | group), family = "poisson")
  beta1 <- fixef(mod)
  sigma1 <- as.numeric(VarCorr(mod))
  v0 <- c(ranef(mod)$group)$`(Intercept)`
  
  beta.glmer <- beta1
  sigma.glmer <- sigma1
  v0.glmer <- v0
  mu.glmer <- c(x %*% beta.glmer) + rep(v0.glmer, times = c(ni))
  fit.glmer <- exp(mu.glmer)
  
  
  
  const <- 4 * k^2 * (1 - pnorm(k)) * ((1 - qtl)^2 + qtl^2) - 4 * k * dnorm(k) * 
    ((1 - qtl)^2 + qtl^2) + 4 * (1 - qtl)^2 * (pnorm(0) - (1 - pnorm(k))) + 4 * 
    qtl^2 * (pnorm(k) - pnorm(0))
  K2_value <- const
  K2 <- diag(K2_value, n)
  
  
  
  beta.hat <- matrix(0, (maxit + 1), p)
  u.hat = matrix(0, (maxit + 1), m)
  sigma2u.hat <- NULL
  
  beta.hat[1, ] <- beta1
  u.hat[1, ] <- v0
  sigma2u.hat[1] <- sigma1
  
  for (iiter in 1:maxit) {
    # Estimation of beta and sigma
    
    iter <- 0
    ZZ <- z %*% t(z)
    
    
    while (TRUE) {
      # STEP 1 Estimation of beta
      xbeta <- c(x %*% beta1)
      mu <- xbeta + rep(v0, times = c(ni))
      fit <- exp(mu)
      R <- Diagonal(x = exp(-mu))
      G <- Diagonal(x = rep(sigma1, areanumber))
      e.star <- (y - fit) * exp(-mu)
      ystar <- mu + e.star
      V <- R + z %*% G %*% t(z)
      V.inv <- chol2inv(chol(V))
      G.inv <- chol2inv(chol(G))
      R.inv <- chol2inv(chol(R))
      U <- Diagonal(x = diag(V))
      U.inv <- chol2inv(chol(U))
      r <- c(sqrt(U.inv) %*% (ystar - xbeta))
      psi.r <- my.psi(as.vector(r[[1]]), k = k, q = qtl)
      der.psi.r <- der.psi(as.vector(r[[1]]), k = k, q = qtl)
      qq <- V.inv %*% sqrt(U) %*% psi.r
      q1 <- t(x) %*% qq
      KK5 <- sqrt(U) %*% V.inv
      M1 <- t(x) %*% sqrt(U.inv) %*% Diagonal(x = der.psi.r) %*% KK5 %*% x
      beta <- beta1 + c(solve(M1) %*% q1)[[1]]
      
      # Prediction Random Effects
      zv0 <- rep(v0, times = c(ni))
      r1 <- c(sqrt(R.inv) %*% (ystar - xbeta - zv0))
      psi.r1 <- my.psi(as.vector(r1[[1]]), k = k_v, q = qtl)
      
      v1 <- c(sqrt(G.inv) %*% v0)
      psi.v1 <- my.psi(as.vector(v1[[1]]), k = k_v, q = qtl)
      
      H <- t(z) %*% sqrt(R.inv) %*% psi.r1 - sqrt(G.inv) %*% psi.v1
      E.psi.der <- pnorm(k_v) - pnorm(-k_v)
      
      HH <- t(z) %*% sqrt(R.inv) %*% diag(rep(E.psi.der, n)) %*% sqrt(R.inv) %*% 
        z + sqrt(G.inv) %*% diag(rep(E.psi.der, m)) %*% sqrt(G.inv)
      
      rob.v <- v0 + c(solve(HH) %*% as.vector(H))[[1]]
      
      fehler <- sum(as.numeric(abs(beta - beta1))) + sum(abs(rob.v - v0))
      ifelse(iter < maxit, ifelse(fehler > tol, {
        iter = iter + 1
      }, {
        break
      }), {
        break
      })
      beta1 <- as.vector(beta)
      v0 <- as.vector(rob.v)
    }
    beta.hat[iiter + 1, ] <- beta1
    u.hat[iiter + 1, ] <- v0
    
    iter1 <- 0
    xbeta <- c(x %*% beta1)
    mu <- xbeta + rep(v0, times = c(ni))
    fit <- exp(mu)
    R <- Diagonal(x = exp(-mu))
    R.inv <- chol2inv(chol(R))
    
    e.star <- (y - fit) * exp(-mu)
    ystar <- mu + e.star
    
    while (TRUE) {
      G <- Diagonal(x = rep(sigma1, areanumber))
      Ti <- (1/sigma1) * sum(diag(solve(solve(G) + t(z) %*% solve(R) %*% (z))))
      r1 <- c((1/sqrt(sigma1)) * (v0))
      psi.r1 <- my.psi(as.vector(r1), k = k_v, q = qtl)
      
      sigma = (1/(K2[1, 1] * (m - Ti))) * (sigma1 * sum(psi.r1^2))
      fehler1 <- abs(sigma - sigma1)
      ifelse(iter1 < maxit, ifelse(fehler1 > tol, {
        iter1 = iter1 + 1
      }, {
        break
      }), {
        break
      })
      sigma1 <- sigma
    }
    
    sigma2u.hat[iiter + 1] <- sigma1
    
    
    diff <- (sigma2u.hat[iiter + 1] - sigma2u.hat[iiter])^2 + sum((beta.hat[iiter + 
                                                                              1, ] - beta.hat[iiter, ])^2) + sum((u.hat[iiter + 1, ] - u.hat[iiter, 
                                                                                                                                             ])^2)
    done <- (diff < tol)
    if (done) 
      break
  }
  
  
  
  
  
  
  beta1 = beta.hat[iiter + 1, ]
  v0 = rob.eblup.v = u.hat[iiter + 1, ]
  sigma1 = sigma2u.hat[iiter + 1]
  
  xbeta <- c(x %*% beta1)
  mu <- xbeta + rep(v0, times = c(ni))
  fit <- exp(mu)
  sigma2.e <- exp(-mu)
  e.star <- (y - fit) * exp(-mu)
  ystar <- mu + e.star
  R <- Diagonal(x = exp(-mu))
  G <- Diagonal(x = rep(sigma1, areanumber))
  V <- R + z %*% G %*% t(z)
  V.inv <- chol2inv(chol(V))
  U <- Diagonal(x = diag(V))
  U.inv <- chol2inv(chol(U))
  r <- c(sqrt(U.inv) %*% (ystar - xbeta))
  psi.r <- my.psi(as.vector(r[[1]]), k = k, q = qtl)
  der.psi.r <- der.psi(as.vector(r[[1]]), k = k, q = qtl)
  
  
  # STANDARD ERROR BETA
  #--------------------
  si = array(c(rep(0, (m * p))), dim = c(p, p, m))
  Hi = array(c(rep(0, (m * p))), dim = c(p, p, m))
  
  for (i in 1:m) {
    zi = matrix(rep(1, ni[i]), ni[i], 1)
    Rh = Diagonal(x = sigma2.e[group == i])
    Vh <- Rh + (sigma1 * zi %*% t(zi))
    Vih <- chol2inv(chol(Vh))
    Uh <- diag(diag(Vh), ni[i])
    Uih <- chol2inv(chol(Uh))
    
    xi <- matrix(x[group == i, ], nrow = ni[i], ncol = p)
    
    res1 <- r[[1]][group == i]
    res2 <- psi.r[group == i]
    res3 <- der.psi.r[group == i]
    
    si[, , i] <- as.matrix(t(xi) %*% Vih %*% sqrt(Uh) %*% res2 %*% t(res2) %*% 
                             sqrt(Uh) %*% Vih %*% xi)
    Hi[, , i] <- as.matrix(t(xi) %*% Vih %*% diag(res3, ncol = ni[i]) %*% xi)
  }
  
  B1 = matrix(0, p, p)
  for (i in 1:p) {
    for (j in 1:p) {
      B1[i, j] = sum(si[i, j, ])
    }
  }
  
  C1 = matrix(0, p, p)
  for (i in 1:p) {
    for (j in 1:p) {
      C1[i, j] = sum(Hi[i, j, ])
    }
  }
  
  var.beta = solve(C1) %*% B1 %*% t(solve(C1))
  
  sqrt.beta = NULL
  for (oo in 1:p) {
    sqrt.beta[oo] = sqrt(var.beta[oo, oo])
  }
  
  zd <- beta1/(sqrt.beta)
  sig <- 0
  
  for (oo in 1:p) {
    {
      if (zd[oo] > 0) 
        sig[oo] <- (1 - pnorm(zd[oo])) * 2 else sig[oo] <- (pnorm(zd[oo])) * 2
    }
  }
  
  
  Beta = beta1
  Std.Error = (sqrt.beta)
  z_value = (zd)
  p_value = (sig)
  risultati <- cbind(Beta, Std.Error, z_value, p_value)
  
  nnn = NULL
  if (p > 1) {
    for (oo in 2:p) {
      tmp.n = paste("X", (oo - 1))
      nnn = c(nnn, tmp.n)
    }
  }
  
  if (p == 1) 
    res.b = data.frame(round(risultati, 5), row.names = c("Const"))
  if (p > 1) 
    res.b = data.frame(round(risultati, 5), row.names = c("Const", nnn))
  #--------------------
  
  
  
  
  list(fixed = res.b, sigma.u = sigma1, sigma2.e = sigma2.e, quantile = qtl, rob.eblup.v = v0, 
       k = k, k_v = k_v, diff = diff, res.q = r)
}