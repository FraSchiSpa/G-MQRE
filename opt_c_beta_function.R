tun_function=function(y,x,group, qtl=0.50,k=1.345,k_v=1.345, k.ini=1.31)
{
  
  # 1. Fit G-MQRE with c=1.345 and c_u=1.345
  
  gmqre.1345<-GMQRE_2L(y=y,x=x,group=group,
                       qtl=qtl,tol=1e-06,maxit=100,k=k,k_v=k_v)
  
  # save residuals (and variance components for estimating G, R and V)
  sigma2.e=gmqre.1345$sigma2.e
  sigma2.u=gmqre.1345$sigma.u
  residuals=gmqre.1345$res.q
  
  # find the value that maximize the inverse of var beta
  # definig a fine grid of value for c 
  opt_c_beta<-function(y,x,group, sigma2.e, sigma2.u, residuals, 
                       c_vek=seq(from=1,to=4,by=0.01))
  {
    # residuals are calculated from g-mqre with c=c_u=1.345
    my.psi<-function(u,q,k){
      sm<-median(abs(u))/0.6745
      w <- psi.huber(u/sm,k)
      ww <- 2 * (1 - q) * w
      ww[u> 0] <- 2 * q * w[u > 0]
      w <- ww
      w*u
    }
    
    der.psi<-function(u,q,k){
      sm<-median(abs(u))/0.6745
      u<-u/sm
      der.psi <- ifelse(abs(u) <= k, 1, 0)
      ww <- 2 * (1 - q) * der.psi
      ww[u> 0] <- 2 * q * der.psi[u > 0]
      w <- ww
      w
    }
    
    n=length(y)
    ni=table(group)
    m=length(ni)
    areanumber=m
    p=ncol(x)
    gg=unique(group)  
    sigma1=sigma2.u 

    si=array(c(rep(0,(m*p))),dim=c(p,p,m)) 
    Hi=array(c(rep(0,(m*p))),dim=c(p,p,m))
    r=residuals
    var.beta<-matrix(0,length(c_vek),p)
    
    # now I have to calculate psi(r) for different values of the tuning constant
    # and using these different values I re-calcualte the variance
    
    for(ii in 1:length(c_vek)){
      
      psi.r <- my.psi(as.vector(r[[1]]), k = c_vek[ii], q=qtl)
      der.psi.r <- der.psi(as.vector(r[[1]]), k = c_vek[ii], q=qtl)
      
      for (i in 1:m)
      {
        zi=matrix(rep(1,ni[i]),ni[i],1)
        Rh= Diagonal(x = sigma2.e[group==i])
        Vh<-Rh+(sigma1*zi%*%t(zi))
        Vih<-chol2inv(chol(Vh))
        Uh <- diag(diag(Vh),ni[i])
        Uih <- chol2inv(chol(Uh))
        
        xi<-matrix(x[group==i,],nrow=ni[i],ncol=p)
        
        res1<-r[[1]][group==i]
        res2<-psi.r[group==i]
        res3<-der.psi.r[group==i]
        
        si[,,i]<-as.matrix(t(xi)%*%Vih%*%sqrt(Uh)%*%res2%*%t(res2)%*%sqrt(Uh)%*%Vih%*%xi)
        Hi[,,i]<-as.matrix(t(xi)%*%Vih%*%diag(res3,ncol=ni[i])%*%xi)
      }
      
      B1=matrix(0,p,p)
      for(i in 1:p){
        for(j in 1:p){
          B1[i,j]=sum(si[i,j,])
        }
      }
      
      C1=matrix(0,p,p)
      for(i in 1:p){
        for(j in 1:p){
          C1[i,j]=sum(Hi[i,j,])
        }}
      
      var.beta[ii,]=diag(solve(C1)%*%B1%*%t(solve(C1)))
      
    }
    
    # now I define the inverse of the variance summing all the variances of the regressors
    
    inv.var.beta<-1/rowSums(var.beta)
    
    # find the values of c that maximise inv.var.beta
    
    c_opt<-rep(0,length(c_vek))
    
    c_opt=c_vek[match(max(inv.var.beta),inv.var.beta)]
    
    list(c_opt=c_opt,var.beta=var.beta,inv.var.beta=inv.var.beta)
    
    
  }
  
  tun_con=opt_c_beta(y,x,group, sigma2.e, sigma2.u, residuals, 
                     c_vek=seq(from=k.ini,to=4,by=0.01))
  list(c_opt=tun_con$c_opt,var.beta=tun_con$var.beta,
       inv.var.beta=tun_con$inv.var.beta,
       Model=gmqre.1345)
  
  
}