library(MASS) # for pseudo-inverse matrix (ginv)
library(Matrix)
library(mvtnorm)
library(sn)
#library(ccgarch)

###########################
# Tukey--Hanning window
THkernel <- function(x){
  if (x<=1 && x>=-1){
    k <- (1+cos(pi*x))/2
  } else{
    k <- 0
  }
  return(k)
}

########################### NOISE VARIANCE
# matype variance corresponding to "\Sigma" in the paper
matype <- function(coef, adim){
  diags <- list(array(1, adim), array(coef, adim - 1))
  s1 <- bandSparse(n=adim, m=adim, k = c(0, 1), diag = c(diags[1], diags[2]), symm=TRUE)
  array(s1, dim=c(adim, adim))
}

# matype(0.5, 3)
# matype(0.1, 9)

RE_var<-function(adim){
  
  diags <- list(rep(c(3, 2, 1), adim/3), rep(c(1,-0.5, 0), length =(adim-1)), rep(c(0.008, 0, 0), length =(adim-2)))
  s1 <- bandSparse(n=adim, m=adim, k = c(0, 1, 2), diag = c(diags[1], diags[2], diags[3]), symm=TRUE)
  
  return(array(s1, dim=c(adim, adim)))
  
}

FE_vec <- function(adim){
  
  return(0.1*(adim)^{-(2*seq(1:adim))/3})
  
}

###########################
# corresponding to "\Phi" in the paper
coefmat <- function(adim){
  diags <- list(array(rep(c(0.7, -0.5, 0.3), length=adim)), array(rep(c(0, -0.1, 0), length=adim)), array(rep(c(0.3, 0, 0), length=adim)))
  s1 <- bandSparse(adim, k = -c(0, 1, 2), diag = c(diags[1], diags[2], diags[3]), symm=F)
  array(s1, dim=c(adim, adim))
}

#coefmat(3)
#coefmat(9)

coefmat_iid <- function(adim){
  diags <- list(array(rep(c(0.5, 0.5, 0.5), length=adim)), array(rep(c(0, 0, 0), length=adim)), array(rep(c(0, 0, 0), length=adim)))
  s1 <- bandSparse(adim, k = -c(0, 1, 2), diag = c(diags[1], diags[2], diags[3]), symm=F)
  array(s1, dim=c(adim, adim))
}

#coefmat_iid(3)
#coefmat_iid(9)

###########################

garch <- function(nobs, adim, A, R){
  a <- array(1, adim)
  # A <- 0.1 * coefmat(adim)
  B <- 0.1 * diag(adim)
  #  R <- matype(0.5, adim)
  
  X <- eccc.sim(nobs,a, A, B, R, model="extended")$eps
  
  while(anyNA(X)==TRUE){
    X <- eccc.sim(nobs,a, A, B, R, model="extended")$eps
    
  }
  
  return(X)
  # burn-out period is 1000
  # d.f. of t-dist. is inf, this means its innovation follows Gaussian dist.
}

garch_iid <- function(nobs, adim){
  X <- array(0, dim=c(nobs,adim))
  
  for (i in 1:adim){
    X[,i] <- eccc.sim(nobs, 1, 0.05, 0.1, 1, model="extended")$eps
    
  }
  
  while(anyNA(X)==TRUE){
    
    for (i in 1:adim){
      X[,i] <- eccc.sim(nobs, 1, 0.05, 0.1, 1, model="extended")$eps
      
    }
    
  }
  
  return(X)
  # burn-out period is 1000
  # d.f. of t-dist. is inf, this means its innovation follows Gaussian dist.
}


#error 1,2,3 correspond to norm, t, skew-normal dists, respectively

VMA1 <- function(n, n_start, coef, p, sigma, error){
  
  shape <- 50
  y1 <- array(0,dim=c(p,(n+n_start)))
  y2 <- array(0,dim=c(p,(n+n_start)))
  
  x <- array(0,dim=c((n+n_start),p))
  error1 <- numeric(p)
  error2 <- numeric(p)
  
  if (error==1){
    y1[,1] <- t(rmvnorm(1, rep(0, p), sigma))
    
  } else if (error==2) {
    y1[,1] <- t(rmvt(1, delta = rep(0, p), sigma, df = 5))
    
  } else if (error==3){
    y1[,1] <- t(sweep(rmsn(1, xi=rep(0, p), Omega=sigma, alpha=rep(c(shape), length=p)), 2, sqrt(2/pi)*sigma%*%rep(c(shape), length=p)/as.numeric(sqrt(1+rep(c(shape), length=p)%*% sigma %*% rep(c(shape), length=p)))))
    
  } else{}
  
  y2[,2] <- coef %*% y1[,1]
  
  for (t in 2:(n+n_start-1)){
    
    if (error==1){
      y1[,t] <- t(rmvnorm(1, rep(0, p), sigma))
      y2[,(t+1)] <- coef %*% y1[,t]
      
    } else if (error==2){
      y1[,t] <- t(rmvt(1, delta = rep(0, p), sigma, df = 5))
      y2[,(t+1)] <- coef %*% y1[,t]
      
    } else if (error==3){
      y1[,t] <- t(sweep(rmsn(1, xi=rep(0, p), Omega=sigma, alpha=rep(c(shape), length=p)), 2, sqrt(2/pi)*sigma%*%rep(c(shape), length=p)/as.numeric(sqrt(1+rep(c(shape), length=p)%*% sigma %*% rep(c(shape), length=p)))))
      y2[,(t+1)] <- coef %*% y1[,t]
      
    }  else{}
    
  } 
  
  if (error==1){
    y1[,(n+n_start)] <- t(rmvnorm(1, rep(0, p), sigma))
    
  } else if (error==2) {
    y1[,(n+n_start)] <- t(rmvt(1, delta = rep(0, p), sigma, df = 5))
    
  } else if (error==3){
    y1[,(n+n_start)] <- t(sweep(rmsn(1, xi=rep(0, p), Omega=sigma, alpha=rep(c(shape), length=p)), 2, sqrt(2/pi)*sigma%*%rep(c(shape), length=p)/as.numeric(sqrt(1+rep(c(shape), length=p)%*% sigma %*% rep(c(shape), length=p)))))
    
  } else{}
  
  x <- t(y2+y1)
  
  return(x[(n_start+1):(n+n_start),])
  
}


VMA1_iid <- function(n, n_start, coef, p, error){
  
  shape <- 50
  
  y1 <- array(0,dim=c(p,(n+n_start)))
  y2 <- array(0,dim=c(p,(n+n_start)))
  
  x <- array(0,dim=c((n+n_start),p))
  error1 <- numeric(p)
  error2 <- numeric(p)
  
  if (error==1){
    y1[,1] <- t(rnorm(p, mean=0, sd=1))
    
  } else if (error==2) {
    y1[,1] <- t(rt(p, df = 5))
    
  } else if (error==3){
    y1[,1] <- t(rsn(p, xi=0, omega=1, alpha=shape) - shape/sqrt(1+shape^2)*sqrt(2)/sqrt(pi))
    
  } else{}
  
  y2[,2] <- coef %*% y1[,1]
  
  for (t in 2:(n+n_start-1)){
    
    if (error==1){
      y1[,t] <- t(rnorm(p, mean=0, sd=1))
      y2[,(t+1)] <- coef %*% y1[,t]
      
    } else if (error==2) {
      y1[,t] <- t(rt(p, df = 5))
      y2[,(t+1)] <- coef %*% y1[,t]
      
    } else if (error==3){
      y1[,t] <- t(rsn(p, xi=0, omega=1, alpha=shape) - shape/sqrt(1+shape^2)*sqrt(2)/sqrt(pi))
      y2[,(t+1)] <- coef %*% y1[,t]
      
    }  else{}
    
  } 
  
  if (error==1){
    y1[,(n+n_start)] <- t(rnorm(p, mean=0, sd=1))
    
  } else if (error==2) {
    y1[,(n+n_start)] <- t(rt(p, df = 5))
    
  } else if (error==3){
    y1[,(n+n_start)] <- t(rsn(p, xi=0, omega=1, alpha=shape) - shape/sqrt(1+shape^2)*sqrt(2)/sqrt(pi))
    
  } else{}
  
  x <- t(y2+y1)
  
  return(x[(n_start+1):(n+n_start),])
  
}


# VAR(1) generation function for uncorrelated (iid) errors
VAR1_iid <- function(n, n_start, coef, p, error){
  shape <- 50
  x <- array(0, dim=c((n+n_start), p))
  
  # Generate innovations (error terms) all at once to speed up computation
  if (error == 1) {
    eps <- matrix(rnorm((n+n_start)*p, mean=0, sd=1), ncol=p)
  } else if (error == 2) {
    eps <- matrix(rt((n+n_start)*p, df=5), ncol=p)
  } else if (error == 3) {
    # Same centering adjustment as in VMA1_iid
    eps_raw <- rsn((n+n_start)*p, xi=0, omega=1, alpha=shape) - shape/sqrt(1+shape^2)*sqrt(2)/sqrt(pi)
    eps <- matrix(eps_raw, ncol=p)
  }
  
  x[1,] <- eps[1,]
  for (t in 2:(n+n_start)){
    x[t,] <- as.numeric(coef %*% x[t-1,]) + eps[t,]
  }
  return(x[(n_start+1):(n+n_start),])
}

# VAR(1) generation function for correlated errors
VAR1 <- function(n, n_start, coef, p, sigma, error){
  shape <- 50
  x <- array(0, dim=c((n+n_start), p))
  
  # Generate innovations (error terms) all at once
  if (error == 1) {
    eps <- rmvnorm((n+n_start), rep(0, p), sigma)
  } else if (error == 2) {
    eps <- rmvt((n+n_start), delta = rep(0, p), sigma = sigma, df = 5)
  } else if (error == 3) {
    # Vectorized centering adjustment, same as in VMA1
    alpha_vec <- rep(shape, p)
    mean_adj <- sqrt(2/pi) * sigma %*% alpha_vec / as.numeric(sqrt(1 + t(alpha_vec) %*% sigma %*% alpha_vec))
    eps_raw <- rmsn((n+n_start), xi=rep(0, p), Omega=sigma, alpha=alpha_vec)
    eps <- sweep(eps_raw, 2, mean_adj)
  }
  
  x[1,] <- eps[1,]
  for (t in 2:(n+n_start)){
    x[t,] <- as.numeric(coef %*% x[t-1,]) + eps[t,]
  }
  return(x[(n_start+1):(n+n_start),])
}


GALTmethod_subsample <- function(data, n, b){
  a <- length(data[, 1, 1])
  p <- length(data[1, , 1])
  
#########################################################
# full sample statistic
  
  y_ap    <- array(0, c(a, p))
  y_p     <- numeric(p)
  vec_y   <- numeric((a * p))
  
  # bar y_{i.}
  for (i in 1:a) {
    for (j in 1:p) {
      y_ap[i, j] <- sum(data[i, j, 1:n[i]]) / n[i]
    }
  }
  
  # bar y_{..}
  for (j in 1:p) {
    y_p[j] <- y_p[j] + sum(y_ap[, j]) / a
  }
  
  # the large vector in our test statistic
  for (i in 1:a) {
    vec_y[((i - 1) * p + 1):(i * p)] <- y_ap[i, ] - y_p
  }
  
  T_n <- min(n) * t(vec_y) %*% vec_y
  
#########################################################
# sub sample statistic
  
  T_b <- numeric(min(n) - b + 1)
  pval <- numeric(min(n) - b + 1)
  
  for (s in 1:(min(n) - b + 1)) {
    
    sub_y_ap    <- array(0, c(a, p))
    sub_y_p     <- numeric(p)
    sub_vec_y   <- numeric((a * p))
    
    # bar y_{i.}
    for (i in 1:a) {
      for (j in 1:p) {
        sub_y_ap[i, j] <- sum(data[i, j, (s:(s + b - 1))]) / b
      }
    }
    
    # bar y_{..}
    for (j in 1:p) {
      sub_y_p[j] <- sub_y_p[j] + sum(sub_y_ap[, j]) / a
    }
    
    # the large vector in our test statistic
    for (i in 1:a) {
      sub_vec_y[((i - 1) * p + 1):(i * p)] <- sub_y_ap[i, ] - sub_y_p
    }
    
    T_b[s] <- b * t(sub_vec_y) %*% sub_vec_y
    pval[s] <- (T_b[s] > T_n)
  }

  pval_mean <- mean(pval)

  return(pval_mean)
}

################################################################################
################################################################################

GALTmethod_subsample_for_block_size <- function(data, n, b, alpha) {
  a <- length(data[, 1, 1])
  p <- length(data[1, , 1])
  
  #########################################################
  # full sample statistic
  
  y_ap    <- array(0, c(a, p))
  y_p     <- numeric(p)
  vec_y   <- numeric((a * p))
  
  # bar y_{i.}
  for (i in 1:a) {
    for (j in 1:p) {
      y_ap[i, j] <- sum(data[i, j, 1:n[i]]) / n[i]
    }
  }
  
  # bar y_{..}
  for (j in 1:p) {
    y_p[j] <- y_p[j] + sum(y_ap[, j]) / a
  }
  
  # the large vector in our test statistic
  for (i in 1:a) {
    vec_y[((i - 1) * p + 1):(i * p)] <- y_ap[i, ] - y_p
  }
  
  T_n <- min(n) * t(vec_y) %*% vec_y
  
  #########################################################
  # sub sample statistic
  
  T_b <- numeric(min(n) - b + 1)
  pval <- numeric(min(n) - b + 1)
  
  for (s in 1:(min(n) - b + 1)) {
    
    sub_y_ap    <- array(0, c(a, p))
    sub_y_p     <- numeric(p)
    sub_vec_y   <- numeric((a * p))
    
    # bar y_{i.}
    for (i in 1:a) {
      for (j in 1:p) {
        sub_y_ap[i, j] <- sum(data[i, j, (s:(s + b - 1))]) / b
      }
    }
    
    # bar y_{..}
    for (j in 1:p) {
      sub_y_p[j] <- sub_y_p[j] + sum(sub_y_ap[, j]) / a
    }
    
    # the large vector in our test statistic
    for (i in 1:a) {
      sub_vec_y[((i - 1) * p + 1):(i * p)] <- sub_y_ap[i, ] - sub_y_p
    }
    
    T_b[s] <- b * t(sub_vec_y) %*% sub_vec_y
    pval[s] <- (T_b[s] > T_n)
  }
  
  pval_mean <- mean(pval)
  crit_val <- quantile(T_b, probs = 1 - alpha)
  
  return(list(　　  pval = pval_mean, 
                crit_val = as.numeric(crit_val))
  )
}
#########################################################
# Minimum Volatility Method for Block Size Selection

minimum_volatility_b <- function(data, n, c_min = 2, c_max = 5, step_b = 1, alpha = 0.05, k = 1, show_plot = FALSE) {
  # Get the minimum sample size (n_min)
  n_min <- min(n)
  
  # Calculate b_min and b_max directly based on the theoretical rate O(n^(1/3))
  b_min <- floor(c_min * (n_min^(1/3)))
  b_max <- floor(c_max * (n_min^(1/3)))
  
  # Generate the grid of b values (ensuring no duplicates)
  b_grid <- seq(b_min, b_max, by = step_b)
  
  # Vector to store critical values for each block size b
  crit_vals <- numeric(length(b_grid))
  
  # 1. Execute subsampling for each b to obtain the critical value
  for (m in 1:length(b_grid)) {
    b <- b_grid[m]
    res <- GALTmethod_subsample_for_block_size(data, n, b, alpha)
    crit_vals[m] <- res$crit_val
  }
  
  volatilities <- numeric(length(b_grid))
  
  # 2. Calculate volatility (local standard deviation within a window of +/- k)
  for (m in 1:length(b_grid)) {
    # Start and end indices of the window (handling boundaries)
    idx_start <- max(1, m - k)
    idx_end <- min(length(b_grid), m + k)
    
    # Calculate local standard deviation
    volatilities[m] <- sd(crit_vals[idx_start:idx_end])
  }
  
  # 3. Find the block size with the minimum volatility
  best_idx <- which.min(volatilities)
  best_b <- b_grid[best_idx]
  
  # [Visual Check] Plot the critical values against block sizes
  if (show_plot) {
  plot(b_grid, crit_vals, type = "o", col = "blue", pch = 16,
       xlab = "Block size (b)", ylab = "Critical Value (1-alpha quantile)",
       main = "Minimum Volatility Method")
  abline(v = best_b, col = "red", lty = 2)
  legend("topleft", legend = paste("Optimal b =", best_b), text.col = "red", bty = "n")
  }
  
  return(list(optimal_b = best_b, 
              b_grid = b_grid, 
              crit_vals = crit_vals, 
              volatilities = volatilities))
}


##################################################################################################
GALTmethod_unbalanced <- function(data, n){
  
  a <- length(data[,1,1])
  p <- length(data[1,,1])
  
  #n <- length(data[1,1,])
  M <- floor(3 * min(n)^{1/5})
  
  y_ap    <- array(0,c(a,p))
  y_p     <- numeric(p)
  vec_y   <- numeric((a*p)) 
  spec    <- array(0,c((a*p),(a*p)))
  hatV2   <- array(0,c((a*p),(a*p)))
  hatV3   <- array(0,c(p,p))
  hatV4   <- array(0,c((a*p),(a*p)))
  hatV    <- array(0,c((a*p),(a*p)))
  
  # bar y_{i.}
  for (i in 1:a){
    for (j in 1:p){
      y_ap[i,j] <- sum(data[i,j,1:n[i]])/n[i]
    }
  }
  
  # bar y_{..}
  for (j in 1:p){
    y_p[j] <- y_p[j] + sum(y_ap[,j])/a
  }
  
  
  # the large vector in our test statistic
  for (i in 1:a){
    vec_y[((i-1)*p+1):(i*p)] <- y_ap[i,] - y_p
  }
  
  # compute the estimate for spectral density matrix * (2pi)
  for (i1 in 1:a){
    for (i2 in 1:a){
      
      # We have to divide the code by cases p=1 and p>1
      if (p==1){
        
        for (h in 0:M){
          spec[i1,i2] <- spec[i1,i2] + min(n[i1]/sum(n), n[i2]/sum(n))/(n[i1]/sum(n) * n[i2]/sum(n)) * THkernel(h/M) * t(data[i1,,(1+h):min(n[i1],n[i2])]-y_ap[i1,]) %*% (data[i2,,1:(min(n[i1],n[i2])-h)]-y_ap[i2,])/(min(n[i1],n[i2])-abs(h))
        }
        
        for (h in (-M):(-1)){
          spec[i1,i2] <- spec[i1,i2] + min(n[i1]/sum(n), n[i2]/sum(n))/(n[i1]/sum(n) * n[i2]/sum(n)) * THkernel(h/M) * t(data[i1,,1:(min(n[i1],n[i2])+h)]-y_ap[i1,]) %*% (data[i2,,(-h+1):min(n[i1],n[i2])]-y_ap[i2,])/(min(n[i1],n[i2])-abs(h))
        }
      } else{
        for (h in 0:M){
          spec[((i1-1)*p+1):(i1*p),((i2-1)*p+1):(i2*p)] <- spec[((i1-1)*p+1):(i1*p),((i2-1)*p+1):(i2*p)] + min(n[i1]/sum(n), n[i2]/sum(n))/(n[i1]/sum(n) * n[i2]/sum(n)) * THkernel(h/M) * (data[i1,,(1+h):min(n[i1],n[i2])]-y_ap[i1,]) %*% t(data[i2,,1:(min(n[i1],n[i2])-h)]-y_ap[i2,])/(min(n[i1],n[i2])-abs(h))
        }
        
        for (h in (-M):(-1)){  
          spec[((i1-1)*p+1):(i1*p),((i2-1)*p+1):(i2*p)] <- spec[((i1-1)*p+1):(i1*p),((i2-1)*p+1):(i2*p)] + min(n[i1]/sum(n), n[i2]/sum(n))/(n[i1]/sum(n) * n[i2]/sum(n)) * THkernel(h/M) * (data[i1,,1:(min(n[i1],n[i2])+h)]-y_ap[i1,]) %*% t(data[i2,,(-h+1):min(n[i1],n[i2])]-y_ap[i2,])/(min(n[i1],n[i2])-abs(h))
        }
      }
    }
  }
  
  #################################################
  # true spectra ### to confirm it works
  #AR1
  #spec <- solve(diag(2)-coef)%*%solve(diag(2)-coef)
  #spec <- solve(diag(3)-coef)%*%solve(diag(3)-coef)
  
  #MA1
  #spec <- (diag(2)+coef)%*%(diag(2)+coef)
  #spec <- (diag(3)+coef)%*%(diag(3)+coef)
  #################################################
  
  
  # second term of hat V
  for (i1 in 1:a){
    for (i2 in 1:a){
      for (i3 in 1:a){
        hatV2[((i1-1)*p+1):(i1*p),((i2-1)*p+1):(i2*p)] <- hatV2[((i1-1)*p+1):(i1*p),((i2-1)*p+1):(i2*p)] + (spec[((i1-1)*p+1):(i1*p),((i3-1)*p+1):(i3*p)] + spec[((i3-1)*p+1):(i3*p),((i2-1)*p+1):(i2*p)]) / a
      }
    }
  }
  
  # preparation for third term of hat V
  for (i3 in 1:a){
    for (i4 in 1:a){
      hatV3[,] <- hatV3[,] + (spec[((i3-1)*p+1):(i3*p),((i4-1)*p+1):(i4*p)]) / a^2
    }
  }
  
  # third term of hat V
  for (i1 in 1:a){
    for (i2 in 1:a){
      hatV4[((i1-1)*p+1):(i1*p),((i2-1)*p+1):(i2*p)] <- hatV3[,]
    }
  }
  
  #hat V
  hatV <- spec - hatV2 + hatV4
  
  Tn <- numeric(0)
  
  ################################################
  #generalized inverse
  
  Tn <- sum(n) * (t(vec_y)%*% ginv(hatV) %*% vec_y)
  df <- qr(hatV)$rank #(a-1)*p
  pval <- pchisq(Tn, df, lower.tail=FALSE)
  
  ##############################################
  #competitor Nagahata & Taniguchi 2018
  
  Tn_normalize_spec <- array(0, dim=c(p,p))
  Tn_NTstat <- numeric(1)
  
  for (i in 1:a){
    Tn_normalize_spec <- Tn_normalize_spec + spec[((i-1)*p+1):(i*p),((i-1)*p+1):(i*p)]/(a)
  }
  
  for (i in 1:a){
    Tn_NTstat <- Tn_NTstat + sum(n) * t(y_ap[i,] - y_p) %*% solve(Tn_normalize_spec) %*% (y_ap[i,] - y_p)
  }
  
  df_NTstat <- (a-1)*p
  pval_NTstat <- pchisq(Tn_NTstat, df_NTstat, lower.tail=FALSE)
  
  ##############################################
  res <- list(Tn   = Tn,
              pval = pval,
              rank = df,
              Tn_NTstat   = Tn_NTstat,
              pval_NTstat = pval_NTstat,
              rank_NTstat = df_NTstat)
  
  return(res)
}
