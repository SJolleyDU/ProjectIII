theta <- c(0.01923*200,3.1028)
thetagpt <- c(4.48,2.73)
M <- 5000

Init_eyam <- function(){
  
  s <- c(254, 235, 201, 154, 121, 108, 97, 83)
  i <- c(7,14, 22, 29, 20, 8, 8, 0)
  t <- c(0,0.5,1,1.5,2,2.5,3,4)
  
  plot(x = 1,
       type = "n",
       xlim = c(0, 4), 
       ylim = c(0, 260),
       pch = 16,
       xlab = "Time", 
       ylab = "No. of people")
  
  #points(t,s, col = "green", pch = 4)
  #points(t,i, col="red", pch = 4)
  
  eyamData <- matrix(nrow = 8,ncol=3)
  eyamData[,1] <- t
  eyamData[,2] <- s
  eyamData[,3] <- i
}

dtmc_fast <- function(beta, gamma, x0, deltaT, stopTime){
  times <- seq(0, stopTime, by = deltaT)
  
  res <- matrix(nrow = length(times), ncol = 3)
  res[,1] <- times
  res[1,-1] <- x0
  
  nT <- length(times)
  
  s <- integer(nT)
  i <- integer(nT)
  s[1] <- x0[1]
  i[1] <- x0[2]
  
  N <- sum(x0)
  
  for(c in 2:nT){
    si <- s[c-1]
    ii <- i[c-1]
    
    pSI <- beta * si * ii / N * deltaT
    pIR <- gamma * ii * deltaT
    pStay <- max(0, 1 - pSI - pIR)
    
    u <- runif(1)
    
    if(u < pSI){
      s[c] <- si - 1
      i[c] <- ii + 1
    } else if(u < pSI + pIR){
      s[c] <- si
      i[c] <- ii - 1
    } else {
      s[c] <- si
      i[c] <- ii
    }
  }
  
  res[,2] <- s
  res[,3] <- i
  res
}

phat <- function(yprev, ycurr, theta, M){
  count <- 0
  for(j in 1:M){
    poismat <- dtmc_fast(theta[1],theta[2], yprev[-1], 0.001, ycurr[1] - yprev[1])
    if(all(poismat[nrow(poismat), -1] == ycurr[-1])){count <- count + 1}
  }
  return(count/M)
}

#DEBUGGING:
test <- function(){
  pvec <- rep(0,nrow(eyamData)-1)
  for(i in 1:(nrow(eyamData)-1)){
    pvec[i] <- phat(eyamData[i,], eyamData[i+1,],thetagpt,M)
  }
  pvec
}
test()
prod(pvec)
sum(log(pvec))
####


LHat <- function(data, theta, M){
  pvec <- rep(0,nrow(data)-1)
  for(i in 1:(nrow(data)-1)){
    pvec[i] <- phat(data[i,], data[i+1,],theta,M)
  }
  if(prod(pvec) == 0){return(-1e10)}else{
    return(sum(log(pvec)))}
}
LHat(eyamData, thetagpt, M)

LHat_fast <- function(data, theta, M){
  loglik <- 0
  
  for(i in 1:(nrow(data)-1)){
    p <- phat(data[i,], data[i+1,], theta, M)
    p <- max(p, 1e-12)
    loglik <- loglik + log(p)
  }
  
  loglik
}

LHat_fast(eyamData,thetagpt,5000)

pmmh <- function(N, init, V, M = 1000){
  thetamat <- matrix(0, ncol = 2, nrow = N)
  thetamat[1,] <- init
  
  Lcurr <- LHat_fast(eyamData, init, M)
  acc <- 0
  
  for(i in 2:N){
    thetaStar <- mvrnorm(1, thetamat[i-1,], V)
    Lstar <- LHat_fast(eyamData, thetaStar, M)
    
    logR <- Lstar - Lcurr + 
      dmnorm(thetamat[i-1,], thetaStar, V, log = TRUE) - dmnorm(thetaStar, thetamat[i-1,], V, log = TRUE)
    if(log(runif(1)) < min(0, logR)){
      thetamat[i,] <- thetaStar
      Lcurr <- Lstar
      acc <- acc + 1
    } else {
      thetamat[i,] <- thetamat[i-1,]
    }
  }
  
  cat("Acceptance:", 100*acc/(N-1), "\n")
  return(thetamat)
}

V <- diag(rep(0.05,2))
out <- pmmh(100, thetagpt, V)
plot(ts(out))
sigtune <- .25*sigtune

# Takes ~40 mins with M=N=1000, dt = 0.001! #
outTune <- pmmh(5000, thetagpt, sigtune)

par(mfrow = c(2,1))

plot(outTune[,1], type = "l",
     main = "Time Series for Beta",
     xlab = "Iteration",
     ylab = expression(beta))

plot(outTune[,2], type = "l",
     main = "Time Series for Gamma",
     ylab = expression(gamma),
     xlab = "Iteration")

par(mfrow = c(1,1))

burn <- 100
post <- outTune[(burn + 1):nrow(outTune), ]

par(mfrow = c(1,2))

hist(post[,1], breaks = 40, freq = FALSE,
     main = expression("Posterior of " * beta),
     xlab = expression(beta))

hist(post[,2], breaks = 40, freq = FALSE,
     main = expression("Posterior of " * gamma),
     xlab = expression(gamma))

par(mfrow = c(1,2))

plot(density(post[,1]),
     main = expression("Posterior density of " * beta),
     xlab = expression(beta),
     lwd = 2)

plot(density(post[,2]),
     main = expression("Posterior density of " * gamma),
     xlab = expression(gamma),
     lwd = 2)


par(mfrow = c(1,2))

hist(post[,1], breaks = 40, freq = FALSE,
     main = expression(beta),
     xlab = expression(beta))
lines(density(post[,1]), lwd = 2, col = "blue")

hist(post[,2], breaks = 40, freq = FALSE,
     main = expression(gamma),
     xlab = expression(gamma))

lines(density(post[,2]), lwd = 2, col = "red")

quantile(post[,1], c(0.025, 0.5, 0.975))
quantile(post[,2], c(0.025, 0.5, 0.975))

mean(post[,1]); sd(post[,1])
mean(post[,2]); sd(post[,2])

plot(post[,1], post[,2],
     pch = 16, cex = 0.4,
     xlab = expression(beta),
     ylab = expression(gamma),
     main = "Joint posterior")

library(MASS)
k <- kde2d(post[,1], post[,2])
contour(k, xlab = expression(beta), ylab = expression(gamma))
points(post[,1], post[,2], pch = ".", col = rgb(0,0,0,0.2))
