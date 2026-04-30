theta <- c(0.01923*200,3.1028)
thetagpt <- c(4.48,2.73)
M <- 50000

Init_eyam_partial <- function(){
  i <- c(14, 22, 29, 20, 8, 8, 0)
  t <- c(0.5,1,1.5,2,2.5,3,4)
  
  plot(x = 1,
       type = "n",
       xlim = c(0, 4), 
       ylim = c(0, 260),
       pch = 16,
       xlab = "Time", 
       ylab = "No. of people")
  
  #points(t,s, col = "green", pch = 4)
  #points(t,i, col="red", pch = 4)
  
  eyamData <- matrix(nrow = 7,ncol=2)
  eyamData[,1] <- t
  eyamData[,2] <- i
  
  eyamData
}

poisProc <- function(beta, gamma, x0, deltaT, stopTime){
  times <- seq(0,stopTime,by=deltaT)
  
  res <- matrix(nrow = length(times), ncol = 3)
  res[,1] <- times
  res[1,-1] <- x0
  
  nT <- length(times)
  
  s <- integer(nT)
  i <- integer(nT)
  s[1] <- x0[1]
  i[1] <- x0[2]
  
  N <- sum(x0)
  
  for(j in 2:nT){
    sj <- s[j-1]
    ij <- i[j-1]
    
    iplus <- rpois(1, beta/N * sj * ij * deltaT)
    iminus <- rpois(1, gamma * ij * deltaT)
    
    s[j] <- sj - iplus
    i[j] <- ij + iplus - iminus
  }
  
  res[,2] <- s
  res[,3] <- i
  res
}

particleFilter <- function(theta, x0, deltaT, data, M){
  beta <- theta[1]
  gamma <- theta[2]
  
  nT <- nrow(data)
  pHatVec <- integer(nT)
  
  newdata <- matrix(data = NA, nrow = nT+1, ncol = 3)
  newdata[1,] <- c(0,x0[1], x0[2])
  newdata[-1,1] <- data[,1]
  newdata[-1,3] <- data[,2]
  
  for(i in 1:nT){
    sVec <- integer(M)
    wVec <- integer(M)
    xprev <- newdata[i,-1]
    
    for(j in 1:M){
      poisout <- poisProc(beta, gamma, xprev, deltaT, newdata[i+1,1]-newdata[i,1])
      poisout <- poisout[nrow(poisout),]
      
      wj <- ifelse(poisout[3] == newdata[i+1,3], 1, 0)
      sVec[j] <- poisout[2]
      wVec[j] <- wj
    }
    sAccept <- sample(sVec, 1 , prob = wVec)
    pHat <- sum(wVec)/M
    
    pHatVec[i] <- pHat
    newdata[i+1,2] <- sAccept
  }
  return(prod(pHatVec))
}

EyamPartial <- Init_eyam_partial()
x0Eyam <- c(254,7)

pmmhPartial <- function(N, init, V, M = 5000, dt = 0.001){
  thetamat <- matrix(0, ncol = 2, nrow = N)
  thetamat[1,] <- init
  
  Lcurr <- particleFilter(theta = init, x0 = x0Eyam, deltaT = dt, data = EyamPartial, M = M)
  acc <- 0
  
  for(i in 2:N){
    thetaStar <- mvrnorm(1, thetamat[i-1,], V)
    Lstar <- particleFilter(thetaStar, x0Eyam, dt, EyamPartial, M)
    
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

V <- diag(rep(0.005,2))
out <- pmmhPartial(100, thetagpt, V)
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
