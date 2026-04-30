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

x0Test <- c(254,7)
partialTest <- EyamPartial[1,]

particleFilter(theta = thetaPost, x0 = x0Test, deltaT = 0.01, data = partialTest, M = 5000)
