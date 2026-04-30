theta <- c(0.01923*261,3.1028)
M <- 1000
deltaT <- 0.01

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
partialData <- Init_eyam_partial()
x0 <- c(254,7)

logPrior <- function(theta, a = c(10,2), b = c(5,2)){
  piBeta <- dgamma(theta[1], a[1], a[2], log = TRUE)
  piGamma <- dgamma(theta[2], b[1], b[2], log = TRUE)
  
  return(piBeta + piGamma)
}

poisProc <- function(beta, gamma, x0, deltaT, stopTime, popsize = 261){
  times <- seq(0,stopTime,by=deltaT)
  
  res <- matrix(nrow = length(times), ncol = 3)
  res[,1] <- times
  res[1,-1] <- x0
  
  nT <- length(times)
  
  s <- integer(nT)
  i <- integer(nT)
  s[1] <- x0[1]
  i[1] <- x0[2]
  
  N <- popsize
  
  for(j in 2:nT){
    sj <- s[j-1]
    ij <- i[j-1]
    
    iplus <- rpois(1, beta/N * sj * ij * deltaT)
    iminus <- rpois(1, gamma * ij * deltaT)
    
    s[j] <- sj - iplus
    i[j] <- ij + iplus - iminus
    
    if(i[j]<0){i[j] <- 0}
    if(s[j]<0){s[j] <- 0}
  }
  
  res[,2] <- s
  res[,3] <- i
  res
}

View(poisProc(theta[1],theta[2], x0, 0.01, 4))

pFilterLik <- function(theta, x0, deltaT, data, M){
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
    
    if(all(wVec <= 0)){return(-1e7)} # If weights are all zero return l-likelihood small!
    
    sAccept <- sample(sVec, 1 , prob = wVec)
    pHat <- sum(wVec)/M

    pHatVec[i] <- pHat
    newdata[i+1,2] <- sAccept
  }

  sum(log(pHatVec))
}

pFilterLik(theta, x0, 0.01, partialData, M) # TEST LINE

pmmhPartialFilter <- function(N, init, V, M = 1000, dt = 0.01, x0, data){ #N: num iterations, M: num particles
  startTime <- Sys.time()
  
  thetamat <- matrix(0, ncol = 2, nrow = N)
  thetamat[1,] <- init
  
  Lcurr <- pFilterLik(theta = init, x0 = x0, deltaT = dt, data = data, M = M)
  acc <- 0
  
  for(i in 2:N){
    thetaStar <- mvrnorm(1, thetamat[i-1,], V)
    if(all(thetaStar > 0)){
      Lstar <- pFilterLik(theta = thetaStar, x0 = x0, deltaT = dt, data = data, M = M)
    
      logR <- Lstar - Lcurr + logPrior(thetaStar) - logPrior(thetamat[i-1,])
    
      if(log(runif(1)) < min(0, logR)){
        thetamat[i,] <- thetaStar
        Lcurr <- Lstar
        acc <- acc + 1
      } else {
        thetamat[i,] <- thetamat[i-1,]
      }
    } else{thetamat[i,] <- thetamat[i-1,]}
  }
  endTime <- Sys.time()
  timediff <- difftime(endTime, startTime, units = "secs")
  
  cat("Acceptance:", 100*acc/(N-1), "\n")
  cat("Elapsed time (s):", timediff, "\n")
  
  return(thetamat)
}

V <- diag(rep(0.5,2))
out <- pmmhPartialFilter(1000, theta, V, 1000, 0.01, x0, partialData)
plot(ts(out))

sigtune <- (2.38^2)/2 * var(out)
firstOut <- out

outTune <- pmmhPartialFilter(5000,theta, sigtune, 1000, 0.01, x0, partialData)
plot(ts(outTune))

burn <- 100
post <- outTune[(burn + 1):nrow(outTune), ]


# TRACE PLOTS:

par(mfrow = c(2,1))
postNames <- data.frame(Beta = post[,1], Gamma = post[,2])

plot(ts(postNames[,1]), main = expression("Trace plot for beta"), xlab = "Iteration", ylab = "Beta")

plot(ts(postNames[,2]), main = expression("Trace plot for gamma"), xlab = "Iteration", ylab = "Gamma")


mean(post[,2])
mean(post[,1])

# DENSITY PLOTS:

par(mfrow = c(1,2))

plot(density(postNames[,1]),
     main = "",
     xlab = expression(beta),
     lwd = 2)

plot(density(postNames[,2]),
     main = "",
     xlab = expression(gamma),
     lwd = 2)

par(mfrow = c(1,1), mar = c(5.1, 4.1, 4.1, 2.1))

R0post <- post[,1]/post[,2]
mean(R0post>1) # Probability epidemic will grow. 0.9991837 implies strong evidence that data supports supercritical transmission.
quantile(R0post, probs = c(0.025,0.975)) # 95% CI
# Previous suggests high chance R0>1 so 

plot(density(R0post),
     main = "",
     xlab = expression("R"[0]),
     lwd = 2)
abline(v=1.6)
abline(v=mean(R0post), col="red")

effOut500 <- pmmhPartialFilter(5000,theta, sigtune, 500, 0.01, x0, partialData)
effPost500 <- effOut500[(burn + 1):nrow(effOut500), ]
effPostNames500 <- data.frame(Beta = effPost500[,1], Gamma = effPost500[,2])
ess(effPost500)
ess(effPost500)/922.5692
esjd2(effPost500)/922.5692
# elapsed = 922.5692s

effOut250 <- pmmhPartialFilter(5000,theta, sigtune, 250, 0.01, x0, partialData)
effPost250 <- effOut250[(burn + 1):nrow(effOut250), ]
effPostNames250 <- data.frame(Beta = effPost250[,1], Gamma = effPost250[,2])
ess(effPost250)
ess(effPost250)/439.6943
esjd2(effPost250)/439.6943
# elapsed = 439.6943

effOut750 <- pmmhPartialFilter(5000,theta, sigtune, 750, 0.01, x0, partialData)
effPost750 <- effOut750[(burn + 1):nrow(effOut750), ]
effPostNames750 <- data.frame(Beta = effPost750[,1], Gamma = effPost750[,2])
ess(effPost750)
ess(effPost750)/1384.802
esjd2(effPost750)/1384.802
# elapsed = 1384.802

effOut1250 <- pmmhPartialFilter(5000,theta, sigtune, 1250, 0.01, x0, partialData)
effPost1250 <- effOut1250[(burn + 1):nrow(effOut1250), ]
effPostNames1250 <- data.frame(Beta = effPost1250[,1], Gamma = effPost1250[,2])
ess(effPost1250)
ess(effPost1250)/2317.151
esjd2(effPost1250)/2317.151
# elapsed = 2317.151

effOut100 <- pmmhPartialFilter(5000,theta, sigtune, 100, 0.01, x0, partialData)
effPost100 <- effOut100[(burn + 1):nrow(effOut100), ]
effPostNames100 <- data.frame(Beta = effPost100[,1], Gamma = effPost100[,2])
ess(effPost100)
ess(effPost100)/153.8938
esjd2(effPost100)/153.8938
# elapsed = 153.8938

effOut75 <- pmmhPartialFilter(5000,theta, sigtune, 75, 0.01, x0, partialData)
effPost75 <- effOut75[(burn + 1):nrow(effOut75), ]
effPostNames75 <- data.frame(Beta = effPost75[,1], Gamma = effPost75[,2])
ess(effPost75)
ess(effPost75)/96.49843
esjd2(effPost75)/96.49843
# elapsed = 96.49843

effOut50 <- pmmhPartialFilter(5000,theta, sigtune, 50, 0.01, x0, partialData)
effPost50 <- effOut50[(burn + 1):nrow(effOut50), ]
effPostNames50 <- data.frame(Beta = effPost50[,1], Gamma = effPost50[,2])
ess(effPost50)
ess(effPost50)/50.25079
esjd2(effPost50)/50.25079
# elapsed = 50.25079

effOut25 <- pmmhPartialFilter(5000,theta, sigtune, 25, 0.01, x0, partialData)
effPost25<- effOut25[(burn + 1):nrow(effOut25), ]
effPostNames25 <- data.frame(Beta = effPost25[,1], Gamma = effPost25[,2])
ess(effPost25)
ess(effPost25)/14.55561
esjd2(effPost25)/14.55561
# elapsed = 14.55561
plot(ts(effPostNames25))

esjd <- function(chain_matrix) {
  # chain_matrix: iterations x parameters matrix
  
  if (!is.matrix(chain_matrix)) {
    chain_matrix <- as.matrix(chain_matrix)
  }
  
  if (nrow(chain_matrix) < 2) {
    stop("chain_matrix must have at least 2 rows")
  }
  
  # successive jumps
  jumps <- chain_matrix[-1, , drop = FALSE] - chain_matrix[-nrow(chain_matrix), , drop = FALSE]
  
  # squared Euclidean distance for each jump
  sq_jump_dist <- rowSums(jumps^2)
  
  # expected squared jumping distance
  mean(sq_jump_dist)
}

esjd2 <- function(chain_matrix) {
  if (!is.matrix(chain_matrix)) {
    chain_matrix <- as.matrix(chain_matrix)
  }
  
  sds <- apply(chain_matrix, 2, sd)
  
  if (any(sds == 0)) {
    stop("At least one column has zero standard deviation")
  }
  
  chain_scaled <- sweep(chain_matrix, 2, sds, "/")
  
  jumps <- chain_scaled[-1, , drop = FALSE] - chain_scaled[-nrow(chain_scaled), , drop = FALSE]
  sq_jump_dist <- rowSums(jumps^2)
  
  mean(sq_jump_dist)
}


effOut90 <- pmmhPartialFilter(5000,theta, sigtune, 90, 0.01, x0, partialData)
effPost90<- effOut90[(burn + 1):nrow(effOut90), ]
effPostNames90 <- data.frame(Beta = effPost90[,1], Gamma = effPost90[,2])
ess(effPost90)
# elapsed = 126.4584

effOut95 <- pmmhPartialFilter(5000,theta, sigtune, 95, 0.01, x0, partialData)
effPost95<- effOut95[(burn + 1):nrow(effOut95), ]
effPostNames95 <- data.frame(Beta = effPost95[,1], Gamma = effPost95[,2])
ess(effPost95)
# elapsed = 


