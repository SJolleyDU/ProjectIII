eulerSIR <-  function(x0, theta, deltaT, stoppingTime, plot = FALSE){
  timescale <- seq(0,stoppingTime,by=deltaT)
  returnMat <- matrix(nrow = length(timescale), ncol = 3)
  returnMat[1,] <- c(x0,timescale[1])
  xPrev <- x0
  for(i in 2:length(timescale)){
    si <- returnMat[i-1,1] - theta[1]*returnMat[i-1,1]*returnMat[i-1,2]*deltaT
    ii <- returnMat[i-1,2] + theta[1]*returnMat[i-1,1]*returnMat[i-1,2]*deltaT - theta[2]*returnMat[i-1,2]*deltaT
    returnMat[i,] <- c(si,ii,timescale[i])
  }
  
  if(plot == TRUE){
    plot(timescale, returnMat[,1], type="l", col="green",ylim = c(0,1.25*sum(x0)), ylab = "Number of People", xlab = "Time")
    lines(timescale, returnMat[,2], col="red")
    lines(timescale, sum(x0)-returnMat[,1]-returnMat[,2], col="blue")
    legend("topright", legend = c("Susceptible","Infected", "Removed"), col = c("green","red","blue"), pch = 15, bty = "n")
  }
  return(returnMat)
}

lLikelihood <- function(theta, x0, deltaT, stoppingTime, y){
  
  betaGamma <- theta[1:2]
  sigma <- theta[3]
  
  res <- eulerSIR(x0,betaGamma,deltaT,stoppingTime) # Find I values based on parameters
  
  I <- res[,2][res[,3] %in% y[,1]]
  
  L <- sum(dnorm(y[,2],mean=I,sigma,log = TRUE))
  
  return(L)
}

logPrior <- function(psivec){
  return(sum(dnorm(psivec,0,1,log=TRUE)))
}

mhEpi <- function(N,init,V,timeStep=0.1,x0=c(762,1),stopTime=15){
  psimat <- matrix(0,ncol=3,nrow=N)
  psimat[1,] <- log(init)
  count <- 0
  
  for(i in 2:N){
    prop <- mvrnorm(1,psimat[i-1,],V)
    
    logR <- logPrior(prop) - logPrior(psimat[i-1,]) + 
      lLikelihood(exp(prop),x0,timeStep,stopTime,data) - lLikelihood(exp(psimat[i-1,]), x0,timeStep,stopTime,data)
    
    laprob <- min(0,logR)
    
    if(log(runif(1))<laprob){
      psimat[i,] = prop
      count <- count+1
    }
    else{
      psimat[i,] <- psimat[i-1,]
    }
  }
  
  print(count/(N-1))
  return(psimat)
}

# Eyam Data: ####
data <- matrix(nrow = 8,ncol=2)
data[,1] <- c(0,.5,1,1.5,2,2.5,3,4)
data[,2] <- c(7,14,22,29,20,8,8,0)

x0 <- c(254,7)
deltaT <- 0.01
stoppingTime <- 4
init <- c(0.02,3.2,1)

# Simulated Data (Boarding School): ####
x0 <- c(762,1)
timeStep <- 0.01
stopTime <- 15
theta <- c(exp(-6),0.5)

res <- eulerSIR(x0,theta/sum(x0),timeStep,stopTime)

sigma <- 10

preNoise <- res[,2][res[,3] %in% 1:(stopTime)]

noise <- rnorm(stopTime,0,sigma)

postNoise <- preNoise + noise

data <- matrix(nrow=stopTime+1, ncol=2)
data[,1] <- 0:(stopTime)
data[1,2] <- x0[2]
data[-1,2] <- postNoise

plot(data[,1],data[,2],col=rgb(1,0,0,0.5),pch=4)
lines(ts(res[,2],start=0,deltat=0.01))

init <- c(exp(-6),0.5,10)

#####

# Pilot Run
V <- diag(rep(0.001,3))
V[3,3]=1
out <- mhEpi(10000,init,V, timeStep = deltaT, x0 = x0, stopTime=4)
plot(ts(out))
sigtune <- 2.38^2/3*var(out)
# Re-run
outTune<-mhEpi(10000,init,sigtune, timeStep = deltaT, x0 = x0, stopTime=4)
plot(ts(outTune))

mhEpiNoBurn <- exp(outTune[-750:-1,])
plot(ts(mhEpiNoBurn))

mhNames <- data.frame(Beta = mhEpiNoBurn[,1], Gamma = mhEpiNoBurn[,2], Sigma = mhEpiNoBurn[,3])

#acceptance = 27.51275

par(mfrow = c(3,1), mar = c(2,4.1, 4.1, 2.1), cex = 0.8)
plot(ts(mhNames[,1]), main = expression("Trace plot for beta"), xlab = "", ylab = "Beta")
plot(ts(mhNames[,2]), main = expression("Trace plot for gamma"), xlab = "", ylab = "Gamma")
plot(ts(mhNames[,3]), main = expression("Trace plot for sigma"), xlab = "", ylab = "Sigma")
par(mfrow = c(1,1), mar = c(5.1, 4.1, 4.1, 2.1), cex = 1)

par(mfrow = c(1,3), cex = 1.25)
plot(density(mhNames[,1]),
     main = "",
     xlab = expression(beta),
     lwd = 2)

plot(density(mhNames[,2]),
     main = "",
     xlab = expression(gamma),
     lwd = 2)

plot(density(mhNames[,3]),
     main = "",
     xlab = expression(sigma),
     lwd = 2)

R0Sample <- mhNames[,1]*sum(x0)/mhNames[,2]

plot(density(R0Sample),
     main = '',
     xlab = expression("R"[0]),
     lwd = 2)
abline(v = quantile(R0Sample, c(0.025,0.5,0.975)), col = c("black","red","black"), lwd =1.5, lty = c(3,1,3))


mean(mhNames[,1])
mean(mhNames[,2])
mean(mhNames[,3])

quantile(mhNames[,1], c(0.025,0.975))
quantile(mhNames[,2], c(0.025,0.975))
quantile(mhNames[,3], c(0.025,0.975))
