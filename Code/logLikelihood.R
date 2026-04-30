lLikelihood <- function(theta, x0, deltaT, stoppingTime, y){
  
  betaGamma <- theta[1:2]
  sigma <- theta[3]
  
  res <- eulerSIR(x0,betaGamma,deltaT,stoppingTime) # Find I values based on parameters
  
  I <- res[,2][res[,3] %in% y[,1]]
  
  L <- sum(dnorm(y[,2],mean=I,sigma,log = TRUE))
  
  return(L)
}

x0 <- c(762,1)
timeStep <- 0.02
stopTime <- 15

y <- matrix(nrow = 15, ncol = 2)
y[,1] <- 0:14
y[,2] <- c(1,3,6,25,73,221,294,257,236,189,125,67,26,10,3)

logL <- function(theta){
  return(lLikelihood(theta,x0,timeStep,stopTime,y))
}

Tguess <- c(1.67/763,0.45,10)
Tguess <- c(0.003,0.5,10)

MLE <- maxLik(logL, start=Tguess)$estimate

eulerSIR(x0,MLE,timeStep,stopTime, plot=TRUE)
points(y[,1],y[,2],col=rgb(1,0,0,0.5),pch=4)

