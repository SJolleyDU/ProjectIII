data <- matrix(nrow = 8,ncol=2)
data[,1] <- c(0,.5,1,1.5,2,2.5,3,4)
data[,2] <- c(7,14,22,29,20,8,8,0)

x0 <- c(254,7)
timeStep <- 0.001
stopTime <- 4

Tguess <- c(0.02,3.2,1)

lLikelihood <- function(theta, x0, deltaT, stoppingTime, y){
  
  betaGamma <- theta[1:2]
  sigma <- theta[3]
  
  res <- eulerSIR(x0,betaGamma,deltaT,stoppingTime) # Find I values based on parameters
  
  I <- res[,2][res[,3] %in% y[,1]]
  
  L <- sum(dnorm(y[,2],mean=I,sigma*I^0.5,log = TRUE))
  
  return(L)
}

logL <- function(theta){
  return(lLikelihood(theta,x0,timeStep,stopTime,data))
}

a <- maxLik(logL, start=Tguess)
MLE <- a$estimate
lik <- a$maximum

res <- eulerSIR(x0,MLE,timeStep,stopTime, plot=TRUE)
points(data[,1],data[,2],col=rgb(1,0,0,0.5),pch=4)

lCred <- qnorm(0.025, mean = res[,2], sd <- MLE[3]*res[,2]^0.5)
uCred <- qnorm(0.975, mean = res[,2], sd <- MLE[3]*res[,2]^0.5)
lines(res[,3],lCred, lty=4)
lines(res[,3],uCred, lty=4)
