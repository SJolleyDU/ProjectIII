x0 <- c(11000-100,100)
timeStep <- 0.02
stopTime <- 40
theta <- c(0.5/11000,0.1)
res <- eulerSIR(x0,theta,timeStep,stopTime)

sigma <- 0.5
Tguess <- c(0.6/11000,0.1,1)

preNoise <- res[,2][res[,3] %in% 0:(stopTime-1)]

noise <- rlnorm(stopTime,0,sigma)

postNoise <- preNoise * noise
# postNoise[postNoise < 0] <- 0

data <- matrix(nrow=stopTime, ncol=2)
data[,1] <- 0:(stopTime-1)
data[,2] <- postNoise

lLikelihood <- function(theta, x0, deltaT, stoppingTime, y){
  
  betaGamma <- theta[1:2]
  sigma <- theta[3]
  
  res <- eulerSIR(x0,betaGamma,deltaT,stoppingTime) # Find I values based on parameters
  
  I <- res[,2][res[,3] %in% y[,1]]
  
  L <- sum(dlnorm(y[,2],meanlog=log(I),sdlog=sigma,log = TRUE))
  
  return(L)
}

logL <- function(theta){
  return(lLikelihood(theta,x0,timeStep,stopTime,data))
}

MLE <- maxLik(logL, start=Tguess)$estimate
# abs(MLE - append(theta,100))


eulerSIR(x0,MLE,timeStep,stopTime, plot=TRUE)
points(data[,1],data[,2],col=rgb(1,0,0,0.5),pch=4)

