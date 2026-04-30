x0 <- c(990,10)
timeStep <- 0.01
stopTime <- 15
theta <- c(1.67/1000,0.44)
res <- eulerSIR(x0,theta,timeStep,stopTime)

sigma <- 5

Tguess <- c(0.0015,0.45,5)

preNoise <- res[,2][res[,3] %in% 1:(stopTime)]

noise <- rnorm(stopTime,0,sigma*preNoise^0.5)

postNoise <- preNoise + noise
# postNoise[postNoise < 0] <- 0

data <- matrix(nrow=stopTime+1, ncol=2)
data[,1] <- 0:(stopTime)
data[1,2] <- x0[2]
data[-1,2] <- postNoise
plot(data[,1],data[,2], pch=4)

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

MLE <- maxLik(logL, start=Tguess)$estimate
# abs(MLE - append(theta,100))

eulerSIR(x0,MLE,timeStep,stopTime, plot=TRUE)
points(data[,1],data[,2],col=rgb(1,0,0,0.5),pch=4)

