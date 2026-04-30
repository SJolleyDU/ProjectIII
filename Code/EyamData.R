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

points(t,s, col = "green", pch = 4)
points(t,i, col="red", pch = 4)

eyamData <- matrix(nrow = 8,ncol=3)
eyamData[,1] <- t
eyamData[,2] <- s
eyamData[,3] <- i
}
View(eyamData)

par(mfrow = c(1,1))
Init_eyam()
eulerSIR()
postmeans[1] <- postmeans[1] / (254+7)
postmodes[1] <- postmodes[1] / (254+7)
eulerTheta <- c(0.01923, theta[2])

eulerSIR(x0 = c(254,7), theta = eulerTheta, 0.01, 4, plot = TRUE)
points(t,s, col = "green", pch = 4)
points(t,i, col="red", pch = 4)
