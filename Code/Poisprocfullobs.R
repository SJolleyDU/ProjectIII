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

thetaPost <- c(3.409,3.313)

runsim <- function(){
plot(x = 1,
     type = "n",
     xlim = c(0, 4), 
     ylim = c(0, 260),
     pch = 16,
     xlab = "Time", 
     ylab = "No. of people")

points(eyamData[,1],eyamData[,2], col = "green", pch = 4)
points(eyamData[,1],eyamData[,3], col="red", pch = 4)

poisout <- poisProc(thetagpt[1], thetagpt[2], eyamData[1,-1], 0.01, 4)
lines(poisout[,1], poisout[,2], type = "S", col = "green")
lines(poisout[,1], poisout[,3], type = "S", col = "red")
}
runsim()
