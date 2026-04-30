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
    plot(timescale, returnMat[,1], type="l", col=alpha("green",0.3),ylim = c(0,1.25*sum(x0)), ylab = "Number of People", xlab = "Time")
    lines(timescale, returnMat[,2], col=alpha("red",0.3))
    lines(timescale, sum(x0)-returnMat[,1]-returnMat[,2], col=alpha("blue",0.3))
    legend("topright", legend = c("Susceptible","Infected", "Removed"), col = c("green","red","blue"), pch = 15, bty = "n")
  }
  return(returnMat)
}


x0 <- c(254,7)
theta <- c(0.01923375,3.10280420)
res <- eulerSIR(x0,theta,0.02,4, plot = TRUE)

abline(v=res[,3][res[,2] == max(res[,2])]) # max R

boardX <- 0:14
boardY <- c(1,3,6,25,73,221,294,257,236,189,125,67,26,10,3)

points(boardX,boardY,col=rgb(1,0,0,0.5),pch=4)

