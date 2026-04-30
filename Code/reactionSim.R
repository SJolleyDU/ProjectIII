reactionSim <- function(x0, theta, endTime, deltaT){
    beta <- theta[1]
    gamma <- theta[2]
    
    timeList <- seq(from=0, to=endTime, by=deltaT)
    res <- matrix(data=NA, nrow=length(timeList),ncol=2)
    
    S <- matrix(data=c(-1,1,0,-1), nrow=2, ncol=2)
    
    res[1,] <- x0
    St <- x0[1]
    It <- x0[2]
    
    for(i in 2:length(timeList)){
      h1 <- beta*St*It
      h2 <- gamma*It
    
      dR1 <- rpois(1,h1*deltaT)
      dR2 <- rpois(1,h2*deltaT)
      dMat <- matrix(data=c(dR1,dR2),nrow=2,ncol=1)
      
      xt <- matrix(data=c(St,It),nrow=2,ncol=1)
      
      j <- c(1,2)
      xdt <- xt + S%*%dMat + S%*%S%*%dMat
      
      xdt <- t(xdt)
      St <- xdt[1]
      It <- xdt[2]
    
      res[i,] <- xdt
    }
    return(res)
}

multipleReactions <- function(x0, theta, endTime, deltaT, sims){
  SIvec <- replicate(sims, reactionSim(x0,theta,endTime,deltaT))
}

x0 <- c(254,7)
theta <- c(.02,3.2)
endTime <- 4
deltaT <- 0.001

t <- multipleReactions(x0, theta, endTime, deltaT, 1)
