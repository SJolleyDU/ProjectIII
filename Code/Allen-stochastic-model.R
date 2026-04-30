beta <- 0.01923375*261
gamma <- 3.10280420

x0 <- c(254,7)

b <- 0

deltaT <- 0.001

dtmc <- function(beta,gamma,x0,b=0,deltaT,stopTime){
  times <- seq(0,stopTime,by=deltaT)
  res <- matrix(nrow = length(times), ncol = 3)
  res[,1] <- times
  res[1,-1] <- x0
  N <- sum(x0) # ASSUMES b=0
  
  for(c in 2:length(times)){
    s <- res[c-1,2]
    i <- res[c-1,3]
    
    transProbs <- c(beta*i*s/N * deltaT, gamma*i*deltaT, b*i*deltaT, b*(N - s - i)*deltaT, 1-beta*i*s/N*deltaT - (gamma*i + b*(N-s))*deltaT)
    transProbs[transProbs<0] <- 0
    kj <- sample(list(c(-1,1),
                  c(0,-1),
                  c(1,-1),
                  c(1,0),
                  c(0,0)), 1, prob = transProbs)
    k <- kj[[1]][1]
    j <- kj[[1]][2]
    res[c,2] <- s+k
    res[c,3] <- i+j
  }
  return(res)
}

dtmc_fast <- function(beta, gamma, x0, deltaT, stopTime){
  times <- seq(0, stopTime, by = deltaT)
  
  res <- matrix(nrow = length(times), ncol = 3)
  res[,1] <- times
  res[1,-1] <- x0
  
  nT <- length(times)
  
  s <- integer(nT)
  i <- integer(nT)
  s[1] <- x0[1]
  i[1] <- x0[2]
  
  N <- sum(x0)
  
  for(c in 2:nT){
    si <- s[c-1]
    ii <- i[c-1]
    
    pSI <- beta * si * ii / N * deltaT
    pIR <- gamma * ii * deltaT
    pStay <- max(0, 1 - pSI - pIR)
    
    u <- runif(1)
    
    if(u < pSI){
      s[c] <- si - 1
      i[c] <- ii + 1
    } else if(u < pSI + pIR){
      s[c] <- si
      i[c] <- ii - 1
    } else {
      s[c] <- si
      i[c] <- ii
    }
  }
  
  res[,2] <- s
  res[,3] <- i
  res
}


runPoisLeap <- function(){
  out <- dtmc_fast(beta,gamma,x0,deltaT,4)

  eulerSIR(x0,theta = c(beta/261,gamma),deltaT,4,plot=TRUE)

  lines(out[,1],out[,2], type="S", col = "green")
  lines(out[,1],out[,3], type="S", col = "red")
  lines(out[,1], sum(x0)-out[,2]-out[,3], type = "S", col = "blue")
  
  out[nrow(out),-1]
}

runPoisLeap2 <- function(theta, x0, b=0, deltaT, t){
  
  beta <- theta[1]
  gamma <- theta[2]
  out <- dtmc(beta,gamma,x0,b=0,deltaT,0.5)
  
  #eulerSIR(x0,theta = c(beta/261,gamma),deltaT,t,plot=TRUE)
  if(identical(out[nrow(out),-1], eyamData[1,2:3])){
    plot(out[,1][out[,1]<=0.5],out[,2][out[,1]<=0.5], type="S", col = "green",xlim=c(0,t),ylim = c(0,1.25*sum(x0)), ylab = "Number of People", xlab = "Time")
    lines(out[,1][out[,1]<=0.5],out[,3][out[,1]<=0.5], type="S", col = "red")
    #lines(out[,1], sum(x0)-out[,2]-out[,3], type = "S", col = "blue")
    legend("topright", legend = c("Susceptible","Infected"), col = c("green","red"), pch = 15, bty = "n")
  }else{
    plot(out[,1][out[,1]<=0.5],out[,2][out[,1]<=0.5], type="S", col = adjustcolor( "green", alpha.f = 0.2),xlim=c(0,1),ylim = c(0,1.25*sum(x0)), ylab = "Number of People", xlab = "Time")
    lines(out[,1][out[,1]<=0.5],out[,3][out[,1]<=0.5], type="S", col = adjustcolor( "red", alpha.f = 0.2))
    #lines(out[,1], sum(x0)-out[,2]-out[,3], type = "S", col = "blue")
    legend("topright", legend = c("Susceptible","Infected"), col = c("green","red"), pch = 15, bty = "n")
  }
  
  #plot(out[,1][out[,1]<=0.5],out[,2][out[,1]<=0.5], type="S", col = "green",xlim=c(0,1),ylim = c(0,1.25*sum(x0)), ylab = "Number of People", xlab = "Time")
  #lines(out[,1][out[,1]<=0.5],out[,3][out[,1]<=0.5], type="S", col = "red")
  #lines(out[,1], sum(x0)-out[,2]-out[,3], type = "S", col = "blue")
  #legend("topright", legend = c("Susceptible","Infected"), col = c("green","red"), pch = 15, bty = "n")
  
  points(eyamData[,1],eyamData[,2], col = "green", pch = 4,lwd=1.5)
  points(eyamData[,1],eyamData[,3], col="red", pch = 4,lwd=1.5)
  
  out[nrow(out),-1]
}

runPoisLeap3 <- function(theta, x0, b=0, deltaT, t){
  
  beta <- theta[1]
  gamma <- theta[2]
  out <- dtmc(beta,gamma,x0,b=0,deltaT,0.5)
  
  #eulerSIR(x0,theta = c(beta/261,gamma),deltaT,t,plot=TRUE)
  if(identical(out[nrow(out),-1], eyamData[1,2:3])){
    lines(out[,1][out[,1]<=0.5],out[,2][out[,1]<=0.5], type="S", col = "green",xlim=c(0,t),ylim = c(0,1.25*sum(x0)), ylab = "Number of People", xlab = "Time")
    lines(out[,1][out[,1]<=0.5],out[,3][out[,1]<=0.5], type="S", col = "red")
    #lines(out[,1], sum(x0)-out[,2]-out[,3], type = "S", col = "blue")
  }else{
    lines(out[,1][out[,1]<=0.5],out[,2][out[,1]<=0.5], type="S", col = adjustcolor( "green", alpha.f = 0.2),xlim=c(0,1),ylim = c(0,1.25*sum(x0)), ylab = "Number of People", xlab = "Time")
    lines(out[,1][out[,1]<=0.5],out[,3][out[,1]<=0.5], type="S", col = adjustcolor( "red", alpha.f = 0.2))
    #lines(out[,1], sum(x0)-out[,2]-out[,3], type = "S", col = "blue")
  }
  
  #plot(out[,1][out[,1]<=0.5],out[,2][out[,1]<=0.5], type="S", col = "green",xlim=c(0,1),ylim = c(0,1.25*sum(x0)), ylab = "Number of People", xlab = "Time")
  #lines(out[,1][out[,1]<=0.5],out[,3][out[,1]<=0.5], type="S", col = "red")
  #lines(out[,1], sum(x0)-out[,2]-out[,3], type = "S", col = "blue")
  #legend("topright", legend = c("Susceptible","Infected"), col = c("green","red"), pch = 15, bty = "n")
  
  out[nrow(out),-1]
}

runPoisLeap()
runPoisLeap2(c(beta, gamma), x0, 0, deltaT, 1)

for(i in 1:49){runPoisLeap3(c(beta, gamma), x0, 0, deltaT, 1)}


out <- dtmc(beta,gamma,x0,0,deltaT,1)
out[out[,1]==0.5][2:3]
eyamData
