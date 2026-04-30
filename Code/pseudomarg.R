theta <- c(0.01923*200,3.1028)
thetagpt <- c(4,3)
M <- 5000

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
  
  #points(t,s, col = "green", pch = 4)
  #points(t,i, col="red", pch = 4)
  
  eyamData <- matrix(nrow = 8,ncol=3)
  eyamData[,1] <- t
  eyamData[,2] <- s
  eyamData[,3] <- i
}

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

phat <- function(yprev, ycurr, theta, M){
  count <- 0
  for(j in 1:M){
    poismat <- dtmc(theta[1],theta[2], yprev[-1], 0, 0.001, ycurr[1] - yprev[1])
    if(setequal(poismat[nrow(poismat),-1], ycurr[-1])){count <- count + 1}
  }
  return(count/M)
}

#DEBUGGING:
test <- function(){
pvec <- rep(0,nrow(eyamData)-1)
for(i in 1:(nrow(eyamData)-1)){
  pvec[i] <- phat(eyamData[i,], eyamData[i+1,],thetagpt,M)
}
pvec
}
test()
prod(pvec)
sum(log(pvec))
phat(eyamData[1,], eyamData[2,], theta, M)
poismat <- dtmc(theta[1],theta[2], eyamData[7,-1],0, 0.01, eyamData[8,][1]-eyamData[7,][1])
poismat[nrow(poismat),-1]
eyamData[8,][-1]
####


phat2 <- function(yprev, ycurr, theta, M){
  mean(replicate(M, {
    poismat <- dtmc(theta[1], theta[2], yprev, 0, 0.001, 1)
    setequal(poismat[nrow(poismat), -1], ycurr)
  }))
}
phat2(yprev, ycurr, theta, M)


LHat <- function(data, theta, M){
  pvec <- rep(0,nrow(data)-1)
  for(i in 1:(nrow(data)-1)){
    pvec[i] <- phat(data[i,], data[i+1,],theta,M)
  }
  if(prod(pvec) == 0){return(-1e10)}else{
    return(sum(log(pvec)))}
}
LHat(eyamData, thetagpt, M)

pmmh <- function(N,init,V, M=1000){
  thetamat <- matrix(0,ncol=2,nrow=N)
  thetamat[1,] <- init
  count <- 0
  LHatU <- LHat(eyamData, thetamat[1,], M)
    
    for(i in 2:N){
      thetaStar <- mvrnorm(1,thetamat[i-1,],V)
      
      logR <- LHat(eyamData, thetaStar, M) - LHat(eyamData, thetamat[i-1,], M) + 
        dmnorm(thetamat[i-1,], thetaStar, V, log = TRUE) - dmnorm(thetaStar, thetamat[i-1,], V, log = TRUE)
      
      logalpha <- max(0,logR)
      
      if(log(runif(1))<logalpha){
        thetamat[i,] <- thetaStar
        count <- count+1
      }
      else{
        thetamat[i,] <- thetamat[i-1,]
      }
    }
  
  print(count/(N-1))
  return(thetamat)
}

V <- diag(rep(0.1,2))
out <- pmmh(100, thetagpt, V)
plot(ts(out[,1]))
plot(ts(out[,2]))
