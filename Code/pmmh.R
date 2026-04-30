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
    poismat <- dtmc(theta[1],theta[2], yprev[-1], 0, 0.01, ycurr[1] - yprev[1])
    if(setequal(poismat[nrow(poismat),-1], ycurr[-1])){count <-  count + 1}
  }
  
  return(count/M)
}

LHat <- function(data, theta, M){
  pvec <- rep(0,nrow(data)-1)
  for(i in 1:nrow(data)-1){
    pvec[i] <- phat(data[i,], data[i+1,],theta,M)
  }
  return(prod(pvec))
}

pmmh <- function(N,init,V,timeStep=0.1,x0=c(762,1),stopTime=15){
  thetamat <- matrix(0,ncol=2,nrow=N)
  psimat[1,] <- init
  count <- 0
  
  for(i in 2:N){
    prop <- mvrnorm(1,psimat[i-1,],V)
    
    R <- logPrior(prop) - logPrior(psimat[i-1,]) + 
      lLikelihood(exp(prop),x0,timeStep,stopTime,data) - lLikelihood(exp(psimat[i-1,]), x0,timeStep,stopTime,data)
    
    accprob <- min(1,logR)
    
    if(log(runif(1))<laprob){
      psimat[i,] = prop
      count <- count+1
    }
    else{
      psimat[i,] <- psimat[i-1,]
    }
  }
  
  print(count/(N-1))
  return(psimat)
}
