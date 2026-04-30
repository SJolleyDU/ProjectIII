set.seed(123)

target_density <- function(theta) {
  dnorm(theta, mean = 0, sd = 1)
}

draw_u <- function(sigma) {
  rlnorm(1, meanlog = -0.5 * sigma^2, sdlog = sigma)
}

pseudo_marginal_mh <- function(n_iter,
                               sigma,
                               proposal_sd = 1,
                               theta_init = 0) {
  
  theta <- numeric(n_iter)
  u <- numeric(n_iter)
  log_est <- numeric(n_iter)  
  accepted <- logical(n_iter)
  
  # Initial state
  theta[1] <- theta_init
  u[1] <- draw_u(sigma)
  log_est[1] <- dnorm(theta[1], 0, 1, log = TRUE) + log(u[1])
  accepted[1] <- NA
  
  for (t in 2:n_iter) {
    
    
    theta_curr <- theta[t - 1]
    u_curr <- u[t - 1]
    log_est_curr <- log_est[t - 1]
    
    
    theta_prop <- rnorm(1, mean = theta_curr, sd = proposal_sd)
    
    
    u_prop <- draw_u(sigma)
    
    
    log_est_prop <- dnorm(theta_prop, 0, 1, log = TRUE) + log(u_prop)
    
    
    log_alpha <- log_est_prop - log_est_curr
    
    if (log(runif(1)) < log_alpha) {
      theta[t] <- theta_prop
      u[t] <- u_prop
      log_est[t] <- log_est_prop
      accepted[t] <- TRUE
    } else {
      theta[t] <- theta_curr
      u[t] <- u_curr
      log_est[t] <- log_est_curr
      accepted[t] <- FALSE
    }
  }
  
  list(
    theta = theta,
    u = u,
    log_est = log_est,
    accepted = accepted,
    acceptance_rate = mean(accepted[-1])
  )
}

n_iter <- 10000

out_001 <- pseudo_marginal_mh(n_iter = n_iter, sigma = 0.01, proposal_sd = 1)
out_1  <- pseudo_marginal_mh(n_iter = n_iter, sigma = 1.0, proposal_sd = 1)
out_2  <- pseudo_marginal_mh(n_iter = n_iter, sigma = 2.0, proposal_sd = 1)

cat("Acceptance rates:\n")
cat("sigma = 0.01 :", out_001$acceptance_rate, "\n")
cat("sigma = 1.0 :", out_1$acceptance_rate, "\n")
cat("sigma = 2.0 :", out_2$acceptance_rate, "\n")

# Trace plots:

par(mfrow = c(3, 1), mar = c(3, 4, 2, 1))

plot(out_001$theta, type = "l",
     main = expression(paste("Pseudo-marginal MH trace, ", sigma, " = 0.01")),
     xlab = "Iteration", ylab = expression(theta))

plot(out_1$theta, type = "l",
     main = expression(paste("Pseudo-marginal MH trace, ", sigma, " = 1")),
     xlab = "Iteration", ylab = expression(theta))

plot(out_2$theta, type = "l",
     main = expression(paste("Pseudo-marginal MH trace, ", sigma, " = 2")),
     xlab = "Iteration", ylab = expression(theta))

# Histogram against the true target:

par(mfrow = c(1, 3))

hist(out_001$theta, probability = TRUE, breaks = 40,
     main = expression(paste("Histogram of samples, ", sigma, " = 0.01")),
     xlab = expression(theta))
curve(dnorm(x, 0, 1), add = TRUE, lwd = 2)

hist(out_1$theta, probability = TRUE, breaks = 40,
     main = expression(paste("Histogram of samples, ", sigma, " = 1")),
     xlab = expression(theta))
curve(dnorm(x, 0, 1), add = TRUE, lwd = 2)

hist(out_2$theta, probability = TRUE, breaks = 40,
     main = expression(paste("Histogram of samples, ", sigma, " = 2")),
     xlab = expression(theta))
curve(dnorm(x, 0, 1), add = TRUE, lwd = 2)

