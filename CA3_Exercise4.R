df <- with(mtcars, data.frame(y = mpg, x1 = disp, x2 = hp, x3 = wt))

nll_lm <- function(par,data) {
  b0 <- par[1]
  b1 <- par[2]
  b2 <- par[3]
  b3 <- par[4]
  sigma <- par[5]
  
  y <- data$y
  x1 <- data$x1
  x2 <- data$x2
  x3 <- data$x3
  
  mu <- b0 + b1 * x1 + b2 * x2 + b3 * x3
  
  llik <- sum(dnorm(y, mean = mu, sd = sigma, log = TRUE))
  
  -llik
  
  inits <- c( mean(df$y), 0, 0, 0, sd(df$y))
  
  lower_bounds <- c(-.Machine$double.xmax, -.Machine$double.xmax, -.Machine$double.xmax, -.Machine$double.xmax, .Machine$double.xmin)
  upper_bounds <- rep(.Machine$double.xmax, 5)
  
  fit <- optim(inits, nll_lm, data = df,
               method = "L-BFGS-B",
               lower = lower_bounds,
               upper = upper_bounds)
  
  fit$par
  
  y <- df$y
  X <- cbind(1, df$x1, df$x2, df$x3)
  
  beta_LS3 <- function(x,y) {
    solve(crossprod(x), crossprod(x,y))
  }
  
  beta_LS3(X,y)
  fit$par[1:4]
  
  y_hat <- X %*% beta_LS3(X,y)
  res <- y - y_hat
  n <- nrow(X)
  p <- ncol(X)
  
  sqrt(sum(res^2)/(n - p))
  fit$par[5]
  
  fit <- optim(inits, nll_lm, data = df,
               method = "L-BFGS-B",
               lower = lower_bounds,
               upper = upper_bounds,
               hessian = TRUE)
  se_hat <- sqrt(diag(solve(fit$hessian)))
  se_hat[1:4]
  
  fit_lm <- lm(y ~ x1 + x2 + x3, data = df)
  coef(fit_lm)
  summary(fit_lm)