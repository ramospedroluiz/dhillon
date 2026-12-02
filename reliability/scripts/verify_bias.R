# Deterministic check of the per-observation Cox--Snell coefficient.

bias_from_likelihood <- function(beta, theta, log_parameter = FALSE) {
  alpha <- log(theta)
  p <- if (log_parameter) alpha else theta
  log_likelihood <- if (log_parameter) {
    quote(log(beta) + p + (beta - 1) * x - 2 * log(1 + exp(p + beta * x)))
  } else {
    quote(log(beta) + log(p) + (beta - 1) * x - 2 * log(1 + p * exp(beta * x)))
  }
  par_names <- c("beta", "p")
  scores <- lapply(par_names, function(i) D(log_likelihood, i))
  expectation <- function(expr) {
    integrand <- function(z) {
      x <- (z - alpha) / beta
      eval(expr) * dlogis(z)
    }
    integrate(integrand, -60, 60, subdivisions = 250L,
              rel.tol = 2e-12, abs.tol = 2e-12, stop.on.error = TRUE)$value
  }

  information <- matrix(0, 2, 2)
  cumulants <- array(0, c(2, 2, 2))
  for (i in 1:2) {
    for (j in 1:2) {
      hessian <- D(scores[[i]], par_names[j])
      information[i, j] <- -expectation(hessian)
      for (k in 1:2) {
        third <- D(hessian, par_names[k])
        expr <- substitute(h * s + third_order / 2,
                           list(h = hessian, s = scores[[k]], third_order = third))
        cumulants[i, j, k] <- expectation(expr)
      }
    }
  }
  inverse <- solve(information)
  drop(inverse %*% vapply(1:2, function(i) sum(inverse * cumulants[i, , ]), numeric(1)))
}

C <- pi^2 + 3
k_shape <- 9 * (8 * pi^2 + 15) / (4 * (pi^2 + 3)^2)
cases <- data.frame(beta = c(0.7, 1.3, 2, 3, 4, 2),
                    theta = c(0.05, 0.15, 1, 0.5, 2, 3))
results <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) {
  b <- cases$beta[i]
  t <- cases$theta[i]
  L <- log(t)
  closed <- c(k_shape * b, t * (1.5 + k_shape * L + 9 * L^2 / (2 * C)))
  closed_log <- c(k_shape * b, k_shape * L)
  relative_error <- function(actual, expected) {
    max(abs(actual - expected) / pmax(1, abs(expected)))
  }
  errors <- c(raw_quadrature = relative_error(bias_from_likelihood(b, t), closed),
              log_quadrature = relative_error(bias_from_likelihood(b, t, TRUE), closed_log))
  data.frame(beta = b, theta = t, t(errors), check.names = FALSE)
}))
print(results, digits = 4, row.names = FALSE)
cat("k =", format(k_shape, digits = 15), "\n")
stopifnot(max(as.matrix(results[, -(1:2)])) < 1e-8)
