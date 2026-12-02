# Parameters for lifetimes: beta (shape), theta. Fit on log time with alpha = log(theta).
pDhillon <- function(t, beta, theta) plogis(log(theta) + beta * log(t))

rDhillon <- function(n, beta, theta) {
  u <- runif(n)
  (u / (theta * (1 - u)))^(1 / beta)
}

k <- 9 * (8 * pi^2 + 15) / (4 * (pi^2 + 3)^2)
methods <- c("MLE", "CS", "LME", "MPSE", "LSE", "WLSE", "CVME", "ADE", "RTADE")
numerical <- setdiff(methods, c("CS", "LME"))

# Fit one of the seven numerical estimators to sorted log times.
# The optimizer uses slopes > 0. Constant terms and positive scale factors
# independent of the parameters are omitted from the objective functions.
fit_log <- function(logt, method = "MLE") {
  n <- length(logt)
  center <- mean(logt)
  scale <- sqrt(mean((logt - center)^2))
  if (!is.finite(scale) || scale <= 0) stop("Nonconstant positive times required")
  x <- (logt - center) / scale
  rank <- seq_len(n)
  target <- if (method == "CVME") (rank - 0.5) / n else rank / (n + 1)
  weight <- if (method == "WLSE") 1 / (target * (1 - target)) else 1
  right <- (2 * (n - rank) + 1) / n
  gap <- diff(x)
  if (method == "MPSE" && any(gap <= 0)) stop("MPSE requires distinct sorted times")

  # Return the loss, two derivatives and the three entries of the Hessian.
  # For the squared-distance criteria use the Gauss-Newton approximation.
  criterion <- function(a, b) {
    z <- a + b * x
    p <- plogis(z)
    w <- p * (1 - p)
    extra_g <- extra_h <- 0
    if (method == "MLE" || method == "MPSE") {
      loss <- sum(abs(z) + 2 * log1p(exp(-abs(z))))
      g <- 2 * p - 1
      h <- 2 * w
      if (method == "MLE") {
        loss <- loss - n * log(b)
        extra_g <- -n / b
        extra_h <- n / b^2
      } else {
        # Stable difference of consecutive fitted CDF values.
        d <- -expm1(-b * gap)
        loss <- loss - sum(log(d))
        extra_g <- -sum(gap * (1 - d) / d)
        extra_h <- sum(gap^2 * (1 - d) / d^2)
      }
    } else if (method == "ADE") {
      loss <- -sum((2 - right) * plogis(z, log.p = TRUE) +
        right * plogis(-z, log.p = TRUE))
      g <- 2 * p - (2 - right)
      h <- 2 * w
    } else if (method == "RTADE") {
      loss <- -sum(2 * p + right * plogis(-z, log.p = TRUE))
      g <- right * p - 2 * w
      h <- w * (right - 2 * (1 - 2 * p))
    } else {
      loss <- sum(weight * (p - target)^2)
      g <- 2 * weight * (p - target) * w
      h <- 2 * weight * w^2
    }
    c(
      loss, sum(g), sum(g * x) + extra_g, sum(h), sum(h * x),
      sum(h * x * x) + extra_h
    ) / n
  }

  a <- 0
  b <- pi / sqrt(3)
  v <- criterion(a, b)
  for (iter in seq_len(200)) {
    if (max(abs(v[2:3])) < 2e-9) break
    det <- v[4] * v[6] - v[5]^2
    step <- v[2:3]
    if (det > 1e-13 && v[4] > 0) {
      step <- c(v[6] * v[2] - v[5] * v[3], v[4] * v[3] - v[5] * v[2]) / det
    }
    rate <- if (step[2] > 0) min(1, 0.8 * b / step[2]) else 1
    repeat {
      candidate <- criterion(a - rate * step[1], b - rate * step[2])
      if (candidate[1] <= v[1] - 1e-4 * rate * sum(v[2:3] * step) + 2e-15) break
      rate <- rate / 2
      if (rate < 1e-14) stop("Line search failed for ", method)
    }
    a <- a - rate * step[1]
    b <- b - rate * step[2]
    v <- candidate
  }
  if (max(abs(v[2:3])) > 5e-7) stop("Convergence failure for ", method)
  c(alpha = a - b * center / scale, beta = b / scale)
}

# Affine transformation from standard logistic samples to log lifetimes.
# L-moments are computed directly on lifetimes.
estimates <- function(z, fits, beta, theta) {
  n <- nrow(z)
  out <- lapply(fits, function(p) {
    cbind(alpha = p[, 1] + p[, 2] * log(theta), beta = p[, 2] * beta)
  })
  out$CS <- out$MLE * (1 - k / n)
  times <- exp((z - log(theta)) / beta)
  l1 <- colMeans(times)
  l2 <- colMeans(times * ((2 * seq_len(n) - n - 1) / (n - 1)))
  shape <- l1 / l2
  out$LME <- cbind(alpha = shape * log(pi / (shape * sin(pi / shape) * l1)), beta = shape)
  out[methods]
}

# Gauss-Legendre grid on (0,1) from the symmetric Jacobi matrix.
make_grid <- function(m = 160L) {
  i <- seq_len(m - 1)
  mat <- matrix(0, m, m)
  mat[cbind(i, i + 1)] <- i / sqrt(4 * i^2 - 1)
  eig <- eigen(mat + t(mat), symmetric = TRUE)
  list(v = (1 + eig$values) / 2, w = eig$vectors[1, ]^2)
}
grid <- make_grid()

# Rows contain fitted (alpha,beta) pairs. Return P(T2 < T1) and,
# when sample sizes are supplied, its delta-method standard error.
rss <- function(first, second, n1 = NULL, n2 = NULL) {
  r <- second[, 2] / first[, 2]
  x <- outer(-first[, 1], qlogis(grid$v), "+")
  prob <- plogis(second[, 1] + r * x)
  value <- drop(prob %*% grid$w)
  if (is.null(n1)) {
    return(value)
  }
  d <- prob * (1 - prob)
  mass <- drop(d %*% grid$w)
  slope <- drop((d * x) %*% grid$w) / first[, 2]
  variance <- function(p, ga, gb, n) {
    (3 * ga^2 + 9 / (pi^2 + 3) * (p[, 1] * ga + p[, 2] * gb)^2) / n
  }
  se <- sqrt(variance(first, -r * mass, -r * slope, n1) +
    variance(second, mass, slope, n2))
  list(R = value, se = se)
}
