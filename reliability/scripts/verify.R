# Independent check using the original lifetime-scale criteria and optim().
verify_fits <- function() {
  set.seed(405)
  for (n in c(20, 60, 120)) {
    for (pair in list(c(3, 0.05), c(4, 2))) {
      t <- sort(rDhillon(n, pair[1], pair[2]))
      i <- seq_len(n)
      target <- i / (n + 1)
      objective <- function(logpar, method) {
        beta <- exp(logpar[1])
        theta <- exp(logpar[2])
        G <- pDhillon(t, beta, theta)
        switch(method,
          MLE = -(n * log(beta * theta) + (beta - 1) * sum(log(t)) - 2 * sum(log1p(theta * t^beta))),
          MPSE = -mean(log(diff(c(0, G, 1)))),
          LSE = sum((G - target)^2),
          WLSE = sum((n + 1)^2 * (n + 2) / (i * (n - i + 1)) * (G - target)^2),
          CVME = 1 / (12 * n) + sum((G - (2 * i - 1) / (2 * n))^2),
          ADE = -n - sum((2 * i - 1) * (log(G) + log1p(-rev(G)))) / n,
          RTADE = n / 2 - 2 * sum(G) - sum((2 * i - 1) * log1p(-rev(G))) / n
        )
      }
      for (method in numerical) {
        direct <- optim(log(pair), function(p) objective(p, method),
          control = list(reltol = 1e-14, maxit = 500)
        )
        par <- fit_log(log(t), method)
        reference <- c(direct$par[2], exp(direct$par[1]))
        standard <- fit_log(log(pair[2]) + pair[1] * log(t), method)
        transported <- c(standard[1] + standard[2] * log(pair[2]), standard[2] * pair[1])
        stopifnot(
          direct$convergence == 0, max(abs(par - reference)) < 2e-5,
          max(abs(par - transported)) < 1e-6
        )
      }
    }
  }
}

# Compare the quadrature and analytic SE with integration and finite differences.
verify_rss <- function() {
  direct <- function(p) {
    r <- p[4] / p[2]
    chi <- exp(p[3] - p[1] * r)
    integrate(function(v) chi * v^r / ((1 - v)^r + chi * v^r), 0, 1, rel.tol = 1e-11)$value
  }
  for (pair in scenarios) {
    p <- c(log(pair[[1]][2]), pair[[1]][1], log(pair[[2]][2]), pair[[2]][1])
    step <- diag(4) * 1e-5
    g <- apply(step, 1, function(h) (direct(p + h) - direct(p - h)) / 2e-5)
    fit <- rss(matrix(p[1:2], 1), matrix(p[3:4], 1), 20, 40)
    var_group <- function(a, b, grad, n) {
      J <- matrix(c(1 / 3, -a / (3 * b), -a / (3 * b), (pi^2 + 3 + 3 * a^2) / (9 * b^2)), 2)
      drop(crossprod(grad, solve(n * J, grad)))
    }
    se <- sqrt(var_group(p[1], p[2], g[1:2], 20) + var_group(p[3], p[4], g[3:4], 40))
    stopifnot(abs(fit$R - direct(p)) < 2e-8, abs(fit$se - se) < 2e-8)
  }
}
