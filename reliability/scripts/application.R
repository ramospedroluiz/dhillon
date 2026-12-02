# Diesel-engine records. Work with all fractional-day intervals.
ks_stat <- function(logt, par) {
  F <- plogis(par[1] + par[2] * sort(logt))
  i <- seq_along(F)
  max(i / length(F) - F, F - (i - 1) / length(F))
}

bootstrap_ks <- function(t, par, seed, B = 10000L) {
  set.seed(seed, kind = "Mersenne-Twister")
  n <- length(t)
  D <- ks_stat(log(t), par)
  draws <- replicate(B, {
    x <- sort(log(rDhillon(n, par[2], exp(par[1]))))
    corrected <- fit_log(x) * (1 - k / n)
    ks_stat(x, corrected)
  })
  exceed <- sum(draws >= D)
  p <- (1 + exceed) / (B + 1)
  ref <- ks.test(t, pDhillon, par[2], exp(par[1]), exact = TRUE)
  stopifnot(abs(D - unname(ref$statistic)) < 1e-10)
  c(D = D, fixed_p = ref$p.value, exceed = exceed, p = p, mcse = sqrt(p * (1 - p) / B))
}

grouped_fit <- function(t, mle) {
  counts <- table(floor(t + 0.5))
  day <- as.numeric(names(counts))
  lower <- pmax(0, day - 0.5)
  upper <- day + 0.5
  loss <- function(p) {
    b <- exp(p[2])
    high <- p[1] + b * log(upper)
    low <- p[1] + b * log(lower)
    log_mass <- plogis(high, log.p = TRUE) + plogis(-low, log.p = TRUE) +
      log(-expm1(low - high))
    -sum(counts * log_mass)
  }
  opt <- optim(c(mle[1], log(mle[2])), loss, control = list(reltol = 1e-14))
  stopifnot(opt$convergence == 0)
  c(opt$par[1], exp(opt$par[2]))
}

benchmarks <- function(t, mle) {
  n <- length(t)
  x <- log(t)
  mu <- mean(x)
  sigma <- sqrt(mean((x - mu)^2))
  # Profile out scale in the Weibull and Gamma likelihoods.
  shape <- uniroot(function(b) 1 / b + mu - weighted.mean(x, t^b),
    c(0.01, 20),
    tol = 1e-12
  )$root
  scale <- mean(t^shape)^(1 / shape)
  gamma_shape <- uniroot(function(b) log(b) - digamma(b) - log(mean(t)) + mu,
    c(0.01, 100),
    tol = 1e-12
  )$root

  # GE, WL and EP log likelihoods on the original time scale.
  loglge <- function(a, lambda) {
    n * log(a * lambda) + (a - 1) * sum(log(-expm1(-lambda * t))) - lambda * sum(t)
  }
  loglwl <- function(phi, lambda) {
    n * ((phi + 1) * log(lambda) - log(lambda + phi) - lgamma(phi)) +
      (phi - 1) * sum(x) + sum(log1p(t)) - lambda * sum(t)
  }
  loglep <- function(theta, lambda) {
    n * (log(theta * lambda) - log(-expm1(-theta))) -
      lambda * sum(t) - theta * sum(exp(-lambda * t))
  }
  maximize <- function(loglik) {
    loss <- function(p) -loglik(exp(p[1]), exp(p[2]))
    fits <- lapply(c(0.2, 1, 4), function(start) {
      optim(log(c(start, 1 / mean(t))), loss,
        method = "L-BFGS-B",
        lower = c(-22, -15), upper = c(10, 10), control = list(factr = 100)
      )
    })
    ok <- Filter(function(f) f$convergence == 0, fits)
    if (!length(ok)) stop("Benchmark fit failed")
    -min(vapply(ok, function(f) f$value, numeric(1)))
  }
  exponential <- sum(dexp(t, 1 / mean(t), log = TRUE))
  stopifnot(maximize(loglep) <= exponential + 1e-6)
  ll <- c(
    Dhillon = sum(log(mle[2]) - x + dlogis(mle[1] + mle[2] * x, log = TRUE)),
    Weibull = sum(dweibull(t, shape, scale, log = TRUE)),
    Lognormal = sum(dlnorm(t, mu, sigma, log = TRUE)),
    Gamma = sum(dgamma(t, gamma_shape, rate = gamma_shape / mean(t), log = TRUE)),
    GE = maximize(loglge), WL = maximize(loglwl),
    "Exponential (EP limit)" = exponential
  )
  df <- ifelse(names(ll) == "Exponential (EP limit)", 1, 2)
  aic <- 2 * df - 2 * ll
  criteria <- data.frame(
    model = names(ll), k = df, logLik = ll, AIC = aic,
    AICc = aic + 2 * df * (df + 1) / (n - df - 1), BIC = df * log(n) - 2 * ll
  )
  list(criteria = criteria, shape = shape, scale = scale, mu = mu, sigma = sigma)
}

plot_survival <- function(t, par, machine) {
  pdf(paste0("results/SurvivalMachine", machine, ".pdf"),
    width = 5, height = 3.3,
    pointsize = 11, useDingbats = FALSE
  )
  on.exit(dev.off())
  par(mar = c(4, 4, 0.8, 0.8), mgp = c(2.45, 0.7, 0), las = 1)
  u <- exp(seq(log(min(t) * 0.8), log(max(t) * 1.15), length.out = 500))
  plot(u, plogis(-par[1] - par[2] * log(u)),
    type = "n", log = "x", ylim = c(0, 1),
    xlab = "Interval between interventions (days)", ylab = "Survival probability",
    bty = "l", xaxt = "n"
  )
  axis(1, at = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100"))
  lines(c(min(u), sort(t), max(u)), c(1, 1 - seq_along(t) / length(t), 0),
    type = "s", col = "#333333", lwd = 1.7
  )
  lines(u, plogis(-par[1] - par[2] * log(u)), col = "#205a87", lwd = 2)
  legend("topright", c("Empirical", "Log-logistic (Cox-Snell)"),
    col = c("#333333", "#205a87"), lwd = c(1.7, 2), bty = "n", cex = 0.82
  )
}

application <- function() {
  data <- read.csv("data/engine_intervals.csv")
  times <- split(data$days, data$machine)
  stopifnot(identical(names(times), c("A", "B")), all(lengths(times) == c(64, 65)))
  fits <- groups <- stats <- models <- list()
  for (m in names(times)) {
    t <- times[[m]]
    n <- length(t)
    stopifnot(all(t > 0), !anyDuplicated(t))
    mle <- unname(fit_log(sort(log(t))))
    par <- mle * (1 - k / n)
    fits[[m]] <- matrix(par, nrow = 1)
    groups[[m]] <- matrix(grouped_fit(t, mle), nrow = 1)
    models[[m]] <- benchmarks(t, mle)
    test <- bootstrap_ks(t, par, if (m == "A") 2026L else 2027L)
    stats[[m]] <- data.frame(
      machine = m, n = n, minimum = min(t), median = median(t),
      maximum = max(t), mle_alpha = mle[1], mle_beta = mle[2], cs_alpha = par[1],
      cs_beta = par[2], cs_theta = exp(par[1]), fitted_median = exp(-par[1] / par[2]),
      se_alpha = sqrt((3 + 9 * par[1]^2 / (pi^2 + 3)) / n),
      se_beta = sqrt(9 * par[2]^2 / ((pi^2 + 3) * n)),
      grouped_alpha = groups[[m]][1], grouped_beta = groups[[m]][2], as.list(test)
    )
    plot_survival(t, par, m)
  }
  fit <- rss(fits$A, fits$B, length(times$A), length(times$B))
  a <- models$A
  b <- models$B
  weibull <- integrate(function(u) {
    pweibull(qweibull(u, a$shape, a$scale), b$shape, b$scale)
  }, 0, 1, rel.tol = 1e-10)$value
  comparison <- data.frame(
    R = fit$R, se = fit$se, lower = fit$R - qnorm(.975) * fit$se,
    upper = fit$R + qnorm(.975) * fit$se, empirical = mean(outer(times$A, times$B, ">")),
    grouped_R = rss(groups$A, groups$B), Weibull = weibull,
    Lognormal = pnorm((a$mu - b$mu) / sqrt(a$sigma^2 + b$sigma^2))
  )
  criteria <- rbind(data.frame(machine = "A", a$criteria), data.frame(machine = "B", b$criteria))
  write.csv(do.call(rbind, stats), "results/engines.csv", row.names = FALSE)
  write.csv(comparison, "results/comparison.csv", row.names = FALSE)
  write.csv(criteria, "results/criteria.csv", row.names = FALSE)
}
