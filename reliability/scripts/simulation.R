# The first two columns of each design point are beta and theta.
sizes <- seq(20, 120, 20)
settings <- list(c(3, 0.5), c(4, 2), c(2, 3), c(3, 0.05))
scenarios <- list(
  A = list(c(2, 3), c(3, 1.5)),
  B = list(c(2, 3), c(2, 3)),
  C = list(c(1.35, 0.16), c(1.52, 0.13))
)

simulate_size <- function(n) {
  B <- 10000L
  set.seed(2025L + n, kind = "Mersenne-Twister")
  # Share standardized samples across the fitted methods and parameter settings.
  samples <- replicate(2, replicate(B, sort(log(rDhillon(n, 1, 1)))), simplify = FALSE)
  fits <- lapply(samples, function(z) {
    setNames(lapply(numerical, function(method) {
      t(vapply(seq_len(B), function(i) fit_log(z[, i], method), numeric(2)))
    }), numerical)
  })
  fitted <- function(j, pair) estimates(samples[[j]], fits[[j]], pair[1], pair[2])
  parameters <- list()
  for (pair in settings) {
    est <- fitted(1, pair)
    for (name in methods) {
      da <- est[[name]][, 1] - log(pair[2])
      db <- est[[name]][, 2] - pair[1]
      parameters[[length(parameters) + 1L]] <- data.frame(
        beta = pair[1], theta = pair[2], n = n, method = name,
        bias_alpha = mean(da), mse_alpha = mean(da^2),
        mre_beta = mean(est[[name]][, 2]) / pair[1], mse_beta = mean(db^2),
        mcse_bias_alpha = sd(da) / sqrt(B), mcse_mre_beta = sd(db) / (sqrt(B) * pair[1]),
        replicates = B
      )
    }
  }
  stress <- list()
  row_par <- function(pair) matrix(c(log(pair[2]), pair[1]), nrow = 1)
  for (scenario in names(scenarios)) {
    pair <- scenarios[[scenario]]
    truth <- rss(row_par(pair[[1]]), row_par(pair[[2]]))
    first <- fitted(1, pair[[1]])
    second <- fitted(2, pair[[2]])
    for (name in methods) {
      error <- se <- numeric(B)
      wald <- name %in% c("MLE", "CS")
      for (start in seq(1, B, 500)) {
        idx <- start:min(B, start + 499)
        x <- first[[name]][idx, , drop = FALSE]
        y <- second[[name]][idx, , drop = FALSE]
        if (wald) {
          fit <- rss(x, y, n, n)
          error[idx] <- fit$R - truth
          se[idx] <- fit$se
        } else {
          error[idx] <- rss(x, y) - truth
        }
      }
      stress[[length(stress) + 1L]] <- data.frame(
        scenario = scenario, n = n, method = name, true_R = truth,
        bias = mean(error), mse = mean(error^2),
        coverage = if (wald) mean(abs(error) <= qnorm(0.975) * se) else NA_real_,
        mcse_bias = sd(error) / sqrt(B), replicates = B
      )
    }
  }
  list(parameters = do.call(rbind, parameters), stress_strength = do.call(rbind, stress))
}

simulate_all <- function(workers = 1L) {
  if (workers == 1L) {
    runs <- lapply(sizes, simulate_size)
  } else {
    cl <- parallel::makeCluster(min(workers, length(sizes)), rscript_args = "--vanilla")
    on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, {
      source("scripts/dhillon.R")
      source("scripts/simulation.R")
      NULL
    })
    runs <- parallel::parLapply(cl, sizes, simulate_size)
  }
  for (name in names(runs[[1]])) {
    tab <- do.call(rbind, lapply(runs, "[[", name))
    write.csv(tab, file.path("results", paste0(name, ".csv")), row.names = FALSE, na = "")
  }
}
