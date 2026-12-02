# Generate LaTeX with the same row order and precision as the printed tables.
make_tables <- function() {
  out <- file.path("results", "tables")
  dir.create(out, showWarnings = FALSE)
  read <- function(file) read.csv(file.path("results", paste0(file, ".csv")))
  parameters <- read("parameters")
  stress <- read("stress_strength")
  engines <- read("engines")
  criteria <- read("criteria")

  fmt <- function(x, digits) {
    x[abs(x) < 0.5 * 10^-digits] <- 0
    sprintf(paste0("%.", digits, "f"), x)
  }
  row <- function(x) paste0(paste(x, collapse = " & "), " \\\\")
  mid <- "\\midrule"
  save_table <- function(file, caption, label, cols, lines, size = "small") {
    header <- c(
      "\\begin{table}[!htbp]", "\\centering",
      paste0("\\caption{", caption, "}"), paste0("\\label{tab:", label, "}"),
      paste0("\\", size), "\\setlength{\\tabcolsep}{3pt}"
    )
    if (startsWith(file, "parameters_")) {
      header <- c(header, "\\renewcommand{\\arraystretch}{0.98}")
    }
    tex <- c(
      header, paste0("\\begin{tabular}{", cols, "}"), "\\toprule",
      lines, "\\bottomrule", "\\end{tabular}", "\\end{table}"
    )
    writeLines(tex, file.path(out, paste0(file, ".tex")))
  }
  for (i in seq_along(settings)) {
    pair <- settings[[i]]
    x <- subset(parameters, beta == pair[1] & theta == pair[2])
    lines <- row(c("Method", sizes))
    for (panel in c("alpha", "beta")) {
      title <- if (panel == "alpha") {
        "$\\alpha=\\log\\theta$: signed bias"
      } else {
        "$\\beta$: mean relative estimate"
      }
      lines <- c(lines, mid, row(paste0("\\multicolumn{7}{c}{", title, " / MSE}")))
      for (name in methods) {
        values <- x[x$method == name, ]
        values <- values[match(sizes, values$n), ]
        first <- if (panel == "alpha") values$bias_alpha else values$mre_beta
        mse <- values[[paste0("mse_", panel)]]
        lines <- c(lines, row(c(name, paste(fmt(first, 3), fmt(mse, 3), sep = " / "))))
      }
    }
    caption <- paste0(
      "Monte Carlo summaries for $\\beta=", pair[1],
      "$ and $\\theta=", pair[2], "$ across $n\\in\\{20,40,60,80,100,120\\}$."
    )
    save_table(
      paste0("parameters_", i), caption, paste0("parameter-", i),
      "lrrrrrr", lines, "footnotesize"
    )
  }

  span <- function(n, names) paste0("\\multicolumn{", n, "}{c}{", names, "}")
  groups <- paste("Scenario", names(scenarios))
  lines <- c(
    row(c("", "", span(3, groups))),
    row(c("$n$", "Method", rep(c("Bias", "MSE", "CP"), 3))), mid
  )
  for (size in sizes) {
    for (name in c("MLE", "CS")) {
      x <- subset(stress, n == size & method == name)
      cells <- c(if (name == "MLE") size else "", name)
      for (j in seq_len(nrow(x))) {
        cells <- c(cells, fmt(x$bias[j], 5), fmt(x$mse[j], 5), fmt(x$coverage[j], 4))
      }
      lines <- c(lines, row(cells))
    }
  }
  caption <- paste(
    "Monte Carlo performance for the stress--strength reliability",
    "$\\mathcal R_{SS}$ using the MLE and CS.",
    "CP gives empirical coverage of nominal 95\\% Wald intervals."
  )
  save_table("stress_likelihood", caption, "rss-mc", "rlrrrrrrrrr", lines, "scriptsize")

  lines <- c(row(c("", span(2, groups))), row(c("Method", rep(c("$n=20$", "$n=120$"), 3))), mid)
  for (name in methods) {
    x <- subset(stress, n %in% range(sizes) & method == name)
    x <- x[order(x$scenario, x$n), ]
    lines <- c(lines, row(c(name, fmt(x$mse, 6))))
  }
  caption <- paste(
    "Mean squared error of the nine plug-in estimators of $\\mathcal R_{SS}$",
    "at the smallest and largest sample sizes."
  )
  save_table("stress_methods", caption, "stress-methods", "lrrrrrr", lines)

  machine <- paste("Machine", engines$machine)
  fields <- c(
    n = "Complete intervals", minimum = "Minimum (days)", median = "Observed median (days)",
    maximum = "Maximum (days)", cs_beta = "$\\widetilde\\beta$",
    cs_alpha = "$\\widetilde\\alpha$", cs_theta = "$\\exp(\\widetilde\\alpha)$",
    fitted_median = "Fitted median (days)", D = "KS statistic",
    fixed_p = "Reference $p$ (fixed CDF)", p = "Refitted bootstrap $p$",
    mcse = "Monte Carlo SE of bootstrap $p$"
  )
  digits <- c(0, 3, 3, 3, 4, 4, 4, 3, 4, 4, 4, 4)
  lines <- c(row(c("Quantity", machine)), mid)
  for (i in seq_along(fields)) {
    values <- engines[[names(fields)[i]]]
    lines <- c(lines, row(c(fields[i], fmt(values, digits[i]))))
  }
  caption <- paste(
    "Recorded intervals and two-sided KS diagnostics for the diesel engines.",
    "Estimates use the Cox--Snell correction in shape and log-parameter."
  )
  save_table("engine_fit", caption, "engines", "lrr", lines)

  measures <- c("AIC", "AICc", "BIC")
  lines <- c(row(c("", span(3, machine))), row(c("Model", rep(measures, 2))), mid)
  for (name in unique(criteria$model)) {
    x <- criteria[criteria$model == name, measures]
    lines <- c(lines, row(c(name, fmt(as.vector(t(x)), 2))))
  }
  caption <- "Model comparison for the diesel engines (common set across machines). Lower is better."
  save_table("criteria", caption, "criteria", "lrrrrrr", lines)
}
