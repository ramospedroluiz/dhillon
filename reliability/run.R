# From the reliability directory: Rscript --vanilla run.R
# Optional worker count: Rscript --vanilla run.R 6
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1]) else 1L
if (length(args) > 1 || is.na(workers) || workers < 1) stop("Expected a positive worker count")
source("scripts/dhillon.R")
source("scripts/simulation.R")
source("scripts/application.R")
source("scripts/tables.R")
source("scripts/verify.R")
dir.create("results", showWarnings = FALSE)

message("Checking fitting criteria, reliability, standard errors and bias")
verify_fits()
verify_rss()
source("scripts/verify_bias.R", local = new.env())
message("Running simulations")
simulate_all(workers)
message("Fitting engines and calibrating KS tests")
application()
make_tables()
message("Complete. See results/ for the numerical summaries, tables and figures.")
