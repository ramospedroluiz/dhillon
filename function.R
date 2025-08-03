require(coda)
require(MCMCpack)
require(VGAM)

# simulador Dhillon
rDhillon <- function(n, beta, theta) {
  u <- runif(n)
  (u / (theta * (1 - u)))^(1 / beta)
}

MCMC <- function(x, R, burn, jump, b1 = 1, b2 = 1) {
  t <- x
  n <- length(t)
  
  # --- inicializador de momentos interno ---
  mom_init <- function(t) {
    bt <- mean(t)
    m2 <- mean(t^2)
    Rmom  <- m2 / bt^2
    g  <- function(b) (2 * b / pi) * (sin(pi / b)^2) / sin(2 * pi / b) - Rmom
    b0 <- try(uniroot(g, lower = 2 + 1e-8, upper = 1e3)$root, silent = TRUE)
    if (inherits(b0, "try-error") || is.na(b0) || b0 <= 0) {
      b0 <- (2 * (mean(t^2)^2) - mean(t^4))^(1/4)
      if (is.na(b0) || b0 <= 0) b0 <- 1
    }
    th0 <- try((bt * (b0 * sin(pi / b0) / pi))^(-b0), silent = TRUE)
    if (inherits(th0, "try-error") || is.na(th0) || th0 <= 0) {
      th0 <- sqrt((1 / 2) * (mean(t^2) - b0^2))
      if (is.na(th0) || th0 <= 0) th0 <- 1
    }
    c(b0, th0)
  }
  
  # --- log-posterior Dhillon com prior de Jeffreys ---
  logPost <- function(beta, theta, t) {
    if (beta <= 0 || theta <= 0) return(-1e10)
    (n - 1) * (log(beta) + log(theta)) +
      (beta - 1) * sum(log(t)) -
      2 * sum(log(1 + theta * t^beta))
  }
  
  # inicialização dos parâmetros
  init <- try(mom_init(t), silent = TRUE)
  if (inherits(init, "try-error") || any(!is.finite(init)) ||
      init[1] <= 0 || init[2] <= 0) {
    eta <- length(R + 1)
    alfa <- length(R + 1)
    eta[1] <- (2 * (mean(t^2)^2) - mean(t^4))^(1/4)
    alfa[1] <- sqrt((1 / 2) * (mean(t^2) - eta[1]^2))
    if (is.na(eta[1]) || eta[1] <= 0) eta[1] <- 1
    if (is.na(alfa[1]) || alfa[1] <= 0) alfa[1] <- 1
  } else {
    eta <- numeric(R + 1); alfa <- numeric(R + 1)
    eta[1] <- init[1]
    alfa[1] <- init[2]
  }
  
  # prealoca vetores de aceitação
  c1 <- rep(0, times = R)
  c2 <- rep(0, times = R)
  a1 <- 0; a2 <- 0; i <- 1; c10 <- 0
  
  try(
    while (i <= R) {
      if (i < 1) i <- 2
      
      ## update eta (beta)
      prop1 <- rgamma(1, shape = b1 * eta[i], rate = b1)
      ratio1 <- logPost(prop1, alfa[i], t) - logPost(eta[i], alfa[i], t) +
        dgamma(eta[i], shape = b1 * prop1, rate = b1, log = TRUE) -
        dgamma(prop1, shape = b1 * eta[i], rate = b1, log = TRUE)
      alpha1 <- min(1, exp(ratio1)); u1 <- runif(1)
      if (u1 < alpha1 && is.finite(alpha1)) {
        eta[i+1] <- prop1; c1[i] <- 0; a1 <- 0
      } else {
        eta[i+1] <- eta[i]; c1[i] <- 1; a1 <- a1 + 1
      }
      
      ## update alfa (theta)
      prop2 <- rgamma(1, shape = b2 * alfa[i], rate = b2)
      ratio2 <- logPost(eta[i+1], prop2, t) - logPost(eta[i+1], alfa[i], t) +
        dgamma(alfa[i], shape = b2 * prop2, rate = b2, log = TRUE) -
        dgamma(prop2, shape = b2 * alfa[i], rate = b2, log = TRUE)
      alpha2 <- min(1, exp(ratio2)); u2 <- runif(1)
      if (u2 < alpha2 && is.finite(alpha2)) {
        alfa[i+1] <- prop2; c2[i] <- 0; a2 <- 0
      } else {
        alfa[i+1] <- alfa[i]; c2[i] <- 1; a2 <- a2 + 1
      }
      
      if (a1 == 40) { i <- i - 50; a1 <- 0 }
      i <- i + 1; c10 <- c10 + 1
      if (c10 == 50000000) { i <- R + 1; alfa[] <- 0; eta[] <- 0 }
    }
  )
  
  # amostragem com burn-in e thinning
  try(veta <- eta[seq(burn, R, jump)])
  try(valfa <- alfa[seq(burn, R, jump)])
  
  # preditivo posterior: um xpred por par (beta, theta)
  xpred <- NULL
  if (length(veta) == length(valfa) && length(veta) > 0) {
    u <- runif(length(veta))
    xpred <- (u / (valfa * (1 - u)))^(1 / veta)  # vetorizado
  }
  
  # diagnósticos
  acep <- (1 - sum(c1) / length(c1))
  geweke_eta <- abs(geweke.diag(veta)$z[1])
  geweke_alpha <- abs(geweke.diag(valfa)$z[1])
  CIL_eta <- quantile(veta, probs = 0.025, na.rm = FALSE, names = FALSE, type = 7)
  CIS_eta <- quantile(veta, probs = 0.975, na.rm = FALSE, names = FALSE, type = 7)
  CIL_alpha <- quantile(valfa, probs = 0.025, na.rm = FALSE, names = FALSE, type = 7)
  CIS_alpha <- quantile(valfa, probs = 0.975, na.rm = FALSE, names = FALSE, type = 7)
  auxeta <- mean(veta)
  auxalfa <- mean(valfa)
  sdeta<-sd(veta)
  sdalfa<-sd(valfa)
  sdpred<-sd(xpred)
  # preditivo: média e intervalos
  auxpred <- if (!is.null(xpred)) mean(xpred) else NA
  CIL_xpred <- if (!is.null(xpred)) quantile(xpred, probs = 0.025, names = FALSE, type = 7) else NA
  CIS_xpred <- if (!is.null(xpred)) quantile(xpred, probs = 0.975, names = FALSE, type = 7) else NA
  
  return(list(
    acep = acep,
    eta = auxeta,
    alpha = auxalfa,
    sdalpha=sdalfa,
    sdeta=sdeta,
    CIL_eta = CIL_eta,
    CIS_eta = CIS_eta,
    CIL_alpha = CIL_alpha,
    CIS_alpha = CIS_alpha,
    Geweke.statistics_eta = geweke_eta,
    Geweke.statistics_alpha = geweke_alpha,
    xpred_mean = auxpred,
    sdpre<-sdpred,
    CIL_xpred = CIL_xpred,
    CIS_xpred = CIS_xpred
  ))
}



################################################################
## Example ###
################################################################

t_DieselEngine<-c(1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,2,2,2,2,2,2,2,2,3,3,3,3,3,4,4,4,4,5,5,6,7,7,7,7,8,9,11,11,11,13,14,15,15,16,18,21,21,21,22,25,26,28,32,52,59)
t_LineDivider<-c(1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,2,2,2,2,2,2,2,2,3,3,3,3,3,3,4,4,4,4,4,4,5,5,5,5,5,6,6,6,6,6,6,7,7,8,8,8,8,9,11,11,11,11,11,11,11,12,14,14,15,17,17,18,19,21,24,29,31,32,34)

x <- t_DieselEngine
n<-length(x)
MCMC(x,R=55000,burn=5000,jump=5)

x <- t_LineDivider
n<-length(x)
MCMC(x,R=55000,burn=5000,jump=5)


