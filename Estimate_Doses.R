library(philentropy)
source("Models.R")

# Returns a vector of length 6, containing estimated effective dose at level p
# for each estimation method, using assumed model and observed:
# > m - number of responses for each dose
# > n - number of subjects in each group
# > x - given doses

# We optimize distances using 'optim' function with (0, 0) starting point
# with optional 'control = list(fnscale = -1)' when maximizing

estimate.doses <- function(model, m, n, x, p){
  K <- length(x)
  P <- c(m/n, 1-m/n) / K 

  # ======================= ML =======================
  max.likelihood <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    sum(m * sapply(eta, log) + (n-m) * sapply(1 - eta, log))
  }
  
  ML.theta <- optim(c(0, 0), max.likelihood, control = list(fnscale = -1))$par
  ML <- (model$link(p) - ML.theta[1])/ML.theta[2]
  
  # ======================= WLS =======================
  y <- sapply(m/n, model$link)
  w <- (sapply(y, model$f))^2 / (m/n * (1 - m/n)) 
  w[is.nan(w)] <- 0
  y[abs(y)==Inf] <- 0
  
  x.bar.w <- sum(w * x) / sum(w)
  y.bar.w <- sum(w * y) / sum(w)
  x.y.bar.w <- sum(w * x * y) / sum(w)
  x2.bar.w <- sum(w * x^2) / sum(w)
  
  beta.WLS <- (x.y.bar.w - x.bar.w * y.bar.w) / (x2.bar.w - x.bar.w^2)
  alpha.WLS <- y.bar.w - beta.WLS * x.bar.w
  
  WLS <- (model$link(p) - alpha.WLS)/beta.WLS
  
  # ======================= HD =======================
  hellinger.distance <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    Q <- c(eta, 1-eta) / K
    
    sum((sapply(P, sqrt) - sapply(Q, sqrt))^2)
  }
  
  HD.theta <- optim(c(0, 0), hellinger.distance)$par
  HD <- (model$link(p) - HD.theta[1])/HD.theta[2]
  
  # ======================= SCD =======================
  sym.chi.squared.distance <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    Q <- c(eta, 1-eta) / K
    
    sum((P-Q)^2/(P+Q)^2)
  }
  
  SCD.theta <- optim(c(0, 0), sym.chi.squared.distance)$par
  SCD <- (model$link(p) - SCD.theta[1])/SCD.theta[2]
  
  # ======================= JSD =======================
  jensen.shannon.divergence <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    Q <- c(eta, 1-eta) / K
    R <- (P + Q) / 2
    suppressMessages((KL(rbind(P, R)) + KL(rbind(Q, R))) / 2)
  }
  
  JSD.theta <- optim(c(0, 0), jensen.shannon.divergence)$par
  JSD <- (model$link(p) - JSD.theta[1])/JSD.theta[2]
  
  # ======================= BD tilde =======================
  P <- Map(function(x, y) c(x, y), m/n, 1-m/n)
  
  bhattacharyya.distance <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    Q <- Map(function(x, y) c(x, y), eta, 1-eta)
    
    sum(sapply(unlist(Map(function(p, q) sum(sapply(p*q, sqrt)), P, Q)), log))
  }
  BD.tilde.theta <- optim(c(0, 0), bhattacharyya.distance,
                    control = list(fnscale = -1))$par
  BD.tilde <- (model$link(p) - BD.tilde.theta[1])/BD.tilde.theta[2]
  
  exp(c(ML = ML, WLS = WLS, HD = HD, SCD = SCD, JSD = JSD, BD.tilde = BD.tilde))
}