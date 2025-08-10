source("Models.R")
library(philentropy)
library(ggplot2)
library(GLMsData)
library(dplyr)

estimate.params <- function(model, m, n, x){
  K <- length(x)
  P <- c(m/n, 1-m/n) / K
  
  # ======================= ML =======================
  max.likelihood <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    sum(m * sapply(eta, log) + (n-m) * sapply(1 - eta, log))
  }
  
  ML.theta <- optim(c(0, 0), max.likelihood, control = list(fnscale = -1))$par
  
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
  
  WLS.theta <- c(alpha.WLS, beta.WLS)
  
  # ======================= HD =======================
  hellinger.distance <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    Q <- c(eta, 1-eta) / K
    
    sum((sapply(P, sqrt) - sapply(Q, sqrt))^2)
  }
  
  HD.theta <- optim(c(0, 0), hellinger.distance)$par
  
  # ======================= SCD =======================
  sym.chi.squared.distance <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    Q <- c(eta, 1-eta) / K
    
    sum((P-Q)^2/(P+Q)^2)
  }
  
  SCD.theta <- optim(c(0, 0), sym.chi.squared.distance)$par
  
  # ======================= JSD =======================
  jensen.shannon.divergence <- function(theta){
    linear.predictor <- theta[1] + theta[2] * x
    eta <- sapply(linear.predictor, model$F)
    Q <- c(eta, 1-eta) / K
    R <- (P + Q) / 2
    suppressMessages((KL(rbind(P, R)) + KL(rbind(Q, R))) / 2)
  }
  
  JSD.theta <- optim(c(0, 0), jensen.shannon.divergence)$par
  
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
  
  
  list(ML = ML.theta, WLS = WLS.theta, HD = HD.theta, SCD = SCD.theta,
       JSD = JSD.theta, BD.tilde = BD.tilde.theta)
}

data("deposit")
data <- deposit %>% rename(m = Killed, n = Number, Dawka = Deposit, Pestycyd = Insecticide)
data$LogDawka <- log(data$Dawka)

effective.doses <- data.frame(
  Pestycyd = character(),
  p = numeric(),
  ML = numeric(),
  WLS = numeric(),
  HD = numeric(),
  SCD = numeric(),
  JS = numeric(),
  BD.tilde = numeric()
)

for (pesticide in c("A", "B", "C")){
  subset <- data[data$Pestycyd==pesticide,]
  theta.estimates <- estimate.params(logistic, subset$m, subset$n, subset$LogDawka)
  
  theta.ML <- theta.estimates$ML
  theta.WLS <- theta.estimates$WLS
  theta.HD <- theta.estimates$HD
  theta.SCD <- theta.estimates$SCD
  theta.JSD <- theta.estimates$JSD
  theta.BD.tilde <- theta.estimates$BD.tilde
  
  plot.1 <- ggplot(data=subset, aes(x=Dawka, y=m/n)) +
    geom_point(aes(color = "Dane"), size = 3) +
    geom_function(aes(color = "ML"),
                  fun = function(x){logistic$F(theta.ML[1] + theta.ML[2] * log(x))}) +
    geom_function(aes(color = "WLS"),
                  fun = function(x){logistic$F(theta.WLS[1] + theta.WLS[2] * log(x))}) +
    geom_function(aes(color = "HD"),
                  fun = function(x){logistic$F(theta.HD[1] + theta.HD[2] * log(x))}) +
    geom_function(aes(color = "SCD"),
                  fun = function(x){logistic$F(theta.SCD[1] + theta.SCD[2] * log(x))}) +
    geom_function(aes(color = "JSD"),
                  fun = function(x){logistic$F(theta.JSD[1] + theta.JSD[2] * log(x))}) +
    geom_function(aes(color = "BD.tilde"),
                  fun = function(x){logistic$F(theta.BD.tilde[1] + theta.BD.tilde[2] * log(x))}) +
    labs(x = "Dawka [mg]", y = "Prawdopodobieństwo zajścia pożądanej reakcji") +
    
    geom_hline(yintercept = 0.1, linetype = "dashed", color = "gray") +
    annotate("text", x = max(data$Dawka), y = 0.1, label = paste("p =", 0.1),
             vjust = -1, hjust = 0, color = "gray") +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray") +
    annotate("text", x = max(data$Dawka), y = 0.5, label = paste("p =", 0.5),
             vjust = -1, hjust = 0, color = "gray") +
    geom_hline(yintercept = 0.9, linetype = "dashed", color = "gray") +
    annotate("text", x = max(data$Dawka), y = 0.9, label = paste("p =", 0.9),
             vjust = -1, hjust = 0, color = "gray") +
    
    xlim(0, 11) +
    
    scale_color_manual(
      name = "",
      values = c("ML" = "#BF616AFF",
                 "WLS" = "#D08770FF",
                 "HD" = "#EBCB8BFF",
                 "SCD" = "#A3BE8CFF",
                 "JSD" = "#B48EADFF",
                 "BD.tilde" = "lightskyblue",
                 "Dane" = "darkred"),
      # Legend order
      breaks = c("ML", "WLS", "HD", "SCD", "JSD", "BD.tilde", "Dane"),
      labels = c("ML", "WLS", "HD", "SCD", "JSD", expression(widetilde("BD")), "Dane")
    ) +
    theme_minimal()
  
  print(plot.1)
  for (p in c(0.1, 0.5, 0.9)) {
    new.row <- data.frame(
      Pesticide = pesticide,
      p = p,
      ML = exp((logistic$link(p) - theta.ML[1])/theta.ML[2]),
      WLS = exp((logistic$link(p) - theta.WLS[1])/theta.WLS[2]),
      HD = exp((logistic$link(p) - theta.HD[1])/theta.HD[2]),
      SCD = exp((logistic$link(p) - theta.SCD[1])/theta.SCD[2]),
      JSD = exp((logistic$link(p) - theta.JSD[1])/theta.JSD[2]),
      BD.tilde = exp((logistic$link(p) - theta.BD.tilde[1])/theta.BD.tilde[2])
    )
    effective.doses <- rbind(effective.doses, new.row)
  }
}

kable(effective.doses[effective.doses$p==0.1,-2],
      format = "latex", booktabs = TRUE, escape = FALSE, row.names = FALSE,
      caption = "Wartości $ED_{0.1}$ według każdej z rozważanych metod estymacji parametrów",
      label = "ED_0.1", align = rep("c", 8),
      col.names = c("Pestycyd", "$ML$", "$WLS$", "$HD$", "$SCD$", "$JSD$", "$\\widetilde{BD}$")) %>%
  kable_styling(latex_options = c("HOLD_position"))
kable(effective.doses[effective.doses$p==0.5,-2],
      format = "latex", booktabs = TRUE, escape = FALSE, row.names = FALSE,
      caption = "Wartości $ED_{0.5}$ według każdej z rozważanych metod estymacji parametrów",
      label = "ED_0.5", align = rep("c", 8),
      col.names = c("Pestycyd", "$ML$", "$WLS$", "$HD$", "$SCD$", "$JSD$", "$\\widetilde{BD}$")) %>%
  kable_styling(latex_options = c("HOLD_position"))
kable(effective.doses[effective.doses$p==0.9,-2],
      format = "latex", booktabs = TRUE, escape = FALSE, row.names = FALSE,
      caption = "Wartości $ED_{0.9}$ według każdej z rozważanych metod estymacji parametrów",
      label = "ED_0.9", align = rep("c", 8),
      col.names = c("Pestycyd", "$ML$", "$WLS$", "$HD$", "$SCD$", "$JSD$", "$\\widetilde{BD}$")) %>%
  kable_styling(latex_options = c("HOLD_position"))
