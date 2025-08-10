logistic <- list(
  name = "logistic",
  link = qlogis,
  F = plogis,
  f = dlogis
)
probit <- list(
  name = "probit",
  link = qnorm,
  F = pnorm,
  f = dnorm
)
model.1 <- list(
  name = "Model I",
  link = qlogis,
  F = plogis
)
model.2 <- list(
  name = "Model II",
  link = function(x){qlogis((x-0.05)/0.9)},
  F = function(x){0.9 * plogis(x) + 0.05}
)
model.3 <- list(
  name = "Model III",
  link = qlogis,
  F = function(x){plogis(x+rnorm(1,0,0.1))}
)
model.4 <- list(
  name = "Model IV",
  link = function(p){uniroot(function(x){(plogis(x) + pnorm(x))/2 - p}, 
                             interval = c(-10,10), tol = 1e-8)$root},
  F = function(x){(plogis(x) + pnorm(x))/2}
)
model.5 <- list(
  name = "Model V",
  link = qnorm,
  F = pnorm
)