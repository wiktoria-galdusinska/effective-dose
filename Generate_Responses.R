source("Models.R")
# Generates a matrix of size (sims.number, length(doses))
# with numbers of responses for each of the doses
# according to true link function and parameters
generate_responses <- function(model.true, theta.true, n, x, sims.number){
  set.seed(47)
  linear.predictor <- theta.true[1] + theta.true[2] * x
  probs <- sapply(linear.predictor, model.true$F)
  
  responses <- rbinom(n=sims.number * length(x), size=n, p = probs)
  matrix(responses, nrow = sims.number, byrow = TRUE)
}

generate_responses(model.1, c(-2, 0.4), 30, 1:10, 5)
