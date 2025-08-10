source("Models.R")
source("Estimate_Doses.R")
source("Generate_Responses.R")

library(reshape2)

simulation.results <- function(sims.number, models.true, theta.true,
                               models.used, p.vec, n.vec, x){
  df <- data.frame(row.names = c("model.true", "model.used",
                                 "p", "n", "estimator", "dose", "dose.true"))
  
  steps.num <- length(n.vec) * length(models.true) * length(p.vec) * length(models.used)
  
  i <- 0
  pb = txtProgressBar(min = 0, max = steps.num, initial = 0, style = 3)
  
  for (n in n.vec){
    for (model.true in models.true) {
      # Generate responses
      responses <- generate_responses(model.true, theta.true, n, x, sims.number)
      for (p in p.vec){
        for (model.used in models.used){
          doses.est <- apply(responses, 1, function(m){estimate.doses(model.used, m, n, x, p)})
          doses.est <- data.frame(t(doses.est))
          s <- suppressMessages(melt(doses.est, variable.name = "estimator", value.name = "dose"))
          s$model.true <- model.true$name
          s$model.used <- model.used$name
          s$p <- p
          s$n <- n
          s$dose.true <- exp((model.true$link(p) - theta.true[1])/theta.true[2])
          
          df <- rbind(df, s)
          i <- i+1
          setTxtProgressBar(pb,i)
        }
      }
    }
  }
  close(pb)
  df
}