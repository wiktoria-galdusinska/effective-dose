source("Simulation_Results.R")
source("Save_Plots_and_Tables.R")

sims.number <- 10
models.true <- list(model.1, model.2, model.3, model.4, model.5)
theta.true <- c(-2, 1.75)
models.used <- list(logistic, probit)
p.vec <- c(0.1, 0.5, 0.9)
n.vec <- c(30, 60)
K <- 10
doses <- 1:K

x <- log(doses)

sim.res <- simulation.results(sims.number, models.true,
                              theta.true, models.used,
                              p.vec, n.vec, x)

for(n in n.vec){
  for(p in p.vec){
    save.plots.and.tables(n, p, sim.res)
  }
}
