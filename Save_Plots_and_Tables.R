source("Simulation_Results.R")
library(ggplot2)
library(dplyr)
library(tidyr)
library(kableExtra)
library(paletteer)

# generates latex code for creating tables with RMSE and MAPE values
tab.to.latex <- function(error.values, measure){

  # Count how many rows per model.used
  row_counts <- table(error.values$model.used)
  
  # Remove duplicates
  df_clean_latex <- error.values %>%
    mutate(model.used = replace(model.used, duplicated(model.used), "")) %>%
    mutate(model.used = case_when(
      model.used == "logistic" ~ paste0("\\multirow{", row_counts["logistic"], "}{2cm}{regresja logistyczna}"),
      model.used == "probit" ~ paste0("\\multirow{", row_counts["probit"], "}{2cm}{regresja probitowa}"),
      TRUE ~ model.used))
  
  # Bolden smallest value in each row
  value_cols <- c("ML", "WLS", "HD", "SCD", "JSD", "BD.tilde")
  df_clean_latex <- df_clean_latex %>%
    rowwise() %>%
    mutate(across(all_of(value_cols), ~ {
      min_val <- min(c_across(all_of(value_cols)))
      if (. == min_val) paste("$\\mathbf{",.,"}$", sep="") else as.character(.)
    }))
  
  latex_table <- kable(df_clean_latex, format = "latex", booktabs = TRUE, escape = FALSE,
                    col.names = c("$\\eta_{\\theta}(x)$", "$\\eta(x)$",
                                  "$ML$", "$WLS$", "$HD$", "$SCD$", "$JSD$", "$\\widetilde{BD}$"),
                    align = c("l", "l", "c", "c", "c", "c", "c", "c"),
                    caption = paste("Wartości ", measure, " oszacowań efektywnej dawki dla $p = ", p, "$ i $n = ", n, "$", sep=""),
                    label = paste(measure, "_p_", 100*p, "_n_", n, sep="")) %>%
                kable_styling(latex_options = c("HOLD_position"))
  latex_table <- gsub("\\\\addlinespace", "\\\\midrule", latex_table)
  latex_table
}


save.plots.and.tables <- function(n, p, sim.res) {
  subset <- sim.res[sim.res$p==p & sim.res$n==n,
                    c("estimator", "dose", "model.true",
                      "model.used", "dose.true")]
  
  model.used.labeller <- as_labeller(c(`logistic` = "Regresja logistyczna",
                           `probit` = "Regresja probitowa"))
  
  
  color.palette = c(paletteer_d("nord::aurora"), "#78A890FF", "lightskyblue")
  plot.1 <- ggplot(subset, aes(x = estimator, y = dose, fill=estimator)) +
    geom_hline(data=subset, aes(yintercept = dose.true), color = "red") +
    geom_boxplot(show.legend = FALSE) +
    facet_grid(rows = vars(model.true), cols = vars(model.used),
               labeller = labeller(model.used = model.used.labeller)) +
    scale_fill_manual(values = color.palette) +
    scale_x_discrete(labels = c("BD.tilde"=expression(widetilde(BD))))+
    xlab("") + ylab(paste("Efektywna dawka na poziomie p =", p)) +
    theme_bw()
  ggsave(paste("plots/boxplot_p_", 100*p, "_n_", n, ".png", sep = ""),
         plot.1)
  
  errors <- subset %>%
    group_by(estimator, model.true, model.used) %>%
    summarise(
      RMSE = sqrt(mean((dose - dose.true)^2)),
      MAPE = mean(abs((dose - dose.true) / dose.true)) * 100,
      .groups = "drop")
  
  RMSE.values <- errors %>%
    select(model.used, model.true, estimator, RMSE) %>%
    pivot_wider(names_from = estimator, values_from = RMSE) %>%
    arrange(model.used, model.true) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))
  
  MAPE.values <- errors %>%
    select(model.used, model.true, estimator, MAPE) %>%
    pivot_wider(names_from = estimator, values_from = MAPE) %>%
    arrange(model.used, model.true) %>%
    mutate(across(where(is.numeric), ~ round(.x, 2)))
  
  cat(paste("\n====== RMSE for n =", n, "and p =",p, "======\n"))
  cat(tab.to.latex(RMSE.values, "RMSE"))
  cat(paste("\n====== MAPE for n =", n, "and p =",p, "======\n"))
  cat(tab.to.latex(MAPE.values, "MAPE"))
}
