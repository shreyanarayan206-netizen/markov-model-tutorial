# Markov cohort model for cost-effectiveness analysis - R implementation
# Same model as code/markov_model.py: 4-state Markov (Well, Sick, Sicker, Dead)
# comparing standard care vs new treatment, with half-cycle correction,
# 3% discounting, ICER, and a cohort trace plot.
#
# Reads shared parameters from data/inputs.csv.
# Requires: ggplot2 (install.packages("ggplot2") if needed)

library(ggplot2)

BASE <- file.path(dirname(dirname(normalizePath(sub("/code.*", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))])))))

load_inputs <- function() {
  df <- read.csv(file.path(BASE, "data", "inputs.csv"), comment.char = "#")
  vals <- df$value
  names(vals) <- df$parameter
  vals <- suppressWarnings(as.numeric(vals))
  vals[!is.na(vals)]
}

transition_matrix <- function(p, strategy) {
  # States: 1=Well, 2=Sick, 3=Sicker, 4=Dead (absorbing)
  new <- strategy == "new"
  p_ws <- if (new) p["p_well_sick_new"] else p["p_well_sick_standard"]
  p_ss <- if (new) p["p_sick_sicker_new"] else p["p_sick_sicker_standard"]
  m_w  <- p["background_mortality"]
  m_s  <- p["background_mortality"] + p["p_sick_death"]
  m_x  <- p["background_mortality"] + p["p_sicker_death"]
  T <- matrix(c(
    1 - p_ws - m_w, p_ws,           0,      m_w,
    0,              1 - p_ss - m_s, p_ss,   m_s,
    0,              0,              1 - m_x, m_x,
    0,              0,              0,      1
  ), nrow = 4, byrow = TRUE)
  stopifnot(all(abs(rowSums(T) - 1) < 1e-12))  # rows must sum to 1
  T
}

state_values <- function(p, strategy) {
  new <- strategy == "new"
  utils <- c(p["utility_well"], p["utility_sick"], p["utility_sicker"], p["utility_dead"])
  costs <- c(
    if (new) p["cost_well_new"] else p["cost_well_standard"],
    if (new) p["cost_sick_new"] else p["cost_sick_standard"],
    p["cost_sicker"], p["cost_dead"]
  )
  list(utils = utils, costs = costs)
}

run_markov <- function(p, strategy, half_cycle_correction = TRUE) {
  T <- transition_matrix(p, strategy)
  v <- state_values(p, strategy)
  n <- as.integer(p["n_cycles"])
  r <- p["discount_rate"]

  state <- c(1, 0, 0, 0)
  trace <- matrix(NA, nrow = n + 1, ncol = 4)
  trace[1, ] <- state
  for (t in 1:n) {
    state <- state %*% T
    trace[t + 1, ] <- state
  }

  occ <- if (half_cycle_correction) (trace[-(n + 1), ] + trace[-1, ]) / 2 else trace[-1, ]
  disc <- (1 + r) ^ -(1:n)

  qalys <- sum((occ[, 1:3] %*% v$utils[1:3]) * disc)
  costs <- sum((occ %*% v$costs) * disc)
  list(qalys = qalys, costs = costs, trace = trace)
}

main <- function() {
  p <- load_inputs()

  res <- lapply(c("standard", "new"), function(s) run_markov(p, s))
  names(res) <- c("standard", "new")

  df <- data.frame(
    Strategy = c("standard", "new"),
    QALYs = round(sapply(res, function(x) x$qalys), 3),
    Cost_USD = round(sapply(res, function(x) x$costs), 0)
  )
  icer <- (df$Cost_USD[2] - df$Cost_USD[1]) / (df$QALYs[2] - df$QALYs[1])
  df$ICER_USD_per_QALY <- c(NA, round(icer, 0))

  cat("=== Markov cohort model (R): standard care vs new treatment ===\n")
  print(df, row.names = FALSE)
  wtp <- p["wtp_threshold"]
  cat(sprintf("\nWTP threshold: US$%s/QALY -> New treatment is %s\n",
              formatC(wtp, format = "d", big.mark = ","),
              ifelse(icer < wtp, "COST-EFFECTIVE", "NOT cost-effective")))

  write.csv(df, file.path(BASE, "results", "cea_results_R.csv"), row.names = FALSE)

  # Cohort trace plot
  labels <- c("Well", "Sick", "Sicker", "Dead")
  plot_df <- do.call(rbind, lapply(names(res), function(s) {
    tr <- res[[s]]$trace
    data.frame(cycle = 0:(nrow(tr) - 1), strategy = s,
               state = rep(labels, each = nrow(tr)),
               proportion = as.vector(tr))
  }))
  plot_df$state <- factor(plot_df$state, levels = labels)

  g <- ggplot(plot_df, aes(x = cycle, y = proportion, color = state)) +
    geom_line(linewidth = 1) +
    facet_wrap(~strategy) +
    labs(title = "Cohort trace: standard care vs new treatment",
         x = "Cycle (years)", y = "Proportion of cohort", color = "State") +
    theme_minimal()
  ggsave(file.path(BASE, "figures", "cohort_trace_R.png"), g,
         width = 9, height = 4, dpi = 150)
  cat("\nChart saved to figures/cohort_trace_R.png\n")
}

main()
