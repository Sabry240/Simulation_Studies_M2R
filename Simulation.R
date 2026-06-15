# Generate simulations for randomised response techniques
# Load necessary libraries
library(ggplot2)
library(kableExtra)
library(dplyr)

simulate_warner_rrt <- function(n, theta_true, p, iterations = 51000) {
  
  # Safety check to prevent dividing by zero
  if(p == 0.5) stop("In the Warner model, p cannot equal 0.5.")
  
  estimates <- numeric(iterations)
  
  for (i in 1:iterations) {
    # 1. Simulate true behavior: 1 = committed act, 0 = did not
    true_status <- rbinom(n, size = 1, prob = theta_true)
    
    # 2. Simulate the randomiser device: 1 = Statement A, 0 = Statement B
    randomiser <- rbinom(n, size = 1, prob = p)
    
    # 3. Generate observed answers
    # If randomiser == 1, they answer truthfully about their status.
    # If randomiser == 0, they answer truthfully about the OPPOSITE of their status.
    observed_responses <- ifelse(randomiser == 1, true_status, 1 - true_status)
    
    n_1 <- sum(observed_responses)
    
    # 5. Apply the Warner Estimator formula
    theta_hat <- (p - 1) / (2 * p - 1) + n_1 / (n * (2 * p - 1))
    
    estimates[i] <- theta_hat
  }
  
  lower_bound <- quantile(estimates, probs = 0.025)
  
  upper_bound <- quantile(estimates, probs = 0.975)
  
  # Return metrics
  return(data.frame(
    n = n,
    mean_estimate = sprintf("%.3f", mean(estimates)),
    CI = sprintf("[%.3f, %.3f]", max(lower_bound, 0), min(upper_bound, 1)),
    CI_width = sprintf("%.3f", min(upper_bound, 1) - max(lower_bound, 0))
  )
  )
}

#compute simulation table
compute_table <- function(theta_true, p){

  sample_sizes = c(30, 50, 100, 200, 500, 1000, 2000)
  results_list <- list()
  for (n in sample_sizes) {
    sim_result <- simulate_warner_rrt(n = n, theta_true, p, iterations = 1000)
    results_list[[length(results_list) + 1]] <- sim_result
  }
  results <- do.call(rbind, results_list)
  return (results)
}

# Convert your R dataframe to a LaTeX table
generate_latex_table <- function(df){
  df %>%
    kbl(
      format = "latex",
      booktabs = FALSE,  
      align = "c",       
      escape = FALSE,    
      linesep = "",      # <-- This overrides the default 5-row separator
    ) %>%
    kable_styling(
      position = "center", 
      latex_options = "HOLD_position" 
    ) %>%
    print()}

#simulations for unknown theta
unknown_theta <- function(p){
  # Range of theta values and sample sizes
  theta_range  <- seq(0.10, 0.90, by = 0.10)
  sample_sizes <- c(1000, 1100, 1200, 1300, 1400, 1500, 1600, 1700, 1800, 1900, 2000, 2100, 2200, 2300, 2400, 2500)
  
  # Run simulation for all combinations
  results <- data.frame()
  set.seed(42)
  for (theta in theta_range) {
    for (n in sample_sizes) {
      res     <- simulate_warner_rrt(n, theta, p, iterations = 1000)
      res$pi_true <- theta
      results <- rbind(results, res)
    }
  }
  results$CI_width <- as.numeric(results$CI_width)
  # For each theta, find the smallest n achieving w <= 0.20
  min_n_required <- results %>%
    filter(CI_width <= 0.20) %>%
    group_by(pi_true) %>%
    summarise(min_n = min(n))
  
  return(min_n_required)}