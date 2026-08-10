library(rstan)
options(mc.cores = parallel::detectCores())

# This script assumes pred_mat and output_df already exist in the workspace
# (from final_model_predictions_sine_all.R).
# pred_mat: matrix [countries x 365] of predicted daily R0
# output_df: data.frame with columns R0, tmin_T2M_MIN, etc.

countries_to_fit <- c("Serbia", "Lithuania", "Argentina")

results_list <- list()

for (cnt in countries_to_fit) {
  cat("Fitting:", cnt, "\n")

  N <- 365
  t_raw <- seq(1, 365, length.out = N)
  R_raw <- as.numeric(pred_mat[cnt, ])
  R0_est <- output_df[cnt, "R0"]
  tmin_T <- output_df[cnt, "tmin_T2M_MIN"]

  # Calendar shift for countries whose peak is near year boundary
  # (before day 60 or after day 300)
  shifted <- FALSE
  t_use <- t_raw
  R_use <- R_raw
  tmin_T_use <- tmin_T

  if (tmin_T < 60 || tmin_T > 300) {
    # Shift time series by 183 days
    shift_idx <- c(184:365, 1:183)
    R_use <- R_raw[shift_idx]
    # Adjust the prior center accordingly
    tmin_T_use <- ((tmin_T - 1 + 183) %% 365) + 1
    shifted <- TRUE
    cat("  Applied 183-day shift. Original tmin_T:", tmin_T,
        "-> Shifted tmin_T:", tmin_T_use, "\n")
  }

  data_list <- list(
    N = N,
    t = t_use,
    R = R_use,
    R0_est = R0_est,
    tmin_T = tmin_T_use
  )

  fit <- stan(
    file = "cosine_fit.stan",
    data = data_list,
    chains = 4,
    iter = 2000,
    warmup = 1000,
    thin = 1,
    seed = 123
  )

  # Extract posterior summaries
  posterior <- extract(fit)
  result <- list(
    country = cnt,
    R_base_mean = mean(posterior$R_base),
    A_SF_mean = mean(posterior$A_SF),
    tmin_mean = mean(posterior$tmin),
    sigma_mean = mean(posterior$sigma),
    shifted = shifted,
    fit = fit
  )

  # If shifted, convert tmin back to original calendar
  if (shifted) {
    result$tmin_original <- ((result$tmin_mean - 1 - 183) %% 365) + 1
  } else {
    result$tmin_original <- result$tmin_mean
  }

  cat("  R_base:", round(result$R_base_mean, 3),
      "A_SF:", round(result$A_SF_mean, 4),
      "tmin (original calendar):", round(result$tmin_original, 1), "\n")

  results_list[[cnt]] <- result
}