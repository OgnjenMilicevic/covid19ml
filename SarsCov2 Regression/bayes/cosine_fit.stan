data {
  int<lower=0> N;            // Number of data points (365)
  vector[N] t;               // Day of year (1..365)
  vector[N] R;               // Predicted daily R0 values
  real R0_est;               // Frequentist R0 estimate for this country
  real tmin_T;               // Day of minimum temperature for this country
}

parameters {
  real<lower=0> R_base;                // Baseline annual reproduction number
  real<lower=0> A_SF;                  // Relative amplitude of seasonal forcing
  real<lower=0, upper=365> tmin;       // Day of peak R0 (= day of min temperature)
  real<lower=0> sigma;                 // Residual standard deviation
}

model {
  // Priors (as specified in the paper)
  A_SF ~ normal(0.35, 0.05);
  tmin ~ normal(tmin_T, 30);
  sigma ~ lognormal(0, 1);
  R_base ~ normal(R0_est, 0.35 * R0_est);

  // Likelihood
  for (i in 1:N) {
    R[i] ~ normal(R_base + R_base * A_SF * cos(2 * pi() * (t[i] - tmin) / 365), sigma);
  }
}