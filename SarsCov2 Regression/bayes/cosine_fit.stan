data {
  int<lower=0> N;        // Number of data points
  vector[N] t;           // Input variable t
  vector[N] R;           // Output variable R
  int tmin_low;
  int tmin_high;
  int argmin_t;      // date of lowest temperature
  real R0;
}

parameters {
  real<lower=0> A;       // Amplitude, constrained to be positive
  real<lower=tmin_low, upper=tmin_high> tmin; // tmin, constrained differently based on maximum
  real<lower=0> sigma;   // Standard deviation of R, constrained to be positive
  real R_base;  // median value around which it oscillates
}

model {
  // Priors
  A ~ normal(0.35, 0.05);      // Prior for A
  tmin ~ normal(argmin_t, 30);      // Prior for tmin
  sigma ~ lognormal(0, 1);        // Prior for sigma, assuming a broad normal distribution
  R_base ~ normal(R0, 0.35*R0);       // Prior for R_base, assuming a broad normal distribution

  // Likelihood
  for (i in 1:N) {
    R[i] ~ normal(R_base + R_base * A * cos(2*3.14159*(t[i] - tmin)/365), sigma);
  }
}
