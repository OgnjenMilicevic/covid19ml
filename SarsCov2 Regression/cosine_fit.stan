data {
  int<lower=0> N;        // Number of data points
  vector[N] t;           // Input variable t
  vector[N] R;           // Output variable R
}

parameters {
  real<lower=0> A;       // Amplitude, constrained to be positive
  real<lower=0, upper=365> tmin; // tmin, constrained between 0 and 365
  real<lower=0> sigma;   // Standard deviation of R, constrained to be positive
}

model {
  // Priors
  A ~ normal(0.35, 0.05);      // Prior for A
  tmin ~ uniform(0, 365);      // Prior for tmin
  sigma ~ lognormal(0, 1);        // Prior for sigma, assuming a broad normal distribution

  // Likelihood
  for (i in 1:N) {
    R[i] ~ normal(A * cos(t[i] - tmin), sigma);
  }
}