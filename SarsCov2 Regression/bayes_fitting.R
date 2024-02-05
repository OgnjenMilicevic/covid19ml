library(rstan)
#options(mc.cores = parallel::detectCores()) # Use multiple cores if available

cnt = "Serbia"

# Import data
N <- 365 # Number of data points
t <- seq(1, 365, length.out = N) # Simulate some input variable 't'
R <- pred_mat[cnt,]

data_list <- list(N = N, t = t, R = R)

fit <- stan(
  file = "cosine_fit.stan", # Path to the Stan model file
  data = data_list,
  chains = 4, # Number of Markov chains
  iter = 2000, # Number of iterations per chain
  warmup = 1000, # Number of warmup/burn-in iterations per chain
  thin = 1, # Thinning rate
  seed = 123 # Seed for reproducibility
)

