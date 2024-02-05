library(rstan)
#options(mc.cores = parallel::detectCores()) # Use multiple cores if available

cnt = "Argentina"
modfile <- "sars/cosine_fit_unshifted.stan"
pred_mat = read.csv("sars/predicted_vals.csv")

# Import data
N <- 365 # Number of data points
t <- seq(1, 365, length.out = N) # Simulate some input variable 't'
R <- as.numeric(pred_mat[cnt,])
med <- median(R)
R_centered <- R - med

guess_tmin <- which.max(R)
if (guess_tmin < 60 | guess_tmin > 300) {
  print("Shifting model...")
  modfile <- "sars/cosine_fit.stan"
  t = t - 183
  R_centered <- c(R_centered[184:365], R_centered[1:183])
  R <- c(R[184:365], R[1:183])
}

data_list <- list(N = N, t = t, R = R)

fit <- stan(
  file = modfile, # Path to the Stan model file
  data = data_list,
  chains = 4, # Number of Markov chains
  iter = 2000, # Number of iterations per chain
  warmup = 1000, # Number of warmup/burn-in iterations per chain
  thin = 1, # Thinning rate
  seed = 123 # Seed for reproducibility
)

print(fit) # Print summary statistics for the model parameters
plot(fit) # Plot diagnostic plots
samples <- extract(fit)
write.csv(data.frame(samples), paste0(cnt, "_samples.csv"))
