library(rstan)
#options(mc.cores = parallel::detectCores()) # Use multiple cores if available

cnt = "Belgium"
modfile <- "sars/cosine_fit.stan"
pred_mat = read.csv("sars/predicted_vals.csv")

# Import sine fits file
fit_mat <- read.csv("sars/sine_fits.csv", row.names = "country")

# Import data
N <- 365 # Number of data points
t <- seq(1, 365, length.out = N) # Simulate some input variable 't'
R <- as.numeric(pred_mat[cnt,])
#med <- median(R)
#R_centered <- R - med
R0 <- fit_mat[cnt, "R0"]
tmin_low <- 1
tmin_high <- 365
argmin_t <- fit_mat[cnt, "tmin_T2M_MIN"]

#guess_tmin <- which.max(R)
if (argmin_t < 60 | argmin_t > 300) {
  print("Shifting model...")
  t = t - 183
  #R_centered <- c(R_centered[184:365], R_centered[1:183])
  R <- c(R[184:365], R[1:183])
  tmin_low <- -182
  tmin_high <- 182
  if (argmin_t > 300){
    argmin_t <- argmin_t - 365
  }
}

data_list <- list(N = N, t = t, R = R, tmin_low=tmin_low, tmin_high=tmin_high, argmin_t=argmin_t, R0=R0)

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
