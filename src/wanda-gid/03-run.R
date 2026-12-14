# Full model run: sources the config (data + parameters) and fits the MCMC.
# Every chain is written to runs/{sampler}/{MODEL}/ as its own file (see
# run-io.R): chains are saved as soon as they finish, so a crash loses at most
# the chain in progress, and extra chains can be added later without redoing
# the finished ones.
source("src/wanda-gid/02-config.R")
source("src/01b-mcmc.R")
source("src/wanda-gid/run-io.R")

time0 <- Sys.time()

# Snapshot the configuration once, before fitting, so every saved chain embeds
# the same reproducible description.
cfg <- snapshot_config(environment())

# The Stan data block declares y as vector[n]; the config keeps Y as a matrix.
y_vec <- drop(Y)

# ---- Fit with the IWLS sampler (one chain at a time) ----
# Each chain starts from beta0 jittered by N(0, 0.1^2), as in
# example-discrete-spatial.R, and uses the reproducible per-chain seed
# SEED + chain. The base SEED is shared by all chains and is part of the file
# names, so N{N_ITER}_S{SEED}_C*.rds collects exactly this run.
iwls_fits <- vector("list", N_CHAINS)
iwls_array <- array(NA_real_, c(N_ITER, N_CHAINS, P + n_tau))
for (ch in seq_len(N_CHAINS)) {
  set.seed(SEED + ch)
  iwls_fits[[ch]] <- MCMC_IWLS(
    niter = N_ITER,
    X_dummy = X_dummy,
    X_cont = X_cont,
    Z_cont = Z_cont,
    Z_spat = NULL,
    X_GMRF = X_GMRF,
    id = NULL, # no random effects
    y = y_vec,
    k = K,
    k_deriv = K_DERIV,
    c = C,
    c_deriv = C_DERIV,
    d = d,
    beta0 = beta0 + rnorm(P, sd = 0.1),
    a_tau = a_tau,
    b_tau = b_tau,
    theta_re = NULL, # no random effects
    theta_GMRF = theta_GMRF,
    K_GMRF = K_GMRF,
    intercept_mean = INTERCEPT_MEAN,
    intercept_sd = INTERCEPT_SD,
    calibration = CALIBRATION,
    verbose = 2
  )
  save_run(iwls_fits[[ch]], sampler = "iwls", model = MODEL,
           niter = N_ITER, seed = SEED, chain = ch, config = cfg,
           meta = list(started = format(time0, "%Y-%m-%d %H:%M:%S")))
  
  iwls_array[, ch, ] <- cbind(iwls_fits[[ch]]$beta, iwls_fits[[ch]]$tau)
}
iwls_summary <- posterior::summarise_draws(posterior::as_draws_array(iwls_array))
print(iwls_summary, n = P + n_tau)

# ---- Fit the same model with noncentered Stan ----
# tau_idx (from 02-config.R) says which variance block belongs to each
# coefficient after the intercept: one per binary and per linear effect, one
# shared per nonlinear DR block, and one shared for all spatial coefficients.
# Noncentering means Stan samples z ~ N(0, I) and sets beta_j = tau_j * z_j.
# It changes the coordinates used for sampling, while keeping the same model.
stan_data <- list(
  n = n, P = P, X = X, y = y_vec, k = K, c = C, w = CALIBRATION$w,
  n_tau = n_tau, n_ig = n_ig, tau_idx = tau_idx,
  a_tau = a_tau[seq_len(n_ig)], b_tau = b_tau[seq_len(n_ig)],
  s = s, theta_GMRF = theta_GMRF,
  intercept_mean = INTERCEPT_MEAN, intercept_sd = INTERCEPT_SD
)
stan_model <- rstan::stan_model(
  file = "src/sim-study/stan/nils-gbi-noncentered.stan", auto_write = FALSE
)
stan_fit <- rstan::sampling(
  stan_model, data = stan_data, chains = N_CHAINS, cores = 1,
  iter = STAN_ITER, warmup = STAN_WARMUP, seed = STAN_SEED,
  control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 500
)

# Store one draws file per chain. beta and tau are transformed parameters, so
# every split keeps the draws on the centered scale; the sampler-internal
# diagnostics (accept_stat, stepsize, treedepth, divergent, energy) go into
# the metadata of each chain file.
stan_draws <- posterior::as_draws_array(stan_fit)
sampler_params <- rstan::get_sampler_params(stan_fit, inc_warmup = FALSE)
print(sampler_params)
for (ch in seq_len(N_CHAINS)) {
  save_run(posterior::subset_draws(stan_draws, chain = ch),
           sampler = "stan", model = MODEL,
           niter = STAN_ITER, seed = STAN_SEED, chain = ch, config = cfg,
           meta = list(started = format(time0, "%Y-%m-%d %H:%M:%S"),
                       sampler_params = sampler_params[[ch]]))
}
