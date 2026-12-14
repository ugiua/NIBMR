# Configure data and parameters for the MCMC run
source("src/01a-utils.R")
source("src/01b-mcmc.R")

# Select spatial model
# 3 options: "A", "B", "C"
#   "A": include only OW, the East-West-Indicator
#   "B": include both OW and the ror
#   "C": include only the ror, "Raumordnungsregionen"
MODEL <- "B"
cat("Selected spatial model: ", MODEL, ".\n")

use_OW  <- MODEL %in% c("A", "B")
use_ror <- MODEL %in% c("B", "C")

spline_base <- "DR"

# ---- Data -------------------------------------------------------------------
N_obs <- 40965
#filename <- paste0("src/wanda-gid/data/prepared/GID_", N_obs, ".rds")
filename <- "src/wanda-gid/data/prepared/GID_spatial_subset_12.rds"
data <- readRDS(filename)

# ---- Parameters for the MCMC ------------------------------------------------
N_ITER <- 5000
STAN_ITER <- 5000
STAN_WARMUP <- 2000
N_CHAINS <- 1
SEED   <- 1001
STAN_SEED <- 1001
proposal_smoothing <- 5

# ---- Prepare the data for the MCMC ------------------------------------------
Y       <- as.matrix(data$labgrossia)
X_dummy <- as.matrix(data[, c("educlvl",  if (use_OW) "OW"), drop = FALSE])
X_cont  <- as.matrix(data[, c("age", "year", "expfapt"), drop = FALSE])

# Scale the continous covariates
X_cont <- scale(X_cont)

# Dimensions
n <- length(Y)
q <- ncol(X_dummy)
p <- ncol(X_cont)


# ---- DR spline bases for the continuous covariates --------------------------
# TODO: add switch for different spline bases
d <- c(5, 5, 5) # Dimensions of the spline bases for each continuous covariate

splines_list <- lapply(seq_len(p), function(j) {
  construct_DR_basis(X_cont[, j], d = d[j], type_of_splines = "ps")
})

Z_cont <- do.call(cbind, lapply(splines_list, `[[`, "Z"))
colnames(Z_cont) <- unlist(lapply(seq_len(p), function(j) {
  paste0(colnames(X_cont)[j], "_DR", seq_len(d[j]))
}))


# Treat spatial effects if selected
if (use_ror) {
  require("BayesX")

  # Extract the boundaries of the regions
  boundaries <- BayesX::read.bnd("src/wanda-gid/data/raw/germany_ROR.bnd")
  # Construct the graph penalty matrix of the regions
  K_adj <- unclass(BayesX::bnd2gra(boundaries))

  # Order the membership matrix's columns like the graph's regions.
  graph_regions <- rownames(K_adj)
  ror_lv <- sort(unique(data$ror))
  stopifnot(!is.null(graph_regions),
            setequal(as.character(ror_lv), graph_regions))
  ror_lv <- ror_lv[match(graph_regions, as.character(ror_lv))]
  # Construct the membership matrix
  Z <- matrix(0, n, length(ror_lv))
  colnames(Z) <- ror_lv
  Z[cbind(seq_len(n), match(data$ror, ror_lv))] <- 1

  # Use Mixed Model Representation
  e <- eigen(K_adj)
  tol <- 1e-10 * max(e$values)

  e_pos <- e$values > tol
  e_null <- !e_pos
  stopifnot(sum(e_null) == 1L)

  Gamma_pos <- e$vectors[, e_pos, drop = FALSE]
  #Gamma_neg <- e$vectors[, e_null, drop = FALSE]
  omega_pos <- e$values[e_pos, drop = FALSE]
  
  L <- Gamma_pos %*% diag(sqrt(omega_pos))
  V_tilde <- L %*% solve(t(L) %*% L)

  X_GMRF <- Z %*% V_tilde
  # Name the transformed spatial coefficients
  colnames(X_GMRF) <- paste0("spatial", seq_len(ncol(X_GMRF)))
  
  # penalty on the spatial coefficients
  K_GMRF <- diag(ncol(X_GMRF))
  
  # Construct pseudo inverse of the original penalty K_adj
  Omega_minus = diag(0, sum(e_pos), sum(e_pos))
  dOmega = omega_pos
  diag(Omega_minus)[dOmega > 0 ] = 1 / dOmega[dOmega > 0 ]

  K_minus = Gamma_pos %*% Omega_minus %*% t(Gamma_pos)

  
  #
  # Scale-dependent prior on the shared spatial variance 
  theta_GMRF <- sdPrior::get_theta(
      alpha = 0.01, method = "integrate",
      Z = diag(sum(e_pos) + sum(e_null)), c = 3,
      eps = .Machine$double.eps, Kinv = K_minus
  )$root
  # theta_GMRF below is the root of sdPrior::get_theta(Z = diag(sum(e_pos) + sum(e_null)),
  # Kinv = K_minus, c = 3, alpha = 0.05).
  # theta_GMRF <- 0.1336314 # calculate once, then keep for efficiency
  theta_GMRF <- 0.0729311 # same but alpha = 0.01

  s <- ncol(X_GMRF)
} else {
  Z <- X_GMRF <- K_GMRF <- theta_GMRF <- NULL
  s <- 0L
}



# ---- Dimensions -------------------------------------------------------------
P <- 1 + q + p + sum(d) + s   # Dimension of beta

# Variance blocks, in the layout used by MCMC_IWLS and the Stan model: one
# inverse-gamma variance per binary effect (q), one per linear effect (p) and
# one shared per nonlinear spline block (p). The spatial block uses the
# scale-dependent prior (theta_GMRF) instead of an inverse-gamma prior; its
# a_tau/b_tau entry is a placeholder required by the sampler's layout and is
# never used (cf. example-discrete-spatial.R).
n_ig  <- q + 2 * p                # inverse-gamma variance blocks actually used
n_tau <- n_ig + as.integer(s > 0) # total variance blocks incl. the placeholder
Q <- n_ig  # kept for snapshot_config() in run-io.R; equals the IG block count

# tau_idx: which variance block each coefficient after the intercept belongs to.
# Identical to the mapping built inside MCMC_IWLS; the Stan data needs it too.
tau_idx <- c(
  seq_len(q),                                        # binary effects
  q + seq_len(p),                                    # linear effects
  q + p + rep(seq_len(p), d),                        # nonlinear blocks
  if (s > 0) rep(q + 2 * p + 1L, s) else integer(0)  # spatial (shared)
)
stopifnot(length(tau_idx) == P - 1L)

# Inverse-gamma hyperparameters for the variance blocks.
# One variance per binary effect (q) and per linear effect (p), and one shared
# variance per nonlinear spline block (p). The final entry is the spatial
# placeholder described above: with X_GMRF the spatial variance follows the
# scale-dependent prior via theta_GMRF, so A_TAU_SPATIAL/B_TAU_SPATIAL are
# never used by either sampler.
A_TAU_LINEAR <- 1
B_TAU_LINEAR <- 1e-1
A_TAU_SMOOTH <- 1
B_TAU_SMOOTH <- 1e-3
A_TAU_SPATIAL <- 1
B_TAU_SPATIAL <- 1

a_tau <- c(rep(A_TAU_LINEAR, q + p), rep(A_TAU_SMOOTH, p), A_TAU_SPATIAL)
b_tau <- c(rep(B_TAU_LINEAR, q + p), rep(B_TAU_SMOOTH, p), B_TAU_SPATIAL)
stopifnot(length(a_tau) == n_tau, length(b_tau) == n_tau)

INTERCEPT_MEAN <- 0 # set as default
INTERCEPT_SD <- 100


# ------ Selection of beta0 -----------------------------
# Full design matrix
X = cbind(Intercept = rep(1, n), X_dummy, X_cont, Z_cont, X_GMRF)

# reference median regression on the full design X
#suppressPackageStartupMessages(library("quantreg"))
median_fit <- quantreg::rq.fit(X, drop(Y), tau = 0.5, method = "fn")
beta0 <- unname(median_fit$coefficients)


# ------ Selection of C and K -----------------------------
residual <- drop(Y - X %*% beta0)
negative_residual <- residual[residual < 0]
positive_residual <- residual[residual >= 0]

s1 <- sqrt(var(negative_residual) + (mean(negative_residual) - mean(residual))^2)
s2 <- sqrt(var(positive_residual) + (mean(positive_residual) - mean(residual))^2)

# Frequentist inspired choice of K
const = n^(5 / 12) * log(n)^(7 / 12) / n^(7 / 12) # Constant for frequentist K
kn <- (n / const)^(1 / 7)
print(kn)

K <- c(kn / s1, kn / s2)
print(K)
K_DERIV <- K / proposal_smoothing
C <- 1e-2
C_DERIV <- C * proposal_smoothing


# --------------- Calibration -------------------------------------------------
# Calibrate the loss weight once. Reuse it for every chain and both samplers,
# otherwise we would be comparing different posterior distributions.
# This keeps the current simulation's UILC rule: w = (1/2) / mean held-out loss.
CALIBRATION <- calibrate_nils(X = X, y = Y, beta0 = beta0, k = K, c = C,
                              K_fold = 10, seed = SEED, method = "uilc")
print(CALIBRATION$w)
