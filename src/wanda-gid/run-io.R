# ==============================================================================
# 01c-run-io.R --- Standardised saving/loading of MCMC run results
# ------------------------------------------------------------------------------
# Conventions (point 6 of the diagnostics plan):
#   * every chain is stored as a wrapped object
#       runs/{sampler}/{MODEL}/N{niter}_S{seed}_C{chain}.rds
#     with sampler in {"iwls", "stan"}; the sampler folder sits ABOVE the model
#     folder (A/B/C). The file contains list(mcmc, config, meta):
#       - mcmc   : the object returned by MCMC_IWLS() (sampler = "iwls") or a
#                  posterior::draws_array with exactly one chain, subset from
#                  the full stanfit (sampler = "stan")
#       - config : reproducible snapshot of the model configuration
#                  (see snapshot_config()); the large design matrices are
#                  deliberately excluded (re-derivable from design$filename)
#       - meta   : provenance (sampler, model, niter, seed, chain, timestamps,
#                  optionally Stan sampler diagnostics)
#   * S{seed} is the BASE seed, shared by all chains of one run, so
#     N{niter}_S{seed}_C*.rds globs exactly one run; per-chain RNG seeds are
#     derived as seed + chain by the caller.
#   * load_run() reads ONLY the wrapped format above; legacy layouts
#     (runs/{MODEL}/N{niter}_S{seed}.rds or runs/{MODEL}/N{niter}.rds) are
#     not supported.
# ==============================================================================

## Config snapshot --------------------------------------------------------------
#' Snapshot of the configuration of a run, for reproducible bookkeeping.
#'
#' Collects the model configuration from the environment in which config.R was
#' sourced (e.g. the global environment after `source("config.R")`) into a plain
#' list that is safe to serialize together with the MCMC object. The large
#' design matrices (X, Z_cont, X_GMRF, y) are deliberately NOT stored: they are
#' reproducible from `design$filename` by re-sourcing config.R, and storing
#' them would inflate the file to tens of MB.
#'
#' @param env Environment from which the config objects are read (default: the
#'   caller's environment).
#'
#' @return A named list with elements `run`, `loss`, `priors`, `design` and,
#'   when `use_ror` is TRUE, `spatial`.
snapshot_config <- function(env = parent.frame()) {
  get1 <- function(nm) get(nm, envir = env)

  # Keep only what is needed to reconstruct smooth effects / reproduce the fit:
  # the mgcv smooth object, the DR transformation and the (small) Gram/penalty
  # matrices. The n x d basis matrices Z themselves are dropped.
  splines_trimmed <- lapply(get1("splines_list"), function(sl) {
    list(smooth_object = sl$smooth_object,
         Trafo         = sl$Trafo,
         Gram          = sl$Gram,
         Penalty       = sl$Penalty)
  })

  out <- list(
    run = list(
      model   = get1("MODEL"),
      use_OW  = get1("use_OW"),
      use_ror = get1("use_ror"),
      n   = get1("n"), q = get1("q"), p = get1("p"), s = get1("s"),
      P   = get1("P"), Q = get1("Q"),
      N_ITER = get1("N_ITER"),
      SEED   = get1("SEED")
    ),
    loss = list(
      K       = get1("K"),
      K_DERIV = get1("K_DERIV"),
      C       = get1("C"),
      C_DERIV = get1("C_DERIV"),
      const   = get1("const")
    ),
    priors = list(
      A_TAU_LINEAR  = get1("A_TAU_LINEAR"),
      B_TAU_LINEAR  = get1("B_TAU_LINEAR"),
      A_TAU_SMOOTH  = get1("A_TAU_SMOOTH"),
      B_TAU_SMOOTH  = get1("B_TAU_SMOOTH"),
      A_TAU_SPATIAL = get1("A_TAU_SPATIAL"),
      B_TAU_SPATIAL = get1("B_TAU_SPATIAL"),
      a_tau = get1("a_tau"),
      b_tau = get1("b_tau")
    ),
    design = list(
      filename       = get1("filename"),
      N_obs          = get1("N_obs"),
      colnames_dummy = colnames(get1("X_dummy")),
      colnames_cont  = colnames(get1("X_cont")),
      d       = get1("d"),
      splines = splines_trimmed
    )
  )

  if (get1("use_ror")) {
    out$spatial <- list(
      n_regions = length(get1("ror_lv")),
      ror_lv    = get1("ror_lv"),
      V_tilde   = get1("V_tilde"),
      omega_pos = get1("omega_pos"),
      bnd_file  = "data/raw/germany_ROR.bnd"
    )
  }

  out
}

## Save a run -------------------------------------------------------------------
#' Save one sampler chain in the standardised format.
#'
#' Writes `list(mcmc, config, meta)` to
#' `dir/{sampler}/{model}/N{niter}_S{seed}_C{chain}.rds`. The folder level
#' above the model separates the two samplers ("iwls" and "stan"); the base
#' seed is shared by all chains of one run, so `N{niter}_S{seed}_C*.rds`
#' globs exactly that run. `sampler`, `chain`, `seed` and `niter` are also
#' recorded in `meta`, so every file is self-describing.
#'
#' @param mcmc Chain result: the object returned by MCMC_IWLS() for
#'   sampler = "iwls", or a posterior::draws_array with exactly one chain,
#'   subset from the full stanfit, for sampler = "stan".
#' @param sampler Either "iwls" or "stan".
#' @param model Model label ("A", "B" or "C").
#' @param niter Number of sampler iterations of the run (as in the config).
#'   For Stan this is the configured `iter` (warm-up excluded from the draws).
#' @param seed Base random seed of the run (as in the config); per-chain RNG
#'   seeds are derived as seed + chain by the caller.
#' @param chain Chain id (1-based integer).
#' @param dir Top-level results directory (default "runs").
#' @param config Optional config snapshot (see snapshot_config()).
#' @param meta Optional named list of provenance metadata; `sampler`, `model`,
#'   `niter`, `seed`, `chain` and `finished` (a timestamp) are always appended.
#' @param overwrite Overwrite an existing file with the same name? Default
#'   FALSE to avoid silently destroying a previous run; set TRUE deliberately.
#'
#' @return Invisibly, the path of the written file.
save_run <- function(mcmc, sampler, model, niter, seed, chain = 1L,
                     dir = "runs", config = NULL, meta = NULL,
                     overwrite = FALSE) {
  ok_mcmc <- is.list(mcmc) ||
    (inherits(mcmc, "draws_array") && length(dim(mcmc)) == 3L &&
       dim(mcmc)[2] == 1L)
  stopifnot(ok_mcmc,
            is.character(sampler), length(sampler) == 1L,
            sampler %in% c("iwls", "stan"),
            is.character(model), length(model) == 1L,
            is.numeric(niter), length(niter) == 1L, is.finite(niter),
            is.numeric(seed), length(seed) == 1L, is.finite(seed),
            is.numeric(chain), length(chain) == 1L, is.finite(chain),
            chain >= 1)

  outdir <- file.path(dir, sampler, model)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  file <- file.path(outdir,
                    sprintf("N%d_S%d_C%d.rds", niter, seed, as.integer(chain)))

  if (file.exists(file) && !overwrite) {
    stop("Run file already exists: ", file, "\n",
         "Use overwrite = TRUE to replace it (or choose a different ",
         "seed/chain).", call. = FALSE)
  }

  out <- list(
    mcmc   = mcmc,
    config = config,
    meta   = c(meta,
               list(sampler = sampler, model = model,
                    niter = niter, seed = seed, chain = as.integer(chain),
                    finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  )

  saveRDS(out, file)
  cat("Saved run to:", file, "\n")
  invisible(file)
}

## Load a run -------------------------------------------------------------------
#' Load a single saved chain.
#'
#' Reads `runs/{sampler}/{model}/N{niter}_S{seed}_C{chain}.rds` and returns the
#' wrapped object `list(mcmc, config, meta)`.
#'
#' @param model Model label ("A", "B" or "C").
#' @param sampler Either "iwls" or "stan".
#' @param niter Number of sampler iterations of the run to load.
#' @param seed Base seed of the run to load.
#' @param chain Chain id to load (default 1).
#' @param dir Top-level results directory (default "runs").
#'
#' @return The wrapped list with elements `mcmc`, `config` and `meta`.
load_run <- function(model, sampler, niter, seed, chain = 1L, dir = "runs") {
  file <- file.path(dir, sampler, model,
                    sprintf("N%d_S%d_C%d.rds", niter, seed, as.integer(chain)))

  if (!file.exists(file)) {
    stop("No run found at: ", file, call. = FALSE)
  }

  out <- readRDS(file)
  if (!all(c("mcmc", "config", "meta") %in% names(out))) {
    stop("File is not in the current run format: ", file, "\n",
         "Expected a list with elements mcmc, config and meta.",
         call. = FALSE)
  }

  out
}

## Load all chains of a run ----------------------------------------------------
#' Load every saved chain of one run and combine them into a draws array.
#'
#' Globs `dir/{sampler}/{model}/N{niter}_S{seed}_C*.rds`, reads each wrapped
#' chain and binds them along the chain dimension, giving one
#' posterior::draws_array ready for R-hat/ESS summaries.
#'
#' IWLS chains are converted from the stored beta/tau matrices after dropping
#' `burnin` warm-up draws; Stan chains are used exactly as stored (rstan
#' already excludes warm-up). Variable names differ between the samplers
#' (IWLS: the columns of beta plus tau1, tau2, ...; Stan: beta[1]..beta[P],
#' tau[1]..tau[n_tau], z, tau2, lp__, ...), so compare individual variables,
#' not whole arrays.
#'
#' @param model Model label ("A", "B" or "C").
#' @param sampler Either "iwls" or "stan".
#' @param niter Number of sampler iterations of the run.
#' @param seed Base seed of the run.
#' @param dir Top-level results directory (default "runs").
#' @param burnin Number of initial IWLS draws to discard (default 0).
#'
#' @return A posterior::draws_array with one chain per saved file.
load_chains <- function(model, sampler, niter, seed, dir = "runs",
                        burnin = 0L) {
  if (!requireNamespace("posterior", quietly = TRUE))
    stop("load_chains() needs the posterior package.", call. = FALSE)

  pattern <- file.path(dir, sampler, model,
                       sprintf("N%d_S%d_C*.rds", niter, seed))
  files <- Sys.glob(pattern)
  if (!length(files))
    stop("No chains found matching: ", pattern, call. = FALSE)

  chain_draws <- lapply(files, function(f) {
    wrapped <- readRDS(f)
    m <- wrapped$mcmc
    chain_id <- wrapped$meta$chain
    if (inherits(m, "draws_array")) {
      m
    } else if (is.list(m) && !is.null(m$beta) && !is.null(m$tau)) {
      keep <- seq.int(burnin + 1L, niter)
      arr <- cbind(m$beta[keep, , drop = FALSE], m$tau[keep, , drop = FALSE])
      dim(arr) <- c(length(keep), 1L, ncol(arr))
      tau_names <- if (is.null(colnames(m$tau)))
        paste0("tau", seq_len(ncol(m$tau))) else colnames(m$tau)
      dimnames(arr) <- list(NULL, as.character(chain_id),
                            c(colnames(m$beta), tau_names))
      posterior::as_draws_array(arr)
    } else {
      stop("Unrecognised mcmc object in: ", f, call. = FALSE)
    }
  })

  do.call(posterior::bind_draws, c(chain_draws, list(along = "chain")))
}
