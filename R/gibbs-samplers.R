## Classical LBM (Poisson / Bernoulli)

#' Gibbs sampler for a classical LBM
#'
#' Runs a Gibbs sampler for a classical (non-latent) latent block model,
#' driven by the `emission` distribution: Poisson counts or Bernoulli
#' interactions. Shared engine used by [gibbs_sampling_lbm_poisson()] and
#' [gibbs_sampling_lbm_bernoulli()].
#'
#' @param emission a string indicating the emission distribution:
#'   `"poisson"` or `"bernoulli"`. Defaults to `"poisson"`.
#' @inheritParams gibbs_sampling_lbm_poisson
#'
#' @return A `draws_array` with sampled trajectories:
#'   `W_array`, `Z_array`, `rho_array`, `pi_array`, `alpha_array`.
#' @keywords internal
gibbs_sampling_lbm_internal <- function(
  Y,
  K,
  R,
  emission = "poisson",
  niter = 50L,
  priors_hyper_params = list(
    etas_0 = rep(2, K),
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  init_Z = NULL,
  init_W = NULL,
  known_alpha = NULL,
  known_W = NULL,
  known_Z = NULL,
  known_pi = NULL,
  known_rho = NULL,
  tol = TOL,
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  prefix = "",
  force_order = FALSE,
  auto_save_path = tempfile(pattern = "lbm_", fileext = ".Rds"),
  save_every_each_iter = 100L
) {
  check_emission_distribution(emission)

  # Forcing future exports
  invisible(c(TOL))

  if (verbose && !is.null(auto_save_path)) {
    cli::cli_inform(
      "The state of the chain will be saved to {.file {auto_save_path}} every {.val save_every_each_iter} iterations"
    )
  }

  setup <- setup_gibbs_data(Y)
  Y <- setup$Y
  mask <- setup$mask

  # Initialize the whole arrays of variables
  rho_array <- new_membership_array(niter, R, "rho")
  pi_array <- new_membership_array(niter, K, "pi")
  alpha_array <- new_alpha_array(niter, K, R)
  Z_array <- new_membership_array(niter, nrow(Y), "Z")
  W_array <- new_membership_array(niter, ncol(Y), "W")

  # Initialization
  priors <- extract_priors(priors_hyper_params)
  gammas_0 <- priors$gammas_0
  etas_0 <- priors$etas_0
  a0 <- priors$a0
  b0 <- priors$b0

  ### Passing Z and W as labels (canonical internal representation)
  if (is.null(init_W)) {
    current_rho <- as.vector(MCMCpack::rdirichlet(n = 1, alpha = gammas_0))
    if (force_order) {
      col_order <- order(current_rho, decreasing = TRUE)
      current_rho <- current_rho[col_order]
    }
    current_W_memb <- sample.int(
      n = R,
      size = ncol(Y),
      prob = current_rho,
      replace = TRUE
    )
  } else {
    current_W_memb <- known_membership_to_labels(init_W)
  }
  W <- .one_hot(current_W_memb, R)

  ### Z
  if (is.null(init_Z)) {
    current_pi <- as.vector(MCMCpack::rdirichlet(n = 1, alpha = etas_0))
    if (force_order) {
      row_order <- order(current_pi, decreasing = TRUE)
      current_pi <- current_pi[row_order]
    }
    current_Z_memb <- sample.int(
      n = K,
      size = nrow(Y),
      prob = current_pi,
      replace = TRUE
    )
  } else {
    current_Z_memb <- known_membership_to_labels(init_Z)
  }
  Z <- .one_hot(current_Z_memb, K)

  pb <- progressr::progressor(niter)

  for (iter in seq(niter)) {
    report_iteration(iter, niter, prefix, pb)

    ### rho | W
    if (is.null(known_rho)) {
      current_rho <- sample_rho_given_W(
        gammas_post = param_rho_given_W(gammas = gammas_0, W)
      )
    } else {
      current_rho <- known_rho
    }
    if (force_order) {
      col_order <- order(current_rho, decreasing = TRUE)
      current_rho <- current_rho[col_order]
    }
    rho_array[iter, ] <- current_rho

    ### pi | Z
    if (is.null(known_pi)) {
      current_pi <- sample_pi_given_Z(
        etas_post = param_pi_given_Z(etas = etas_0, Z)
      )
    } else {
      current_pi <- known_pi
    }

    if (force_order) {
      row_order <- order(current_pi, decreasing = TRUE)
      current_pi <- current_pi[row_order]
    }

    pi_array[iter, ] <- current_pi

    ### alpha | Y, Z, W (column sufficient statistics)
    stats_cols <- sufficient_stats_cols(Y, mask, Z, emission = emission)
    if (is.null(known_alpha)) {
      alpha_params <- param_alpha_given_Y_Z_W(
        a0 = a0,
        b0 = b0,
        Y = Y,
        Z = Z,
        W = W,
        mask = mask,
        emission = emission,
        stats_cols = stats_cols
      )
      current_alpha <- sample_alpha_given_Y_Z_W(
        alpha_params = alpha_params,
        emission = emission
      )
    } else {
      current_alpha <- known_alpha
    }

    alpha_array[iter, , ] <- current_alpha

    ### W | Z,Y,rho,alpha
    if (is.null(known_W)) {
      W_post_probs <- param_multinom_probs_W(
        Y,
        current_alpha,
        Z,
        rho = current_rho,
        mask = mask,
        emission = emission,
        tol = tol,
        stats = stats_cols
      )
      current_W_memb <- sample_categorical_rows(probs = W_post_probs)
    } else {
      current_W_memb <- known_membership_to_labels(known_W)
    }
    W <- .one_hot(current_W_memb, R)
    W_array[iter, ] <- current_W_memb

    ### Z | pi,W,Y,alpha (row sufficient statistics)
    stats_rows <- sufficient_stats_rows(Y, mask, W, emission = emission)
    if (is.null(known_Z)) {
      Z_post_probs <- param_multinom_probs_Z(
        Y = Y,
        alpha = current_alpha,
        W = W,
        row_prior = current_pi,
        mask = mask,
        emission = emission,
        tol = tol,
        stats = stats_rows
      )
      current_Z_memb <- sample_categorical_rows(probs = Z_post_probs)
    } else {
      current_Z_memb <- known_membership_to_labels(known_Z)
    }
    Z <- .one_hot(current_Z_memb, K)
    Z_array[iter, ] <- current_Z_memb

    if (iter %% save_every_each_iter || iter == niter) {
      out_array <- posterior::as_draws_array(list_arrays_to_stan(
        array_list = list(
          W_array = W_array,
          Z_array = Z_array,
          rho_array = rho_array,
          pi_array = pi_array,
          alpha_array = alpha_array
        )
      ))
      auto_save(object = out_array, path = auto_save_path, verbose = verbose)
    }
    pb()
  }

  return(out_array)
}

#' Gibbs sampler for Bernoulli LBM
#'
#' Runs a Gibbs sampler for a Bernoulli latent block model.
#'
#' @param Y Binary (0 or 1) matrix of observed interactions.
#' @param init_Z Initial row-membership indicator
#' matrix (`nrow(Y)` x `K`).
#' @param init_W Initial column-membership indicator
#' matrix (`ncol(Y)` x `R`).
#' @param K Number of row groups.
#' @param R Number of column groups.
#' @param niter Number of Gibbs iterations.
#' @param priors_hyper_params List of hyperparameters:
#' `alpha_0`, `beta_0`,
#'   `gammas_0`, `a0`, `b0`.
#' @param tol Numeric; a small number indicating the
#' tolerance at which one wants to clamp the values,
#' i.e., if `value<tol` it gets set to tol and if
#' `value>1-tol` it gets set to `1-tol`. Only used for
#' probabilities.
#' @param verbose Logical; if `TRUE` the iterations
#' will print a message each 10 iterations
#' @param prefix Optional character string; a prefix to
#' append before logs. Will not print anything if
#' `verbose=FALSE`. Defaults to '' (empty string)
#' @param known_alpha NULL (default) or a matrix (\eqn{K\times R}) indicating the known \eqn{\alpha} connectivity matrix
#' @param known_pi NULL (default) or a vector (\eqn{K})
#' indicating the known row block proportions
#' indicating the known columns block memberships
#' @param known_Z NULL (default) or a matrix (\eqn{n_1\times K})
#' indicating the known columns block memberships
#' @param known_W NULL (default) or a matrix (\eqn{n_2\times R})
#' indicating the known columns block memberships
#' @param known_rho NULL (default) or a vectior (\eqn{R}) indicating the block
#' a priori proportions
#' @param force_order a boolean indicating if the order the groups
#' \eqn{\{1,\dots,K\}} and \eqn{\{1,\dots,R\}} should be the
#' decreasing marginals order(pi%*%alpha,decreasing=TRUE) and
#' order(alpha %*% rho,decreasing=TRUE) to
#' alleviate label-switching
#' @param auto_save_path a path to auto save the chain to. Defaults to
#' a temp file. If NULL is provided, disables auto-saving.
#' @param save_every_each_iter an integer indicating the number of
#' iter between auto-saves. Defaults to 100.
#'
#' @inheritParams sample_P_metropolis_classical rho
#'
#' @return A list with sampled trajectories:
#'   `sigma2_array`, `P_array`, `W_array`, `Z_array`, `rho_array`, `alpha_array`.
#' @export
gibbs_sampling_lbm_bernoulli <- function(
  Y,
  K,
  R,
  niter = 50L,
  priors_hyper_params = list(
    etas_0 = rep(2, K),
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  init_Z = NULL,
  init_W = NULL,
  known_alpha = NULL,
  known_W = NULL,
  known_Z = NULL,
  known_pi = NULL,
  known_rho = NULL,
  tol = TOL,
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  prefix = "",
  force_order = FALSE,
  auto_save_path = tempfile(pattern = "lbm_bernoulli_", fileext = ".Rds"),
  save_every_each_iter = 100L
) {
  gibbs_sampling_lbm_internal(
    Y = Y,
    K = K,
    R = R,
    emission = "bernoulli",
    niter = niter,
    priors_hyper_params = priors_hyper_params,
    rho = rho,
    init_Z = init_Z,
    init_W = init_W,
    known_alpha = known_alpha,
    known_W = known_W,
    known_Z = known_Z,
    known_pi = known_pi,
    known_rho = known_rho,
    tol = tol,
    verbose = verbose,
    prefix = prefix,
    force_order = force_order,
    auto_save_path = auto_save_path,
    save_every_each_iter = save_every_each_iter
  )
}

#' Gibbs sampler for Poisson LBM
#'
#' Runs a Gibbs sampler for a Poisson latent block model.
#'
#' @param Y Non-negative integer matrix of observed
#' counts.
#' @param init_Z Initial row-membership indicator
#' matrix (`nrow(Y)` x `K`).
#' @param init_W Initial column-membership indicator
#' matrix (`ncol(Y)` x `R`).
#' @param K Number of row groups.
#' @param R Number of column groups.
#' @param niter Number of Gibbs iterations.
#' @param priors_hyper_params List of hyperparameters:
#' `alpha_0`, `beta_0`,
#'   `gammas_0`, `a0`, `b0`.
#' @param tol Numeric; a small number indicating the
#' tolerance at which one wants to clamp the values,
#' i.e., if `value<tol` it gets set to tol and if
#' `value>1-tol` it gets set to `1-tol`. Only used for
#' probabilities.
#' @param verbose Logical; if `TRUE` the iterations
#' will print a message each 10 iterations
#' @param prefix Optional character string; a prefix to
#' append before logs. Will not print anything if
#' `verbose=FALSE`. Defaults to '' (empty string)
#' @param known_alpha NULL (default) or a matrix (\eqn{K\times R}) indicating the known \eqn{\alpha} connectivity matrix
#' @param known_pi NULL (default) or a vector (\eqn{K})
#' indicating the known row block proportions
#' indicating the known columns block memberships
#' @param known_Z NULL (default) or a matrix (\eqn{n_1\times K})
#' indicating the known columns block memberships
#' @param known_W NULL (default) or a matrix (\eqn{n_2\times R})
#' indicating the known columns block memberships
#' @param known_rho NULL (default) or a vectior (\eqn{R}) indicating the block
#' a priori proportions
#' @param force_order a boolean indicating if the order the groups
#' \eqn{\{1,\dots,K\}} and \eqn{\{1,\dots,R\}} should be the
#' decreasing marginals order(pi%*%alpha,decreasing=TRUE) and
#' order(alpha %*% rho,decreasing=TRUE) to
#' alleviate label-switching
#' @param auto_save_path a path to auto save the chain to. Defaults to
#' a temp file. If NULL is provided, disables auto-saving.
#' @param save_every_each_iter an integer indicating the number of
#' iter between auto-saves. Defaults to 100.
#'
#' @inheritParams sample_P_metropolis_classical rho
#'
#' @return A list with sampled trajectories:
#'   `sigma2_array`, `P_array`, `W_array`, `Z_array`, `rho_array`, `alpha_array`.
#' @export
gibbs_sampling_lbm_poisson <- function(
  Y,
  K,
  R,
  niter = 50L,
  priors_hyper_params = list(
    etas_0 = rep(2, K),
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  init_Z = NULL,
  init_W = NULL,
  known_alpha = NULL,
  known_W = NULL,
  known_Z = NULL,
  known_pi = NULL,
  known_rho = NULL,
  tol = TOL,
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  prefix = "",
  force_order = FALSE,
  auto_save_path = tempfile(pattern = "lbm_poisson_", fileext = ".Rds"),
  save_every_each_iter = 100L
) {
  gibbs_sampling_lbm_internal(
    Y = Y,
    K = K,
    R = R,
    emission = "poisson",
    niter = niter,
    priors_hyper_params = priors_hyper_params,
    rho = rho,
    init_Z = init_Z,
    init_W = init_W,
    known_alpha = known_alpha,
    known_W = known_W,
    known_Z = known_Z,
    known_pi = known_pi,
    known_rho = known_rho,
    tol = tol,
    verbose = verbose,
    prefix = prefix,
    force_order = force_order,
    auto_save_path = auto_save_path,
    save_every_each_iter = save_every_each_iter
  )
}


## Full LBM with latent phylo Poisson / Bernoulli

#' Gibbs sampler for latent covariance LBM
#'
#' Runs a Gibbs sampler for a latent block model with latent row effects
#' `P` structured by the covariance matrix `Sigma`, driven by the
#' `emission` distribution: Poisson counts or Bernoulli interactions.
#' Shared engine used by [gibbs_sampling_lbm_cov_poisson()] and
#' [gibbs_sampling_lbm_cov_bernoulli()].
#'
#' @param emission a string indicating the emission distribution:
#'   `"poisson"` or `"bernoulli"`. Defaults to `"poisson"`.
#' @param init_P a matrix or NULL, indicating a starting value
#' for the P matrix
#' @inheritParams gibbs_sampling_lbm_cov_poisson
#'
#' @return A list with sampled trajectories:
#'   `sigma2_array`, `P_array`, `W_array`, `Z_array`, `rho_array`, `alpha_array`.
#' @keywords internal
gibbs_sampling_lbm_cov_internal <- function(
  Sigma,
  Y,
  K,
  R,
  emission = "poisson",
  init_Z = NULL,
  init_W = NULL,
  init_P = NULL,
  niter = 50L,
  niter_metropolis = 1L,
  priors_hyper_params = list(
    alpha_0 = 1,
    beta_0 = 1,
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  sigma2_fixed = TRUE,
  known_alpha = NULL,
  known_P = NULL,
  known_W = NULL,
  known_Z = NULL,
  known_rho = NULL,
  P_sampler = sample_P_metropolis_trick_cpp_fast,
  minibatch = TRUE,
  tol = TOL,
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  prefix = "",
  auto_save_path = tempfile(pattern = "lbmcov_", fileext = ".Rds"),
  save_every_each_iter = 100L
) {
  check_emission_distribution(emission)

  # Forcing future exports
  invisible(c(ilrInv, cat_dist_ilr_given_Pi, sample_Pi_given, TOL))

  if (verbose && !is.null(auto_save_path)) {
    cli::cli_inform(
      "The state of the chain will be saved to {.file {auto_save_path}} every {.val save_every_each_iter} iterations"
    )
  }

  setup <- setup_gibbs_data(Y)
  Y <- setup$Y
  mask <- setup$mask

  # Initialize the whole arrays of variables
  sigma2_array <- new_sigma2_array(niter)
  P_array <- new_P_array(niter, nrow(Y), K)
  rho_array <- new_membership_array(niter, R, "rho")
  alpha_array <- new_alpha_array(niter, K, R)
  Z_array <- new_membership_array(niter, nrow(Y), "Z")
  W_array <- new_membership_array(niter, ncol(Y), "W")

  # Initialization
  Theta <- solve(Sigma)

  priors <- extract_priors(priors_hyper_params, latent = TRUE)
  alpha_0 <- priors$alpha_0
  beta_0 <- priors$beta_0
  gammas_0 <- priors$gammas_0
  a0 <- priors$a0
  b0 <- priors$b0

  ### Passing Z and W as labels (canonical internal representation)
  if (is.null(init_W)) {
    current_rho <- as.vector(MCMCpack::rdirichlet(n = 1, alpha = gammas_0))
    current_W_memb <- sample.int(
      n = R,
      size = ncol(Y),
      prob = current_rho,
      replace = TRUE
    )
  } else {
    current_W_memb <- known_membership_to_labels(init_W)
  }
  W <- .one_hot(current_W_memb, R)

  ### sigma2
  if (!sigma2_fixed) {
    current_sigma2 <- sample_inv_gamma_rate(shape = alpha_0, rate = beta_0)
  } else if (is.numeric(sigma2_fixed)) {
    message("Using sigma2=", sigma2_fixed)
    current_sigma2 <- sigma2_fixed
  } else {
    current_sigma2 <- 1.0
  }

  ### P
  if (is.null(init_P)) {
    current_P <- t(mvtnorm::rmvnorm(
      n = K - 1,
      mean = rep(0, nrow(Sigma)),
      sigma = current_sigma2 * Sigma
    ))
  } else {
    current_P <- init_P
  }
  dimnames(current_P) <- list(
    "Individual" = paste0("P", seq_len(nrow(Y))),
    "Coordinates" = seq_len(K - 1)
  )

  ### Z
  if (is.null(init_Z)) {
    current_Z_memb <- sapply(seq_len(nrow(Y)), function(j) {
      sample.int(
        n = K,
        size = 1,
        replace = TRUE,
        prob = ilrInv(current_P)[j, ]
      )
    })
  } else {
    current_Z_memb <- known_membership_to_labels(init_Z)
  }
  Z <- .one_hot(current_Z_memb, K)
  pb <- progressr::progressor(niter)

  for (iter in seq(niter)) {
    report_iteration(iter, niter, prefix, pb)

    ### rho | W
    if (is.null(known_rho)) {
      current_rho <- sample_rho_given_W(
        gammas_post = param_rho_given_W(gammas = gammas_0, W)
      )
    } else {
      current_rho <- known_rho
    }
    rho_array[iter, ] <- current_rho

    ### alpha | Y, Z, W (column sufficient statistics)
    stats_cols <- sufficient_stats_cols(Y, mask, Z, emission = emission)
    if (is.null(known_alpha)) {
      alpha_params <- param_alpha_given_Y_Z_W(
        a0 = a0,
        b0 = b0,
        Y = Y,
        Z = Z,
        W = W,
        mask = mask,
        emission = emission,
        stats_cols = stats_cols
      )
      current_alpha <- sample_alpha_given_Y_Z_W(
        alpha_params = alpha_params,
        emission = emission
      )
    } else {
      current_alpha <- known_alpha
    }

    alpha_array[iter, , ] <- current_alpha

    ### P | sigma2, Z
    if (is.null(known_P)) {
      if ("Theta" %in% names(formals(P_sampler))) {
        current_P <- P_sampler(
          P = current_P,
          Z = Z,
          Sigma = Sigma,
          sigma2 = current_sigma2,
          minibatch = minibatch,
          niter_metropolis = niter_metropolis,
          rho = rho,
          Theta = Theta
        )
      } else {
        current_P <- P_sampler(
          P = current_P,
          Z = Z,
          Sigma = Sigma,
          sigma2 = current_sigma2,
          minibatch = minibatch,
          niter_metropolis = niter_metropolis,
          rho = rho
        )
      }
    } else {
      current_P <- known_P
    }
    P_array[iter, , ] <- current_P

    ### sigma2 | P (not running currently)

    if (!sigma2_fixed) {
      sigma2_post_params <- param_sigma2_given_P(
        alpha_0 = alpha_0,
        beta_0,
        P = current_P,
        Theta = Theta
      )
      current_sigma2 <- sample_sigma2_given_P(
        shape = sigma2_post_params[["alpha"]],
        rate = sigma2_post_params[["beta"]]
      )
    } else if (is.numeric(sigma2_fixed)) {
      current_sigma2 <- sigma2_fixed
    } else {
      current_sigma2 <- 1.0
    }

    sigma2_array[iter, ] <- current_sigma2

    ### W | Z,Y,rho,alpha
    if (is.null(known_W)) {
      W_post_probs <- param_multinom_probs_W(
        Y,
        current_alpha,
        Z,
        rho = current_rho,
        mask = mask,
        emission = emission,
        tol = tol,
        stats = stats_cols
      )
      current_W_memb <- sample_categorical_rows(probs = W_post_probs)
    } else {
      current_W_memb <- known_membership_to_labels(known_W)
    }
    W <- .one_hot(current_W_memb, R)
    W_array[iter, ] <- current_W_memb

    ### Z | P,W,Y,alpha (row sufficient statistics)
    stats_rows <- sufficient_stats_rows(Y, mask, W, emission = emission)
    if (is.null(known_Z)) {
      Z_post_probs <- param_multinom_probs_Z(
        Y = Y,
        alpha = current_alpha,
        W = W,
        row_prior = ilrInv(current_P),
        mask = mask,
        emission = emission,
        tol = tol,
        stats = stats_rows
      )
      current_Z_memb <- sample_categorical_rows(probs = Z_post_probs)
    } else {
      current_Z_memb <- known_membership_to_labels(known_Z)
    }
    Z <- .one_hot(current_Z_memb, K)
    Z_array[iter, ] <- current_Z_memb

    if (iter %% save_every_each_iter || iter == niter) {
      out_array <- posterior::as_draws_array(list_arrays_to_stan(
        array_list = list(
          sigma2_array = sigma2_array,
          P_array = P_array,
          W_array = W_array,
          Z_array = Z_array,
          rho_array = rho_array,
          alpha_array = alpha_array
        )
      ))
      auto_save(object = out_array, path = auto_save_path, verbose = verbose)
    }
    pb()
  }

  return(out_array)
}

#' Gibbs sampler for latent covariance Bernoulli LBM
#'
#' Runs a Gibbs sampler for a Bernoulli latent block model with latent row
#' effects `P` structured by the covariance matrix `Sigma`.
#'
#' @inheritParams gibbs_sampling_lbm_cov_poisson
#'
#' @return A list with sampled trajectories:
#'   `sigma2_array`, `P_array`, `W_array`, `Z_array`, `rho_array`, `alpha_array`.
#' @export
gibbs_sampling_lbm_cov_bernoulli <- function(
  Sigma,
  Y,
  K,
  R,
  init_Z = NULL,
  init_W = NULL,
  init_P = NULL,
  niter = 50L,
  niter_metropolis = 1L,
  priors_hyper_params = list(
    alpha_0 = 1,
    beta_0 = 1,
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  sigma2_fixed = TRUE,
  known_alpha = NULL,
  known_P = NULL,
  known_W = NULL,
  known_Z = NULL,
  known_rho = NULL,
  P_sampler = sample_P_metropolis_trick_cpp_fast,
  minibatch = TRUE,
  tol = TOL,
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  prefix = "",
  auto_save_path = tempfile(pattern = "lbmcov_bernoulli_", fileext = ".Rds"),
  save_every_each_iter = 100L
) {
  gibbs_sampling_lbm_cov_internal(
    Sigma = Sigma,
    Y = Y,
    K = K,
    R = R,
    emission = "bernoulli",
    init_Z = init_Z,
    init_W = init_W,
    niter = niter,
    niter_metropolis = niter_metropolis,
    priors_hyper_params = priors_hyper_params,
    rho = rho,
    sigma2_fixed = sigma2_fixed,
    known_alpha = known_alpha,
    known_P = known_P,
    known_W = known_W,
    known_Z = known_Z,
    known_rho = known_rho,
    P_sampler = P_sampler,
    minibatch = minibatch,
    tol = tol,
    verbose = verbose,
    prefix = prefix,
    auto_save_path = auto_save_path,
    save_every_each_iter = save_every_each_iter
  )
}

#' Gibbs sampler for latent covariance Poisson LBM
#'
#' Runs a Gibbs sampler for a Poisson latent block model with latent row effects
#' `P` structured by the covariance matrix `Sigma`.
#'
#' @param Sigma Numeric covariance matrix for row
#' latent effects.
#' @param Y Non-negative integer matrix of observed
#' counts.
#' @param K Number of row groups.
#' @param R Number of column groups.
#' @param init_Z Initial row-membership indicator
#' matrix (`nrow(Y)` x `K`). Defaults to NULL.
#' @param init_W Initial column-membership indicator
#' matrix (`ncol(Y)` x `R`). Defaults to NULL.
#' @param init_P a matrix or NULL, indicating a starting value
#' for the P matrix
#' @param niter Number of Gibbs iterations.
#' @param niter_metropolis Number of Metropolis updates
#' per row for `P`.
#' @param priors_hyper_params List of hyperparameters:
#' `alpha_0`, `beta_0`,
#'   `gammas_0`, `a0`, `b0`.
#' @param sigma2_fixed Logical; if `TRUE`, keeps
#' `sigma2 = 1`, otherwise samples
#'   `sigma2` from its inverse-gamma full conditional.
#' @param minibatch Logical; if `TRUE` the update order
#' for P will change on each Gibbs iteration
#' @param tol Numeric; a small number indicating the
#' tolerance at which one wants to clamp the values,
#' i.e., if `value<tol` it gets set to tol and if
#' `value>1-tol` it gets set to `1-tol`. Only used for
#' probabilities.
#' @param verbose Logical; if `TRUE` the iterations
#' will print a message each 10 iterations
#' @param prefix Optional character string; a prefix to
#' append before logs. Will not print anything if
#' `verbose=FALSE`. Defaults to '' (empty string)
#' @param known_P NULL (default) or a matrix (\eqn{n_1\times K-1}) indicating the known latent correlated position used to compute probabilities of blocks
#' @param P_sampler a function indicating the sampler to use for the P
#' variable. Default to sample_P_metropolis_trick_cpp_fast
#'
#' @inheritParams sample_P_metropolis_classical
#' @inheritParams sample_P_metropolis_trick
#' @inheritParams gibbs_sampling_lbm_poisson
#'
#'
#' @return A list with sampled trajectories:
#'   `sigma2_array`, `P_array`, `W_array`, `Z_array`, `rho_array`, `alpha_array`.
#' @export
gibbs_sampling_lbm_cov_poisson <- function(
  Sigma,
  Y,
  K,
  R,
  init_Z = NULL,
  init_W = NULL,
  init_P = NULL,
  niter = 50L,
  niter_metropolis = 1L,
  priors_hyper_params = list(
    alpha_0 = 1,
    beta_0 = 1,
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  sigma2_fixed = TRUE,
  known_alpha = NULL,
  known_P = NULL,
  known_W = NULL,
  known_Z = NULL,
  known_rho = NULL,
  P_sampler = sample_P_metropolis_trick_cpp_fast,
  minibatch = TRUE,
  tol = TOL,
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  prefix = "",
  auto_save_path = tempfile(pattern = "lbmcov_poisson_", fileext = ".Rds"),
  save_every_each_iter = 100L
) {
  gibbs_sampling_lbm_cov_internal(
    Sigma = Sigma,
    Y = Y,
    K = K,
    R = R,
    emission = "poisson",
    init_Z = init_Z,
    init_W = init_W,
    niter = niter,
    niter_metropolis = niter_metropolis,
    priors_hyper_params = priors_hyper_params,
    rho = rho,
    sigma2_fixed = sigma2_fixed,
    known_alpha = known_alpha,
    known_P = known_P,
    known_W = known_W,
    known_Z = known_Z,
    known_rho = known_rho,
    P_sampler = P_sampler,
    minibatch = minibatch,
    tol = tol,
    verbose = verbose,
    prefix = prefix,
    auto_save_path = auto_save_path,
    save_every_each_iter = save_every_each_iter
  )
}


## Mixed-membership LBM with latent phylo Poisson / Bernoulli
##
## Soft (mixed-membership) version of
## [gibbs_sampling_lbm_cov_internal()] in which the hard row-membership
## indicator `Z` is removed entirely and replaced everywhere by the soft
## membership probabilities `Z_post_probs` (an `n_1 x K` matrix whose rows
## sum to 1). The column memberships `W` remain hard.

#' Gibbs sampler for mixed-membership latent phylogenetic LBM
#'
#' Soft (mixed-membership) analogue of [gibbs_sampling_lbm_cov_internal()].
#' The hard row-membership indicator `Z` is removed and every step involving
#' `Z` is rewritten in terms of the soft membership probabilities
#' `Z_post_probs`:
#'
#' * `alpha | Y, Z, W` replaces the hard counts `t(Z) %*% Y %*% W` and
#'   `t(Z) %*% 1 %*% W` by their fractional (soft) counterparts computed with
#'   `Z_post_probs`;
#' * `W | Z, Y, rho, alpha` uses `Z_post_probs` in the soft sufficient
#'   statistics `t(Y) %*% Z_post_probs` and `colSums(Z_post_probs)`;
#' * `P | sigma2, Z` uses a soft membership likelihood
#'   ([sample_P_metropolis_trick_soft()]) instead of the hard `which.max(Z)`;
#' * `Z | P, W, Y, alpha` computes `Z_post_probs` and keeps it (no collapsed
#'   draw is produced).
#'
#' @param emission a string indicating the emission distribution:
#'   `"poisson"` or `"bernoulli"`. Defaults to `"poisson"`.
#' @inheritParams gibbs_sampling_lbm_cov_poisson_mixed_membership
#'
#' @return A list with sampled trajectories:
#'   `sigma2_array`, `P_array`, `W_array`, `Z_post_probs_array`, `rho_array`, `alpha_array`.
#' @keywords internal
gibbs_sampling_lbm_cov_mixed_membership_internal <- function(
  Sigma,
  Y,
  init_Z = NULL,
  init_W = NULL,
  init_P = NULL,
  K,
  R,
  emission = "poisson",
  niter = 50L,
  niter_metropolis = 1L,
  priors_hyper_params = list(
    alpha_0 = 1,
    beta_0 = 1,
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  sigma2_fixed = TRUE,
  known_alpha = NULL,
  known_P = NULL,
  known_W = NULL,
  known_rho = NULL,
  P_sampler = sample_P_metropolis_trick_soft_cpp_fast,
  minibatch = TRUE,
  tol = TOL,
  verbose = FALSE,
  prefix = "",
  auto_save_path = tempfile(pattern = "lbmcovsoft_", fileext = ".Rds"),
  save_every_each_iter = 100L
) {
  check_emission_distribution(emission)

  # Forcing future exports
  invisible(c(ilrInv, cat_dist_ilr_given_Pi, sample_Pi_given, TOL))
  if (verbose && !is.null(auto_save_path)) {
    cli::cli_inform(
      "The state of the chain will be saved to {.file {auto_save_path}} every {.val save_every_each_iter} iterations"
    )
  }
  # Initialize the whole arrays of variables
  sigma2_array <- new_sigma2_array(niter)
  P_array <- new_P_array(niter, nrow(Y), K)
  rho_array <- new_membership_array(niter, R, "rho")
  alpha_array <- new_alpha_array(niter, K, R)
  Z_post_probs_array <- new_Z_post_probs_array(niter, nrow(Y), K)
  W_array <- new_membership_array(niter, ncol(Y), "W")

  setup <- setup_gibbs_data(Y)
  Y <- setup$Y
  mask <- setup$mask
  Theta <- solve(Sigma)

  priors <- extract_priors(priors_hyper_params, latent = TRUE)
  alpha_0 <- priors$alpha_0
  beta_0 <- priors$beta_0
  gammas_0 <- priors$gammas_0
  a0 <- priors$a0
  b0 <- priors$b0

  ### Passing W as labels (canonical internal representation)
  if (is.null(init_W)) {
    current_rho <- as.vector(MCMCpack::rdirichlet(n = 1, alpha = gammas_0))
    current_W_memb <- sample.int(
      n = R,
      size = ncol(Y),
      prob = current_rho,
      replace = TRUE
    )
  } else {
    current_W_memb <- known_membership_to_labels(init_W)
  }
  W <- .one_hot(current_W_memb, R)

  ### sigma2
  if (!sigma2_fixed) {
    current_sigma2 <- sample_inv_gamma_rate(shape = alpha_0, rate = beta_0)
  } else if (is.numeric(sigma2_fixed)) {
    message("Using sigma2=", sigma2_fixed)
    current_sigma2 <- sigma2_fixed
  } else {
    current_sigma2 <- 1.0
  }

  ### P
  if (is.null(init_P)) {
    current_P <- t(mvtnorm::rmvnorm(
      n = K - 1,
      mean = rep(0, nrow(Sigma)),
      sigma = current_sigma2 * Sigma
    ))
  } else {
    current_P <- init_P
  }
  dimnames(current_P) <- list(
    "Individual" = paste0("P", seq_len(nrow(Y))),
    "Coordinates" = seq_len(K - 1)
  )

  ### Z_post_probs (soft memberships)
  if (is.null(init_Z)) {
    Z_post_probs <- ilrInv(current_P)
  } else {
    Z_post_probs <- init_Z
  }

  pb <- progressr::progressor(niter)

  for (iter in seq(niter)) {
    report_iteration(iter, niter, prefix, pb)

    ### rho | W
    if (is.null(known_rho)) {
      current_rho <- sample_rho_given_W(
        gammas_post = param_rho_given_W(gammas = gammas_0, W)
      )
    } else {
      current_rho <- known_rho
    }
    rho_array[iter, ] <- current_rho

    ### alpha | Y, Z_post_probs, W (soft sufficient statistics)
    stats_cols <- sufficient_stats_cols(
      Y,
      mask,
      Z_post_probs,
      emission = emission
    )
    if (is.null(known_alpha)) {
      alpha_params <- param_alpha_given_Y_Z_W(
        a0 = a0,
        b0 = b0,
        Y = Y,
        Z = Z_post_probs,
        W = W,
        mask = mask,
        emission = emission,
        stats_cols = stats_cols
      )
      current_alpha <- sample_alpha_given_Y_Z_W(
        alpha_params = alpha_params,
        emission = emission
      )
    } else {
      current_alpha <- known_alpha
    }

    alpha_array[iter, , ] <- current_alpha

    ### P | sigma2, Z_post_probs (soft membership likelihood)
    if (is.null(known_P)) {
      if ("Theta" %in% names(formals(P_sampler))) {
        current_P <- P_sampler(
          P = current_P,
          Z = Z_post_probs,
          Sigma = Sigma,
          sigma2 = current_sigma2,
          minibatch = minibatch,
          niter_metropolis = niter_metropolis,
          rho = rho,
          Theta = Theta
        )
      } else {
        current_P <- P_sampler(
          P = current_P,
          Z = Z_post_probs,
          Sigma = Sigma,
          sigma2 = current_sigma2,
          minibatch = minibatch,
          niter_metropolis = niter_metropolis,
          rho = rho
        )
      }
    } else {
      current_P <- known_P
    }
    P_array[iter, , ] <- current_P

    ### sigma2 | P (not running currently)
    if (!sigma2_fixed) {
      sigma2_post_params <- param_sigma2_given_P(
        alpha_0 = alpha_0,
        beta_0,
        P = current_P,
        Theta = Theta
      )
      current_sigma2 <- sample_sigma2_given_P(
        shape = sigma2_post_params[["alpha"]],
        rate = sigma2_post_params[["beta"]]
      )
    } else if (is.numeric(sigma2_fixed)) {
      current_sigma2 <- sigma2_fixed
    } else {
      current_sigma2 <- 1.0
    }

    sigma2_array[iter, ] <- current_sigma2

    ### W | Z_post_probs, Y, rho, alpha (soft sufficient statistics)
    if (is.null(known_W)) {
      W_post_probs <- param_multinom_probs_W(
        Y,
        current_alpha,
        Z = Z_post_probs,
        rho = current_rho,
        mask = mask,
        emission = emission,
        tol = tol,
        stats = stats_cols
      )
      current_W_memb <- sample_categorical_rows(probs = W_post_probs)
    } else {
      current_W_memb <- known_membership_to_labels(known_W)
    }
    W <- .one_hot(current_W_memb, R)
    W_array[iter, ] <- current_W_memb

    ### Z_post_probs | P, W, Y, alpha (kept soft, no hard draw)
    stats_rows <- sufficient_stats_rows(Y, mask, W, emission = emission)
    Z_post_probs <- param_multinom_probs_Z(
      Y = Y,
      alpha = current_alpha,
      W = W,
      row_prior = ilrInv(current_P),
      mask = mask,
      emission = emission,
      tol = tol,
      stats = stats_rows
    )
    Z_post_probs_array[iter, , ] <- Z_post_probs

    if (iter %% save_every_each_iter || iter == niter) {
      out_array <- posterior::as_draws_array(list_arrays_to_stan(
        array_list = list(
          sigma2_array = sigma2_array,
          P_array = P_array,
          W_array = W_array,
          Z_post_probs_array = Z_post_probs_array,
          rho_array = rho_array,
          alpha_array = alpha_array
        )
      ))
      auto_save(object = out_array, path = auto_save_path, verbose = verbose)
    }
    pb()
  }

  return(out_array)
}

#' Gibbs sampler for mixed-membership latent phylogenetic Bernoulli LBM
#'
#' Soft (mixed-membership) Bernoulli analogue of
#' [gibbs_sampling_lbm_cov_bernoulli()]. See
#' [gibbs_sampling_lbm_cov_poisson_mixed_membership()] for the description of
#' the soft (mixed-membership) update scheme.
#'
#' @inheritParams gibbs_sampling_lbm_cov_poisson_mixed_membership
#'
#' @return A list with sampled trajectories:
#'   `sigma2_array`, `P_array`, `W_array`, `Z_post_probs_array`, `rho_array`, `alpha_array`.
#' @export
gibbs_sampling_lbm_cov_bernoulli_mixed_membership <- function(
  Sigma,
  Y,
  init_Z = NULL,
  init_W = NULL,
  init_P = NULL,
  K,
  R,
  niter = 50L,
  niter_metropolis = 1L,
  priors_hyper_params = list(
    alpha_0 = 1,
    beta_0 = 1,
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  sigma2_fixed = TRUE,
  known_alpha = NULL,
  known_P = NULL,
  known_W = NULL,
  known_rho = NULL,
  P_sampler = sample_P_metropolis_trick_soft_cpp_fast,
  minibatch = TRUE,
  tol = TOL,
  verbose = FALSE,
  prefix = "",
  auto_save_path = tempfile(
    pattern = "lbmcovsoft_bernoulli_",
    fileext = ".Rds"
  ),
  save_every_each_iter = 100L
) {
  gibbs_sampling_lbm_cov_mixed_membership_internal(
    Sigma = Sigma,
    Y = Y,
    init_Z = init_Z,
    init_W = init_W,
    K = K,
    R = R,
    emission = "bernoulli",
    niter = niter,
    niter_metropolis = niter_metropolis,
    priors_hyper_params = priors_hyper_params,
    rho = rho,
    sigma2_fixed = sigma2_fixed,
    known_alpha = known_alpha,
    known_P = known_P,
    known_W = known_W,
    known_rho = known_rho,
    P_sampler = P_sampler,
    minibatch = minibatch,
    tol = tol,
    verbose = verbose,
    prefix = prefix,
    auto_save_path = auto_save_path,
    save_every_each_iter = save_every_each_iter
  )
}

#' Gibbs sampler for mixed-membership latent phylogenetic Poisson LBM
#'
#' Soft (mixed-membership) analogue of [gibbs_sampling_lbm_cov_poisson()].
#' The hard row-membership indicator `Z` is removed and every step involving
#' `Z` is rewritten in terms of the soft membership probabilities
#' `Z_post_probs`:
#'
#' * `alpha | Y, Z, W` replaces the hard counts `t(Z) %*% Y %*% W` and
#'   `t(Z) %*% 1 %*% W` by their fractional (soft) counterparts computed with
#'   `Z_post_probs`;
#' * `W | Z, Y, rho, alpha` uses `Z_post_probs` in the soft sufficient
#'   statistics `t(Y) %*% Z_post_probs` and `colSums(Z_post_probs)`;
#' * `P | sigma2, Z` uses a soft membership likelihood
#'   ([sample_P_metropolis_trick_soft()]) instead of the hard `which.max(Z)`;
#' * `Z | P, W, Y, alpha` computes `Z_post_probs` and keeps it (no collapsed
#'   draw is produced).
#'
#' @inheritParams gibbs_sampling_lbm_cov_poisson
#' @param init_Z NULL (default) or an (\eqn{n_1 \times K}) matrix of initial
#'   **soft** memberships (rows sum to 1). If NULL the memberships are
#'   initialized from `ilrInv(current_P)`.
#' @param auto_save_path the path to which results will be autosaved
#'
#' @return A list with sampled trajectories:
#'   `sigma2_array`, `P_array`, `W_array`, `Z_post_probs_array`, `rho_array`, `alpha_array`.
#' @export
gibbs_sampling_lbm_cov_poisson_mixed_membership <- function(
  Sigma,
  Y,
  init_Z = NULL,
  init_W = NULL,
  init_P = NULL,
  K,
  R,
  niter = 50L,
  niter_metropolis = 1L,
  priors_hyper_params = list(
    alpha_0 = 1,
    beta_0 = 1,
    gammas_0 = rep(2, R),
    a0 = 1,
    b0 = 1
  ),
  rho = 1,
  sigma2_fixed = TRUE,
  known_alpha = NULL,
  known_P = NULL,
  known_W = NULL,
  known_rho = NULL,
  P_sampler = sample_P_metropolis_trick_soft_cpp_fast,
  minibatch = TRUE,
  tol = TOL,
  verbose = FALSE,
  prefix = "",
  auto_save_path = tempfile(pattern = "lbmcovsoft_poisson_", fileext = ".Rds"),
  save_every_each_iter = 100L
) {
  gibbs_sampling_lbm_cov_mixed_membership_internal(
    Sigma = Sigma,
    Y = Y,
    init_Z = init_Z,
    init_W = init_W,
    K = K,
    R = R,
    emission = "poisson",
    niter = niter,
    niter_metropolis = niter_metropolis,
    priors_hyper_params = priors_hyper_params,
    rho = rho,
    sigma2_fixed = sigma2_fixed,
    known_alpha = known_alpha,
    known_P = known_P,
    known_W = known_W,
    known_rho = known_rho,
    P_sampler = P_sampler,
    minibatch = minibatch,
    tol = tol,
    verbose = verbose,
    prefix = prefix,
    auto_save_path = auto_save_path,
    save_every_each_iter = save_every_each_iter
  )
}

#' Run nchains of LBM Poisson Gibbs Sampler
#'
#' Runs several independent chains of [gibbs_sampling_lbm_poisson()]
#' concurrently, prefixing each chain logs with its index.
#'
#' @inheritParams run_chains
#' @inheritDotParams gibbs_sampling_lbm_poisson
#'
#' @return A stan draws array with concatenated chains results of[gibbs_sampling_lbm_poisson()].
#' @export
chains_gibbs_sampling_lbm_poisson <- function(
  nchains,
  auto_save_path = tempfile("lbm_poisson_"),
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  ...
) {
  run_chains(
    fun = gibbs_sampling_lbm_poisson,
    nchains = nchains,
    auto_save_path = auto_save_path,
    verbose = verbose,
    ...
  )
}

#' Run nchains of the latent phylogenetic Poisson LBM Gibbs sampler
#'
#' Runs several independent chains of [gibbs_sampling_lbm_cov_poisson()]
#' concurrently, prefixing each chain logs with its index.
#'
#' @inheritParams chains_gibbs_sampling_lbm_poisson
#' @inheritDotParams gibbs_sampling_lbm_cov_poisson
#'
#' @return A stan draws array with concatenated chains results of [gibbs_sampling_lbm_cov_poisson()].
#' @export
chains_gibbs_sampling_lbm_cov_poisson <- function(
  nchains,
  auto_save_path = tempfile("lbmcov_poisson_"),
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  ...
) {
  run_chains(
    fun = gibbs_sampling_lbm_cov_poisson,
    nchains = nchains,
    auto_save_path = auto_save_path,
    verbose = verbose,
    ...
  )
}

#' Run nchains of the mixed-membership latent phylogenetic Poisson LBM Gibbs sampler
#'
#' Runs several independent chains of [gibbs_sampling_lbm_cov_poisson_mixed_membership()]
#' concurrently, prefixing each chain logs with its index.
#'
#' @param nchains the number of chains to run concurrently
#' @inheritParams chains_gibbs_sampling_lbm_cov_poisson
#' @inheritDotParams gibbs_sampling_lbm_cov_poisson_mixed_membership
#'
#' @return A list of length `nchains` where each element is the output
#'   of a single call to [gibbs_sampling_lbm_cov_poisson_mixed_membership()].
#' @export
chains_gibbs_sampling_lbm_cov_poisson_mixed_membership <- function(
  nchains,
  auto_save_path = tempfile("lbmsoft_poisson_"),
  verbose = getOption("latentcov.sbm.verbose", default = FALSE),
  ...
) {
  run_chains(
    fun = gibbs_sampling_lbm_cov_poisson_mixed_membership,
    nchains = nchains,
    auto_save_path = auto_save_path,
    verbose = verbose,
    ...
  )
}
