estimate_and_select_model <- function(
  Y,
  Sigma = NULL,
  emission = "poisson",
  niter = 1000L,
  priors_hyper_params = default_priors(emission)
) {}

#' Compute the exact ICL for the integrated alpha parameter
#'
#' @inheritParams icl_logL_rho
#'
#' @return the integrated term of the exact ICL for the emission
#' parameters
#'
#' @keywords internal
icl_logL_alpha <- function(
  emission = "poisson",
  K,
  R,
  priors,
  Y,
  Z,
  W,
  mask = (!is.na(Y)) * 1L
) {
  check_emission_distribution(emission)

  suff_emission_stats <- sufficient_stats_emission(Y, Z, W, emission, mask)

  switch(
    emission,
    "poisson" = {
      a0 <- priors[["a0"]]
      b0 <- priors[["b0"]]
      S <- suff_emission_stats[["S"]]
      E <- suff_emission_stats[["E"]]
      logfactY <- suff_emission_stats[["logfactY"]]
      constant_term <- K * R * (a0 * log(b0) - lgamma(a0))
      stats_term <- sum(lgamma(a0 + S) - (a0 + S) * log(b0 + E))

      return(constant_term + stats_term - logfactY)
    },
    "bernoulli" = {
      a0 <- priors[["a0"]]
      b0 <- priors[["b0"]]
      S <- suff_emission_stats[["S"]]
      F <- suff_emission_stats[["F"]]
      constant_term <- -K * R * lbeta(a0, b0)
      stats_term <- sum(lbeta(a0 + S, b0 + F))

      return(constant_term + stats_term)
    }
  )
}

#' Compute the exact ICL for the integrated rho parameter
#'
#' @param R the number of column groups
#' @param priors the priors list
#' @param W a matrix of size \eqn{n_2 \times R} indicating hard or
#' soft-memberhips for the column nodes
#'
#' @return the integrated term of the exact ICL for the column
#' parameters
#'
#' @keywords internal
icl_logL_rho <- function(
  R,
  priors,
  W
) {
  gammas <- priors[["gammas_0"]]
  N_W <- colSums(W)

  return(mvlbeta(N_W + gammas) - mvlbeta(gammas))
}


icl_logL_P_approx <- function(
  Pstar,
  Z,
  Sigma,
  sigma2,
  basis = default_Psi_function(ncol(Pstar) + 1),
  transformation = ilrInv
) {
  n1 <- nrow(Pstar)
  K <- ncol(Pstar) + 1
  h_Pstar_Z <- log_prior_plus_log_Z_given_P(
    P = Pstar,
    Z = Z,
    Sigma = Sigma,
    sigma2 = sigma2,
    basis = basis,
    transformation = transformation
  )

  return(
    h_Pstar_Z +
      n1 * (K - 1) * 0.5 * log(2 * pi) -
      0.5 *
        log(det(log_prior_plus_log_Z_given_P_hessian_vec_row(
          Pstar,
          Sigma,
          sigma2,
          basis,
          transformation
        )))
  )
}

#' Compute ICL MAP for Y,Z,W
#'
#' @param Y the adjacency matrix
#' @param W the col attributions
#' @param emission the emission distribution
#' @param priors the priors used there
#' @inheritParams log_prior_plus_log_Z_given_P
compute_icl_MAP_laplace <- function(
  Y,
  Z,
  W,
  P,
  Sigma,
  sigma2,
  emission = "poisson",
  priors = default_priors(
    K = ncol(Z),
    R = ncol(W),
    model = "latent",
    emission = emission
  ),
  basis = default_Psi_function(ncol(P) + 1),
  transformation = ilrInv,
  sum_only = TRUE
) {
  Pstar <- relaxed_fixed_point_MAP_P(
    Pinit = P,
    Sigma = Sigma,
    sigma2 = sigma2,
    Z = Z,
    basis = basis,
    transformation = transformation
  )

  K <- ncol(Z)
  R <- ncol(W)

  icl_alpha <- icl_logL_alpha(
    emission = emission,
    K = K,
    R = R,
    priors = priors,
    Y = Y,
    Z = Z,
    W = W
  )
  icl_rho <- icl_logL_rho(R = R, priors = priors, W = W)
  icl_P <- icl_logL_P_approx(
    Pstar = Pstar,
    Z = Z,
    Sigma = Sigma,
    sigma2 = sigma2,
    basis = basis,
    transformation = transformation
  )
  if (sum_only) {
    return(icl_alpha + icl_rho + icl_P)
  } else {
    return(list(icl_alpha = icl_alpha, icl_rho = icl_rho, icl_P = icl_P))
  }
}

#' Fixed-point algorithm to compute \eqn{P^{*}} the maximum a
#' posteriori
#'
#' @param Pinit the inital value of P from which to start the
#' estimation
#' @inheritParams log_prior_plus_log_Z_given_P
#' @param tolerance the tolerance to which we stop the algorithm.
#' Defaults to 1e-3
#' @param max_iterations the maximum iterations of the
#' optimization. Defaults to 1000.
#'
#' @return estimated \eqn{P^{*}}
relaxed_fixed_point_MAP_P <- function(
  Pinit,
  Sigma,
  sigma2,
  Z,
  basis = default_Psi_function(ncol(Pinit) + 1),
  transformation = ilrInv,
  value_only = TRUE,
  tolerance = 1e-3,
  max_iterations = 100L,
  relax_coeff = 0.5
) {
  Pold <- Pinit
  Pold2 <- Pold
  probs_old <- transformation(Pold, basis = basis)
  Pnew <- relax_coeff *
    (sigma2 * Sigma %*% (Z - probs_old) %*% t(basis)) +
    (1 - relax_coeff) * Pold
  iter <- 1
  obj_vec <- c(log_prior_plus_log_Z_given_P(
    Pnew,
    Z,
    Sigma,
    sigma2,
    basis,
    transformation
  ))
  difference_vec <- c(norm(Pnew - Pold, type = "F"))
  grad_vec <- c(
    sum(log_prior_plus_log_Z_given_P_grad(
      Pnew,
      Z,
      Sigma,
      sigma2,
      basis,
      transformation
    ))^2
  )
  while (
    iter < max_iterations &&
      norm(Pnew - Pold, type = "F") > tolerance &&
      all(Pnew != Pold2)
  ) {
    Pold2 <- Pold
    Pold <- Pnew
    probs_old <- transformation(Pold, basis = basis)
    Pnew <- relax_coeff *
      (sigma2 * Sigma %*% (Z - probs_old) %*% t(basis)) +
      (1 - relax_coeff) * Pold
    obj_vec <- c(
      obj_vec,
      log_prior_plus_log_Z_given_P(
        Pnew,
        Z,
        Sigma,
        sigma2,
        basis,
        transformation
      )
    )
    difference_vec <- c(difference_vec, norm(Pnew - Pold, type = "F"))
    grad_vec <- c(
      grad_vec,
      sum(log_prior_plus_log_Z_given_P_grad(
        Pnew,
        Z,
        Sigma,
        sigma2,
        basis,
        transformation
      ))^2
    )
    iter <- iter + 1
  }
  if (value_only) {
    return(Pnew)
  } else {
    return(list(
      P = Pnew,
      obj = obj_vec,
      grad = grad_vec,
      diff = difference_vec
    ))
  }
}

#' Unfinished attempt at Newton implementation
newton_MAP_P <- function(
  Pinit,
  Sigma,
  sigma2,
  Z,
  basis = default_Psi_function(ncol(Pinit) + 1),
  transformation = ilrInv,
  tolerance = 1e-3,
  max_iterations = 10000L
) {
  Pold <- Pinit
  Pold2 <- Pold
  # The Newton pace
  Pnew <- Pold -
    matrix(
      solve(log_prior_plus_log_Z_given_P_hessian_vec_row(
        Pold,
        Sigma,
        sigma2,
        basis,
        transformation
      )) %*%
        matrix(
          t(log_prior_plus_log_Z_given_P_grad(
            Pold,
            Z,
            Sigma,
            sigma2,
            basis,
            transformation
          )),
          ncol = 1
        ),
      byrow = TRUE,
      ncol = ncol(Pold)
    )
  iter <- 1
  obj_vec <- c(log_prior_plus_log_Z_given_P(
    Pnew,
    Z,
    Sigma,
    sigma2,
    basis,
    transformation
  ))
  difference_vec <- c(norm(Pnew - Pold, type = "F"))
  grad_vec <- c(
    sum(log_prior_plus_log_Z_given_P_grad(
      Pnew,
      Z,
      Sigma,
      sigma2,
      basis,
      transformation
    ))^2
  )
  while (
    iter < max_iterations &&
      norm(Pnew - Pold, type = "F") > tolerance &&
      all(Pnew != Pold2)
  ) {
    Pold2 <- Pold
    Pold <- Pnew
    Pnew <- Pold -
      matrix(
        solve(log_prior_plus_log_Z_given_P_hessian_vec_row(
          Pold,
          Sigma,
          sigma2,
          basis,
          transformation
        )) %*%
          matrix(
            t(log_prior_plus_log_Z_given_P_grad(
              Pold,
              Z,
              Sigma,
              sigma2,
              basis,
              transformation
            )),
            ncol = 1
          ),
        ncol = ncol(Pold)
      )
    obj_vec <- c(
      obj_vec,
      log_prior_plus_log_Z_given_P(
        Pnew,
        Z,
        Sigma,
        sigma2,
        basis,
        transformation
      )
    )
    difference_vec <- c(difference_vec, norm(Pnew - Pold, type = "F"))
    grad_vec <- c(
      grad_vec,
      sum(log_prior_plus_log_Z_given_P_grad(
        Pnew,
        Z,
        Sigma,
        sigma2,
        basis,
        transformation
      ))^2
    )
    iter <- iter + 1
  }
  return(list(P = Pnew, obj = obj_vec, grad = grad_vec, diff = difference_vec))
}

#' Returns a matrix with the model index having the best ICL
#'
#' @param ICL_array an array in (K,R,Nb Models) for which the
#' best model index is extracted
#'
#' @return the matrix with indices
#'
#' @keywords internal
select_best_ICL <- function(ICL_array) {
  mat <- apply(ICL_array, 1:2, which.max)
  mat[sapply(mat, function(x) length(x) == 0)] <- NA_real_
  mat
}

select_best_model <- function(model_array, ICL_array) {
  best_ICL_array <- select_best_ICL(ICL_array)
  apply(model_array, 1:2, FUN = function(model_list) {
    sapply(model_list, function(model) {
      Z <- .one_hot(extract_MAP_draws(draws, variable = "Z"), k)
    })
  })
}

#' Split a list of clusters
#'
#' @param X an adjacency matrix
#' @param Z a vector of cluster memberships
#' @param Q The number of maximal clusters
#'
#' @keywords internal
#'
#' @return A list of Q clustering of Q+1 clusters
split_clust <- function(X, Z, Q, is_bipartite = nrow(X) != ncol(X)) {
  X <- matrix(X, nrow = nrow(X), ncol = ncol(X))
  Z_split <- lapply(
    seq(Q),
    FUN = function(q) {
      if (sum(Z == q) <= 3) {
        return(Z)
      }
      Z_new <- Z
      mx <- ifelse(
        is_bipartite,
        mean(X[Z == q, ], na.rm = TRUE),
        mean(X[Z == q, Z == q], na.rm = TRUE)
      )
      X[is.na(X)] <- mx
      if (isSymmetric.matrix(X) || is_bipartite) {
        Xsub <- X[Z == q, , drop = FALSE]
      } else {
        Xsub <- cbind(X[Z == q, , drop = FALSE], t(X[, Z == q, drop = FALSE]))
      }
      Xsub <- as.matrix(Xsub)
      if (nrow(unique(Xsub, MARGIN = 1)) <= 3) {
        return(Z)
      }
      C <- stats::kmeans(x = Xsub, centers = 2)$cluster
      # C  <-  hierarClust(Xsub, 2)# + Q#stats::kmeans(x = .5 * (X[Z==q,] + t(X[,Z==q])), centers = 2)$cluster + Q
      if (length(unique(C)) == 2) {
        if (!is_bipartite) {
          p1 <- c(
            mean(X[Z == q, , drop = FALSE][C == 1, ]),
            mean(X[, Z == q, drop = FALSE][, C == 1])
          )
          p2 <- c(
            mean(X[Z == q, , drop = FALSE][C == 2, ]),
            mean(X[, Z == q, drop = FALSE][, C == 2])
          )
        } else {
          p1 <- c(
            mean(X[Z == q, , drop = FALSE][C == 1, ])
          )
          p2 <- c(
            mean(X[Z == q, , drop = FALSE][C == 2, ])
          )
        }
        c <- which.max(abs(p1 - p2))
        md <- sample(
          x = 2,
          size = 2,
          replace = FALSE,
          prob = c(
            max(1 / ncol(Xsub), p1[c]),
            max(1 / ncol(Xsub), p2[c])
          )
        )
        Z_new[Z == q][C == which.min(md)] <- Q + 1
      }

      return(Z_new)
    }
  )
  Z_split <- Z_split[which(sapply(X = Z_split, FUN = function(x) !is.null(x)))]
  return(Z_split)
}

#' Merge a list of clusters
#'
#' @importFrom utils combn
#'
#' @param Z a vector of cluster memberships
#' @param Q the number of original clusters
#'
#' @return A list of Q(Q-1)/2 clustering of Q-1 clusters
#'
#' @keywords internal
merge_clust <- function(Z, Q) {
  Z_merge <- lapply(
    X = 1:choose(Q, 2),
    FUN = function(q) {
      Z[Z == utils::combn(Q, 2)[2, q]] <- utils::combn(Q, 2)[1, q]
      if (utils::combn(Q, 2)[2, q] < Q) {
        Z[Z > utils::combn(Q, 2)[2, q]] <- Z[Z > utils::combn(Q, 2)[2, q]] - 1
      }
      return(Z)
    }
  )
  return(Z_merge)
}

#' Split P by drawing another vector
#'
#' @inheritParams gibbs_sampling_lbm_cov_internal
#'
#' @keywords internal
split_with_P <- function(P, Sigma, sigma2) {
  new_col <- t(mvtnorm::rmvnorm(n = 1, sigma = sigma2 * Sigma))
  Pnew <- cbind(P, new_col)
  return(Pnew)
}

#' Perform model selection with an ICL criterion
#'
#' @inheritParams gibbs_sampling_lbm_cov_internal
#' @param priors_hyper_params_generator A function of (K,R)
#' providing the wanted priors
#' @param nmodels_keep an integer, the number of models to keep to
#' along with the best one
#' @param max_K the maximal number of row groups to explore to
#' @param max_R the maximal number of column groups to explore to
model_selection_lbm_cov_internal <- function(
  Sigma,
  Y,
  max_K = 10,
  max_R = 10,
  ICL_criterion = compute_icl_MAP_laplace,
  emission = "poisson",
  init_Z = NULL,
  init_W = NULL,
  niter = 1000L,
  niter_metropolis = 1L,
  max_passes = 10,
  nmodels_keep = 5L,
  priors_hyper_params_generator = default_priors,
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
  # Start by fitting at K=2, R=2
  model_array <- array(list(), dim = c(max_K, max_R, nmodels_keep))
  MAP_param_array <- array(list(), dim = c(max_K, max_R, nmodels_keep))
  k <- 2
  r <- 2
  model_array[k, r, ] <- lapply(seq(nmodels_keep), function(m) {
    gibbs_sampling_lbm_cov_internal(
      Sigma = Sigma,
      Y = Y,
      K = k,
      R = r,
      emission = emission,
      init_Z = init_Z,
      init_W = init_W,
      niter = niter,
      niter_metropolis = niter_metropolis,
      priors_hyper_params = priors_hyper_params_generator(k, r),
      rho = rho,
      sigma2_fixed = sigma2_fixed,
      known_alpha = known_alpha,
      known_P = known_P,
      known_W = known_W,
      known_Z = known_Z,
      P_sampler = P_sampler,
      minibatch = minibatch,
      tol = tol,
      verbose = verbose,
      prefix = ifelse(
        prefix == "",
        glue::glue("({k},{r}) repetition {m} - "),
        glue::glue("{prefix} - ({k},{r}) repetition {m} - ")
      )
    )
  })
}
