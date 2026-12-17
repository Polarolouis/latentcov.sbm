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
#' @param Z a vector OR a factor of cluster memberships
#' @param Q The number of maximal clusters
#' @param is_bipartite whether X is bipartite (default: nrow != ncol)
#'
#' @keywords internal
#'
#' @return A list of Q clustering of Q+1 clusters (same type as Z)
split_clust <- function(X, Z, Q, is_bipartite = nrow(X) != ncol(X)) {
  is_fac <- is.factor(Z)
  lev <- if (is_fac) levels(Z)
  Z <- as.integer(Z) # les codes du factor (1..Q) servent de membreship

  # Reconstruction d'un factor (niveaux d'origine + nouveau niveau Q + 1)
  restore <- function(z) {
    if (!is_fac) {
      return(z)
    }
    new_lev <- c(lev, as.character(Q + 1))
    factor(z, levels = seq_along(new_lev), labels = new_lev)
  }

  lapply(seq_len(Q), function(q) {
    Z_new <- Z
    idx <- which(Z == q)
    if (length(idx) <= 3) {
      return(if (is_fac) restore(Z_new) else Z_new)
    }

    # Bloc du cluster q (lignes seules si biparti, sinon lignes + colonnes)
    block <- if (is_bipartite) {
      X[idx, , drop = FALSE]
    } else {
      X[idx, idx, drop = FALSE]
    }

    # Valeurs manquantes remplacées par la moyenne du cluster
    Xf <- X
    Xf[is.na(Xf)] <- mean(block, na.rm = TRUE)

    # Sous-matrice servant à séparer le cluster en deux
    Xsub <- if (is_bipartite || isSymmetric(Xf)) {
      Xf[idx, , drop = FALSE]
    } else {
      cbind(Xf[idx, , drop = FALSE], t(Xf[, idx, drop = FALSE]))
    }

    if (nrow(unique(Xsub)) <= 3) {
      return(if (is_fac) restore(Z_new) else Z_new)
    }

    C <- stats::kmeans(Xsub, centers = 2)$cluster
    if (length(unique(C)) != 2) {
      return(if (is_fac) restore(Z_new) else Z_new)
    }

    # Moyennes des deux sous-groupes (lignes / colonnes pour le cas non symétrique)
    p1 <- if (is_bipartite) {
      mean(Xf[idx, ][C == 1, ])
    } else {
      c(mean(Xf[idx, ][C == 1, ]), mean(Xf[, idx][, C == 1]))
    }
    p2 <- if (is_bipartite) {
      mean(Xf[idx, ][C == 2, ])
    } else {
      c(mean(Xf[idx, ][C == 2, ]), mean(Xf[, idx][, C == 2]))
    }

    # Dimension la plus discriminante
    cd <- which.max(abs(p1 - p2))

    # Choix pondéré aléatoire du sous-groupe déplacé vers Q + 1
    md <- sample(
      2,
      2,
      replace = FALSE,
      prob = c(max(1 / ncol(Xsub), p1[cd]), max(1 / ncol(Xsub), p2[cd]))
    )

    Z_new[idx][C == which.min(md)] <- Q + 1

    if (is_fac) restore(Z_new) else Z_new
  })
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

# Exact ICL in Wyse, Friel and Latouche fashion

## Delta ICL_{g\to l} : moving row nodes

#' Compute the \eqn{\Delta_{g\to l}ICL_{ex}(Z)}
#'
#' @param i an integer, indicating the row node being tested
#' @param l an integer, indicating the cluster to which a node is
#' added
#' @param Sigma the covariance matrix for the rows of P
#' @param sigma2 the variance between columns of the matrix P
#' @param Z the source clustering that will be modified, an
#' indicator matrix
#' @param Pstar the MAP P associated to Z
#' @param Theta the precision matrix (inverse of \eqn{\Sigma}).
#' Defaults to inverting \eqn{\Sigma}
delta_ICLex_Z <- function(
  i,
  l,
  Sigma,
  sigma2,
  Z,
  Pstar,
  Theta = solve(Sigma)
) {
  g <- which(Z[i, ] == 1)
  # If there is no move delta is 0
  if (g == l) {
    return(0)
  }

  # Preparing Ztest
  Ztest <- Z
  Ztest[i, g] <- 0
  Ztest[i, l] <- 1
  Ptest <- relaxed_fixed_point_MAP_P(
    Pinit = Pstar,
    Sigma = Sigma,
    sigma2 = sigma2,
    Z = Ztest
  )
  # Preparing necessary quantities
  n1 <- nrow(Pstar)

  # Handle the case of N^Z_g = 0
  added_term <- 0
  if (sum(Ztest[, g]) == 0) {
    added_term <- 0.5 * n1 * log(sigma2) + 0.5 * log(det(Sigma))
  }

  delta_P <- log(ilrInv(Ptest[i, ])[l]) -
    log(ilrInv(Pstar[i, ])[g]) -
    0.5 /
      sigma2 *
      (sum(diag(crossprod(Ptest, Theta %*% Ptest))) -
        sum(diag(crossprod(Pstar, Theta %*% Pstar)))) -
    0.5 *
      (log(det(log_prior_plus_log_Z_given_P_hessian_vec_row(
        Ptest,
        Sigma,
        sigma2
      ))) -
        log(det(log_prior_plus_log_Z_given_P_hessian_vec_row(
          Pstar,
          Sigma,
          sigma2
        )))) +
    added_term
  return(delta_P)
}

## Delta ICL_{s\to t} : moving column nodes

#' Compute the \eqn{\Delta_{s\to t}ICL_{ex}(Y\mid Z, W)}
#'
#' @param j the column node index that will try to move
#' @param t the index of the column block to move to
#' @param Y the adjacency matrix
#' @param Z the row clustering
#' @param W the column clustering that will change
#' @param S the sufficient stats, \eqn{S = Z^{\top} Y W}, will be
#' recomputed if not provided
#' @param priors a list of priors
#' @param emission the emission distribution
delta_ICLex_Y_given_Z_W_moving_W <- function(
  j,
  t,
  Y,
  Z,
  W,
  S = NULL,
  priors = list(a0 = 1, b0 = 1),
  emission
) {
  check_emission_distribution(emission)
  s <- which(W[j, ] == 1)
  if (s == t) {
    return(0)
  }

  Wtest <- W
  Wtest[j, c(s, t)] <- c(0, 1)

  # Preparing stats
  N_Z <- colSums(Z)
  N_W <- colSums(W)

  if (is.null(S)) {
    S <- t(Z) %*% Y %*% W
  }

  # Preparing test stats
  N_Wtest <- N_W
  N_Wtest[s] <- N_Wtest[s] - 1
  N_Wtest[t] <- N_Wtest[t] + 1
  Stest <- t(Z) %*% Y %*% Wtest

  logL_p1_term <- switch(
    emission,
    "bernoulli" = {
      a0 <- priors[["a0"]]
      b0 <- priors[["b0"]]

      logL_p1 <- sum(
        lgamma(Stest[, t] + a0) +
          lgamma(N_Z * (N_W[t] + 1) - Stest[, t] + b0) -
          lgamma(N_Z * (N_W[t] + 1) + a0 + b0) -
          lgamma(S[, t] + a0) -
          lgamma(N_Z * N_W[t] - S[, t] + b0) +
          lgamma(N_Z * N_W[t] + a0 + b0)
      )
      logL_p1
    },
    "poisson" = {
      a0 <- priors[["a0"]]
      b0 <- priors[["b0"]]

      logL_p1 <- sum(
        lgamma(Stest[, t] + a0) -
          (Stest[, t] + a0) * log(N_Z * (N_W[t] + 1) + b0) -
          lgamma(S[, t] + a0) +
          (S[, t] + a0) * log(N_Z * N_W[t] + b0)
      )
      logL_p1
    }
  )
  if (N_Wtest[s] > 0) {
    # Exit block delta with remaining nodes
    logL_m1_term <- switch(
      emission,
      "bernoulli" = {
        a0 <- priors[["a0"]]
        b0 <- priors[["b0"]]

        logL_m1 <- sum(
          lgamma(Stest[, s] + a0) +
            lgamma(N_Z * (N_W[s] - 1) - Stest[, s] + b0) -
            lgamma(N_Z * (N_W[s] - 1) + a0 + b0) -
            lgamma(S[, s] + a0) -
            lgamma(N_Z * N_W[s] - S[, s] + b0) +
            lgamma(N_Z * N_W[s] + a0 + b0)
        )
        logL_m1
      },
      "poisson" = {
        a0 <- priors[["a0"]]
        b0 <- priors[["b0"]]

        logL_m1 <- sum(
          lgamma(Stest[, s] + a0) -
            (Stest[, s] + a0) * log(N_Z * (N_W[s] - 1) + b0) -
            lgamma(S[, s] + a0) +
            (S[, s] + a0) * log(N_Z * N_W[s] + b0)
        )
        logfact <- sum(crossprod(
          Z,
          lfactorial(Y[, -j]) %*% matrix(W[-j, s] - W[-j, t], ncol = 1)
        ))
        logL_m1 + logfact
      }
    )
    exit_block_delta <- logL_m1_term + logL_p1_term
  } else {}

  return(exit_block_delta)
}

#' Computes the change in ICL for the p(W) part
#' @inheritParams delta_ICLex_Y_given_Z_W_moving_W
#' @param priors a list of priors, containing \code{"gammas"} the
#' priors for W
delta_ICLex_W <- function(j, t, W, priors) {
  n2 <- nrow(W)
  s <- which(W[j, ] == 1)
  if (s == t) {
    return(0)
  }
  gammas <- priors[["gammas"]]

  N_W <- colSums(W)

  if (N_W[s] > 0) {
    return(log(N_W[t] + gammas[t]) - log(N_W[s] - 1 + gammas[s]))
  } else {
    return(
      log(N_W[t] + gammas[t]) -
        log(gammas[s]) +
        lgamma(n2 + sum(gammas)) -
        lgamma(
          n2 +
            sum(gammas) -
            gammas[s]
        ) +
        lgamma(sum(gammas) - gammas[s]) -
        lgamma(sum(gammas))
    )
  }
}
