#' Simulate P and Z matrices
#'
#' Simulates the P and Z matrices for the Latent Covariance Stochastic Block Model
#' @param K number of clusters
#' @param Sigma covariance matrix
#' @param sigma2 variance parameter
#' @param M the mean matrix. Defaults to a null matrix.
#'
#' @return A list containing Z, P, and probs
#' @importFrom stats rmultinom
#' @noRd
simulate_P_and_Z <- function(
  K,
  Sigma,
  sigma2,
  M = matrix(0, nrow(Sigma), K - 1)
) {
  # lifecycle::deprecate_soft(when = "0.0.9000", what = "simulate_P_and_Z()", details = "Please prefer simulate_P() and simulate_Z_from_P(), as the latter allows to control the applied transformation.")
  P <- simulate_P(K, Sigma, sigma2, M)
  probs <- ilrInv(P)
  Z <- simulate_Z_from_P(P)
  return(list(Z = Z, P = P, probs = probs))
}

#' Simulate P matrix
#'
#' Simulates the P matrix for the Latent Covariance Stochastic Block Model
#' @param K number of clusters
#' @param Sigma covariance matrix
#' @param sigma2 variance parameter
#' @param M the mean matrix. Defaults to a null matrix.
#'
#' @return the P matrix
#' @export
simulate_P <- function(K, Sigma, sigma2, M = matrix(0, nrow(Sigma), K - 1)) {
  # ---- Guard rails ---------------------------------------------------------

  if (
    !is.numeric(K) || length(K) != 1L || is.na(K) || K != round(K) || K < 2L
  ) {
    cli::cli_abort(c(
      "x" = "`K` must be a single integer larger or equal to 2 (the number of row clusters).",
      "i" = "You provided {.val {K}}."
    ))
  }

  if (
    !is.numeric(sigma2) ||
      length(sigma2) != 1L ||
      is.na(sigma2) ||
      !is.finite(sigma2) ||
      sigma2 <= 0
  ) {
    cli::cli_abort(c(
      "x" = "`sigma2` must be a single strictly positive scalar (the variance of the latent coordinates).",
      "i" = "You provided {.val {sigma2}}."
    ))
  }

  if (!is.matrix(Sigma) || !is.numeric(Sigma)) {
    cli::cli_abort(c(
      "x" = "`Sigma` must be a numeric matrix.",
      "i" = "You provided an object of class {.cls {class(Sigma)}}."
    ))
  }

  n1 <- nrow(Sigma)
  if (n1 != ncol(Sigma)) {
    cli::cli_abort(c(
      "x" = "`Sigma` must be a square matrix.",
      "i" = "It has {n1} row(s) and {.val {ncol(Sigma)}} column(s)."
    ))
  }

  if (n1 < K) {
    cli::cli_abort(c(
      "x" = "`Sigma` must have at least `K` rows/columns.",
      "i" = "It has {n1} and `K` = {K}."
    ))
  }

  if (!isSymmetric(Sigma)) {
    cli::cli_abort(c(
      "x" = "`Sigma` must be symmetric.",
      "i" = "The largest |Sigma - t(Sigma)| entry is {.val {max(abs(Sigma - t(Sigma)))}}."
    ))
  }

  diag_dev <- max(abs(diag(Sigma) - 1))
  if (diag_dev > 1e-4) {
    cli::cli_warn(c(
      "!" = "`Sigma` does not look like a correlation matrix: its diagonal deviates from 1.",
      "i" = "max |diag(Sigma) - 1| = {.val {diag_dev}}.",
      "i" = "Since the rows of `P` have variance {.val sigma2 * Sigma[i, i]}, a diagonal different from 1 breaks the marginal standardisation of the latent coordinates."
    ))
  }

  e <- eigen(Sigma, symmetric = TRUE)
  lambda <- e$values
  lambda_scale <- max(1, max(abs(lambda)))
  tol_min <- 1e-8 * lambda_scale

  if (min(lambda) < -tol_min) {
    cli::cli_abort(c(
      "x" = "`Sigma` is not positive semi-definite, hence cannot be a correlation matrix.",
      "i" = "Its smallest eigenvalue is {.val {min(lambda)}}.",
      "i" = "For a block-structured matrix (within-block {.val rho_w}, between-block {.val rho_b}) the minimal feasible {.code rho_b} is the unique negative root of {.code 1 + rho_b * sum(m_q / ((rho_w - rho_b) * m_q + (1 - rho_w))) = 0} ({.code rho_b = -(1 + (m - 1) * rho_w) / (m * (Q - 1))} for equal blocks).",
      "i" = "Project `Sigma` onto the correlation-matrix cone first (e.g. a Higham nearest-correlation-matrix algorithm such as the one provided in the experiments repository)."
    ))
  }

  if (min(lambda) < tol_min) {
    cli::cli_warn(c(
      "!" = "`Sigma` is (numerically) singular: its smallest eigenvalue is close to 0 ({.val {min(lambda)}}).",
      "i" = "An eigen (SVD-like) based sampler is used, robust to positive semi-definite matrices.",
      "i" = "For better-conditioned draws consider making `Sigma` positive definite (small ridge on the diagonal or spectral clipping)."
    ))
  }

  # ---- Sampling ------------------------------------------------------------

  if (min(lambda) >= tol_min) {
    # Positive definite: use the classic (chol based) matrix-normal draw.
    P <- rmatrixnormal(M = M, U = Sigma, V = sigma2 * diag(1, K - 1))
  } else {
    # (Numerically) singular: eigen-based draw, vec(P) ~ N(0, sigma2 * I %x% Sigma).
    A <- e$vectors %*% diag(sqrt(pmax(lambda, 0)), n1, n1) %*% t(e$vectors) # A A^T = Sigma
    X <- matrix(stats::rnorm(n1 * (K - 1)), n1, K - 1)
    P <- M + sqrt(sigma2) * (A %*% X)
  }
  return(P)
}

#' Simulate Z from the P matrix using a transformation
#'
#' @param P a matrix of latent values used to compute the probabilities
#' @param transformation a transformation that sends values from \eqn{\mathbb{R}^{K-1}} to \eqn{\Delta_{K}}
#'
#' @return A factor with the Z assignments
#' @export
simulate_Z_from_P <- function(P, transformation = ilrInvcpp) {
  probs <- transformation(P)
  K <- ncol(probs)
  Z <- sapply(seq_len(nrow(probs)), function(i) {
    factor(
      sample.int(n = K, size = 1, replace = TRUE, prob = probs[i, ]),
      levels = seq(K)
    )
  })
  return(Z)
}

#' Simulate W from n and probabilities
#'
#' @param n an integer the number of nodes
#' @param probs a vector of probabilities for each of the
#' clusters
#'
#' @return a sample of the categorical distribution
simulate_W <- function(n, probs) {
  R <- length(probs)
  factor(
    sample.int(R, size = n, replace = TRUE, prob = probs),
    levels = seq(1, R)
  )
}

#' Simulate an SBM from alpha, Z and W with a given emission distribution
#'
#' @param alpha the connectivity matrix, depends on the choice
#' of emission
#' @param Z a vector with integer (or factor) indicating the
#' clusters of the row nodes
#' @param W a vector with integer (or factor) indicating the
#' clusters of the column nodes
#'
#' @return a (bi-)adjacency matrix sampled from the parameters of size \code{length(Z)*length(W)}
simulate_emission_SBM_alpha_Z_W <- function(emission = "poisson", alpha, Z, W) {
  check_emission_distribution(emission)
  ind_Z <- .one_hot(Z, nrow(alpha))
  ind_W <- .one_hot(W, ncol(alpha))

  meanmat <- ind_Z %*% alpha %*% t(ind_W)

  switch(
    emission,
    "poisson" = matrix(
      stats::rpois(n = nrow(ind_Z) * nrow(ind_W), meanmat),
      nrow(ind_Z)
    ),
    "bernoulli" = matrix(
      stats::rbinom(
        n = nrow(ind_Z) * nrow(ind_W),
        size = 1,
        prob = meanmat
      ),
      nrow(ind_Z)
    ),
    cli::cli_abort("Uninmplemented emission: {.val {emission}}")
  )
}

#' Simulate an SBM from alpha, Z and W with a Poisson emission distribution
#'
#' @param alpha the connectivity matrix, real numbers
#' @param Z a vector with integer (or factor) indicating the clusters of the
#' row nodes
#' @param W a vector with integer (or factor) indicating the clusters of the
#' column nodes
#'
#' @return a (bi-)adjacency matrix sampled from the parameters of size \code{length(Z)*length(W)}
simulate_Poisson_SBM_alpha_Z_W <- function(alpha, Z, W) {
  simulate_emission_SBM_alpha_Z_W(
    emission = "poisson",
    alpha = alpha,
    Z = Z,
    W = W
  )
}

#' @rdname simulate_Poisson_SBM_alpha_Z_W
#' @export
simulate_SBM_alpha_Z_W <- simulate_Poisson_SBM_alpha_Z_W

simulate_emission_LatentCovSBM_alpha_Z_W <- function(
  emission = "poisson",
  Sigma,
  sigma2,
  K,
  alpha,
  n2,
  rho
) {
  Z <- simulate_Z_from_P(simulate_P(K, Sigma, sigma2))
  W <- simulate_W(n = n2, probs = rho)
  simulate_emission_SBM_alpha_Z_W(emission, alpha, Z, W)
}
