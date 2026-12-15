devtools::load_all()
n1 <- 100
n2 <- 80
K <- 3
R <- 4
set.seed(1234)
random_noise <- matrix(rnorm(n1**2), n1)
Sigma <- cor(t(random_noise))
Sigma <- spectral_clipping(Sigma)

P <- simulate_P(K = K, Sigma, sigma2 = 1)
Z <- onehot_encode(simulate_Z_from_P(P))

rho <- c(0.3, 0.5, 0.1, 0.1)
W <- onehot_encode(simulate_W(n = n2, rho))

alpha <- matrix(
  c(100, 50, 25, 2, 60, 20, 10, 1, 10, 5, 2, 1),
  nrow = K,
  byrow = TRUE
)

Y <- simulate_emission_SBM_alpha_Z_W(
  emission = "poisson",
  alpha,
  .rev_one_hot(Z),
  .rev_one_hot(W)
)

Pstar <- relaxed_fixed_point_MAP_P(
  P,
  Sigma,
  sigma2 = 1,
  Z = Z,
  relax_coeff = 0.45,
  value_only = TRUE
)
Wwrong <- onehot_encode(sample.int(R, size = n2, replace = TRUE))

update_order <- sample.int(n2)
for (j in update_order) {
  max_idx <- which.max(sapply(seq(R), function(r) {
    delta_ICLex_Y_given_Z_W_moving_W(
      j = j,
      t = r,
      Y,
      Z,
      Wwrong,
      crossprod(Z, Y %*% W),
      emission = "poisson"
    ) +
      delta_ICLex_W(j = j, t = r, Wwrong, gammas = rep(2, R))
  }))

  if (max_idx != which(Wwrong[j, ] == 1)) {
    Wwrong[j, ] <- rep(0, R)
    Wwrong[j, max_idx] <- 1
  } else {
    cli::cli_inform("Not moving j={j}, already at max")
  }
}


# Testing variations of Zi
i <- sample.int(n1, size = 1)
Ztest <- Z


Ptest <- relaxed_fixed_point_MAP_P(
  P,
  Sigma,
  sigma2 = 1,
  Z = Ztest_ind,
  relax_coeff = 0.45,
  value_only = FALSE
)
norm(P - Ptest, type = "F")

# Testing adptative relaxation coefficient Barzilai-Borwein
