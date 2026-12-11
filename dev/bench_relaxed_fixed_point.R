devtools::load_all()
n1 <- 100
K <- 3
set.seed(1234)
random_noise <- matrix(rnorm(n1**2), n1)
Sigma <- cor(t(random_noise))
Sigma <- spectral_clipping(Sigma)

P <- simulate_P(K = K, Sigma, sigma2 = 1)
Z <- simulate_Z_from_P(P)


i <- sample.int(n1, size = 1)
Ztest <- Z
Ztest[i] <- sample(setdiff(seq(K), Z[i]), size = 1)
Ztest_ind <- onehot_encode(Ztest)

Ptest <- relaxed_fixed_point_MAP_P(
  P,
  Sigma,
  sigma2 = 1,
  Z = Ztest_ind,
  relax_coeff = 0.45,
  value_only = FALSE
)
norm(P - Ptest, type = "F")
