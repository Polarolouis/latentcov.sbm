devtools::load_all()
# Simulation settings
nb_data <- 10L
nb_rep_per_data <- 1L
n1 <- 150
n2 <- 150

K <- 3
R <- 4

pi <- c(0.5, 0.3, 0.2)
rho <- c(0.55, 0.25, 0.1, 0.05) # rep(1/R,R)

alpha <- matrix(
  c(
    0.5,
    2,
    0.5,
    0.5,
    2,
    0.5,
    2,
    0.5,
    0.5,
    2,
    2,
    1
  ),
  nrow = K,
  byrow = TRUE
)

alpha_vector <- as.vector(alpha)
names(alpha_vector) <- paste0(
  "alpha[",
  outer(
    seq(K),
    seq(R),
    Vectorize(function(x, y) {
      paste0(x, ",", y)
    })
  ),
  "]"
)


data_id_seq <- seq(nb_data)

set.seed(1234)
simulated_data <- lapply(data_id_seq, function(cond_idx) {
  data_id <- cond_idx
  random_noise <- matrix(rnorm(n1**2), n1)
  Sigma <- cor(t(random_noise))
  Sigma_c <- spectral_clipping(Sigma)
  P <- simulate_P(K, Sigma_c, sigma2 = 1)
  Z <- simulate_Z_from_P(P)
  W <- simulate_W(n2, rho)

  simulated_rho <- prop.table(table(W)) |>
    unname() |>
    as.vector()
  names(simulated_rho) <- paste0("rho[", seq(R), "]")
  simulated_pi <- prop.table(table(Z)) |>
    unname() |>
    as.vector()
  names(simulated_pi) <- paste0("pi[", seq(K), "]")
  simulated_meanpi <- simulated_pi
  names(simulated_meanpi) <- paste0("meanpi[", seq(K), "]")

  Y <- simulate_SBM_alpha_Z_W(alpha, Z, W)
  return(list(
    data_id = data_id,
    Y = Y,
    Z = Z,
    W = W,
    simulated_pi = simulated_pi,
    simulated_rho = simulated_rho,
    Sigma = Sigma_c
  ))
})

Y <- simulated_data[[1]][["Y"]]
Sigma <- simulated_data[[1]][["Sigma"]]

max_K <- 10
max_R <- 10
ICL_criterion <- compute_icl_MAP_laplace
emission <- "poisson"
init_Z <- NULL
init_W <- NULL
niter <- 100L
max_passes <- 10
niter_metropolis <- 1L
nmodels_keep <- 5L
priors_hyper_params_generator <- default_priors
rho <- 1
sigma2_fixed <- TRUE
known_alpha <- NULL
known_P <- NULL
known_W <- NULL
known_Z <- NULL
known_rho <- NULL
P_sampler <- sample_P_metropolis_trick_cpp_fast
minibatch <- TRUE
tol <- TOL
verbose <- getOption("latentcov.sbm.verbose", default = FALSE)
prefix <- ""
auto_save_path <- tempfile(pattern = "lbmcov_", fileext = ".Rds")
save_every_each_iter <- 100L

future::plan("multicore")

# Start by fitting at K=2, R=2
model_array <- array(list(), dim = c(max_K, max_R, nmodels_keep))
best_model_array <- array(list(), dim = c(max_K, max_R))
MAP_param_array <- array(list(), dim = c(max_K, max_R, nmodels_keep))
ICL_array <- array(NA, dim = c(max_K, max_R, nmodels_keep))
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
}) |>
  futurize::futurize(seed = TRUE)
MAP_param_array[k, r, ] <- lapply(model_array[k, r, ], function(draws) {
  list(
    Zfac = extract_MAP_draws(draws, variable = "Z"),
    Wfac = extract_MAP_draws(draws, variable = "W"),
    Zind = .one_hot(extract_MAP_draws(draws, variable = "Z"), k),
    Wind = .one_hot(extract_MAP_draws(draws, variable = "W"), r),
    P = matrix(extract_parameter_draws(draws, variable = "P"), ncol = k - 1)
  )
})
ICL_array[k, r, ] <- sapply(MAP_param_array[k, r, ], function(MAP_list) {
  Z <- MAP_list[["Zind"]]
  W <- MAP_list[["Wind"]]
  P <- matrix(MAP_list[["P"]], ncol = k - 1)
  compute_icl_MAP_laplace(
    Y = Y,
    Z = Z,
    W = W,
    P = P,
    Sigma = Sigma,
    sigma2 = 1,
    emission = "poisson",
    priors = priors_hyper_params_generator(
      K = ncol(Z),
      R = ncol(W),
      model = "latent",
      emission = emission
    )
  )
})

best_ICL_idx <- select_best_ICL(ICL_array)
cbind(c(row(best_ICL_idx)), c(col(best_ICL_idx)), c(best_ICL_idx))
# Beginning passes of split and merge
best_icl <- max(ICL_array, na.rm = TRUE)
continue_passes <- TRUE
continue_forward <- TRUE
continue_backward <- TRUE
pass_step <- 1L
while (continue_passes && pass_step < max_passes) {
  ## Forward split
  if (continue_forward) {
    ### TODO Improve there by parallelizing
    for (k in seq(2, max_K)) {
      for (r in seq(2, max_R)) {
        ####
        # for (split_method in c("clust", "P")) {
        #   #####
        #   switch(split_method,
        #     "clust" = {
        #       split_clust(Y, MAP_param_array[[k - 1, r - 1]])
        #     }
        #   )
        # }
        split_clust(Y, MAP_param_array[[k, r, 1]][["Zfac"]], k)
      }
    }
  }
  ## Backward split
  if (continue_backward) {
    ###
  }
}
