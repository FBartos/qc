### this file contains common stan functions ###
### stan control functions ----

#' @title Stan control settings
#'
#' @description Set values for Stan's HMC sampler.
#'
#' @param adapt_delta tuning parameter of HMC.
#' Defaults to \code{0.80}.
#' @param max_treedepth tuning parameter of HMC.
#' Defaults to \code{15}.
#'
#'
#' @return \code{set_control} returns a list of control settings.
#'
#' @export set_control
#' @name stan_control
#' @aliases set_control
NULL

#' @rdname stan_control
set_control             <- function(adapt_delta = 0.80, max_treedepth = 15){

  BayesTools::check_real(adapt_delta, "adapt_delta", lower = 0, upper = 1)
  BayesTools::check_int(max_treedepth, "max_treedepth", lower = 1)

  control <- list(
    adapt_delta     = adapt_delta,
    max_treedepth   = max_treedepth
  )

  return(control)

}

.stan_check_and_list_fit_settings  <- function(chains, warmup, iter, thin, parallel, cores, silent, seed, control, check_mins = list(chains = 1, warmup = 50, iter = 50, thin = 1), call = ""){

  BayesTools::check_int(chains, "chains",  lower = check_mins[["chains"]],  call = call)
  BayesTools::check_int(warmup, "warmup",  lower = check_mins[["warmup"]],  call = call)
  BayesTools::check_int(iter,   "iter",    lower = max(check_mins[["iter"]], warmup + 1), call = call)
  BayesTools::check_int(thin,   "thin",    lower = check_mins[["thin"]],    call = call)
  BayesTools::check_list(control, "control", check_names = c("adapt_delta", "max_treedepth"))

  BayesTools::check_bool(parallel, "parallel",                call = call)
  BayesTools::check_int(cores,     "cores", lower = 1,        call = call)
  BayesTools::check_bool(silent,   "silent",                  call = call)
  BayesTools::check_int(seed,      "seed", allow_NULL = TRUE, call = call)

  if(!parallel){
    cores <- 1
  }else if(cores > qc.get_option("max_cores")){
    cores <- qc.get_option("max_cores")
  }

  if(is.null(control[["adapt_delta"]])){
    control[["adapt_delta"]] <- 0.80
  }else{
    BayesTools::check_real(control[["adapt_delta"]], "adapt_delta", lower = 0, upper = 1)
  }
  if(is.null(control[["max_treedepth"]])){
    control[["max_treedepth"]] <- 15
  }else{
    BayesTools::check_int(control[["max_treedepth"]], "max_treedepth", lower = 1)
  }
  return(invisible(list(
    chains   = chains,
    warmup   = warmup,
    iter     = iter,
    thin     = thin,
    parallel = parallel,
    cores    = cores,
    silent   = silent,
    adapt_delta     = control[["adapt_delta"]],
    max_treedepth   = control[["max_treedepth"]],
    seed     = seed
  )))
}

### stan prior functions ----
# transforms BayesTools priors into pre-compiled stan code
.stan_distribution            <- function(parameter, prior, sample_priors){

  out <- list()

  # special handling of the Jeffreys priors pseudo-distributions
  if(parameter %in% c("mu", "sigma") && identical(prior, paste0("Jeffreys_", parameter))){

    if (sample_priors)
      stop("Improper prior distributions cannot be sampled from with `sample_priors = TRUE`")

    out[[paste0("estimate_", parameter)]]  <- 1
    out[[paste0("fixed_",    parameter)]]  <- numeric()

    out[[paste0("prior_type_", parameter)]] <- switch(
      prior,
      "Jeffreys_mu"     = 98,
      "Jeffreys_sigma"  = 99
    )

    out[[paste0("bounds_", parameter)]]      <- switch(
      prior,
      "Jeffreys_mu"     = c(999, 999),
      "Jeffreys_sigma"  = c(0,   999)
    )
    out[[paste0("bounds_type_", parameter)]] <- switch(
      prior,
      "Jeffreys_mu"     = c(0, 0),
      "Jeffreys_sigma"  = c(1, 0)
    )

    out[[paste0("prior_parameters_", parameter)]] <- c(999, 999, 999)

    return(out)
  }

  # conjugate components of joint priors (see .stan_prior_map)
  if(inherits(prior, "qc_stan_prior")){

    if (sample_priors && !prior$proper)
      stop("Improper prior distributions cannot be sampled from with `sample_priors = TRUE`")

    out[[paste0("estimate_", parameter)]]         <- 1
    out[[paste0("fixed_",    parameter)]]         <- numeric()
    out[[paste0("prior_type_", parameter)]]       <- prior$type
    out[[paste0("bounds_", parameter)]]           <- prior$bounds
    out[[paste0("bounds_type_", parameter)]]      <- prior$bounds_type
    out[[paste0("prior_parameters_", parameter)]] <- prior$parameters

    return(out)
  }

  if (parameter == "nu") {
    if (is.prior.point(prior)) {
      nu <- prior$parameters$location
      if (!is.finite(nu) || nu <= 2)
        stop("Fixed Student-t degrees of freedom must be finite and greater than 2.", call. = FALSE)
    } else if (is.prior.simple(prior)) {
      prior$truncation$lower <- max(0, prior$truncation$lower)
      if (prior$truncation$upper <= prior$truncation$lower)
        stop("The prior for nu - 2 must have positive support.", call. = FALSE)
    }
  }

  if (parameter == "sigma") {
    if (is.prior.point(prior)) {
      sigma <- prior$parameters$location
      if (!is.finite(sigma) || sigma <= 0)
        stop("A fixed sigma must be finite and positive.", call. = FALSE)
    } else if (is.prior.simple(prior)) {
      prior <- .positive_sigma_prior(prior)
    }
  }

  out[[paste0("prior_type_", parameter)]] <- switch(
    prior[["distribution"]],
    "point"           = 0,
    "normal"          = 1,
    "lognormal"       = 2,
    "t"               = 4,
    "gamma"           = 5,
    "invgamma"        = 6,
    "uniform"         = 7,
    "beta"            = 8,
    "exp"             = 9
  )

  if(is.prior.point(prior)){
    # point priors
    out[[paste0("estimate_", parameter)]]    <- 0
    out[[paste0("fixed_", parameter)]]       <- as.array(prior$parameters[["location"]])

    out[[paste0("bounds_", parameter)]]      <- numeric()
    out[[paste0("bounds_type_", parameter)]] <- numeric()

    out[[paste0("prior_parameters_", parameter)]] <- numeric()

  }else if(is.prior.simple(prior)){
    # non-point priors
    out[[paste0("estimate_", parameter)]]  <- 1
    out[[paste0("fixed_",    parameter)]]  <- numeric()

    out[[paste0("bounds_", parameter)]] <- c(
      if(is.infinite(prior$truncation[["lower"]])) 999 else prior$truncation[["lower"]],
      if(is.infinite(prior$truncation[["upper"]])) 999 else prior$truncation[["upper"]]
    )

    out[[paste0("bounds_type_", parameter)]] <- c(
      if(is.infinite(prior$truncation[["lower"]])) 0 else 1,
      if(is.infinite(prior$truncation[["upper"]])) 0 else 1
    )

    out[[paste0("prior_parameters_", parameter)]] <- .stan_distribution_parameters(prior)

  }else{
    stop("Other prior distributions are not implemented for stan.")
  }

  return(out)
}
# conjugate N(mu0, sigma^2 / k0) prior for mu given sigma
.stan_conditional_mu_prior    <- function(mu0, k0){
  structure(list(
    type        = 10,
    parameters  = c(mu0, k0, 999),
    bounds      = c(999, 999),
    bounds_type = c(0, 0),
    proper      = k0 > 0
  ), class = "qc_stan_prior")
}
# conjugate sigma^(-power) * exp(-beta0 / sigma^2) prior for sigma
.stan_conjugate_sigma_prior   <- function(power, beta0){
  structure(list(
    type        = 11,
    parameters  = c(power, beta0, 999),
    bounds      = c(0, 999),
    bounds_type = c(1, 0),
    proper      = power > 1 && beta0 > 0
  ), class = "qc_stan_prior")
}
.stan_distribution_parameters <- function(prior){

  # a vector of length three always needs to be passed - filling the redundant values with 999
  prior_parameters <- rep(999, 3)

  if(prior[["distribution"]] == "normal"){
    prior_parameters[1] <- prior$parameters[["mean"]]
    prior_parameters[2] <- prior$parameters[["sd"]]
  }else if(prior[["distribution"]] == "lognormal"){
    prior_parameters[1] <- prior$parameters[["meanlog"]]
    prior_parameters[2] <- prior$parameters[["sdlog"]]
  }else if(prior[["distribution"]] == "t"){
    prior_parameters[1] <- prior$parameters[["df"]]
    prior_parameters[2] <- prior$parameters[["location"]]
    prior_parameters[3] <- prior$parameters[["scale"]]
  }else if(prior[["distribution"]] == "gamma"){
    prior_parameters[1] <- prior$parameters[["shape"]]
    prior_parameters[2] <- prior$parameters[["rate"]]
  }else if(prior[["distribution"]] == "invgamma"){
    prior_parameters[1] <- prior$parameters[["shape"]]
    prior_parameters[2] <- prior$parameters[["scale"]]
  }else if(prior[["distribution"]] == "uniform"){
    prior_parameters[1] <- prior$parameters[["a"]]
    prior_parameters[2] <- prior$parameters[["b"]]
  }else if(prior[["distribution"]] == "beta"){
    prior_parameters[1] <- prior$parameters[["alpha"]]
    prior_parameters[2] <- prior$parameters[["beta"]]
  }else if(prior[["distribution"]] == "exp"){
    prior_parameters[1] <- prior$parameters[["rate"]]
  }

  return(prior_parameters)
}
