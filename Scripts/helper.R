
# Helper function to manually build a valid "fitdist" object
make_manual_fitdist <- function(data, distname, estimate, 
                                discrete = FALSE, fix.arg = NULL) {
  # Ensure estimate is a named numeric vector matching the distribution's d/p/q functions
  stopifnot(is.numeric(estimate), !is.null(names(estimate)))
  
  # Calculate log-likelihood using the distribution's density function (e.g., dweibull)
  ddist_fn <- match.fun(paste0("d", distname))
  dens_args <- c(list(x = data, log = TRUE), as.list(estimate), fix.arg)
  loglik <- sum(do.call(ddist_fn, dens_args))
  
  n <- length(data)
  k <- length(estimate)
  
  obj <- list(
    estimate = estimate,
    method   = "manual",
    sd       = rep(NA_real_, k),
    cor      = matrix(NA_real_, k, k),
    vcov     = matrix(NA_real_, k, k),
    loglik   = loglik,
    aic      = -2 * loglik + 2 * k,
    bic      = -2 * loglik + log(n) * k,
    n        = n,
    data     = data,
    distname = distname,
    fix.arg  = fix.arg,
    fix.arg.fun = NULL,
    discrete = discrete,
    dots     = NULL,
    weights  = NULL
  )
  
  class(obj) <- "fitdist"
  return(obj)
}
