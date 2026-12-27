#' Coordinate-wise Optimization with LQA for Joint Modeling
#'
#' Implements a coordinate-wise optimization procedure for joint modeling of 
#' longitudinal and survival data with fused lasso penalties. The algorithm 
#' alternates between parameter blocks (gamma, eta, phi) and uses Local Quadratic 
#' Approximation (LQA) to handle the non-differentiable fused lasso penalty.
#'
#' @param data.surv Survival dataset with columns: surv.Left, surv.Right, 
#'                  surv.AGE, surv.APOE4, surv.PTEDUCAT, surv.PTGENDER
#' @param data.long Longitudinal dataset in long format with columns: id, tau, Y1-Y7
#' @param gamma_init Initial time-fixed coefficients (length 4)
#' @param eta_init Initial time-varying coefficients (q × k matrix)
#' @param phi_init Initial baseline hazard parameters (length m+1)
#' @param tau_list List of individual-specific observation times
#' @param m Degree of Bernstein polynomials
#' @param lambda1 Tuning parameter for fused lasso penalty
#' @param lambda2 Tuning parameter for ridge penalty
#' @param penalty Penalty type: "fused" (default)
#' @param max_iter Maximum number of iterations (default = 100)
#' @param tol Convergence tolerance (default = 1e-3)
#'
#' @return List containing estimated parameters (gamma, eta, phi), 
#'         log-likelihood values, and number of iterations
#' @export
#'
#' @examples
#' \dontrun{
#' # Load preprocessed ADNI data
#' data.surv <- read.csv("survival_MCI_7.csv")
#' data.long <- read.csv("long_MCI_7.csv")
#' 
#' # Extract individual observation times
#' tau_list <- extract_individual_data(data.long)$tau_list
#' Y_list <- extract_individual_data(data.long)$Y_list
#' 
#' # Set model parameters
#' m <- 3  # degree of Bernstein polynomials
#' q <- 7  # number of longitudinal outcomes
#' k <- 7  # number of observation times
#' 
#' # Initialize parameters
#' phi_init <- c(0.01, 0.02, 0.03, 0.04)
#' gamma_init <- c(0.5, -0.3)  
#' eta_init <- matrix(0.001, nrow = q, ncol = k)  
#' 
#' # Set tuning parameters
#' lambda1 <- 2  # fused lasso penalty
#' lambda2 <- 2  # ridge penalty
#' 
#' # Run optimization
#' result <- PIRLS_complete_nlm_app(
#'   data.surv = data.surv,
#'   data.long = data.long,
#'   gamma_init = gamma_init,
#'   eta_init = eta_init,
#'   phi_init = phi_init,
#'   tau_list = tau_list,
#'   m = m,
#'   lambda1 = lambda1,
#'   lambda2 = lambda2,
#'   max_iter = 100,
#'   tol = 1e-3
#' )

source("Core_Functions/bern.R")
source("Core_Functions/loglik.R")
source("Core_Functions/penalty_function.R")
source("Core_Functions/penalty_function_weighted.R")
source("Core_Functions/score_function.R")
source("Core_Functions/hessian_function.R")


objective_function_eta_app <- function(
    eta_vec,
    gamma,
    phi,
    A_lambda,
    q,
    k,
    data.surv,
    data.long,
    tau_list,
    Y_list,
    m
){
  if(length(eta_vec) != q * k){
    stop("Length of eta_vec does not equal q * k.")
  }
  eta <- matrix(
    eta_vec,
    nrow = q,
    ncol = k,
    byrow = TRUE
  )
  loglik <- compute_loglik_individual(
    data.surv = data.surv,
    data.long = data.long,
    gamma = gamma,
    eta = eta,
    phi = phi,
    tau_list = tau_list,
    Y_list = Y_list,
    m = m
  )
  if(!is.finite(loglik)){
    return(1e12)
  }
  penalty <- 0.5 * as.numeric(
    t(eta_vec) %*% A_lambda %*% eta_vec
  )
  
  if(!is.finite(penalty)){
    return(1e12)
  }
  objective <- -loglik + penalty
  
  if(!is.finite(objective)){
    return(1e12)
  }
  
  return(objective)
}

objective_function_gamma_app <- function(
    gamma,
    eta,
    phi,
    data.surv,
    data.long,
    tau_list,
    Y_list,
    m
){
  
  loglik <- compute_loglik_individual(
    data.surv = data.surv,
    data.long = data.long,
    gamma = gamma,
    eta = eta,
    phi = phi,
    tau_list = tau_list,
    Y_list = Y_list,
    m = m
  )
  
  if(!is.finite(loglik)){
    return(1e12)
  }
  
  return(-loglik)
}

objective_function_psi_app <- function(
    psi,
    gamma,
    eta,
    data.surv,
    data.long,
    tau_list,
    Y_list,
    m
){
  phi <- psi_to_phi(psi)
  
  if(any(!is.finite(phi)) || any(phi <= 0)){
    return(1e12)
  }
  loglik <- compute_loglik_individual(
    data.surv = data.surv,
    data.long = data.long,
    gamma = gamma,
    eta = eta,
    phi = phi,
    tau_list = tau_list,
    Y_list = Y_list,
    m = m
  )
  
  if(!is.finite(loglik)){
    return(1e12)
  }
  
  return(-loglik)
}

PIRLS_complete_nlm_app <- function(
    data.surv,
    data.long,
    gamma_init,
    eta_init,
    phi_init,
    tau_list,
    Y_list,
    m,
    lambda1,
    lambda2,
    penalty = "fused",
    max_iter = 100,
    tol = 1e-3
){
  
  gamma <- gamma_init
  eta <- eta_init
  phi <- phi_init
  
  psi <- phi_to_psi(phi_init)
  
  loglik_history <- numeric(max_iter)
  gamma_history <- vector("list", max_iter)
  eta_history <- vector("list", max_iter)
  phi_history <- vector("list", max_iter)
  frozen_eta <- matrix(
    FALSE,
    nrow = nrow(eta),
    ncol = ncol(eta)
  )
  
  for(iter in 1:max_iter){
    
    opt_phi <- nlm(
      f = objective_function_psi_app,
      p = psi,
      gamma = gamma,
      eta = eta,
      data.surv = data.surv,
      data.long = data.long,
      tau_list = tau_list,
      Y_list = Y_list,
      m = m,
      iterlim = 30,
      steptol = 1e-4
    )
    
    psi_new <- opt_phi$estimate
    phi_new <- psi_to_phi(psi_new)
    
    opt_gamma <- nlm(
      f = objective_function_gamma_app,
      p = gamma,
      eta = eta,
      phi = phi_new,
      data.surv = data.surv,
      data.long = data.long,
      tau_list = tau_list,
      Y_list = Y_list,
      m = m,
      iterlim = 30,
      stepmax = 0.2,
      steptol = 1e-4
    )
    
    gamma_new <- opt_gamma$estimate
    
    penalty_info <- approx_penalty(
      eta,
      lambda1,
      lambda2
    )
    
    A_lambda <- penalty_info$A_lambda
    
    initial_eta_vec <- as.vector(t(eta))
    
    active_indices <- seq_along(initial_eta_vec)
    
    
    masked_objective_active <- function(eta_active){
      
      eta_full <- numeric(length(initial_eta_vec))
      
      eta_full[active_indices] <- eta_active
      
      eta_full[frozen_eta] <- 0
      
      objective_function_eta_app(
        eta_vec = eta_full,
        gamma = gamma_new,
        phi = phi_new,
        A_lambda = A_lambda,
        q = nrow(eta),
        k = ncol(eta),
        data.surv = data.surv,
        data.long = data.long,
        tau_list = tau_list,
        Y_list = Y_list,
        m = m
      )
    }
    
    opt_eta_active <- nlm(
      f = masked_objective_active,
      p = initial_eta_vec[active_indices],
      iterlim = 30,
      stepmax = 2,
      steptol = 1e-4
    )
    
    eta_new_vec <- numeric(length(initial_eta_vec))
    
    eta_new_vec[active_indices] <- opt_eta_active$estimate
    
    eta_new_vec[frozen_eta] <- 0
    
    eta_new <- matrix(
      eta_new_vec,
      nrow = nrow(eta),
      ncol = ncol(eta),
      byrow = TRUE
    )
    
    current_loglik <- compute_loglik_individual(
      data.surv,
      data.long,
      gamma_new,
      eta_new,
      phi_new,
      tau_list,
      Y_list,
      m
    )
    
    loglik_history[iter] <- current_loglik
    gamma_diff <- max(
      abs(gamma_new - gamma)
    )
    
    eta_diff <- max(
      abs(eta_new - eta)
    )
    
    phi_diff <- max(
      abs(phi_new - phi)
    )
    gamma_history[[iter]] <- gamma_new
    eta_history[[iter]] <- eta_new
    phi_history[[iter]] <- phi_new
    
    gamma <- gamma_new
    eta <- eta_new
    phi <- phi_new
    psi <- psi_new
    
    if(iter > 1){
      
      relative_loglik_change <-
        abs(
          current_loglik -
            loglik_history[iter - 1]
        ) /
        max(
          1,
          abs(loglik_history[iter - 1])
        )
      
    } else {
      
      relative_loglik_change <- Inf
    }
    
    
    if(
      max(gamma_diff, eta_diff, phi_diff) < tol &&
      relative_loglik_change < tol
    ){
      cat(
        "\n*** Converged at iteration",
        iter,
        "***\n"
      )
      break
    }
  }
  
  return(
    list(
      gamma = gamma,
      eta = eta,
      phi = phi,
      
      loglik = tail(
        loglik_history[
          is.finite(loglik_history)
        ],
        1
      ),
      
      loglik_history =
        loglik_history[1:iter],
      
      gamma_history =
        gamma_history[1:iter],
      
      eta_history =
        eta_history[1:iter],
      
      phi_history =
        phi_history[1:iter],
      
      n_iter = iter
    )
  )
}

tau_list <- extract_individual_data(data.long)$tau_list
Y_list <- extract_individual_data(data.long)$Y_list


m <- 3  
q <- 30
k_max <- max(sapply(tau_list, length))
k <- 7
tau_min <- min(data.long$tau)
tau_max <- max(data.surv$Right[is.finite(data.surv$Right)])
eta_init <- matrix(0, nrow=q, ncol=k)

for(j in 1:q){
  
  cat("Estimating variable:", j,"\n")
  
  formula_j <- as.formula(
    paste0(
      "Surv(start, stop, status) ~ Y",j
    )
  )
  
  fit_j <- coxph(
    formula_j,
    data = data.tdc
  )
  
  coef_j <- coef(fit_j)
  
  
  eta_init[j,] <- rep(
    coef_j,
    k
  )
}


rownames(eta_init) <- paste0("Y",1:q)
colnames(eta_init) <- paste0("time",1:k)


eta_init <- 0.3 * eta_init
phi_init <- c(0.01, 0.02, 0.03, 0.04)
psi_init <- phi_to_psi(phi_init)
gamma_init <- c(0.5,-0.3)
eta_init <- alpha
lambda1 <- 5
lambda2 <- 5
appresult_nlm <- PIRLS_complete_nlm_app(
  data.surv = data.surv,
  data.long = data.long,
  gamma_init = gamma_init,
  eta_init = eta_init,
  phi_init = phi_init,
  tau_list = tau_list,
  Y_list = Y_list,
  m = m,
  lambda1 = lambda1,
  lambda2 = lambda2,
  penalty = "fused",
  max_iter = 50,
  tol = 1e-3
)
nopen <- appresult_nlm
lasso <- appresult_nlm
fused_lasso <- appresult_nlm

result1 <- appresult_nlm

