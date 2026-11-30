#' @importFrom stats lm glm poisson binomial vcov pnorm rnorm rmultinom optim setNames sd formula terms
#' @importFrom dplyr %>% filter mutate group_by arrange summarize left_join ungroup bind_rows select any_of
#' @importFrom numDeriv hessian grad jacobian
#' @importFrom survival coxph
#' @importFrom utils globalVariables
NULL

utils::globalVariables(c(
  "modelm", "order", "para_id", "SSR", "model_id",
  "MSE_CV_value", "extrapo", "bestmodel", "betahat",
  "se_bootstrap", "AIC", "BIC", "ic", "delta_ic", "weight",
  "se_asymptotic", "se_beta", "has_asy", "has_boot", "model",
  "formula", "extrapo"
))

Spectral_multi <- function(MisMatrix, zeta){
  r <- eigen(MisMatrix)
  new_matrix <- r$vectors %*% (diag(r$values))^zeta %*% solve(r$vectors)
  return(new_matrix)
}


MCoperator <- function(MisMatrix, zeta, x, start0 = TRUE){
  MisMatrix_current <- Spectral_multi(MisMatrix, zeta)
  if (start0) {x <- x + 1}
  xnew <- sapply (x, FUN = function(xi){
    return(which(rmultinom(1, 1, prob = MisMatrix_current[xi, ]) == 1))
  })
  if (start0) {xnew <- xnew - 1}
  return(xnew)
}


get_MSE_CV_step <- function(M, ZZ_sub, est, nfold, stepsize, mfold = nfold %/% 3 ){
  folds  <- cut(seq(1, M), breaks = nfold, labels = FALSE)
  ZZ_sub <- data.frame(ZZ_sub)
  est    <- data.frame(est)
  MSE_CV <- NULL

  for (foldtest in 1:mfold){
    testdata_X  <- ZZ_sub[folds %in% 1:foldtest,]
    traindata_X <- ZZ_sub[folds %in% (foldtest+stepsize):nfold,]
    test_est    <- est[folds %in% 1:foldtest,]
    train_est   <- est[folds %in% (foldtest+stepsize):nfold,]

    traindata_X <- as.matrix(traindata_X)
    train_est   <- as.matrix(train_est)

    beta_model <- as.vector(solve(t(traindata_X) %*% traindata_X, tol = 1e-200) %*% t(traindata_X) %*% train_est)
    est_hat_i  <-  t(t(testdata_X)) %*%  beta_model

    ## Calculating SSR
    MSE_CV <- c(MSE_CV, mean((test_est - est_hat_i)^2) )
  }

  MSE_CV_mean <- mean(MSE_CV)

  return(MSE_CV_mean)
}


Summarize_Results <- function(results, M, extrapolation = "all"){
  ## Best subset model
  results_bestsubset <- results %>%
    dplyr::filter(!modelm == 0)  %>%
    dplyr::mutate(
      modelm = as.character(modelm),
      order  = as.character(order)
    ) %>%
    dplyr::group_by(para_id, modelm) %>%
    dplyr::filter(SSR == min(SSR)) %>%
    dplyr::slice(1) %>%
    dplyr::mutate(
      bestmodel = model_id,
      model_id  = paste("best of m=", modelm),
      bestorder = NA,
      AIC       = NA,
      BIC       = NA,
      extrapo   = paste0("best subset of m=", modelm)
    )

  ## Optimal CV Methods
  results_bestorder <-  results_bestsubset  %>%
    dplyr::group_by(para_id) %>%
    dplyr::filter(MSE_CV_value == min(MSE_CV_value)) %>%
    dplyr::slice(1) %>%
    dplyr::mutate(
      bestorder = order,
      model_id  = "optimal m",
      order     = "CV optimal",
      extrapo   = paste0("CV optimal m")
    )

  ## AIC Methods
  results_AIC <-  results_bestsubset  %>%
    dplyr::group_by(para_id) %>%
    dplyr::mutate(AIC = M * log(SSR / M) +2 * (as.numeric(modelm) + 2)) %>%
    dplyr::filter(AIC == min(AIC)) %>%
    dplyr::slice(1) %>%
    dplyr::mutate(
      bestorder = order,
      model_id  = "optimal order",
      order     = "AIC-chosen order",
      extrapo   = paste0("AIC-chosen order")
    )

  ## BIC Methods
  results_BIC <-  results_bestsubset  %>%
    dplyr::group_by(para_id) %>%
    dplyr::mutate(BIC =  M * log(SSR / M) + log(M) * (as.numeric(modelm) + 2)) %>%
    dplyr::filter(BIC == min(BIC)) %>%
    dplyr::slice(1) %>%
    dplyr::mutate(
      bestorder = order,
      model_id  = "optimal order",
      order     = "BIC-chosen order",
      extrapo   = paste0("BIC-chosen order")
    )

  return(rbind(results_bestsubset, results_bestorder, results_AIC, results_BIC))
}


sim <- function(df, L_eps = NULL, PI = NULL, zeta){
  w  <- df[, -1, drop = FALSE]
  n  <- dim(w)[1]
  p  <- dim(w)[2]
  p1 <- 0


  if(!is.null(L_eps)){
    p1 <- ncol(L_eps)
    Z  <- matrix(rnorm(n * p1, 0, 1), nrow = n, ncol = p1)
    conti_noise <- Z %*% L_eps
    scale_noise <- sqrt(zeta) * conti_noise

    for(j in 1:p1){
      w[[j]] <- w[[j]] + scale_noise[, j]
    }
  }

  if(!is.null(PI)){
    if(is.matrix(PI)) PI <- list(PI)
    p2 <- p - p1

    for(k in 1:p2){
      pi_mat <- PI[[k]]
      w[, p1 + k] <- MCoperator(
        MisMatrix = pi_mat,
        zeta      = zeta,
        x         = w[, p1 + k],
        start0    = TRUE
      )
    }
  }
  w <- cbind(df[, 1, drop = FALSE], w)
  return(w)
}


fit_model <- function(formula, df, model){

  if(model == "LM"){
    fit <- stats::lm(formula, data = df)
    return(fit)
  } else if(model == "GLM"){
    fit <- stats::glm(formula, data = df, family = binomial(link = "logit"))
    return(fit)
  } else if(model == "Poisson"){
    fit <- stats::glm(formula, data = df, family = poisson(link = "log"))
    return(fit)
  } else if(model == "Cox"){
    fit <- survival::coxph(formula, data = df)
    return(fit)
  }
}


ext <- function(q, M, zeta, beta_zeta, nfold, CVstep, CVmfold){
  l  <- rep(list(0:1), q)
  p  <- ncol(beta_zeta)
  EX <- expand.grid(l, KEEP.OUT.ATTRS = FALSE)
  EX <- cbind(1, EX)

  knots <- (1:M)/M * zeta

  Fullmodel_index <- 2^(0:q)
  modelorder <- cut(1:2^q, breaks = Fullmodel_index, labels = 0:(q-1), include.lowest = FALSE, right = FALSE)
  modelorder <- factor(modelorder, levels = 0:q, labels = 0:q)
  modelorder[length(modelorder)] <- q

  ZZ <- t(sapply(knots, FUN = function(x) x^(0:q)))
  dec_vec <- (-1)^(0:q)

  betahat_collect     <- NULL
  EX_model_id_collect <- NULL
  para_index_collect  <- NULL
  poly_order_collect  <- NULL
  MSE_CV_value        <- NULL
  SSR                 <- NULL

  for(j in 1:p){
    for(perm_idx in 1:(dim(EX)[1])){
      sub_idx     <- as.logical(EX[perm_idx, ])
      ZZ_sub      <- ZZ[, sub_idx, drop = FALSE]
      dec_vec_sub <- dec_vec[sub_idx]

      est <- beta_zeta[, j]

      beta_model   <- as.vector(solve(t(ZZ_sub) %*% ZZ_sub) %*% t(ZZ_sub) %*% est)
      betahat_poly <- sum(beta_model * dec_vec_sub)

      ## Get CV matrix
      cv_val <- get_MSE_CV_step(M, ZZ_sub, est, nfold, CVstep, CVmfold)

      ## Calculate SSR
      ssr_val <- sum((est - ZZ_sub %*% t(t(beta_model)))^2)

      betahat_collect     <- c(betahat_collect, betahat_poly)
      EX_model_id_collect <- c(EX_model_id_collect, perm_idx)
      para_index_collect  <- c(para_index_collect, j)
      poly_order_collect  <- c(poly_order_collect, modelorder[perm_idx])
      MSE_CV_value        <- c(MSE_CV_value, cv_val)
      SSR                 <- c(SSR, ssr_val)
    }
  }

  raw_results <- data.frame(
    betahat      = betahat_collect,
    model_id     = EX_model_id_collect,
    para_id      = para_index_collect,
    order        = as.numeric(poly_order_collect - 1),
    SSR          = SSR,
    MSE_CV_value = MSE_CV_value,
    modelm       = rep(rowSums(EX) - 1, p)
  )
  return(raw_results)
}


asy_se <- function(df, D, q, M, zeta){
  Sm <- df$bestmodel

  l  <- rep(list(0:1), q)
  EX <- expand.grid(l, KEEP.OUT.ATTRS = FALSE)
  EX <- as.matrix(cbind(1, EX))

  knots   <- (1: M)/M * zeta
  ZZ      <- t(sapply(knots, FUN = function(x) x^(0:q)))
  dec_vec <- (-1)^(0:q)

  n_params <- ncol(D)
  asymp_se <- numeric(n_params)

  for (j in 1: n_params) {
    sm_j <- Sm[j]
    para_idx <- df$para_id[j]

    sub_idx  <- as.logical(EX[sm_j, ])
    Z_Sm     <- ZZ[, sub_idx, drop = FALSE]
    one_Sm   <- dec_vec[sub_idx]

    A        <- matrix(one_Sm, nrow = 1) %*% solve(t(Z_Sm) %*% Z_Sm, tol = 1e-200) %*% t(Z_Sm)
    DZ_j     <- D[, para_idx]
    var_j    <- sum(A^2 * DZ_j)

    asymp_se[j] <- sqrt(var_j)
  }

  return(asymp_se)
}


calc_generic_score_matrix <- function(y, W, theta, g) {
  vector_loss_fn <- function(b) {
    res <- g(y, W, b)
    if (length(res) == 1) {
      res <- sapply(1:nrow(W), function(i) g(y[i], W[i, , drop = FALSE], b))
    }
    return(res)
  }
  psi_mat <- numDeriv::jacobian(vector_loss_fn, theta)
  return(psi_mat)
}

#' Grid-wise Estimation for GSIMEX
#'
#' Computes coefficient estimates at each SIMEX grid point by minimizing the user-specified loss function.
#' When standard error estimation in enabled, the function also calculates the corresponding asymptotic
#' sandwich variance estimates.
#'
#' @param data A data frame containing response and covariates.
#' @param zeta Grid parameter for SIMEX extrapolation.
#' @param M Number of SIMEX grid evaluations.
#' @param sigma_epsilon Covariance matrix for continuous measurement error, or NULL.
#' @param PI Transition probability matrix or list of matrices for misclassification, or NULL.
#' @param g Loss function for M-estimation.
#' @param se Logical. If TRUE (default), computes asymptotic sandwich standard errors at each grid point. If FALSE, returns point estimates only for faster execution.
#'
#' @return A list containing \code{beta_zeta} matrix and (if \code{se = TRUE}) \code{var_beta_zeta} matrix.
#' @export
opt_est <- function(data, zeta, M, sigma_epsilon = NULL, PI = NULL, g, se = TRUE){
  knots <- 1: M / M * zeta
  n <- dim(data)[1]
  p <- dim(data)[2] - 1

  if(!is.null(sigma_epsilon)){
    L_eps <- tryCatch({
      t(chol(sigma_epsilon))
    }, error = function(e){
      eig     <- eigen(sigma_epsilon)
      eig_val <- pmax(eig$values, 0)
      eig$vectors %*% diag(sqrt(eig_val)) %*% t(eig$vectors)
    })
  } else {
    L_eps <- NULL
  }

  beta_zeta     <- matrix(0, nrow = M, ncol = p)
  var_beta_zeta <- if(se) matrix(0, nrow = M, ncol = p) else NULL

  init_par <- rep(0, p)

  for(j in 1: M){
    W <- sim(data, L_eps = L_eps, PI = PI, zeta = knots[j])

    y <- W[, 1]
    W <- as.matrix(W[, -1])

    obj <- function(beta){
      output = g(y, W, beta)
      return(output)
    }

    beta_zeta_j <- optim(
      par    = init_par,
      fn     = obj,
      method = "BFGS"
    )$par

    init_par       <- beta_zeta_j
    beta_zeta[j, ] <- beta_zeta_j

    if(se){
      H_mat <- numDeriv::hessian(obj, beta_zeta_j) / n
      J_inv <- solve(H_mat)

      psi_mat <- calc_generic_score_matrix(y, W, beta_zeta_j, g)
      I_mat   <- (t(psi_mat) %*% psi_mat) / n

      var_beta_zeta[j, ] <- diag((1 / n) * (J_inv %*% I_mat %*% J_inv))
    }
  }

  colnames(beta_zeta) <- colnames(data)[-1]
  if(se) colnames(var_beta_zeta) <- colnames(data)[-1]

  res <- list(beta_zeta = beta_zeta)
  if(se) res$var_beta_zeta <- var_beta_zeta

  return(res)
}

#' Generalized SIMEX Estimation with a User-Specified Loss Function
#'
#' Performs Generalized SIMEX (GSIMEX) estimation based on a user-specified loss function.
#' The function uses M-estimation to obtain coefficient estimates at each SIMEX grid point and calculates asymptotic
#' standard errors using the sandwich variance estimator.
#'
#' @param data A data frame containing the response variable in the first column and covariates in remaining columns.
#' @param sigma_epsilon Covariance matrix for continuous measurement error, or NULL.
#' @param PI Transition probability matrix or list of matrices for misclassification, or NULL.
#' @param g Loss function for M-estimation.
#' @param zeta Grid parameter for SIMEX extrapolation.
#' @param M Number of SIMEX grid evaluations.
#' @param maxq Maximum polynomial order for extrapolation. Default is 6.
#' @param m Fixed order for extrapolation model, or NULL.
#' @param crit Order selection criterion: "AIC", "BIC", "CV", "Avg_AIC", or "Avg_BIC".
#' @param threshold Numerical value for coefficient thresholding/shrinkage, or NULL.
#' @param nfold Number of folds for cross-validation. Default is 10.
#' @param CVstep Step size for cross-validation. Default is 2.
#' @param CVmfold Number of test folds in cross-validation. Default is 3.
#'
#' @return An object of class \code{GSIMEX}.
#' @export
GSIMEX_g <- function(data, sigma_epsilon = NULL, PI = NULL, g, zeta, M, maxq = 6, m = NULL,
                   crit = c("all", "AIC", "BIC", "CV", "Avg_AIC", "Avg_BIC"),
                   threshold = NULL, nfold = 10, CVstep = 2, CVmfold = 3){
  crit <- match.arg(crit)

  if(is.null(sigma_epsilon) && is.null(PI)){
    stop("At least one error parameter ('sigma_epsilon' or 'PI') must be provided.")
  }

  p_covariates <- dim(data)[2] - 1
  p_continuous <- if(!is.null(sigma_epsilon)) dim(sigma_epsilon)[1] else 0
  p_discrete   <- if(!is.null(PI)) (if (is.list(PI)) length(PI) else 1) else 0

  if(p_covariates != p_continuous + p_discrete){
    stop(sprintf(
      "Dimension mismatch: The number of covariates in 'data' (%d) does not match the
      total number of error parameters provided (sigma_epsilon: %d + PI: %d = %d).",
      p_covariates, p_continuous, p_discrete, p_continuous + p_discrete
    ))
  }

  opt <- opt_est(data, zeta, M, sigma_epsilon, PI, g, se = TRUE)
  beta_zeta <- opt$beta_zeta

  para_names <- colnames(beta_zeta)
  n <- dim(data)[1]
  p <- dim(beta_zeta)[2]
  if(is.null(para_names)) para_names <- paste0("beta_", 1:p)

  # Extrapolation
  results <- ext(q = maxq, M, zeta, beta_zeta, nfold, CVstep, CVmfold)

  summary_df <- Summarize_Results(results, M, extrapolation = "all") %>%
    dplyr::ungroup()

  summary_list <- split(summary_df, summary_df$extrapo)
  summary_list <- lapply(summary_list, function(sub_df) {
    sub_df$se_asymptotic <- asy_se(
      df   = sub_df,
      D    = opt$var_beta_zeta,
      q    = maxq,
      M    = M,
      zeta = zeta
    )
    return(sub_df)
  })
  summary_df <- do.call(rbind, summary_list)
  rownames(summary_df) <- NULL

  avg_row_list <- lapply(c("Avg_AIC", "Avg_BIC"), function(cr_type){
    k_penalty <- if(cr_type == "Avg_AIC") 2 else log(M)
    summary_df %>%
      dplyr::filter(grepl("^best subset of m=",extrapo)) %>%
      dplyr::group_by(para_id) %>%
      dplyr::mutate(
        ic       = M * log(SSR/M) + k_penalty * (as.numeric(modelm) + 2),
        delta_ic = ic - min(ic),
        weight   = exp(-0.5 * delta_ic)/sum(exp(-0.5 * delta_ic))
      ) %>%
      dplyr::summarize(
        betahat       = sum(weight * betahat),
        bestmodel     = bestmodel[which.max(weight)],
        se_asymptotic = if (all(is.na(se_asymptotic))) NA_real_ else sqrt(sum(weight * (se_asymptotic^2))),
        se_bootstrap  = NA_real_,
        .groups = 'drop'
      ) %>%
      dplyr::mutate(
        modelm  = paste0(ifelse(cr_type == "Avg_AIC", "AvgAIC(1-", "AvgBIC(1-"), maxq, ")"),
        extrapo = paste0(substring(cr_type, 5), "ModelAvg")
      ) %>%
      dplyr::arrange(para_id)
  })
  avg_df <- dplyr::bind_rows(avg_row_list)
  summary_df <- dplyr::bind_rows(summary_df, avg_df)

  if(crit == "all"){
    if(!is.null(threshold) && is.numeric(threshold) && threshold >0){
      zero_idx <- abs(beta_hat) < threshold
      summary_df$beta_hat[zero_idx] <- 0
      if("se_asymptotic" %in% names(summary_df)) summary_df$se_asymptotic[zero_idx] <- 0
    }

    res <- list(
      beta_hat      = NULL,
      select_m      = NULL,
      crit          = "all",
      model         = "M-estimation",
      threshold     = threshold,
      summary_df    = summary_df,
      raw_results   = results
    )
    class(res) <- "GSIMEX"
    return(res)
  }

  if(!is.null(m)){
    target_extrapo <- paste0("best subset of m=", m)
    crit <- NULL
    select_rows <- summary_df %>%
      dplyr::filter(extrapo == target_extrapo)
  } else if(crit %in% c("Avg_AIC", "Avg_BIC")){
    target_extrapo <- paste0(substring(crit, 5), "ModelAvg")
    select_rows <- summary_df %>%
      dplyr::filter(extrapo == target_extrapo)
  } else {
    target_extrapo <- switch(
      crit,
      "AIC" = "AIC-chosen order",
      "BIC" = "BIC-chosen order",
      "CV"  = "CV optimal m"
    )
    select_rows <- summary_df %>%
      dplyr::filter(extrapo == target_extrapo)
  }

  beta_hat <- stats::setNames(select_rows$betahat, para_names)
  select_m <- stats::setNames(select_rows$modelm, para_names)
  se_beta_asymptotic <- stats::setNames(select_rows$se_asymptotic, para_names)

  if(!is.null(threshold) && is.numeric(threshold) && threshold > 0){
    zero_idx <- abs(beta_hat) < threshold
    beta_hat[zero_idx] <- 0
    se_beta_asymptotic[zero_idx] <- 0
  }

  res <- list(
    beta_hat           = beta_hat,
    se_beta_asymptotic = se_beta_asymptotic,
    se_beta_bootstrap  = NULL,
    select_m           = select_m,
    crit               = crit,
    model              = "M-estimation",
    threshold          = threshold,
    summary_df         = summary_df,
    raw_results        = results
  )
  class(res) <- "GSIMEX"
  return(res)
}

#' @export
print.GSIMEX <- function(x, digits = 4, ...) {
  cat("\n Generalized SIMEX Fit\n")
  cat("--------------------------------------------------------\n")

  if (!is.null(x$model)) {
    cat("Model Family :", x$model, "\n")
  }

  crit_text <- if (is.null(x$crit) || x$crit == "all") {
    "All Criteria Evaluated (AIC, BIC, CV, Avg_AIC, Avg_BIC)"
  } else {
    x$crit
  }
  cat("Criterion    :", crit_text, "\n")

  if (!is.null(x$threshold) && x$threshold > 0) {
    cat("Threshold    :", x$threshold, "\n")
  }
  cat("--------------------------------------------------------\n")

  if (is.null(x$crit) || x$crit == "all") {
    cat("\nSelected Parameter Estimates (Summary snippet):\n")

    preview_df <- x$summary_df %>%
      dplyr::filter(grepl("AIC", extrapo) | grepl("BIC", extrapo) | grepl("CV", extrapo)) %>%
      dplyr::select(extrapo, para_id, betahat, any_of("se_asymptotic")) %>%
      as.data.frame()

    print(preview_df, digits = digits, row.names = FALSE)
    cat("\n[Note] Full results across all m=1..6 and criteria are stored in $summary_df.")
    cat("\n       Use summary(object) to display complete structured output.\n\n")

  } else {
    cat("\nCoefficients:\n")
    print(round(x$beta_hat, digits))

    if (!is.null(x$se_beta_asymptotic)) {
      cat("\nAsymptotic Std. Errors:\n")
      print(round(x$se_beta_asymptotic, digits))
    }

    if (!is.null(x$se_beta_bootstrap)) {
      cat("\nBootstrap Std. Errors:\n")
      print(round(x$se_beta_bootstrap, digits))
    }
    cat("\n")
  }

  invisible(x)
}

#' @export
summary.GSIMEX <- function(object, digits = 4, ...) {

  if (is.null(object$crit) || object$crit == "all") {
    df <- object$summary_df

    fixed_m_table <- df %>%
      dplyr::filter(grepl("^best subset of m=", extrapo)) %>%
      dplyr::select(extrapo, para_id, betahat, dplyr::any_of(c("se_asymptotic", "se_bootstrap")))

    criteria_table <- df %>%
      dplyr::filter(!grepl("^best subset of m=", extrapo)) %>%
      dplyr::select(extrapo, para_id, betahat, dplyr::any_of(c("se_asymptotic", "se_bootstrap")))

    coef_output <- list(
      fixed_orders   = fixed_m_table,
      criteria_chosen = criteria_table,
      full_table      = df
    )

  } else {
    est <- object$beta_hat
    se  <- object$se_beta_asymptotic %||% object$se_beta_bootstrap

    if (!is.null(se)) {
      z_val <- est / se
      p_val <- 2 * (1 - stats::pnorm(abs(z_val)))

      coef_matrix <- cbind(
        "Estimate"   = est,
        "Std. Error" = se,
        "z value"    = z_val,
        "Pr(>|z|)"   = p_val
      )
    } else {
      coef_matrix <- cbind("Estimate" = est)
    }

    coef_output <- coef_matrix
  }

  res <- list(
    call         = object$call,
    model        = object$model,
    crit         = object$crit,
    digits       = digits,
    coefficients = coef_output
  )

  class(res) <- "summary.GSIMEX"
  return(res)
}

#' @export
print.summary.GSIMEX <- function(x, ...) {
  digits <- x$digits %||% 4

  cat("\n========================================================\n")
  cat("        Generalized SIMEX (GSIMEX) Estimation Results         \n")
  cat("========================================================\n")

  if (!is.null(x$call)) {
    cat("Call:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  }

  cat("Model Family :", x$model %||% "LM", "\n")
  cat("Criterion    :", ifelse(is.null(x$crit) || x$crit == "all", "All Criteria Evaluated", x$crit), "\n")
  cat("--------------------------------------------------------\n\n")

  coefs <- x$coefficients

  if (is.list(coefs) && "fixed_orders" %in% names(coefs)) {
    cat("--- 1. Fixed Polynomial Orders (m = 1 ... maxq) ---\n")
    print(as.data.frame(coefs$fixed_orders), row.names = FALSE, digits = digits)
    cat("\n")

    cat("--- 2. Model Selection & Model Averaging Criteria ---\n")
    print(as.data.frame(coefs$criteria_chosen), row.names = FALSE, digits = digits)
    cat("\n")
  } else {
    cat("Coefficients:\n")
    stats::printCoefmat(
      coefs,
      digits       = digits,
      signif.stars = TRUE,
      P.values     = TRUE,
      has.Pvalue   = ("Pr(>|z|)" %in% colnames(coefs))
    )
    cat("\n")
  }

  cat("========================================================\n")
  invisible(x)
}

#' Generalized SIMEX Estimation
#'
#' Performs Generalized SIMEX (GSIMEX) estimation for regression models with measurement error. The function supports linear,
#' generalized linear, Poisson, and Cox regression models, and provides several methods for selecting the extrapolation model
#' order. Asymptotic and bootstrap standard errors are also availiable.
#'
#' @param formula Model formula.
#' @param data A data frame containing variables in the formula.
#' @param sigma_epsilon Covariance matrix for continuous measurement error, or NULL.
#' @param PI Transition probability matrix or list of matrices for misclassification, or NULL.
#' @param model Model type: "LM", "GLM", "Poisson", or "Cox".
#' @param zeta Grid parameter for SIMEX extrapolation.
#' @param M Number of SIMEX grid evaluations.
#' @param maxq Maximum polynomial order for extrapolation. Default is 6.
#' @param m Fixed order for extrapolation model, or NULL.
#' @param crit Order selection criterion: "AIC", "BIC", "CV", "Avg_AIC", or "Avg_BIC", or "all".
#' @param se_beta Standard error type: "asymptotic", "bootstrap", or "all".
#' @param B Number of bootstrap replications if se_beta includes bootstrap.
#' @param threshold Numerical value for coefficient thresholding/shrinkage, or NULL.
#' @param nfold Number of folds for cross-validation. Default is 10.
#' @param CVstep Step size for cross-validation. Default is 2.
#' @param CVmfold Number of test folds in cross-validation. Default is 3.
#'
#' @return An object of class \code{GSIMEX}.
#' @export
GSIMEX <- function(formula, data, sigma_epsilon = NULL, PI = NULL, model = c("LM", "GLM", "Poisson", "Cox"),
                   zeta, M, maxq = 6, m = NULL, crit = c("all", "AIC", "BIC", "CV", "Avg_AIC", "Avg_BIC"),
                   se_beta = c("asymptotic", "bootstrap", "all"), B = NULL, threshold = NULL, nfold = 10, CVstep = 2, CVmfold = 3){
  crit    <- match.arg(crit)
  model   <- match.arg(model)
  se_beta <- match.arg(se_beta)
  n       <- nrow(data)

  if(is.null(sigma_epsilon) && is.null(PI)){
    stop("At least one error parameter ('sigma_epsilon' or 'PI') must be provided.")
  }

  cov_names    <- attr(stats::terms(formula, data = data), "term.labels")
  p_covariates <- length(cov_names)
  p_continuous <- if(!is.null(sigma_epsilon)) dim(sigma_epsilon)[1] else 0
  p_discrete   <- if(!is.null(PI)) (if(is.list(PI)) length(PI) else 1) else 0

  if(p_covariates != (p_continuous + p_discrete)){
    stop(sprintf(
      "Dimension mismatch: The number of covariates in 'data' (%d) does not match the
      total number of error parameters provided (sigma_epsilon: %d + PI: %d = %d).",
      p_covariates, p_continuous, p_discrete, p_continuous + p_discrete
    ))
  }

  if(se_beta %in% c("bootstrap", "all") && is.null(B)){
    stop("The number of bootstrap 'B' must be provided.")
  }

  knots <- (1:M) / M * zeta

  if(!is.null(sigma_epsilon)){
    L_eps <- tryCatch({
      t(chol(sigma_epsilon))
    }, error = function(e){
      eig     <- eigen(sigma_epsilon)
      eig_val <- pmax(eig$values, 0)
      eig$vectors %*% diag(sqrt(eig_val)) %*% t(eig$vectors)
    })
  } else {
    L_eps <- NULL
  }

  init_working <- sim(data, L_eps, PI, zeta = knots[1])
  init_fit <- fit_model(formula, init_working, model)
  init_coefs <- unlist(init_fit$coefficients)

  p <- length(init_coefs)
  para_names <- names(init_coefs) %||% paste0("beta_", 1:p)

  beta_zeta <- matrix(0, nrow = M, ncol = p)
  D_Z <- if(se_beta %in% c("asymptotic", "all")) matrix(0, nrow = M, ncol = p) else NULL

  beta_zeta[1, ] <- init_coefs
  if(!is.null(D_Z)) D_Z[1, ] <- diag(stats::vcov(init_fit))

  for(i in 2:M){
    z <- knots[i]
    working  <- sim(data, L_eps, PI, zeta = z)
    model_ME <- fit_model(formula, working, model)
    beta_zeta[i, ] <- unlist(model_ME$coefficients)

    if(!is.null(D_Z)) D_Z[i, ] <- diag(stats::vcov(model_ME))
  }


  # Extrapolation
  results <- ext(q = maxq, M, zeta, beta_zeta, nfold, CVstep, CVmfold)

  summary_df <- Summarize_Results(results, M, extrapolation = "all") %>%
    dplyr::ungroup()

  summary_list <- split(summary_df, summary_df$extrapo)
  summary_list <- lapply(summary_list, function(sub_df){
    sub_df$se_asymptotic <- asy_se(
      df = sub_df,
      D = D_Z,
      q = maxq,
      M = M,
      zeta = zeta
    )
    return(sub_df)
  })
  summary_df <- do.call(rbind, summary_list)
  rownames(summary_df) <- NULL

  if(se_beta %in% c("bootstrap", "all")){
    boot_idx <- matrix(sample(n, n * B, replace = TRUE), nrow = B, ncol = n)
    bootstrap_smr_all <- NULL


    for(b in 1: B){
      boot_data    <- data[boot_idx[b, ], ]
      boot_coefs_Z <- matrix(0, nrow = M, ncol = p)

      for(i in 1:M){
        z <- knots[i]
        boot_working <- sim(boot_data, L_eps, PI, zeta = z)
        boot_ME      <- fit_model(formula, boot_working, model)
        boot_coefs_Z[i, ] <- unlist(boot_ME$coefficients)
      }

      boot_result <- ext(q = maxq, M, zeta, as.matrix(boot_coefs_Z), nfold, CVstep, CVmfold)
      boot_summary <- Summarize_Results(boot_result, M, extrapolation = "all") %>%
        dplyr::arrange(model_id) %>%
        dplyr::mutate(bootstrap_id = b)
      bootstrap_smr_all <- rbind(bootstrap_smr_all, boot_summary)
    }

    bootstrap_sd <- bootstrap_smr_all %>%
      dplyr::group_by(extrapo, para_id) %>%
      dplyr::summarize(se_bootstrap = sd(betahat, na.rm = TRUE), .groups = 'drop')

    summary_df <- summary_df %>%
      dplyr::left_join(bootstrap_sd, by = c("extrapo", "para_id"))
  }

  has_asy <- "se_asymptotic" %in% colnames(summary_df)
  has_boot <- "se_bootstrap" %in% colnames(summary_df)

  avg_row_list <- lapply(c("Avg_AIC", "Avg_BIC"), function(cr_type){
    k_penalty <- if(cr_type == "Avg_AIC") 2 else log(M)
    summary_df %>%
      dplyr::filter(grepl("^best subset of m=",extrapo)) %>%
      dplyr::group_by(para_id) %>%
      dplyr::mutate(
        ic       = M * log(SSR / M) + k_penalty * (as.numeric(modelm) + 2),
        delta_ic = ic - min(ic),
        weight   = exp(-0.5 * delta_ic) / sum(exp(-0.5 * delta_ic))
      ) %>%
      dplyr::summarize(
        betahat       = sum(weight * betahat),
        bestmodel     = bestmodel[which.max(weight)],
        se_asymptotic = if (se_beta %in% c("asymptotic", "all") && has_asy) {
          if (all(is.na(se_asymptotic))) NA_real_ else {
            sqrt(sum(weight * (se_asymptotic^2)))
          }
        } else {
          NA_real_
        },
        se_bootstrap = if (se_beta %in% c("bootstrap", "all") && has_boot) {
          if (all(is.na(se_bootstrap))) NA_real_ else {
            sqrt(sum(weight * (se_bootstrap^2)))
          }
        } else {
          NA_real_
        },
        .groups = 'drop'
      ) %>%
      dplyr::mutate(
        modelm  = paste0(ifelse(cr_type == "Avg_AIC", "AvgAIC(1-", "AvgBIC(1-"), maxq, ")"),
        extrapo = paste0(substring(cr_type, 5), "ModelAvg")
      ) %>%
      dplyr::arrange(para_id)
  })
  avg_df <- dplyr::bind_rows(avg_row_list)
  summary_df <- dplyr::bind_rows(summary_df, avg_df)

  if(crit == "all"){
    if(!is.null(threshold) && is.numeric(threshold) && threshold >0){
      zero_idx <- abs(summary_df$betahat) < threshold
      summary_df$betahat[zero_idx] <- 0

      if("se_asymptotic" %in% names(summary_df)) summary_df$se_asymptotic[zero_idx] <- 0
      if("se_bootstrap" %in% names(summary_df)) summary_df$se_bootstrap[zero_idx] <- 0
    }

    res <- list(
      beta_hat      = NULL,
      select_m      = NULL,
      crit          = "all",
      model         = model,
      formula       = formula,
      threshold     = threshold,
      summary_df    = summary_df,
      raw_results   = results
    )
    class(res) <- "GSIMEX"
    return(res)
  }

  if(!is.null(m)){
    target_extrapo <- paste0("best subset of m=", m)
    crit <- NULL
    select_rows <- summary_df %>%
      dplyr::filter(extrapo == target_extrapo)
  } else if(crit %in% c("Avg_AIC", "Avg_BIC")){
    target_extrapo <- paste0(substring(crit, 5), "ModelAvg")
    select_rows <- summary_df %>%
      dplyr::filter(extrapo == target_extrapo)
  } else {
    target_extrapo <- switch(
      crit,
      "AIC" = "AIC-chosen order",
      "BIC" = "BIC-chosen order",
      "CV"  = "CV optimal m"
    )
    select_rows <- summary_df %>%
      dplyr::filter(extrapo == target_extrapo)
  }

  beta_hat <- stats::setNames(select_rows$betahat, para_names)
  select_m <- stats::setNames(select_rows$modelm, para_names)

  se_beta_asymptotic <- NULL
  se_beta_bootstrap <- NULL

  if(se_beta %in% c("asymptotic", "all")){
    se_beta_asymptotic <- stats::setNames(select_rows$se_asymptotic, para_names)
  }
  if(se_beta %in% c("bootstrap", "all")){
    se_beta_bootstrap <- stats::setNames(select_rows$se_bootstrap, para_names)
  }

  if(!is.null(threshold) && is.numeric(threshold) && threshold >0){
    zero_idx <- abs(beta_hat) < threshold
    beta_hat[zero_idx] <- 0

    if(!is.null(se_beta_asymptotic)) se_beta_asymptotic[zero_idx] <- 0
    if(!is.null(se_beta_bootstrap)) se_beta_bootstrap[zero_idx] <- 0
  }

  res <- list(
    beta_hat           = beta_hat,
    se_beta_asymptotic = se_beta_asymptotic,
    se_beta_bootstrap  = se_beta_bootstrap,
    select_m           = select_m,
    crit               = crit,
    threshold          = threshold,
    summary_df         = summary_df,
    raw_results        = results
  )
  class(res) <- "GSIMEX"
  return(res)
}
