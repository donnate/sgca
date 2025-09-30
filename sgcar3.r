## ============================================================
## SGCA r^3 (GCCA) helpers for k-block data
## ============================================================
#source("~/Documents/SGCA/admm_solver.R")
# Build cumulative block indices from p-list

# Optional fast matmul if SMUT is installed
matmul <- function(A, B) {
  if (requireNamespace("SMUT", quietly = TRUE)) {
    SMUT::eigenMapMatMult(A, B)
  } else {
    A %*% B
  }
}

soft_threshold <- function(X, T) {
  # T can be scalar or same shape as X
  sign(X) * pmax(abs(X) - T, 0)
}

sym_inv_sqrt <- function(S, eps = 1e-10) {
  S <- (S + t(S))/2
  ee <- eigen(S, symmetric = TRUE)
  vals <- pmax(ee$values, eps)
  V <- ee$vectors
  matmul(matmul(V, diag(1/sqrt(vals), nrow = length(vals))), t(V))
}

top_eigs_sym <- function(A, r) {
  A <- (A + t(A))/2
  if (requireNamespace("RSpectra", quietly = TRUE) && r < nrow(A)) {
    out <- RSpectra::eigs_sym(A, k = r, which = "LM")
    list(values = Re(out$values), vectors = Re(out$vectors))
  } else {
    ev <- eigen(A, symmetric = TRUE)
    list(values = ev$values[seq_len(r)], vectors = ev$vectors[, seq_len(r), drop = FALSE])
  }
}

.block_indices <- function(plist) {
  edges <- c(0, cumsum(plist))
  lapply(seq_along(plist), function(i) (edges[i] + 1):edges[i + 1])
}


# Allow passing S plus optional S0 (otherwise derive S0 by copying diagonal blocks)
.build_sigma_pair <- function(S, plist, S0 = NULL) {
  S <- (S + t(S)) / 2
  ptot <- nrow(S)
  stopifnot(sum(plist) == ptot)
  
  if (is.null(S0)) {
    S0 <- matrix(0, ptot, ptot)
    idxs <- .block_indices(plist)
    for (idx in idxs) S0[idx, idx] <- S[idx, idx]
  } else {
    S0 <- (S0 + t(S0)) / 2
  }
  list(Sigma = S, Sigma0 = S0)
}



admm_sgca <- function(Sigma, Sigma0, lambda, r,
                      rho = 1,
                      p_list = NULL,
                      penalty = c("l1","l21_rows","l21_groups"),
                      penalize = c("offdiag","all", "block"),   # used for l1 and l21_rows
                      weight = NULL,                   # l1 weights (matrix)
                      row_weights = NULL,              # l21_rows per-row weights (vector)
                      groups_l21 = NULL,               # list of 2-col index matrices (l21_groups)
                      group_weights = NULL,            # optional weights per group
                      symmetrize_z = TRUE,
                      max_iter = 4000,
                      abs_tol = 1e-4, rel_tol = 1e-3,
                      adapt_rho = FALSE, mu = 10, tau_incr = 2, tau_decr = 2,
                      sparsity_threshold = 1e-4,
                      verbose = TRUE) {
  
  penalty  <- match.arg(penalty)
  penalize <- match.arg(penalize)
  p_all <- nrow(Sigma0)
  
  # EVD of Σ0
  ev0 <- eigen((Sigma0 + t(Sigma0))/2, symmetric = TRUE)
  U0 <- ev0$vectors
  lam2 <- pmax(ev0$values, 0)
  Lam2 <- diag(lam2, nrow = length(lam2))
  
  # constants for the C update in Σ0-basis
  Sigma_tilde <- matmul(t(U0), matmul(Sigma, U0))
  const_rhs   <- matmul(matmul(Lam2, Sigma_tilde), Lam2)

  
  
  denom <- rho + outer(lam2^2, lam2^2, `*`)
  
  # init
  C <- matrix(0, p_all, p_all)
  Z <- C
  U <- C  # scaled dual
  
  # masks & weights for l1 / l21_rows
  mask <- matrix(1, p_all, p_all)
  if (penalize == "offdiag"){
    diag(mask) <- 0
  }
  if (penalize == "block"){
    count = 0
    for (u in p_list){
      mask[(count+1):(count+u), (count+1):(count+u)] <-0
      count = count + u
    }
  }
    
  
  if (is.null(weight))      weight      <- matrix(1, p_all, p_all)
  if (is.null(row_weights)) row_weights <- rep(1, p_all)
  
  for (iter in seq_len(max_iter)) {
    Z_prev <- Z
    
    # ----- C update (closed form) -----
    rhs_tilde <- rho * matmul(t(U0), matmul(Z - U, U0)) + const_rhs
      
    
    
    C_tilde <- rhs_tilde / denom
    C <- matmul(U0, matmul(C_tilde, t(U0)))
    
    # ----- Z update (prox) -----
    Z_tilde <- C + U
    if (penalty == "l1") {
      if (all(weight == 1) && all(mask == 1)) {
        Z <- soft_threshold(Z_tilde, lambda / rho)
      } else {
        Z <- Z_tilde
        idx <- (mask == 1)
        Z[idx] <- soft_threshold(Z_tilde[idx], (lambda / rho) * weight[idx])
      }
    } else if (penalty == "l21_rows") {
      Z <- .prox_l21_rows(Z_tilde, tau = (lambda / rho), mask = mask, row_weights = row_weights)
    } else if (penalty == "l21_groups") {
      Z <- .prox_l21_groups(Z_tilde, lambda_over_rho = (lambda / rho),
                            groups_l21 = groups_l21 %||% list(),
                            group_weights = group_weights)
    }
    
    if (symmetrize_z) Z <- (Z + t(Z))/2  # keep things well-behaved for the next C-step
    
    # ----- dual update (scaled) -----
    U <- U + (C - Z)
    
    # ----- diagnostics -----
    r_norm <- norm(C - Z, "F")
    s_norm <- rho * norm(Z - Z_prev, "F")
    eps_pri  <- sqrt(p_all * p_all) * abs_tol + rel_tol * max(norm(C, "F"), norm(Z, "F"))
    eps_dual <- sqrt(p_all * p_all) * abs_tol + rel_tol * rho * norm(U, "F")
    
    if (verbose && iter %% 50 == 0) {
      cat(sprintf("iter %5d  r=%.3e  s=%.3e  eps_pri=%.3e  eps_dual=%.3e  rho=%.3g\n",
                  iter, r_norm, s_norm, eps_pri, eps_dual, rho))
    }
    if (r_norm <= eps_pri && s_norm <= eps_dual) break
    
    # ----- adaptive rho -----
    if (adapt_rho) {
      if (r_norm > mu * s_norm) {
        rho <- rho * tau_incr; U <- U / tau_incr
        denom <- rho + outer(lam2^2, lam2^2, `*`)
      } else if (s_norm > mu * r_norm) {
        rho <- rho / tau_decr; U <- U * tau_decr
        denom <- rho + outer(lam2^2, lam2^2, `*`)
      }
    }
  }
  
  # Step 2: eigenvectors of Σ0^{1/2} C Σ0^{1/2}
  Sigma0_sqrt <- matmul(U0, matmul(diag(sqrt(lam2), nrow = length(lam2)), t(U0)))
  target <- matmul(Sigma0_sqrt, matmul(C, Sigma0_sqrt))
  eU <- top_eigs_sym(target, r)
  U_svd <- eU$vectors
  
  # Step 3: normalization to enforce U^T Σ0 U = I
  B <- matmul(t(U_svd), matmul(Sigma0, U_svd))
  U_canon <- matmul(U_svd, sym_inv_sqrt(B))
  
  list(C = C, U = U_canon,
       C_sparsity = mean(abs(C) < sparsity_threshold),
       U_sparsity = mean(abs(U_canon) < sparsity_threshold))
}

# Build (S, S0) from X-list; returns S, S0, plist, X_tot, n
.compute_S_and_S0_from_X <- function(X, standardize = FALSE) {
  k <- length(X)
  stopifnot(k >= 2)
  n <- nrow(X[[1]])
  stopifnot(all(vapply(X, nrow, integer(1)) == n))
  
  Xc <- if (standardize) lapply(X, scale) else X
  plist <- vapply(Xc, ncol, integer(1))
  ptot  <- sum(plist)
  
  X_tot <- do.call(cbind, Xc)
  S     <- matmul(t(X_tot), X_tot) / n
  S     <- (S + t(S)) / 2
  
  S0 <- matrix(0, ptot, ptot)
  idxs <- .block_indices(plist)
  for (j in seq_along(Xc)) {
    Sj <- matmul(t(Xc[[j]]), Xc[[j]]) / n
    Sj <- (Sj + t(Sj)) / 2
    S0[idxs[[j]], idxs[[j]]] <- Sj
  }
  list(S = S, S0 = S0, plist = plist, X_tot = X_tot, n = n)
}



## ============================================================
## Public API: sgcar3 (fit), sgcar3_from_covariances, CV helpers
## ============================================================

#' SGCA r^3 (GCCA) fit for k datasets (X is a list)
#' Uses ADMM Step-1 closed form + eigen/normalization (Steps 2–3).
#' Returns per-view loadings and diagnostics.
sgcar3 <- function(X,  lambda = 0, r = 2,
                   S = NULL, S0 = NULL, plist = NULL,
                   standardize = FALSE,
                   rho = 1,
                   penalty = c("l1","l21_rows","l21_groups"),
                   penalize = c("offdiag","all", "block"),
                   weight = NULL,            # l1 weights (ptot x ptot)
                   row_weights = NULL,       # l21_rows per-row weights (length ptot)
                   groups_l21 = NULL,        # l21_groups list of (i,j) index matrices
                   group_weights = NULL,     # l21_groups weights
                   symmetrize_z = TRUE,
                   maxiter = 4000, abs_tol = 1e-4, rel_tol = 1e-3,
                   adapt_rho = TRUE, mu = 10, tau_incr = 2, tau_decr = 2,
                   verbose = FALSE) {
  
  # Build S and S0 if needed
  if (is.null(S) || is.null(S0) || is.null(plist)) {
    comps <- .compute_S_and_S0_from_X(X, standardize = standardize)
    S     <- comps$S
    S0    <- comps$S0
    plist <- comps$plist
    n     <- comps$n
    Xc    <- if (standardize) lapply(X, scale) else X
  } else {
    n  <- nrow(X[[1]])
    Xc <- if (standardize) lapply(X, scale) else X
  }
  
  sigs <- .build_sigma_pair(S, plist, S0)
  fit  <- admm_sgca(sigs$Sigma, sigs$Sigma0, lambda = lambda, r = r, rho = rho,
                    penalty = match.arg(penalty), penalize = match.arg(penalize),
                    weight = weight, row_weights = row_weights,
                    groups_l21 = groups_l21, group_weights = group_weights,
                    symmetrize_z = symmetrize_z,
                    max_iter = maxiter, abs_tol = abs_tol, rel_tol = rel_tol,
                    adapt_rho = adapt_rho, mu = mu, tau_incr = tau_incr, tau_decr = tau_decr,
                    verbose = verbose)
  
  # Split U into k blocks
  U_full <- fit$U                 # (ptot x r), with U^T S0 U = I_r
  idxs   <- .block_indices(plist)
  U_list <- lapply(idxs, function(id) U_full[id, , drop = FALSE])
  
  # Generalized “canonical eigenvalues”: diag(U^T S U)
  eigvals <- diag(matmul(t(U_full), matmul(sigs$Sigma, U_full)))
  
  # Optional pairwise MSE across all views (useful for monitoring)
  k  <- length(plist)
  r2 <- max(1L, r)
  denom <- 0; mse_pair <- 0
  for (a in seq_len(k-1)) for (b in (a+1):k) {
    Za <- matmul(Xc[[a]], U_list[[a]])
    Zb <- matmul(Xc[[b]], U_list[[b]])
    mse_pair <- mse_pair + mean((Za - Zb)^2)
    denom <- denom + 1
  }
  loss_val <- if (denom > 0) mse_pair / denom else NA_real_
  
  list(U = U_list, U_full = U_full, eigvals = eigvals, loss = loss_val,
       C = fit$C, S = sigs$Sigma, S0 = sigs$Sigma0, plist = plist,
       C_sparsity = fit$C_sparsity, U_sparsity = fit$U_sparsity)
}

# Fit from covariances (useful inside CV)
sgcar3_from_covariances <- function(S, S0 = NULL, plist, r, lambda, rho = 1,
                                    penalty = c("l1","l21_rows","l21_groups"),
                                    penalize = c("offdiag","all"),
                                    weight = NULL, row_weights = NULL,
                                    groups_l21 = NULL, group_weights = NULL,
                                    symmetrize_z = TRUE,
                                    maxiter = 4000, abs_tol = 1e-4, rel_tol = 1e-3,
                                    adapt_rho = TRUE, mu = 10, tau_incr = 2, tau_decr = 2,
                                    verbose = FALSE) {
  sigs <- .build_sigma_pair(S, plist, S0)
  fit  <- admm_sgca(sigs$Sigma, sigs$Sigma0, lambda = lambda, r = r, rho = rho,
                    penalty = match.arg(penalty), penalize = match.arg(penalize),
                    weight = weight, row_weights = row_weights,
                    groups_l21 = groups_l21, group_weights = group_weights,
                    symmetrize_z = symmetrize_z,
                    max_iter = maxiter, abs_tol = abs_tol, rel_tol = rel_tol,
                    adapt_rho = adapt_rho, mu = mu, tau_incr = tau_incr, tau_decr = tau_decr,
                    verbose = verbose)
  
  U_full <- fit$U
  idxs   <- .block_indices(plist)
  U_list <- lapply(idxs, function(id) U_full[id, , drop = FALSE])
  list(U = U_list, U_full = U_full, C = fit$C)
}

# Fit across a lambda path (no CV)
sgcar3_across_lambdas <- function(X, lambdas, r = 2,
                                  S = NULL, S0 = NULL, plist = NULL,
                                  standardize = TRUE,
                                  rho = 1,
                                  penalty = c("l1","l21_rows","l21_groups"),
                                  penalize = c("offdiag","all"),
                                  weight = NULL, row_weights = NULL,
                                  groups_l21 = NULL, group_weights = NULL,
                                  symmetrize_z = TRUE,
                                  maxiter = 4000, abs_tol = 1e-4, rel_tol = 1e-3,
                                  adapt_rho = TRUE, mu = 10, tau_incr = 2, tau_decr = 2,
                                  verbose = FALSE) {
  
  if (is.null(S) || is.null(S0) || is.null(plist)) {
    comps <- .compute_S_and_S0_from_X(X, standardize = standardize)
    S     <- comps$S
    S0    <- comps$S0
    plist <- comps$plist
  }
  
  U_path <- vector("list", length(lambdas))
  for (i in seq_along(lambdas)) {
    fit <- sgcar3_from_covariances(S, S0, plist, r = r, lambda = lambdas[i],
                                   rho = rho, penalty = penalty, penalize = penalize,
                                   weight = weight, row_weights = row_weights,
                                   groups_l21 = groups_l21, group_weights = group_weights,
                                   symmetrize_z = symmetrize_z,
                                   maxiter = maxiter, abs_tol = abs_tol, rel_tol = rel_tol,
                                   adapt_rho = adapt_rho, mu = mu, tau_incr = tau_incr, tau_decr = tau_decr,
                                   verbose = verbose)
    U_path[[i]] <- fit$U
  }
  if (length(lambdas) == 1L) list(U = U_path[[1]]) else list(U = U_path)
}

# Cross-validation over lambda for SGCA r^3 (parallel-ready)
sgcar3.eval <- function(X, lambdas,
                        r = 2,
                        standardize = TRUE,
                        S = NULL, S0 = NULL, plist = NULL,
                        rho = 1, nfold = 5,
                        penalty = c("l1","l21_rows","l21_groups"),
                        penalize = c("offdiag","all"),
                        weight = NULL, row_weights = NULL,
                        groups_l21 = NULL, group_weights = NULL,
                        symmetrize_z = TRUE,
                        maxiter = 4000, abs_tol = 1e-4, rel_tol = 1e-3,
                        adapt_rho = TRUE, mu = 10, tau_incr = 2, tau_decr = 2,
                        scoring_method = c("mse","trace"),
                        cv_use_median = FALSE,
                        parallel = TRUE, nb_cores = NULL, set_seed_cv = NULL,
                        verbose = FALSE) {
  
  scoring_method <- match.arg(scoring_method)
  
  # Standardize once (outside folds) if asked
  Xc <- if (standardize) lapply(X, scale) else X
  n  <- nrow(Xc[[1]])
  if (n < 2 * nfold) {
    if (verbose && requireNamespace("crayon", quietly = TRUE))
      cat(crayon::yellow(paste0("\nWarning: n=", n, " < 2*folds; using first lambda.")))
    return(list(scores = NULL, lambda.min = lambdas[1], lambda.1se = lambdas[1]))
  }
  
  # Precompute S, S0, plist from the full data (or use provided)
  if (is.null(S) || is.null(S0) || is.null(plist)) {
    comps <- .compute_S_and_S0_from_X(Xc, standardize = FALSE)
    S     <- comps$S
    S0    <- comps$S0
    plist <- comps$plist
  } else {
    S  <- (S  + t(S ))/2
    S0 <- (S0 + t(S0))/2
  }
  ptot <- sum(plist)
  
  if (!is.null(set_seed_cv)) set.seed(set_seed_cv)
  folds <- caret::createFolds(1:n, k = nfold, list = TRUE)
  
  # Optional parallel backend
  if (parallel) {
    if (!requireNamespace("doParallel", quietly = TRUE))
      stop("Package 'doParallel' is required for parallel CV.")
    if (!exists("setup_parallel_backend", mode = "function")) {
      setup_parallel_backend <- function(nb_cores = NULL) {
        cores <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) 1L)
        if (!is.null(nb_cores)) cores <- nb_cores
        cores <- max(1L, cores - 1L)
        if (cores < 2L) return(NULL)
        parallel::makeCluster(cores)
      }
    }
    cl <- setup_parallel_backend(nb_cores)
    if (!is.null(cl)) {
      doParallel::registerDoParallel(cl)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      if (verbose && requireNamespace("crayon", quietly = TRUE))
        cat(crayon::green("Parallel backend registered.\n"))
    } else {
      warning("Parallel setup failed; running serially."); parallel <- FALSE
    }
  }
  
  idxs <- .block_indices(plist)
  
  # Fold scorer
  .score_fold <- function(fold) {
    n_full <- nrow(Xc[[1]])
    X_val  <- lapply(Xc, function(M) M[fold, , drop = FALSE])
    X_tr   <- lapply(Xc, function(M) M[-fold, , drop = FALSE])
    n_val  <- nrow(X_val[[1]])
    n_tr   <- n_full - n_val
    
    # Down-date S (global)
    X_val_tot <- do.call(cbind, X_val)
    S_tr  <- (n_full * S - crossprod(X_val_tot)) / n_tr
    S_tr  <- (S_tr + t(S_tr)) / 2
    
    # Down-date S0: copy only diagonal blocks of S_tr
    S0_tr <- matrix(0, ptot, ptot)
    for (j in seq_along(plist)) {
      id <- idxs[[j]]
      S0_tr[id, id] <- S_tr[id, id]
    }
    
    # Fit across lambda
    scores <- rep(NA_real_, length(lambdas))
    for (j in seq_along(lambdas)) {
      f <- sgcar3_from_covariances(S_tr, S0_tr, plist, r = r, lambda = lambdas[j],
                                   rho = rho, penalty = penalty, penalize = penalize,
                                   weight = weight, row_weights = row_weights,
                                   groups_l21 = groups_l21, group_weights = group_weights,
                                   symmetrize_z = symmetrize_z,
                                   maxiter = maxiter, abs_tol = abs_tol, rel_tol = rel_tol,
                                   adapt_rho = adapt_rho, mu = mu, tau_incr = tau_incr, tau_decr = tau_decr,
                                   verbose = FALSE)
      U_list  <- f$U
      U_full  <- f$U_full
      
      if (scoring_method == "trace") {
        # -tr(U^T S_val U), where S_val = t(X_val_tot) %*% X_val_tot / n_val
        S_val <- crossprod(X_val_tot) / n_val
        scores[j] <- -sum(diag(matmul(t(U_full), matmul(S_val, U_full))))
      } else { # "mse" (pairwise)
        k <- length(plist); denom <- 0; mse <- 0
        for (a in seq_len(k - 1)) for (b in (a + 1):k) {
          Za <- matmul(X_val[[a]], U_list[[a]])
          Zb <- matmul(X_val[[b]], U_list[[b]])
          mse <- mse + mean((Za - Zb)^2)
          denom <- denom + 1
        }
        scores[j] <- if (denom > 0) mse / denom else NA_real_
      }
    }
    scores
  }
  
  if (parallel) {
    cv_list <- foreach::foreach(f = folds,
                                .export = c("sgcar3_from_covariances", ".build_sigma_pair",
                                            ".block_indices", "matmul"),
                                .packages = c("SMUT", "RSpectra"),
                                .errorhandling = "pass") %dopar% .score_fold(f)
  } else {
    cv_list <- lapply(folds, function(f) tryCatch(.score_fold(f), error = function(e) e))
  }
  
  is_err <- vapply(cv_list, function(x) inherits(x, "error"), logical(1))
  if (any(is_err)) warning(sum(is_err), " fold(s) failed during CV; ignoring them.")
  ok <- cv_list[!is_err]; if (!length(ok)) stop("All CV folds failed.")
  
  scores_cv   <- do.call(cbind, ok)
  n_success   <- ncol(scores_cv)
  if (!cv_use_median) {
    scores <- data.frame(lambda = lambdas,
                         mse = rowMeans(scores_cv),
                         se  = matrixStats::rowSds(scores_cv) / sqrt(n_success))
  } else {
    scores <- data.frame(lambda = lambdas,
                         mse = apply(scores_cv, 1, median),
                         se  = matrixStats::rowSds(scores_cv) / sqrt(n_success))
  }
  
  lambda.min <- scores %>% dplyr::slice(which.min(mse)) %>% dplyr::pull(lambda)
  upper      <- scores %>% dplyr::slice(which.min(mse)) %>% dplyr::mutate(upper = mse + se) %>% dplyr::pull(upper)
  lambda.1se <- scores %>% dplyr::filter(mse <= upper) %>% dplyr::pull(lambda) %>% max()
  
  list(scores = scores, lambda.min = lambda.min, lambda.1se = lambda.1se)
}

# Final CV wrapper (mirrors ecca.cv, but for k datasets)
sgcar3.cv <- function(X, lambdas,
                      r = 2,
                      standardize = FALSE,
                      S = NULL, S0 = NULL, plist = NULL,
                      rho = 1, nfold = 5, select = "lambda.min",
                      penalty = c("l1","l21_rows","l21_groups"),
                      penalize = c("offdiag","all"),
                      weight = NULL, row_weights = NULL,
                      groups_l21 = NULL, group_weights = NULL,
                      symmetrize_z = TRUE,
                      maxiter = 4000, abs_tol = 1e-4, rel_tol = 1e-3,
                      adapt_rho = TRUE, mu = 10, tau_incr = 2, tau_decr = 2,
                      parallel = FALSE, nb_cores = NULL, set_seed_cv = NULL,
                      scoring_method = c("mse","trace"), cv_use_median = FALSE,
                      verbose = FALSE) {
  
  if (length(lambdas) > 1L) {
    ev <- sgcar3.eval(X, lambdas = lambdas, r = r, standardize = standardize,
                      S = S, S0 = S0, plist = plist,
                      rho = rho, nfold = nfold,
                      penalty = penalty, penalize = penalize,
                      weight = weight, row_weights = row_weights,
                      groups_l21 = groups_l21, group_weights = group_weights,
                      symmetrize_z = symmetrize_z,
                      maxiter = maxiter, abs_tol = abs_tol, rel_tol = rel_tol,
                      adapt_rho = adapt_rho, mu = mu, tau_incr = tau_incr, tau_decr = tau_decr,
                      parallel = parallel, nb_cores = nb_cores, set_seed_cv = set_seed_cv,
                      scoring_method = match.arg(scoring_method), cv_use_median = cv_use_median,
                      verbose = verbose)
    lambda.opt <- if (identical(select, "lambda.1se")) ev$lambda.1se else ev$lambda.min
  } else {
    lambda.opt <- lambdas; ev <- list(scores = NULL)
  }
  if (verbose) cat("\nselected lambda:", lambda.opt, "\n")
  
  fit <- sgcar3(X, lambda = lambda.opt, r = r,
                S = S, S0 = S0, plist = plist, standardize = standardize,
                rho = rho,
                penalty = penalty, penalize = penalize,
                weight = weight, row_weights = row_weights,
                groups_l21 = groups_l21, group_weights = group_weights,
                symmetrize_z = symmetrize_z,
                maxiter = maxiter, abs_tol = abs_tol, rel_tol = rel_tol,
                adapt_rho = adapt_rho, mu = mu, tau_incr = tau_incr, tau_decr = tau_decr,
                verbose = verbose)
  
  list(U = fit$U, U_full = fit$U_full, eigvals = fit$eigvals, loss = fit$loss,
       lambda.opt = lambda.opt, cv.scores = ev$scores, C = fit$C,
       S = fit$S, S0 = fit$S0, plist = fit$plist)
}
