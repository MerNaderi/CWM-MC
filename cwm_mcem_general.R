# =============================================================================
#'[       Model-based clustering via linear cluster-weighted model
#'[          with incomplete covariates and censored responses                
# =============================================================================
# cens_type = "left"  : Y_i < c_i is censored (delta=1 uncensored, delta=0 censored)
# cens_type = "right" : Y_i > c_i is censored (delta=1 uncensored, delta=0 censored)
# =============================================================================

library(MASS)

# =============================================================================
#  Functions
# =============================================================================
#' Inverse Mills ratio: [lambda(alpha) = phi(alpha) / Phi(alpha)]
#'                      [lambda(alpha) = - phi(alpha) / (1 - Phi(alpha))]
inv_mills = function(alpha, cens_type = "left") {
  if (cens_type == "left") {
    exp(dnorm(alpha, log = TRUE) - pnorm(alpha, log.p = TRUE))
  } else {
    - exp(dnorm(alpha, log = TRUE) - pnorm(alpha, lower.tail = FALSE, log.p = TRUE))
  }
}

#' Truncation factor: [delta(alpha) = lambda(alpha) * (alpha + lambda(alpha))]
trunc_factor = function(lam, alpha) lam * (alpha + lam)

get_lam_delt = function(alpha, cens_type) {
  lam  = inv_mills(alpha, cens_type)
  delt = trunc_factor(lam, alpha)
  list(lam = lam, delt = delt)
}

# =============================================================================
#' Augment covariate vector: [X_i -> X~_i = (1, X_i')]
# =============================================================================
augment = function(xi) c(1.0, xi)

#' Log density of N_p(mu, Sigma) at x
log_dmvn = function(x, mu, Sigma) {
  if (!is.matrix(Sigma)) Sigma = as.matrix(Sigma)
  p       = length(x)
  d       = x - mu
  # Ensure positive-definiteness before solve()
  Sigma   = (Sigma + t(Sigma)) / 2 + 1e-9 * diag(p)
  log_det = determinant(Sigma, logarithm = TRUE)$modulus
  -0.5 * (p * log(2 * pi) + log_det +
            as.numeric(t(d) %*% solve(Sigma) %*% d))
}

# =============================================================================
# Conditional Parameters
# =============================================================================
cond_params = function(xo_i,
                       mu_g,
                       Sigma_g,
                       Btilde_g,
                       sigma2_g,
                       obs_idx_i,
                       mis_idx_i) {
  mu_go = mu_g[obs_idx_i]
  mu_gm = mu_g[mis_idx_i]
  Sigma_goo = Sigma_g[obs_idx_i, obs_idx_i, drop = FALSE]
  Sigma_gmm = Sigma_g[mis_idx_i, mis_idx_i, drop = FALSE]
  Sigma_gom = Sigma_g[obs_idx_i, mis_idx_i, drop = FALSE]
  Sigma_gmo = t(Sigma_gom)
  Sigma_goo_inv = solve(Sigma_goo)
  Sigma_gmmO = matrix(Sigma_gmm - Sigma_gmo %*% Sigma_goo_inv %*% Sigma_gom,
                      nrow = length(mis_idx_i))
  beta_0g = Btilde_g[1]
  beta_igo = Btilde_g[1 + obs_idx_i]
  beta_igm = Btilde_g[1 + mis_idx_i]
  mu_igmO = as.vector(mu_gm + Sigma_gmo %*% Sigma_goo_inv %*% (xo_i - mu_go))
  mu_igom = beta_0g + as.numeric(xo_i %*% beta_igo + mu_igmO %*% beta_igm)
  tau2_ig = sigma2_g + as.numeric(beta_igm %*% Sigma_gmmO %*% beta_igm)
  list(
    mu_igmO = mu_igmO,
    Sigma_gmmO = Sigma_gmmO,
    mu_igom = mu_igom,
    tau2_ig = tau2_ig,
    beta_0g = beta_0g,
    beta_igo = beta_igo,
    beta_igm = beta_igm
  )
}

# =============================================================================
#' Marginal log-likelihood: [log f(v_i | Z_ig = 1)]
# =============================================================================
log_fvig = function(xo_i,
                    Ui,
                    delta_i,
                    mu_g,
                    Sigma_g,
                    Btilde_g,
                    sigma2_g,
                    obs_idx_i,
                    mis_idx_i,
                    cens_type = "left") {
  cp = cond_params(xo_i, mu_g, Sigma_g, Btilde_g, sigma2_g, obs_idx_i, mis_idx_i)
  tau_ig = sqrt(cp$tau2_ig)
  log_xo = log_dmvn(xo_i, mu_g[obs_idx_i], Sigma_g[obs_idx_i, obs_idx_i, drop = FALSE])
  alpha_ig = (Ui - cp$mu_igom) / tau_ig
  
  log_y = if (delta_i == 1) {
    dnorm(Ui,
          mean = cp$mu_igom,
          sd = tau_ig,
          log = TRUE)
  } else if (cens_type == "left") {
    pnorm(alpha_ig, log.p = TRUE)
  } else {
    pnorm(alpha_ig, lower.tail = FALSE, log.p = TRUE)
  }
  log_fg = log_xo + log_y
  pmax(log_fg, -500)
}

# =============================================================================
# Posterior Membership Probabilities: z_ig
# =============================================================================
compute_zig = function(U,
                       delta,
                       X_obs,
                       pi,
                       Btilde,
                       sigma2,
                       mu,
                       Sigma,
                       G,
                       cens_type = "left") {
  n = nrow(X_obs)
  log_zig = matrix(0, n, G)
  for (i in seq_len(n)) {
    # Individual-specific observed and missing indices
    obs_idx_i = which(!is.na(X_obs[i, ]))
    mis_idx_i = which(is.na(X_obs[i, ]))
    xo_i = X_obs[i, obs_idx_i]
    for (g in seq_len(G))
      log_zig[i, g] = log(pi[g] + 1e-300) +
      log_fvig(
        xo_i,
        U[i],
        delta[i],
        mu[[g]],
        Sigma[[g]],
        Btilde[[g]],
        sigma2[[g]],
        obs_idx_i,
        mis_idx_i,
        cens_type
      )
  }
  log_zig = log_zig - apply(log_zig, 1, max)
  zig = exp(log_zig)
  zig / rowSums(zig)
}

# =============================================================================
# E-Step: Cases 1-4
# =============================================================================
case1 = function(Yi, Xi) {
  #' Case 1: Y_i observed, X_i fully observed.
  Xt = augment(Xi)
  list(
    yt = Yi,
    y2t = Yi ^ 2,
    xtt = Xt,
    xxtt = outer(Xt, Xt),
    yxtt = Yi * Xt
  )
}

case2 = function(Yi,
                 xo_i,
                 mu_igmO,
                 Sigma_gmmO,
                 beta_igm,
                 tau2_ig,
                 mu_igom,
                 obs_idx_i,
                 mis_idx_i,
                 p) { 
  #' Case 2: Y_i observed, X_i^m missing.
  Sb = as.vector(Sigma_gmmO %*% beta_igm)
  mu_tilde = as.vector(mu_igmO + Sb / tau2_ig * (Yi - mu_igom))
  Sigma_tilde = matrix(Sigma_gmmO - outer(Sb, Sb) / tau2_ig, nrow = length(mis_idx_i))
  
  # Build E[X_i] in full p-dim space
  x_imp = numeric(p)
  x_imp[obs_idx_i] = as.vector(xo_i)
  x_imp[mis_idx_i] = mu_tilde
  xtt  = augment(x_imp)
  
  # E[X_i X_i'] in p-dim space
  xxcov = matrix(0, p, p)
  xxcov[obs_idx_i, obs_idx_i] = outer(as.vector(xo_i), as.vector(xo_i))
  xxcov[obs_idx_i, mis_idx_i] = outer(as.vector(xo_i), mu_tilde)
  xxcov[mis_idx_i, obs_idx_i] = outer(mu_tilde, as.vector(xo_i))
  xxcov[mis_idx_i, mis_idx_i] = Sigma_tilde + outer(mu_tilde, mu_tilde)
  
  # Embed in (p+1) x (p+1) augmented matrix
  xxtt = matrix(0, p + 1, p + 1)
  xxtt[1, 1] = 1.0
  xxtt[1, -1] = x_imp
  xxtt[-1, 1] = x_imp
  xxtt[-1, -1] = xxcov
  list(
    yt = Yi,
    y2t = Yi ^ 2,
    xtt = xtt,
    xxtt = xxtt,
    yxtt = Yi * xtt
  )
}

case3 = function(Xi, ci, Btilde_g, sigma2_g, cens_type = "left") {
  #' Case 3: Y censored, X fully observed.
  Xt = augment(Xi)
  sigma_g = sqrt(sigma2_g)
  zeta_ig = as.numeric(Xt %*% Btilde_g)
  alpha = (ci - zeta_ig) / sigma_g
  
  ld = get_lam_delt(alpha, cens_type)
  
  # E[Y | censored] = zeta - sigma * lambda(alpha) for both cens_types, where
  # lambda is phi/Phi (left) or -phi/(1-Phi) (right), as in Remark 2.
  Ey = zeta_ig - sigma_g * ld$lam
  
  Ey2 = Ey ^ 2 + sigma2_g * (1 - ld$delt)
  
  list(
    yt = Ey,
    y2t = Ey2,
    xtt = Xt,
    xxtt = outer(Xt, Xt),
    yxtt = Ey * Xt
  )
}

case4 = function(xo_i,
                    ci,
                    mu_g,
                    Sigma_g,
                    Btilde_g,
                    sigma2_g,
                    obs_idx_i,
                    mis_idx_i,
                    p,
                    cens_type = "left") {
  #' Case 4: Y_i censored, X_i^m missing. 
  cp = cond_params(xo_i, mu_g, Sigma_g, Btilde_g, sigma2_g, obs_idx_i, mis_idx_i)
  tau2 = cp$tau2_ig
  tau = sqrt(tau2)
  xo = as.vector(xo_i)
  Sb = as.vector(cp$Sigma_gmmO %*% cp$beta_igm)
  
  alpha = (ci - cp$mu_igom) / tau
  ld = get_lam_delt(alpha, cens_type)
  lam = ld$lam
  delt = ld$delt
  
  Ey = cp$mu_igom - tau * lam
  Vy = tau2 * (1 - delt)
  Ey2 = Ey^2 + Vy
  Exm = as.vector(cp$mu_igmO - Sb / tau * lam)
  Vxm = matrix(cp$Sigma_gmmO - outer(Sb, Sb) / tau2 * delt,
                nrow = length(mis_idx_i))
  Eyxm = Ey * Exm + Sb * (1 - delt)
  # E[X_i] in the full p-dimensional space
  x_imp = numeric(p)
  x_imp[obs_idx_i] = xo
  x_imp[mis_idx_i] = Exm
  xtt = augment(x_imp)
  # E[X_i X_i'] in the p-dimensional space
  xxcov = matrix(0, p, p)
  xxcov[obs_idx_i, obs_idx_i] = outer(xo, xo)
  xxcov[obs_idx_i, mis_idx_i] = outer(xo, Exm)
  xxcov[mis_idx_i, obs_idx_i] = outer(Exm, xo)
  xxcov[mis_idx_i, mis_idx_i] = Vxm + outer(Exm, Exm)
  
  xxtt = matrix(0, p + 1, p + 1)
  xxtt[1, 1] = 1.0
  xxtt[1, -1] = x_imp
  xxtt[-1, 1] = x_imp
  xxtt[-1, -1] = xxcov
  
  # E[Y X~_i]
  yxtt = numeric(p + 1)
  yxtt[1] = Ey
  yxtt[1 + obs_idx_i] = Ey * xo
  yxtt[1 + mis_idx_i] = Eyxm
  
  list(
    yt = Ey,
    y2t = Ey2,
    xtt = xtt,
    xxtt = xxtt,
    yxtt = yxtt
  )
}

# =============================================================================
# E-Step: Full Aggregation
# =============================================================================
e_step = function(U,
                  delta,
                  X_obs,
                  pi,
                  Btilde,
                  sigma2,
                  mu,
                  Sigma,
                  G,
                  cens_type = "left") {
  n = nrow(X_obs)
  p = ncol(X_obs)
  zig = compute_zig(U,
                    delta,
                    X_obs,
                    pi,
                    Btilde,
                    sigma2,
                    mu,
                    Sigma,
                    G,
                    cens_type)
  nhat = numeric(G)
  SY = numeric(G)
  SY2 = numeric(G)
  SXt = lapply(seq_len(G), function(g) numeric(p + 1))
  SXXt = lapply(seq_len(G), function(g) matrix(0, p + 1, p + 1))
  SYXt = lapply(seq_len(G), function(g) numeric(p + 1))
  
  for (i in seq_len(n)) {
    obs_idx_i = which(!is.na(X_obs[i, ]))
    mis_idx_i = which(is.na(X_obs[i, ]))
    xo_i = X_obs[i, obs_idx_i]
    Ui = ci = U[i]
    di = delta[i]
    in_Oy = (di == 1)
    in_M = (length(mis_idx_i) > 0)
    
    for (g in seq_len(G)) {
      if (in_Oy && !in_M) { # Case 1
        ss = case1(Ui, X_obs[i, ])
      } else if (in_Oy && in_M) { # Case 2
        cp = cond_params(xo_i,
                         mu[[g]],
                         Sigma[[g]],
                         Btilde[[g]],
                         sigma2[[g]],
                         obs_idx_i,
                         mis_idx_i)
        ss = case2(
          Ui,
          xo_i,
          cp$mu_igmO,
          cp$Sigma_gmmO,
          cp$beta_igm,
          cp$tau2_ig,
          cp$mu_igom,
          obs_idx_i,
          mis_idx_i,
          p
        )
      } else if (!in_Oy && !in_M) {# Case 3
        ss = case3(X_obs[i, ], ci, Btilde[[g]], sigma2[[g]], cens_type)
      } else {# Case 4
        ss = case4(xo_i,
                      ci,
                      mu[[g]],
                      Sigma[[g]],
                      Btilde[[g]],
                      sigma2[[g]],
                      obs_idx_i,
                      mis_idx_i,
                      p,
                      cens_type)
      }
      zig_i = zig[i, g]
      nhat[[g]] = nhat[[g]] + zig_i
      SY[[g]] = SY[[g]] + zig_i * ss$yt
      SY2[[g]] = SY2[[g]] + zig_i * ss$y2t
      SXt[[g]] = SXt[[g]] + zig_i * ss$xtt
      SXXt[[g]] = SXXt[[g]] + zig_i * ss$xxtt
      SYXt[[g]] = SYXt[[g]] + zig_i * ss$yxtt
    }
  }
  list(
    zig = zig,
    nhat = nhat,
    SY = SY,
    SY2 = SY2,
    SXt = SXt,
    SXXt = SXXt,
    SYXt = SYXt
  )
}

# =============================================================================
# M-Step
# =============================================================================
m_step = function(nhat, SY2, SXt, SXXt, SYXt, 
                  G, n, p, sigma2_floor= 1e-6) {
  pi_new = pmax(nhat / n, 1e-10)
  pi_new = pi_new / sum(pi_new)
  Btilde_new = vector("list", G)
  sigma2_new = numeric(G)
  mu_new = vector("list", G)
  Sigma_new = vector("list", G)
  for (g in seq_len(G)) {
    ng = nhat[[g]]
    Bg = as.vector(solve(SXXt[[g]] + 1e-8 * diag(p + 1), SYXt[[g]]))
    Btilde_new[[g]] = Bg
    rss = SY2[[g]] - 2 * as.numeric(SYXt[[g]] %*% Bg) +
      as.numeric(Bg %*% SXXt[[g]] %*% Bg)
    sigma2_new[[g]] = max(rss / ng, sigma2_floor)
    mg = SXt[[g]][-1] / ng
    mu_new[[g]] = mg
    Sg = SXXt[[g]][-1, -1] / ng - outer(mg, mg)
    Sg = (Sg + t(Sg)) / 2 + 1e-6 * diag(p)
    Sigma_new[[g]] = Sg
  }
  list(
    pi = pi_new,
    Btilde = Btilde_new,
    sigma2 = sigma2_new,
    mu = mu_new,
    Sigma = Sigma_new
  )
}

# =============================================================================
# Relabel components so that pi_1 >= pi_2 >= ... >= pi_G
# =============================================================================
relabel_components = function(pi, Btilde, sigma2, mu, Sigma) {
  ord = order(pi, decreasing = TRUE)
  list(
    pi = pi[ord],
    Btilde = Btilde[ord],
    sigma2 = sigma2[ord],
    mu = mu[ord],
    Sigma = Sigma[ord]
  )
}

# =============================================================================
# Observed-Data Log-Likelihood
# =============================================================================
observed_loglik = function(U,
                           delta,
                           X_obs,
                           pi,
                           Btilde,
                           sigma2,
                           mu,
                           Sigma,
                           G,
                           cens_type = "left") {
  n = nrow(X_obs)
  loglik = 0
  for (i in seq_len(n)) {
    obs_idx_i = which(!is.na(X_obs[i, ]))
    mis_idx_i = which(is.na(X_obs[i, ]))
    xo_i      = X_obs[i, obs_idx_i]
    log_fg    = numeric(G)
    for (g in seq_len(G))
      log_fg[g] = log(pi[g] + 1e-300) +
      log_fvig(
        xo_i,
        U[i],
        delta[i],
        mu[[g]],
        Sigma[[g]],
        Btilde[[g]],
        sigma2[[g]],
        obs_idx_i,
        mis_idx_i,
        cens_type
      )
    log_fg = pmax(log_fg, -500)   # floor: prevents all-(-Inf) situation
    lmax   = max(log_fg)
    loglik = loglik + lmax + log(sum(exp(log_fg - lmax)))
  }
  loglik
}

# =============================================================================
# Main EM Algorithm
# =============================================================================
cwm_em = function(U,
                  delta,
                  X_obs,
                  G,
                  pi_init = NULL,
                  Btilde_init = NULL,
                  sigma2_init = NULL,
                  mu_init = NULL,
                  Sigma_init = NULL,
                  max_iter = 200,
                  tol = 1e-5,
                  cens_type = "left",
                  verbose = TRUE){
  n = nrow(X_obs)
  p = ncol(X_obs)
  
  if (!(cens_type %in% c("left", "right")))
    stop("cens_type must be 'left' or 'right'")
  
  if (is.null(pi_init)) {
    set.seed(1)
    # For initialisation use observed columns only (use complete cases for K-means)
    X_imp = X_obs
    for (j in seq_len(p))
      X_imp[is.na(X_imp[, j]), j] = mean(X_obs[, j], na.rm = TRUE)
    km = kmeans(X_imp, centers = G, nstart = 10)
    labels = km$cluster
    pi = pmax(tabulate(labels, G) / n, 1e-3)
    pi = pi / sum(pi)
    mu = lapply(seq_len(G), function(g)
      colMeans(X_imp[labels == g, , drop = FALSE]))
    Sigma = lapply(seq_len(G), function(g) {
      Sg = cov(X_imp[labels == g, , drop = FALSE])
      if (is.null(Sg) || any(is.na(Sg)))
        diag(p)
      else
        Sg + 1e-3 * diag(p)
    })
    
    Btilde = lapply(seq_len(G), function(g) numeric(p + 1))
    sigma2 = as.list(rep(1.0, G))
    for (g in seq_len(G)) {
      # OLS on complete-case uncensored observations in cluster g
      idx_g = which(labels == g & delta == 1 & complete.cases(X_obs))
      if (length(idx_g) > p + 2) {
        Xk_aug = cbind(1, X_obs[idx_g, , drop = FALSE])
        Yk = U[idx_g]
        bt = tryCatch(
          as.vector(lm(Yk ~ Xk_aug - 1)$coefficients),
          error = function(e)
            numeric(p + 1)
        )
        Btilde[[g]] = bt
        resid_g     = Yk - Xk_aug %*% bt
        sigma2[[g]] = max(var(resid_g), 0.1)
      }
    }
  } else {
    pi = as.numeric(pi_init)
    Btilde = Btilde_init
    sigma2 = as.list(sigma2_init)
    mu = mu_init
    Sigma = Sigma_init
  }
  
  loglik_history  = numeric(max_iter)
  converged       = FALSE
  last_valid_iter = 0          
  
  # last iteration with a finite log-likelihood
  # Store previous iteration's state for rollback on failure
  pi_prev     = pi
  Btilde_prev = Btilde
  sigma2_prev = sigma2
  mu_prev     = mu
  Sigma_prev  = Sigma
  es_prev     = NULL
  
  best_loglik = -Inf
  best_pi = pi; best_Btilde = Btilde; best_sigma2 = sigma2
  best_mu = mu; best_Sigma = Sigma; Zbest = best_iter = 0
  
  for (iter in seq_len(max_iter)) {
    
    es = tryCatch(
      e_step(U, delta, X_obs, pi, Btilde, sigma2, mu, Sigma, G, cens_type),
      error = function(e) {
        if (verbose)
          cat(sprintf(
            "  [E-step failed at iter %d: %s] returning iter %d results.\n",
            iter, conditionMessage(e), iter - 1))
        NULL
      }
    )
    
    if (is.null(es)) {
      pi = pi_prev;  Btilde = Btilde_prev
      sigma2 = sigma2_prev;  mu = mu_prev
      Sigma = Sigma_prev;  es = es_prev
      break
    }
    
    ms = tryCatch(
      m_step(es$nhat, es$SY2, es$SXt, es$SXXt, es$SYXt, 
             G, n, p, sigma2_floor = 0.01 * var(U, na.rm = TRUE)),
      error = function(e) {
        if (verbose)
          cat(sprintf(
            "  [M-step failed at iter %d: %s] returning iter %d results.\n",
            iter, conditionMessage(e), iter - 1))
        NULL
      }
    )
    
    if (is.null(ms)) {
      pi = pi_prev;  Btilde = Btilde_prev
      sigma2 = sigma2_prev;  mu = mu_prev
      Sigma = Sigma_prev;  es = es_prev
      break
    }
    
    # Enforce pi_1 >= pi_2 >= ... >= pi_G
    rl = relabel_components(ms$pi, ms$Btilde, ms$sigma2, ms$mu, ms$Sigma)
    
    # -----------------------------------------------------------------
    # Log-likelihood — returns NA_real_ instead of throwing
    # -----------------------------------------------------------------
    loglik = tryCatch(
      observed_loglik(U, delta, X_obs,
                      rl$pi, rl$Btilde, rl$sigma2, rl$mu, rl$Sigma,
                      G, cens_type),
      error = function(e) NA_real_
    )
    
    # If log-likelihood is not finite, roll back and stop
    if (!is.finite(loglik)) {
      if (verbose)
        cat(sprintf(
          "  [Non-finite log-lik (%.4g) at iter %d] returning iter %d results.\n",
          loglik, iter, iter - 1))
      es = es_prev
      break
    }
    
    pi_prev = pi; pi = rl$pi
    Btilde_prev = Btilde;  Btilde = rl$Btilde
    sigma2_prev = sigma2;  sigma2 = rl$sigma2
    mu_prev = mu;      mu = rl$mu
    Sigma_prev = Sigma;   Sigma = rl$Sigma
    es_prev = es
    
    loglik_history[iter] = loglik
    last_valid_iter = iter
    
    if (loglik > best_loglik) {
      best_loglik = loglik
      best_pi = pi
      best_Btilde = Btilde
      best_sigma2 = sigma2
      best_mu = mu
      best_Sigma = Sigma
      Zbest = es$zig
      best_iter    = iter
    }
    
    if (verbose) {
      pi_str = paste(round(pi, 3), collapse = ", ")
      cat(sprintf("Iter %4d | log-lik = %10.4f | pi = [%s]\n",
                  iter, loglik, pi_str))
    }
    
    if (loglik < best_loglik - 50) {
      if (verbose)
        cat(sprintf(" [Divergence detected at iter %d: ll=%.2f vs best=%.2f] stopping.\n",
                    iter, loglik, best_loglik))
      break
    }
    
    if (iter > 1) {
      change = loglik - loglik_history[iter - 1]
      if (verbose && change < -1e-6)
        cat(sprintf(" [Note: log-lik decreased by %.2e at iter %d; check ridge/floor safeguards]\n",
                    -change, iter))
      if (abs(change) < tol) {
        if (verbose) cat(sprintf("Converged at iteration %d.\n", iter))
        converged = TRUE
        break
      }
    }
  }
  
  list(
    pi = best_pi,       
    Btilde = best_Btilde,
    sigma2 = best_sigma2,
    mu = best_mu,
    Sigma = best_Sigma, 
    best_iter = best_iter,
    zig = Zbest,
    loglik_history = loglik_history[seq_len(max(last_valid_iter, 1))],
    n_iter = last_valid_iter,
    converged = converged,
    cens_type = cens_type
  )
}

# =============================================================================
# Standard Error Estimation
# =============================================================================
compute_se = function(fit, U, delta, X_obs, G) {
  n = length(U)
  p = ncol(X_obs)
  cens_type = fit$cens_type 
  
  pi = fit$pi
  Btilde = fit$Btilde
  sigma2 = fit$sigma2
  mu = fit$mu
  Sigma = fit$Sigma
  
  # Re-run E-step with correct cens_type
  es  = e_step(U,
               delta,
               X_obs,
               pi,
               Btilde,
               sigma2,
               mu,
               Sigma,
               G,
               cens_type)
  zig = es$zig
  
  d_pi = G - 1
  d_Bg = (p + 1) * G
  d_s2 = G
  d_mu = p * G
  d_Sg = p * (p + 1) / 2 * G
  d_total = d_pi + d_Bg + d_s2 + d_mu + d_Sg
  Ie = matrix(0, d_total, d_total)
  
  for (i in seq_len(n)) {
    obs_idx_i = which(!is.na(X_obs[i, ]))
    mis_idx_i = which(is.na(X_obs[i, ]))
    in_Oy = (delta[i] == 1)
    in_M = (length(mis_idx_i) > 0)
    xo_i = X_obs[i, obs_idx_i]
    
    y2t_i = numeric(G)
    xtt_i = vector("list", G)
    xxtt_i = vector("list", G)
    yxtt_i = vector("list", G)
    
    for (g in seq_len(G)) {
      cp = cond_params(xo_i, mu[[g]], Sigma[[g]], Btilde[[g]], sigma2[[g]], obs_idx_i, mis_idx_i)
      if (in_Oy && !in_M) {
        ss = case1(U[i], X_obs[i, ])
      } else if (in_Oy && in_M) {
        ss = case2(
          U[i],
          xo_i,
          cp$mu_igmO,
          cp$Sigma_gmmO,
          cp$beta_igm,
          cp$tau2_ig,
          cp$mu_igom,
          obs_idx_i,
          mis_idx_i,
          p
        )
      } else if (!in_Oy && !in_M) {
        ss = case3(X_obs[i, ], U[i], Btilde[[g]], sigma2[[g]], cens_type)
      } else {
        ss = case4(
          xo_i,
          U[i],
          mu[[g]],
          Sigma[[g]],
          Btilde[[g]],
          sigma2[[g]],
          obs_idx_i,
          mis_idx_i,
          p,
          cens_type
        )
      }
      z = zig[i, g]
      y2t_i[g]    = z * ss$y2t
      xtt_i[[g]]  = z * ss$xtt
      xxtt_i[[g]] = z * ss$xxtt
      yxtt_i[[g]] = z * ss$yxtt
    }
    
    si = c()
    for (g in seq_len(G)) {
      z  = zig[i, g]
      zG = zig[i, G]
      Bg = Btilde[[g]]
      s2g = sigma2[[g]]
      mg = mu[[g]]
      Sg = Sigma[[g]]
      Sg_inv = solve(Sg)
      y2t = y2t_i[g]
      xtt = xtt_i[[g]]
      xxtt = xxtt_i[[g]]
      yxtt = yxtt_i[[g]]
      x_ig = xtt[-1]
      xx_ig = xxtt[-1, -1]
      
      if (g < G)
        si = c(si, z / pi[g] - zG / pi[G])
      
      si = c(si, as.vector((1 / s2g) * (yxtt - xxtt %*% Bg)))
      
      rss_i = y2t - 2 * as.numeric(yxtt %*% Bg) +
        as.numeric(Bg %*% xxtt %*% Bg)
      si = c(si, -z / (2 * s2g) + (1 / (2 * s2g ^ 2)) * rss_i)
      
      si = c(si, as.vector(Sg_inv %*% (x_ig - z * mg)))
      
      Swig = if (z > 1e-10)
        xx_ig / z - outer(x_ig / z, mg) - outer(mg, x_ig / z) + outer(mg, mg)
      else
        outer(mg, mg)
      
      for (r in seq_len(p)) {
        for (s in seq_len(r)) {
          dS = matrix(0, p, p)
          dS[r, s] = 1
          if (r != s)
            dS[s, r] = 1
          A_rs = Sg_inv %*% dS %*% Sg_inv
          si = c(si, -z / 2 * (sum(diag(
            Sg_inv %*% dS
          )) -
            sum(diag(
              A_rs %*% Swig
            ))))
        }
      }
    }
    Ie = Ie + outer(si, si)
  }
  
  Vtheta = tryCatch(
    solve(Ie),
    error = function(e) {
      warning("Information matrix singular; using pseudoinverse.")
      MASS::ginv(Ie)
    }
  )
  se_all = sqrt(pmax(diag(Vtheta), 0))
  idx = 1
  se_pi = se_all[idx:(idx + d_pi - 1)]
  idx = idx + d_pi
  se_Btilde = vector("list", G)
  for (g in seq_len(G)) {
    se_Btilde[[g]] = se_all[idx:(idx + p)]
    idx = idx + p + 1
  }
  se_sigma2 = se_all[idx:(idx + G - 1)]
  idx = idx + G
  se_mu = vector("list", G)
  for (g in seq_len(G)) {
    se_mu[[g]] = se_all[idx:(idx + p - 1)]
    idx = idx + p
  }
  d_tri = p * (p + 1) / 2
  se_Sigma = vector("list", G)
  for (g in seq_len(G)) {
    se_Sigma[[g]] = se_all[idx:(idx + d_tri - 1)]
    idx = idx + d_tri
  }
  
  list(
    se_pi = se_pi,
    se_Btilde = se_Btilde,
    se_sigma2 = se_sigma2,
    se_mu = se_mu,
    se_Sigma = se_Sigma,
    Ie = Ie,
    Vtheta = Vtheta
  )
}

# =============================================================================
# Model Selection and Clustering Performance Criteria
# =============================================================================
# Model selection:
#   AIC  = 2m - 2 * ell_max
#   BIC  = m * log(n) - 2 * ell_max
#   ICL  = = BIC + 2 * sum_i sum_g z_ig * log(z_ig)
# Clustering performance:
#   MCR = misclassification rate
#   RI = Rand index
#   ARI = adjusted Rand index
#   JCI = Jaccard coefficient index
#   Accuracy = proportion of correctly classified observations
#   Precision = TP / (TP + FP)  
#   Recall = TP / (TP + FN)   
#   F1 = 2 * Precision * Recall / (Precision + Recall)
#   Specificity = TN / (TN + FP)   
# =============================================================================
count_free_params = function(G, p)
  (2 * p + 3) * G + p * (p + 1) / 2 * G - 1

model_selection = function(fit, U, delta, X_obs, G, p) {
  n = length(U)
  loglik = observed_loglik(
    U,
    delta,
    X_obs,
    fit$pi,
    fit$Btilde,
    fit$sigma2,
    fit$mu,
    fit$Sigma,
    G,
    fit$cens_type
  )
  m   = count_free_params(G, p)
  AIC = 2 * m - 2 * loglik
  BIC = m * log(n) - 2 * loglik
  zig_safe = ifelse(fit$zig < 1e-300, 1, fit$zig) 
  ICL = BIC + 2 * sum(fit$zig * log(zig_safe))
  list(
    loglik = loglik,
    m = m,
    AIC = AIC,
    BIC = BIC,
    ICL = ICL
  )
}

assign_clusters = function(zig) apply(zig, 1, which.max)

permutations = function(G) {
  if (G == 1) return(matrix(1, 1, 1))
  perms_Gm1 = permutations(G - 1)
  n_prev     = nrow(perms_Gm1)
  result     = matrix(0, G * n_prev, G)
  for (pos in seq_len(G)) {
    rows              = ((pos - 1) * n_prev + 1):(pos * n_prev)
    result[rows, 1]   = pos
    result[rows, 2:G] = perms_Gm1 + (perms_Gm1 >= pos)
  }
  result
}
best_relabelling = function(true_labels, est_labels, G) {
  perms = permutations(G)
  best_err = 1.0
  best_lab = est_labels
  for (k in seq_len(nrow(perms))) {
    relabelled = perms[k, ][est_labels]
    err = mean(relabelled != true_labels)
    if (err < best_err) {
      best_err = err
      best_lab = relabelled
    }
  }
  best_lab
}

mcr = function(true_labels, est_labels, G) {
  mean(best_relabelling(true_labels, est_labels, G) != true_labels)
}

rand_index = function(true_labels, est_labels) {
  same_true = outer(true_labels, true_labels, "==")
  same_est = outer(est_labels,  est_labels,  "==")
  ut = upper.tri(same_true)
  agree = sum((same_true & same_est)[ut]) +
    sum((!same_true & !same_est)[ut])
  total = sum(ut)
  agree / total
}

adjusted_rand_index = function(true_labels, est_labels) {
  tbl = table(true_labels, est_labels)
  n = length(true_labels)
  a = rowSums(tbl)
  b = colSums(tbl)
  sum_nij = sum(choose(tbl, 2))
  sum_ai = sum(choose(a, 2))
  sum_bj = sum(choose(b, 2))
  C_n2 = choose(n, 2)
  expected = sum_ai * sum_bj / C_n2
  max_idx = (sum_ai + sum_bj) / 2
  if (abs(max_idx - expected) < 1e-10) return(1.0)
  (sum_nij - expected) / (max_idx - expected)
}

jaccard_index = function(true_labels, est_labels) {
  same_true = outer(true_labels, true_labels, "==")
  same_est  = outer(est_labels,  est_labels,  "==")
  ut        = upper.tri(same_true)
  TP = sum( same_true[ut] &  same_est[ut])
  FP = sum(!same_true[ut] &  same_est[ut])
  FN = sum( same_true[ut] & !same_est[ut])
  if ((TP + FP + FN) == 0) return(1.0)
  TP / (TP + FP + FN)
}

confusion_counts = function(true_labels, est_labels, g) {
  true_pos = (true_labels == g)
  pred_pos = (est_labels  == g)
  TP = sum( true_pos &  pred_pos)
  FP = sum(!true_pos &  pred_pos)
  TN = sum(!true_pos & !pred_pos)
  FN = sum( true_pos & !pred_pos)
  list(TP = TP, FP = FP, TN = TN, FN = FN)
}

multiclass_metrics = function(true_labels, est_labels, G) {
  n = length(true_labels)
  acc_vec  = numeric(G)
  prec_vec = numeric(G)
  rec_vec  = numeric(G)
  f1_vec   = numeric(G)
  spec_vec = numeric(G)
  
  for (g in seq_len(G)) {
    cc = confusion_counts(true_labels, est_labels, g)
    acc_vec[g]  = (cc$TP + cc$TN) / n
    prec_vec[g] = if ((cc$TP + cc$FP) > 0)
      cc$TP / (cc$TP + cc$FP) else 0
    rec_vec[g]  = if ((cc$TP + cc$FN) > 0)
      cc$TP / (cc$TP + cc$FN) else 0
    f1_vec[g]   = if ((prec_vec[g] + rec_vec[g]) > 0)
      2 * prec_vec[g] * rec_vec[g] / (prec_vec[g] + rec_vec[g]) else 0
    spec_vec[g] = if ((cc$TN + cc$FP) > 0)
      cc$TN / (cc$TN + cc$FP) else 0
  }
  list(
    Accuracy = mean(acc_vec),
    Precision = mean(prec_vec),
    Recall = mean(rec_vec),
    F1 = mean(f1_vec),
    Specificity = mean(spec_vec)
  )
}

compute_criteria = function(fit, U, delta, X_obs, G, p,
                            true_labels = NULL) {
  ms = model_selection(fit, U, delta, X_obs, G, p)
  result = list(
    loglik = ms$loglik,
    m = ms$m,
    AIC = ms$AIC,
    BIC = ms$BIC,
    ICL = ms$ICL,
    entropy = ms$entropy
  )
  
  if (!is.null(true_labels)) {
    raw_labels = assign_clusters(fit$zig)
    est_labels = best_relabelling(true_labels, raw_labels, G)
    result$MCR = mean(est_labels != true_labels)
    result$RI = rand_index(true_labels, est_labels)
    result$ARI = adjusted_rand_index(true_labels, est_labels)
    result$JCI = jaccard_index(true_labels, est_labels)
    mm = multiclass_metrics(true_labels, est_labels, G)
    result$Accuracy = mm$Accuracy
    result$Precision = mm$Precision
    result$Recall = mm$Recall
    result$F1 = mm$F1
    result$Specificity = mm$Specificity
    result$est_labels = est_labels
  }
  result
}

# =============================================================================
# Simulate Data 
# =============================================================================
simulate_cwm = function(n = 600,
                        G = 2,
                        p = 3,
                        pi_true = NULL,
                        Btilde_true = NULL,
                        sigma2_true = NULL,
                        mu_true = NULL,
                        Sigma_true = NULL,
                        censoring_rate = 0.3,
                        missing_rate = 0.3,
                        seed = 42,
                        c_cens = 1,
                        option1 = F,
                        cens_type = "left") {
  set.seed(seed)
  
  if (!(cens_type %in% c("left", "right")))
    stop("cens_type must be 'left' or 'right'")
  
  if (is.null(pi_true)) pi_true = rep(1 / G, G)
  stopifnot(length(pi_true) == G, abs(sum(pi_true) - 1) < 1e-10)
  
  if (is.null(Btilde_true))
    Btilde_true = lapply(seq_len(G), function(g)
      c(0, (-1) ^ g * seq( 0.5, by = 0.5, length.out = p)))
  stopifnot(length(Btilde_true) == G, all(sapply(Btilde_true, length) == p + 1))
  
  if (is.null(sigma2_true))
    sigma2_true = as.list(rep(1.0, G))
  stopifnot(length(sigma2_true) == G, all(sapply(sigma2_true, function(s)
    s > 0)))
  
  if (is.null(mu_true)) {
    mu_true = lapply(seq_len(G), function(g) {
      m = rep(0, p)
      m[1] = (g - (G + 1) / 2) * 2
      m
    })
  }
  stopifnot(length(mu_true) == G, all(sapply(mu_true, length) == p))
  
  if (is.null(Sigma_true)) {
    set.seed(seed + 1)
    Sigma_true = lapply(seq_len(G), function(g) {
      A = matrix(rnorm(p * p, sd = 0.3), p, p)
      t(A) %*% A + diag(p)
    })
  }
  
  Z = sample(seq_len(G), n, replace = TRUE, prob = pi_true)
  X = matrix(0, n, p)
  Y = numeric(n)
  for (i in seq_len(n)) {
    g = Z[i]
    X[i, ] = mvrnorm(1, mu = mu_true[[g]], Sigma = Sigma_true[[g]])
    Y[i] = Btilde_true[[g]][1] +
      X[i, ] %*% Btilde_true[[g]][-1] +
      rnorm(1, 0, sqrt(sigma2_true[[g]]))
  }
  
  if (option1) {
    NC = floor(n * censoring_rate) + 1
    IND = sort(sample(seq_len(n), size = NC, replace = FALSE))
    delta = rep(1L, n)
    U = Y
    
    for (i in IND) {
      u2 = runif(1, 0, c_cens)
      if (cens_type == "left") {
        # Left-censored: c_i = Y_i + u2  =>  Y_i < c_i
        C_vec = Y[i] + u2
      } else {
        # Right-censored: c_i = Y_i - u2  =>  Y_i > c_i
        C_vec = Y[i] - u2
      }
      delta[i] = 0L
      U[i] = C_vec
    }
  } else {
    q_lo = quantile(Y, censoring_rate / 2)
    q_hi = quantile(Y, censoring_rate)
    C_vec = runif(n, q_lo, q_hi)
    if (cens_type == "left") {
      delta = as.integer(Y >= C_vec)
    } else {
      delta = as.integer(Y <= C_vec)
    }
    U = ifelse(delta == 1, Y, C_vec)
  }
  
  gener.na = function(X, na.rate)
  {
    n = nrow(X)
    p = ncol(X)
    num.na = floor(n*p*na.rate)
    keep.part = sample(p, n, replace = T) + p * 0:(n-1)
    na.posi = tabulate(sample((1:(n*p))[-keep.part], num.na), nbins = n*p)
    na.posi = matrix(na.posi, ncol = p, byrow = T)
    X[na.posi == 1] = NA
    return(X)
  }
  X_obs = gener.na(X, missing_rate)
  # X_obs = X
  # for (i in seq_len(n))
  #   for (j in seq_len(p))
  #     if (runif(1) < missing_rate)
  #       X_obs[i, j] = NA
  # 
  # all_missing = apply(is.na(X_obs), 1, all)
  # for (i in which(all_missing)) {
  #   j_keep = sample(seq_len(p), 1)
  #   X_obs[i, j_keep] = X[i, j_keep]
  # }
  
  list(
    U = U,
    delta = delta,
    X_obs = X_obs,
    X_true = X,
    Y_true = Y,
    Z_true = Z,
    pi_true = pi_true,
    Btilde_true = Btilde_true,
    sigma2_true = sigma2_true,
    mu_true = mu_true,
    Sigma_true = Sigma_true,
    cens_type = cens_type
  )
}

# =============================================================================
# print estimates Functions
# =============================================================================
print_estimates = function(fit, se, G, p) {
  cat("\n=== ML Estimates with Standard Errors ===\n\n")
  
  cat("Mixing weights (pi_1 >= pi_2 >= ... >= pi_G):\n")
  for (g in seq_len(G - 1)) {
    cat(sprintf(" pi_%d:  est = %.4f,  SE = %.4f\n", g, fit$pi[g], se$se_pi[g]))
  }
  cat(sprintf(" pi_%d:  est = %.4f  (derived: 1 - sum of others)\n", G, fit$pi[G]))
  
  for (g in seq_len(G)) {
    cat(sprintf("\nComponent %d:\n", g))
    Bt = fit$Btilde[[g]]
    SEb = se$se_Btilde[[g]]
    cat(sprintf("  beta~_%d:\n", g))
    cat(sprintf("    intercept:  est = %8.4f,  SE = %.4f\n", Bt[1], SEb[1]))
    for (j in seq_len(p))
      cat(sprintf("    slope_%d:    est = %8.4f,  SE = %.4f\n", j, Bt[j + 1], SEb[j + 1]))
    
    cat(sprintf(
      "  sigma2_%d:   est = %8.4f,  SE = %.4f\n",
      g,
      fit$sigma2[[g]],
      se$se_sigma2[g]
    ))
    
    cat(sprintf("  mu_%d:\n", g))
    for (j in seq_len(p))
      cat(sprintf(
        "    mu_%d[%d]:   est = %8.4f,  SE = %.4f\n",
        g,
        j,
        fit$mu[[g]][j],
        se$se_mu[[g]][j]
      ))
    
    cat(sprintf("  Sigma_%d (lower triangle):\n", g))
    Sg = fit$Sigma[[g]]
    se_Sg = se$se_Sigma[[g]]
    idx = 1
    for (r in seq_len(p)) {
      for (s in seq_len(r)) {
        cat(sprintf(
          "    Sigma_%d[%d,%d]: est = %8.4f,  SE = %.4f\n",
          g,
          r,
          s,
          Sg[r, s],
          se_Sg[idx]
        ))
        idx = idx + 1
      }
    }
  }
}