
# ---- metrics ----------------------------------------------------------------
auc_rank = function(score, is_pos) {
  n1 = sum(is_pos); n0 = sum(!is_pos)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r = rank(score)
  (sum(r[is_pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

class_metrics = function(truth, pred, score, pos_label) {
  is_pos = truth == pos_label
  sens = if (any(is_pos))  mean(pred[is_pos] == pos_label)  else NA_real_
  spec = if (any(!is_pos)) mean(pred[!is_pos] != pos_label) else NA_real_
  c(MCR = mean(pred != truth), Sens = sens, Spec = spec,
    BalAcc = mean(c(sens, spec)), AUC = auc_rank(score, is_pos))
}

subset_data = function(d, idx)
  list(U = d$U[idx], delta = d$delta[idx],
       X = d$X[idx, , drop = FALSE], lab = d$lab[idx])

fit_cwm_safe = function(d, G, cens_type, max_iter, tol)
  tryCatch(
    cwm_em(U = d$U, delta = d$delta, X_obs = d$X, G = G, max_iter = max_iter,
           tol = tol, cens_type = cens_type, verbose = FALSE),
    error = function(e) NULL)

post_probs = function(fit, d, G, cens_type)
  compute_zig(d$U, d$delta, d$X, fit$pi, fit$Btilde, fit$sigma2,
              fit$mu, fit$Sigma, G, cens_type)

# map[k] = class assigned to component k, chosen on the TRAINING patients
match_components = function(zig_train, lab_train, G) {
  comp  = max.col(zig_train, ties.method = "first")
  perms = permutations(G)
  acc   = apply(perms, 1, function(pm) mean(pm[comp] == lab_train))
  perms[which.max(acc), ]
}

na_row = function(method) {
  data.frame(method = method, subset = "all", n_test = NA_integer_,
             MCR = NA_real_, Sens = NA_real_, Spec = NA_real_,
             BalAcc = NA_real_, AUC = NA_real_, baseline_MCR = NA_real_,
             train_MCR = NA_real_, n_train = NA_integer_,
             converged = NA, n_iter = NA_integer_, failed = TRUE)
}

# ---- one fold ---------------------------------------------------------------
eval_fold = function(d, train_idx, test_idx, G, cens_type, pos_label,
                     include_drop, max_iter, tol) {
  tr = subset_data(d, train_idx)
  te = subset_data(d, test_idx)
  te_cc = complete.cases(te$X)
  
  methods = list("CWM-MC" = tr)
  if (include_drop)
    methods[["Drop"]] = subset_data(tr, which(complete.cases(tr$X)))
  
  maj = as.integer(names(which.max(table(tr$lab))))   # majority class (train)
  base_all = mean(te$lab != maj)
  base_cc  = mean(te$lab[te_cc] != maj)
  
  rows = list()
  for (m in names(methods)) {
    dm  = methods[[m]]
    fit = fit_cwm_safe(dm, G, cens_type, max_iter, tol)
    if (is.null(fit)) { rows[[length(rows) + 1]] = na_row(m); next }
    
    ztr = post_probs(fit, dm, G, cens_type)
    map = match_components(ztr, dm$lab, G)
    train_mcr = mean(map[max.col(ztr, ties.method = "first")] != dm$lab)
    
    zte   = post_probs(fit, te, G, cens_type)
    pred  = map[max.col(zte, ties.method = "first")]
    score = zte[, which(map == pos_label)[1]]
    
    for (sub in c("all", "complete")) {
      idx = if (sub == "all") seq_along(te$lab) else which(te_cc)
      cm  = class_metrics(te$lab[idx], pred[idx], score[idx], pos_label)
      rows[[length(rows) + 1]] = data.frame(
        method = m, subset = sub, n_test = length(idx), t(cm),
        baseline_MCR = if (sub == "all") base_all else base_cc,
        train_MCR = train_mcr, n_train = length(dm$lab),
        converged = fit$converged, n_iter = fit$n_iter, failed = FALSE)
    }
  }
  do.call(rbind, rows)
}

# ---- summary over repeats ---------------------------------------------------
summarise_cv = function(res) {
  res = res[!res$failed, ]
  metrics = c("MCR", "Sens", "Spec", "BalAcc", "AUC", "baseline_MCR", "train_MCR")
  # average over the K folds within each repeat, then mean/SD over the repeats
  per_rep = aggregate(res[, metrics],
                      by = list(method = res$method, subset = res$subset,
                                rep = res$rep),
                      FUN = mean, na.rm = TRUE)
  keys = unique(per_rep[, c("method", "subset")])
  rows = lapply(seq_len(nrow(keys)), function(i) {
    s = per_rep[per_rep$method == keys$method[i] &
                  per_rep$subset == keys$subset[i], ]
    v = unlist(lapply(metrics, function(m)
      c(mean(s[[m]], na.rm = TRUE), sd(s[[m]], na.rm = TRUE))))
    names(v) = as.vector(rbind(paste0(metrics, "_mean"), paste0(metrics, "_sd")))
    data.frame(keys[i, ], n_repeats = nrow(s), t(v), row.names = NULL)
  })
  do.call(rbind, rows)
}


# U      : (transformed) response, e.g. log survival time
# delta  : 1 = uncensored, 0 = censored
# X      : covariate matrix with NA for missing entries
# lab    : known class labels coded 1..G
cv_cwm = function(U, delta, X, lab, K = 5, repeats = 20, G = 2,
                  cens_type = "right", pos_label = 1, include_drop = TRUE,
                  max_iter = 500, tol = 1e-5, ncores = 1, seed = 2026) {
  stopifnot(length(U) == length(delta), length(U) == nrow(X),
            length(U) == length(lab), all(lab %in% seq_len(G)))
  d = list(U = U, delta = delta, X = X, lab = lab)
  n = length(lab)
  
  # stratified folds, generated once for all repeats
  set.seed(seed)
  fold_id = matrix(0L, n, repeats)
  for (r in seq_len(repeats))
    for (cl in unique(lab)) {
      idx = which(lab == cl)
      fold_id[idx, r] = sample(rep_len(seq_len(K), length(idx)))
    }
  
  tasks = expand.grid(rep = seq_len(repeats), fold = seq_len(K))
  run_one = function(t) {
    r = tasks$rep[t]; k = tasks$fold[t]
    test_idx  = which(fold_id[, r] == k)
    train_idx = setdiff(seq_len(n), test_idx)
    out = eval_fold(d, train_idx, test_idx, G, cens_type, pos_label,
                    include_drop, max_iter, tol)
    out$rep = r; out$fold = k
    out
  }
  res = if (ncores > 1)
    parallel::mclapply(seq_len(nrow(tasks)), run_one, mc.cores = ncores)
  else
    lapply(seq_len(nrow(tasks)), run_one)
  
  ok  = !vapply(res, inherits, logical(1), what = "try-error")
  res = do.call(rbind, res[ok])
  
  fit_info = do.call(rbind, lapply(split(res, res$method), function(s) {
    s1 = s[s$subset == "all", ]
    data.frame(method = s$method[1], fits = nrow(s1), failed = sum(s1$failed),
               prop_converged = mean(s1$converged, na.rm = TRUE),
               median_iter = median(s1$n_iter, na.rm = TRUE))
  }))
  
  list(folds = res, summary = summarise_cv(res), fit_info = fit_info,
       tasks_lost = sum(!ok))
}

# ---- final fit on all labelled patients + assignment of new patients --------
assign_new = function(U, delta, X, lab, U_new, delta_new, X_new, G = 2,
                      cens_type = "right", pos_label = 1,
                      max_iter = 500, tol = 1e-5) {
  d   = list(U = U, delta = delta, X = X, lab = lab)
  fit = fit_cwm_safe(d, G, cens_type, max_iter, tol)
  if (is.null(fit)) stop("Final fit failed.")
  ztr = post_probs(fit, d, G, cens_type)
  map = match_components(ztr, lab, G)
  dn  = list(U = U_new, delta = delta_new, X = X_new)
  zn  = post_probs(fit, dn, G, cens_type)
  pred = map[max.col(zn, ties.method = "first")]
  list(fit = fit, map = map,
       train_MCR = mean(map[max.col(ztr, ties.method = "first")] != lab),
       assignment = table(factor(pred, levels = seq_len(G))),
       mean_max_posterior = mean(apply(zn, 1, max)),
       posterior = zn, pred = pred)
}

# Descriptive comparison of two groups (e.g. labelled vs unlabelled patients)
describe_group = function(U, delta, X, name) {
  data.frame(group = name, n = length(U),
             pct_censored = 100 * mean(delta == 0),
             median_response = median(U),
             pct_missing_entries = 100 * mean(is.na(X)),
             pct_complete_cases = 100 * mean(complete.cases(X)))
}
