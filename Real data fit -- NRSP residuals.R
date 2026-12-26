
library(readr)
library(ggplot2)
library(dplyr)
library(tidyr)

source("cwm_mcem_general.R")

data = read_tsv("clinical_data.tsv")

X = as.matrix(data %>%
                     dplyr::select(
                       "Diagnosis Age", "Aneuploidy Score",
                       "Buffa Hypoxia Score", "Fraction Genome Altered",
                       "MSI MANTIS Score", "MSIsensor Score",
                       "Mutation Count", "Tumor Break Load",
                       "TMB (nonsynonymous)", "Winter Hypoxia Score"
                     ))

colnames(X) = c("x1","x2","x3","x4","x5","x6","x7","x8","x9","x10")
X = scale(X)

Y = data %>%
  dplyr::select(time = `Overall Survival (Months)`) %>%
  mutate(
    delta = case_when(
      data$`Overall Survival Status` == "0:LIVING" ~ 0,
      TRUE ~ 1
    ),
    G = case_when(
      data$`Person Neoplasm Cancer Status` == "Tumor Free"  ~ 2,
      data$`Person Neoplasm Cancer Status` == "With Tumor"  ~ 1,
      TRUE                                                   ~ 3
    ),
    X_obs = X
  )

table(Y$delta)
table(Y$G)

Data.fit = Y %>% filter(G < 3)

# b = boxcox (lm(Data.fit$time ~ 1), plotit = F)
# lambda = b$x[ which.max(b$y)]
# lambda

#y = (Data.fit$time^lambda - 1)/lambda
y = sqrt(Data.fit$time)
hist(y, freq = F)

Data.fit$time = y

fit = cwm_em(
  U = (Data.fit$time),
  delta = Data.fit$delta,
  X_obs = Data.fit$X_obs,
  G = 2,
  max_iter = 500,
  tol = 1e-5,
  verbose = TRUE,
  cens_type = "right"
)

fit$pi
fit$Btilde
fit$sigma2
fit$mu
fit$Sigma

fitting_acuracy = compute_criteria(fit, 
                                   U = (Data.fit$time),
                                   delta = Data.fit$delta,
                                   X_obs = Data.fit$X_obs, 
                                   G = 2, 
                                   p = length(fit$mu[[1]]),
                                   true_labels = Data.fit$G)

table(Data.fit$G, fitting_acuracy$est_labels)

se = compute_se(
  fit = fit,
  U = (Data.fit$time),
  delta = Data.fit$delta,
  X_obs = Data.fit$X_obs,
  G = 2
)


Data.est = Y %>% filter(G == 3)
e_st_est = e_step(U = (Data.est$time),
                  delta = Data.est$delta,
                  X_obs = Data.est$X_obs, 
                  fit$pi,
                  fit$Btilde,
                  fit$sigma2,
                  fit$mu,
                  fit$Sigma,
                  G = 2, 
                  cens_type = "right")

table(assign_clusters(e_st_est$zig))
table(Data.est$G, assign_clusters$est_labels)


# =============================================================================
#  Normalized randomized survival probability (NRSP) residuals for the CWM-MC
# =============================================================================

nrsp_setup = function(fit, U, delta, X, G, cens_type = "right") {
  n = length(U); p = ncol(X)
  P = numeric(n); fitted = numeric(n)
  for (i in seq_len(n)) {
    obs = which(!is.na(X[i, ])); mis = which(is.na(X[i, ]))
    xo  = X[i, obs]
    lw = mw = sd_ = numeric(G)
    for (g in seq_len(G)) {
      cp = cond_params(xo, fit$mu[[g]], fit$Sigma[[g]], fit$Btilde[[g]],
                       fit$sigma2[[g]], obs, mis)
      lw[g]  = log(fit$pi[g]) +
        log_dmvn(xo, fit$mu[[g]][obs], fit$Sigma[[g]][obs, obs, drop = FALSE])
      mw[g]  = cp$mu_igom
      sd_[g] = sqrt(cp$tau2_ig)
    }
    w = exp(lw - max(lw)); w = w / sum(w)                  # w_ig
    fitted[i] = sum(w * mw)                                # E[Y_i | x_i^o]
    tail = if (cens_type == "right") pnorm(U[i], mw, sd_, lower.tail = FALSE)
    else                      pnorm(U[i], mw, sd_)
    P[i] = sum(w * tail)
  }
  list(P = P, fitted = fitted, delta = delta, cens_type = cens_type)
}

nrsp_draw = function(setup, J = 1000, seed = 1) {
  set.seed(seed)
  n = length(setup$P)
  cens = which(setup$delta == 0)
  R = matrix(setup$P, n, J)
  R[cens, ] = R[cens, ] * matrix(runif(length(cens) * J), length(cens), J)
  eps = 1e-12
  qnorm(pmin(pmax(R, eps), 1 - eps))
}

pmin_bound = function(p) {
  J = length(p); ps = sort(p)
  min(pmin(1, ps * J / seq_len(J)))
}

nrsp_tests = function(res, fitted, k = 10) {
  J = ncol(res)
  grp = cut(fitted, breaks = k)
  p_sw  = apply(res, 2, function(r) shapiro.test(r)$p.value)
  p_aov = apply(res, 2, function(r) {
    a = anova(lm(r ~ grp)); a[["Pr(>F)"]][1] })
  summ = function(p) c(median_p = median(p), prop_lt_0.05 = mean(p < 0.05),
                       p_min = pmin_bound(p))
  list(SW = summ(p_sw), AOV = summ(p_aov), p_SW = p_sw, p_AOV = p_aov)
}


nrsp_plot = function(setup, res, tests, rep = 1, band = TRUE, return_list = FALSE,
                     base_size = 11,
                     layout = c("auto", "patchwork", "gridExtra", "list")) {
  layout = match.arg(layout)
  r    = res[, rep]
  cens = factor(ifelse(setup$delta == 0, "Censored", "Uncensored"),
                levels = c("Uncensored", "Censored"))
  n    = length(r)
  cols   = c(Uncensored = "darkgreen", Censored = "red")
  shapes = c(Uncensored = 17, Censored = 19)
  p_sw   = tests$p_SW[rep]
  p_min  = as.numeric(tests$SW["p_min"])
  
  # ---- Panel 1: normal QQ plot with the N(0,1) reference line ----------------
  qq = qqnorm(r, plot.it = FALSE)
  d1 = data.frame(theo = qq$x, samp = qq$y, cens = cens)
  p1 = ggplot(d1, aes(theo, samp))
  if (band) {   
    idx = seq_len(n); th = qnorm(ppoints(n))
    env = data.frame(theo = th,
                     lo = qnorm(qbeta(0.025, idx, n - idx + 1)),
                     hi = qnorm(qbeta(0.975, idx, n - idx + 1)))
    p1 = p1 + geom_ribbon(data = env, aes(x = theo, ymin = lo, ymax = hi),
                          inherit.aes = FALSE, fill = "grey80", alpha = 0.6)
  }
  p1 = p1 +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "blue") +
    geom_point(aes(colour = cens, shape = cens), size = 1.8, stroke = 0.7) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_shape_manual(values = shapes, name = NULL) +
    labs(title = "NRSP QQ plot",
         subtitle = sprintf("Shapiro-Wilk p = %.3f", p_sw),
         x = "Theoretical quantiles", y = "Sample quantiles") +
    theme_bw(base_size = base_size)
  
  # ---- Panel 2: residuals versus fitted values -------------------------------
  d2 = data.frame(fitted = setup$fitted, r = r, cens = cens)
  p2 = ggplot(d2, aes(fitted, r)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "blue") +
    geom_point(aes(colour = cens, shape = cens), size = 1.8, stroke = 0.7) +
    geom_smooth(method = "loess", formula = y ~ x, colour = "black",
                fill = "grey60", linewidth = 0.8, se = TRUE) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_shape_manual(values = shapes, name = NULL) +
    labs(title = "NRSP residuals vs fitted values",
         x = "Fitted value E[Y | observed covariates]", y = "NRSP residual") +
    theme_bw(base_size = base_size)
  
  # ---- Panel 3: replicated Shapiro-Wilk p-values -----------------------------
  d3 = data.frame(p = tests$p_SW)
  p3 = ggplot(d3, aes(p)) +
    geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey70", colour = "white") +
    geom_vline(xintercept = p_min, colour = "red", linewidth = 0.9) +
    geom_vline(xintercept = 0.05, colour = "black", linetype = "dotted") +
    labs(title = "Replicated Shapiro-Wilk p-values",
         subtitle = sprintf("red line: p_min = %.3g; dotted line: 0.05", p_min),
         x = "SW p-value", y = "Frequency") +
    theme_bw(base_size = base_size)
  
  panels = list(qq = p1, fit = p2, pval = p3)
  if (return_list || layout == "list") return(panels)
  
  out = NULL
  
  if (layout %in% c("auto", "patchwork") && requireNamespace("patchwork", quietly = TRUE)) {
    out = tryCatch({
      o = patchwork::wrap_plots(p1, p2, p3, nrow = 1, guides = "collect") +
        patchwork::plot_annotation(theme = theme(legend.position = "bottom"))
      print(o); o
    }, error = function(e) {
      message("patchwork layout failed (", conditionMessage(e), "). ",
              "Try install.packages('patchwork') to update it. Using gridExtra instead.")
      NULL
    })
  }
  
  if (is.null(out) && layout != "patchwork" && requireNamespace("gridExtra", quietly = TRUE)) {
    out = gridExtra::arrangeGrob(p1 + theme(legend.position = "bottom"),
                                 p2 + theme(legend.position = "bottom"), p3, 
                                 nrow = 1)
    grid::grid.newpage(); grid::grid.draw(out)
  }
  
  if (is.null(out)) {
    warning("Could not build the 3-panel layout; returning the panels as a list.")
    return(panels)
  }
  invisible(out)
}

nrsp_diagnose = function(fit, U, delta, X, G, cens_type = "right",
                         J = 1000, k = 10, seed = 1, plot = TRUE, ...) {
  setup = nrsp_setup(fit, U, delta, X, G, cens_type)
  res   = nrsp_draw(setup, J, seed)
  tests = nrsp_tests(res, setup$fitted, k)
  fig   = if (plot) nrsp_plot(setup, res, tests, ...) else NULL
  list(setup = setup, res = res, tests = tests, plot = fig)
}

nrsp_cv = function(U, delta, X, G, cens_type = "right", K = 5,
                   max_iter = 500, tol = 1e-5, J = 1000, k = 10, seed = 1,
                   ncores = 1, plot = TRUE, ...) {
  n = length(U); set.seed(seed)
  fold = sample(rep_len(seq_len(K), n))        # folds are generated once, up front
  one_fold = function(f) {
    te = which(fold == f); tr = which(fold != f)
    fit = tryCatch(cwm_em(U[tr], delta[tr], X[tr, , drop = FALSE], G = G,
                          max_iter = max_iter, tol = tol, cens_type = cens_type,
                          verbose = FALSE), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    st = nrsp_setup(fit, U[te], delta[te], X[te, , drop = FALSE], G, cens_type)
    list(te = te, P = st$P, fitted = st$fitted, converged = isTRUE(fit$converged))
  }
  if (ncores > 1 && .Platform$OS.type == "windows") {
    message("Parallel folds are not available on Windows; using ncores = 1."); ncores = 1
  }
  out = if (ncores > 1) parallel::mclapply(seq_len(K), one_fold, mc.cores = min(ncores, K))
  else lapply(seq_len(K), one_fold)
  good = !vapply(out, function(o) is.null(o) || inherits(o, "try-error"), logical(1))
  if (!any(good)) stop("All cross-validation fits failed.")
  if (!all(good)) warning(sprintf("%d of %d fold fits failed; their patients are excluded.",
                                  sum(!good), K))
  P = fitted = rep(NA_real_, n)
  for (o in out[good]) { P[o$te] = o$P; fitted[o$te] = o$fitted }
  conv = vapply(out[good], function(o) o$converged, logical(1))
  if (!all(conv)) warning(sprintf("%d of %d fold fits did not converge within max_iter.",
                                  sum(!conv), sum(good)))
  ok = !is.na(P)
  setup = list(P = P[ok], fitted = fitted[ok], delta = delta[ok], cens_type = cens_type)
  res   = nrsp_draw(setup, J, seed)
  tests = nrsp_tests(res, setup$fitted, k)
  fig   = if (plot) nrsp_plot(setup, res, tests, ...) else NULL
  list(setup = setup, res = res, tests = tests, plot = fig,
       n_used = sum(ok), folds_converged = conv, fold = fold)
}

U = (Data.fit$time) 

# in-sample:
d  = nrsp_diagnose(fit, U, Data.fit$delta, Data.fit$X_obs, G = 2, cens_type = "right", band = T)

# cross-validated
dc = nrsp_cv(U, Data.fit$delta, Data.fit$X_obs, G = 2, cens_type = "right", K = 5)

dc$tests$SW; dc$tests$AOV


