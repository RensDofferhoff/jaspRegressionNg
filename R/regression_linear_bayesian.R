# Bayesian Linear Regression (BAS::bas.lm, Model Comparison, BMA/HPM/MPM, Plots)

RegressionLinearBayesianOptions <- jaspNg::jasp_options(
  model_terms = jaspNg::opt_list(default = list()),
  dependent = jaspNg::opt_var(default = NULL),
  covariates = jaspNg::opt_vars(default = character(0)),
  weights = jaspNg::opt_var(default = NULL),
  posterior_summary_table = jaspNg::opt_bool(default = FALSE),
  effects_type = jaspNg::opt_enum(c("allModels", "matchedModels"), default = "allModels"),
  posterior_summary_plot = jaspNg::opt_bool(default = FALSE),
  posterior_summary_plot_without_intercept = jaspNg::opt_bool(default = FALSE),
  summary_type = jaspNg::opt_enum(c("best", "complex", "median", "averaged"), default = "averaged"),
  posterior_summary_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
  bayes_factor_order = jaspNg::opt_enum(c("bestModelTop", "nullModelTop"), default = "bestModelTop"),
  models_shown = jaspNg::opt_enum(c("unlimited", "limited"), default = "limited"),
  num_models_shown = jaspNg::opt_int(default = 10L, min = 1L),
  descriptives = jaspNg::opt_bool(default = FALSE),
  inclusion_probabilities_plot = jaspNg::opt_bool(default = FALSE),
  marginal_posterior_plot = jaspNg::opt_bool(default = FALSE),
  log_posterior_odds_plot = jaspNg::opt_bool(default = FALSE),
  model_complexity_plot = jaspNg::opt_bool(default = FALSE),
  model_probabilities_plot = jaspNg::opt_bool(default = FALSE),
  residuals_vs_fitted_plot = jaspNg::opt_bool(default = FALSE),
  qq_plot = jaspNg::opt_bool(default = FALSE),
  prior_regression_coefficients = jaspNg::opt_enum(
    c("aic", "bic", "ebGlobal", "ebLocal", "gPrior", "hyperG", "hyperGLaplace", "hyperGN", "jzs"),
    default = "jzs"
  ),
  g_prior_alpha = jaspNg::opt_number(default = 3.0, min = 2.0, max = 4.0),
  jzs_r_scale = jaspNg::opt_number(default = 0.354, max = 100000),
  model_prior = jaspNg::opt_enum(c("betaBinomial", "uniform", "wilson", "castillo", "bernoulli"), default = "betaBinomial"),
  beta_binomial_param_a = jaspNg::opt_number(default = 1.0),
  beta_binomial_param_b = jaspNg::opt_number(default = 1.0),
  wilson_param_lambda = jaspNg::opt_number(default = 1.0, min = 0.0),
  castillo_param_u = jaspNg::opt_number(default = 1.0, min = 1.0),
  bernoulli_param = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0),
  sampling_method = jaspNg::opt_enum(c("bas", "mcmc"), default = "bas"),
  number_of_models = jaspNg::opt_int(default = 0L, min = 0L, max = 100000000L),
  samples = jaspNg::opt_int(default = 0L, min = 0L, max = 100000000L),
  numerical_accuracy = jaspNg::opt_int(default = 1000L, min = 100L, max = 1000000L),
  residuals_saved_to_data = jaspNg::opt_bool(default = FALSE),
  residuals_saved_to_data_column = jaspNg::opt_string(default = ""),
  residual_sds_saved_to_data = jaspNg::opt_bool(default = FALSE),
  residual_sds_saved_to_data_column = jaspNg::opt_string(default = ""),
  bayes_factor_type = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  set_seed = jaspNg::opt_bool(default = FALSE),
  seed = jaspNg::opt_int(default = 1L)
)

.bas_lm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, raw_df, dep_orig, w_s, terms_list, nuisance_flags,
    o2s, prior_coef, g_alpha, jzs_r, m_prior, opts_mp,
    sampling_method, n_models, n_samples, seed_val) {
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  fit_env <- new.env(parent = asNamespace("stats"))
  fit_env$safe_df <- safe_df
  fit_env$.w <- w_vec

  f_full <- .build_safe_formula(dep_orig, terms_list, o2s, intercept = TRUE, env = fit_env)
  nuis_terms <- terms_list[nuisance_flags]
  f_inc <- if (length(nuis_terms) > 0L) {
    rhs <- vapply(nuis_terms, .term_to_safe, character(1L), o2s = o2s)
    stats::as.formula(paste("~", paste(rhs, collapse = " + ")), env = fit_env)
  } else {
    stats::as.formula("~ 1", env = fit_env)
  }

  prior_str <- switch(
    prior_coef,
    aic = "AIC", bic = "BIC", ebGlobal = "EB-global", ebLocal = "EB-local",
    gPrior = "g-prior", hyperG = "hyper-g", hyperGLaplace = "hyper-g-laplace",
    hyperGN = "hyper-g-n", jzs = "JZS", "JZS"
  )
  alpha_val <- if (prior_coef == "jzs") {
    as.numeric(jzs_r)^2
  } else if (prior_coef %in% c("gPrior", "hyperG", "hyperGLaplace", "hyperGN")) {
    as.numeric(g_alpha)
  } else {
    NULL
  }

  n_preds <- sum(!nuisance_flags)
  mp <- .bas_model_prior(m_prior, n_preds, opts_mp)
  meth_str <- if (sampling_method == "mcmc") "MCMC" else "BAS"

  bas_args <- list(
    formula = f_full,
    data = safe_df,
    prior = prior_str,
    alpha = alpha_val,
    modelprior = mp,
    method = meth_str,
    renormalize = TRUE,
    include.always = f_inc
  )
  if (!is.null(w_vec)) bas_args$weights <- w_vec
  if (meth_str == "BAS" && n_models > 0L) bas_args$n.models <- as.integer(n_models)
  if (meth_str == "MCMC" && n_samples > 0L) bas_args$MCMC.iterations <- as.integer(n_samples)

  bas_obj <- jaspNg::jasp_with_seed(seed_val, do.call(BAS::bas.lm, bas_args))
  which_mat <- .bas_which_matrix(bas_obj)
  pr_p <- as.numeric(bas_obj$priorprobs)
  if (sum(pr_p) > 1 + 1e-6 || any(pr_p > 1) || abs(sum(pr_p) - 1) > 1e-9) pr_p <- pr_p / sum(pr_p)
  if (sum(pr_p) <= 0 || any(!is.finite(pr_p))) pr_p <- rep(1 / length(pr_p), length(pr_p))

  # Prefer renormalized marginal-likelihood probs (postprobs.RN) over raw MCMC visit counts
  lm_vec <- as.numeric(bas_obj$logmarg)
  if (!is.null(bas_obj$postprobs.RN) && length(bas_obj$postprobs.RN) == nrow(which_mat) &&
      all(is.finite(bas_obj$postprobs.RN)) && sum(bas_obj$postprobs.RN) > 0) {
    po_p <- as.numeric(bas_obj$postprobs.RN)
    po_p <- po_p / sum(po_p)
  } else if (length(lm_vec) == nrow(which_mat) && all(is.finite(lm_vec))) {
    lw <- lm_vec + log(pmax(pr_p, 1e-300))
    lw <- lw - max(lw)
    po_p <- exp(lw)
    po_p <- po_p / sum(po_p)
  } else {
    po_p <- as.numeric(bas_obj$postprobs)
    po_p <- po_p / sum(po_p)
  }

  bas_obj$priorprobs <- pr_p
  bas_obj$postprobs <- po_p
  bas_obj$postprobs.RN <- po_p
  probne0 <- pmin(pmax(as.numeric(crossprod(which_mat, po_p)), 0.0), 1.0)
  probne0[1L] <- 1.0
  bas_obj$probne0 <- probne0

  nuis_safe <- unlist(lapply(nuis_terms, .term_to_safe, o2s = o2s), use.names = FALSE)
  nuis_cols <- c(TRUE, bas_obj$namesx[-1L] %in% nuis_safe)

  refit_spec <- list(
    is_logistic = FALSE,
    formula_str = paste(deparse(f_full), collapse = " "),
    inc_str = paste(deparse(f_inc), collapse = " "),
    safe_df = safe_df,
    w_vec = w_vec,
    prior_str = prior_str,
    alpha_val = alpha_val,
    m_prior = m_prior,
    n_preds = n_preds,
    opts_mp = opts_mp
  )

  list(
    bas_obj = bas_obj,
    which_mat = which_mat,
    prior_probs = pr_p,
    post_probs = po_p,
    nuis_flags = nuis_cols,
    col_groups = seq_len(ncol(which_mat)),
    refit_spec = refit_spec,
    raw_df = raw_df
  )
}

RegressionLinearBayesian <- jaspNg::jasp_analysis(
  name = "RegressionLinearBayesian",
  options = RegressionLinearBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  dep <- .safe_var(opts$dependent)
  covs <- unique(opts$covariates[nzchar(opts$covariates)])
  w_col <- .safe_var(opts$weights)
  report <- jaspNg::jasp_report()
  if (is.null(dep)) return(report)

  parsed <- .parse_flat_terms(opts$model_terms, covariates = covs, factors = character(0))
  if (length(parsed$terms) == 0L) return(report)

  term_vars <- unique(unlist(parsed$terms, recursive = TRUE, use.names = FALSE))
  used_vars <- unique(c(dep, covs, w_col, term_vars))
  used_vars <- used_vars[nzchar(used_vars)]

  ext <- .extract_df(data, used_vars, complete = TRUE, na_cols = used_vars)
  df <- ext$df
  rids <- ext$row_ids
  if (nrow(df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations for Bayesian linear regression.")
  }
  if (!is.numeric(df[[dep]])) {
    jaspNg::jasp_validation_error("Dependent variable must be numeric.")
  }
  if (!is.null(w_col) && any(df[[w_col]] <= 0, na.rm = TRUE)) {
    jaspNg::jasp_validation_error("WLS weights must be strictly positive.")
  }

  amap <- .make_alias_map(df, used_vars, data)
  w_s <- if (!is.null(w_col)) amap$o2s[[w_col]] else NULL
  seed_val <- if (isTRUE(opts$set_seed)) opts$seed else 1L

  bas_res <- .bas_lm_fit_step(
    safe_df = amap$safe_df,
    raw_df = df,
    dep_orig = dep,
    w_s = w_s,
    terms_list = parsed$terms,
    nuisance_flags = parsed$nuisance,
    o2s = amap$o2s,
    prior_coef = opts$prior_regression_coefficients,
    g_alpha = opts$g_prior_alpha,
    jzs_r = opts$jzs_r_scale,
    m_prior = opts$model_prior,
    opts_mp = list(
      beta_binomial_param_a = opts$beta_binomial_param_a,
      beta_binomial_param_b = opts$beta_binomial_param_b,
      bernoulli_param = opts$bernoulli_param,
      wilson_param_lambda = opts$wilson_param_lambda,
      castillo_param_u = opts$castillo_param_u
    ),
    sampling_method = opts$sampling_method,
    n_models = opts$number_of_models,
    n_samples = opts$samples,
    seed_val = seed_val
  )

  .bas_emit_report(
    report = report,
    bas_res = bas_res,
    opts = opts,
    data = data,
    amap = amap,
    dep = dep,
    rids = rids,
    y_obs = as.numeric(df[[dep]]),
    covs = covs,
    facs = character(0),
    is_logistic = FALSE
  )
}
