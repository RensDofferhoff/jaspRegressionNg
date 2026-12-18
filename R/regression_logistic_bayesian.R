# Bayesian Logistic Regression (BAS::bas.glm, Model Comparison, BMA/HPM/MPM, Plots)

RegressionLogisticBayesianOptions <- jaspNg::jasp_options(
  model_terms = jaspNg::opt_list(default = list()),
  dependent = jaspNg::opt_var(default = NULL),
  covariates = jaspNg::opt_vars(default = character(0)),
  factors = jaspNg::opt_vars(default = character(0)),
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
    c("aic", "bic", "ebLocal", "gPrior", "cch", "betaPrime", "instrinsic", "robust"),
    default = "cch"
  ),
  g_prior_alpha = jaspNg::opt_number(default = 3.0),
  cch_prior_alpha = jaspNg::opt_number(default = 0.5, min = 0.0),
  cch_prior_beta = jaspNg::opt_number(default = 2.0, min = 0.0),
  cch_prior_s = jaspNg::opt_number(default = 0.0),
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

.bas_glm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, raw_df, dep_orig, w_s, terms_list, nuisance_flags,
    o2s, prior_coef, g_alpha, cch_a, cch_b, cch_s,
    m_prior, opts_mp, sampling_method, n_models, n_samples, seed_val) {
  n_obs <- nrow(safe_df)
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  fit_env <- new.env(parent = asNamespace("stats"))
  fit_env$safe_df <- safe_df
  fit_env$.w <- w_vec

  # BAS::bas.glm requires numeric 0/1 response
  dep_s <- o2s[[dep_orig]]
  safe_df[[dep_s]] <- as.integer(factor(safe_df[[dep_s]])) - 1L

  f_full <- .build_safe_formula(dep_orig, terms_list, o2s, intercept = TRUE, env = fit_env)
  nuis_terms <- terms_list[nuisance_flags]
  f_inc <- if (length(nuis_terms) > 0L) {
    rhs <- vapply(nuis_terms, .term_to_safe, character(1L), o2s = o2s)
    stats::as.formula(paste("~", paste(rhs, collapse = " + ")), env = fit_env)
  } else {
    stats::as.formula("~ 1", env = fit_env)
  }

  beta_prior <- switch(
    prior_coef,
    aic = BAS::aic.prior(),
    bic = BAS::bic.prior(n_obs),
    ebLocal = BAS::EB.local(),
    gPrior = BAS::g.prior(as.numeric(g_alpha)),
    cch = BAS::CCH(alpha = as.numeric(cch_a), beta = as.numeric(cch_b), s = as.numeric(cch_s)),
    betaPrime = BAS::beta.prime(n_obs),
    instrinsic = BAS::intrinsic(n_obs),
    robust = BAS::robust(n_obs),
    BAS::CCH(alpha = 0.5, beta = 2.0, s = 0.0)
  )

  n_preds <- sum(!nuisance_flags)
  mp <- .bas_model_prior(m_prior, n_preds, opts_mp)
  meth_str <- if (sampling_method == "mcmc") "MCMC" else "BAS"

  bas_args <- list(
    formula = f_full,
    data = safe_df,
    family = stats::binomial(),
    betaprior = beta_prior,
    modelprior = mp,
    method = meth_str,
    renormalize = TRUE,
    include.always = f_inc
  )
  if (!is.null(w_vec)) bas_args$weights <- w_vec
  if (meth_str == "BAS" && n_models > 0L) bas_args$n.models <- as.integer(n_models)
  if (meth_str == "MCMC" && n_samples > 0L) bas_args$MCMC.iterations <- as.integer(n_samples)

  bas_obj <- jaspNg::jasp_with_seed(seed_val, do.call(BAS::bas.glm, bas_args))
  nuis_safe <- unlist(lapply(nuis_terms, .term_to_safe, o2s = o2s), use.names = FALSE)
  filt <- .bas_filter_heredity_and_groups(
    bas_obj = bas_obj,
    f_full = f_full,
    safe_df = safe_df,
    nuis_safe = nuis_safe,
    m_prior = m_prior,
    opts_mp = opts_mp
  )

  refit_spec <- list(
    is_logistic = TRUE,
    formula_str = paste(deparse(f_full), collapse = " "),
    inc_str = paste(deparse(f_inc), collapse = " "),
    safe_df = safe_df,
    w_vec = w_vec,
    prior_coef = prior_coef,
    g_alpha = g_alpha,
    cch_a = cch_a,
    cch_b = cch_b,
    cch_s = cch_s,
    m_prior = m_prior,
    n_preds = n_preds,
    opts_mp = opts_mp
  )

  list(
    bas_obj = filt$bas_obj,
    which_mat = filt$which_mat,
    prior_probs = filt$prior_probs,
    post_probs = filt$post_probs,
    nuis_flags = filt$nuis_flags,
    col_groups = filt$col_groups,
    refit_spec = refit_spec,
    raw_df = raw_df,
    y01 = safe_df[[dep_s]]
  )
}

RegressionLogisticBayesian <- jaspNg::jasp_analysis(
  name = "RegressionLogisticBayesian",
  options = RegressionLogisticBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  dep <- .safe_var(opts$dependent)
  covs <- unique(opts$covariates[nzchar(opts$covariates)])
  facs <- unique(opts$factors[nzchar(opts$factors)])
  w_col <- .safe_var(opts$weights)
  report <- jaspNg::jasp_report()
  if (is.null(dep)) return(report)

  parsed <- .parse_flat_terms(opts$model_terms, covariates = covs, factors = facs)
  if (length(parsed$terms) == 0L) return(report)

  term_vars <- unique(unlist(parsed$terms, recursive = TRUE, use.names = FALSE))
  used_vars <- unique(c(dep, covs, facs, w_col, term_vars))
  used_vars <- used_vars[nzchar(used_vars)]

  ext <- .extract_df(data, used_vars, complete = TRUE, na_cols = used_vars)
  df <- ext$df
  rids <- ext$row_ids
  if (nrow(df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations for Bayesian logistic regression.")
  }

  df[[dep]] <- factor(df[[dep]])
  if (nlevels(df[[dep]]) != 2L) {
    jaspNg::jasp_validation_error("Dependent variable must have exactly 2 levels.")
  }
  for (fc in facs) {
    if (!is.factor(df[[fc]])) {
      df[[fc]] <- factor(df[[fc]])
    } else if (is.ordered(df[[fc]])) {
      df[[fc]] <- factor(df[[fc]], levels = levels(df[[fc]]), ordered = FALSE)
    }
    df[[fc]] <- droplevels(df[[fc]])
    if (nlevels(df[[fc]]) >= 2L) {
      stats::contrasts(df[[fc]]) <- stats::contr.treatment(levels(df[[fc]]))
    }
  }

  amap <- .make_alias_map(df, used_vars, data)
  w_s <- if (!is.null(w_col)) amap$o2s[[w_col]] else NULL
  seed_val <- if (isTRUE(opts$set_seed)) opts$seed else 1L

  bas_res <- .bas_glm_fit_step(
    safe_df = amap$safe_df,
    raw_df = df,
    dep_orig = dep,
    w_s = w_s,
    terms_list = parsed$terms,
    nuisance_flags = parsed$nuisance,
    o2s = amap$o2s,
    prior_coef = opts$prior_regression_coefficients,
    g_alpha = opts$g_prior_alpha,
    cch_a = opts$cch_prior_alpha,
    cch_b = opts$cch_prior_beta,
    cch_s = opts$cch_prior_s,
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
    y_obs = as.numeric(bas_res$y01),
    covs = covs,
    facs = facs,
    is_logistic = TRUE
  )
}
