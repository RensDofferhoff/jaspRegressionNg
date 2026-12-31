# Bayesian Logistic Regression (BAS::bas.glm, Model Comparison, BMA/HPM/MPM, Plots)

RegressionLogisticBayesianOptions <- jaspNg::jasp_options(
  model_terms = jaspNg::opt_terms(default = list(), include_nuisance = TRUE),
  dependent = jaspNg::opt_var(default = NULL),
  covariates = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  factors = jaspNg::opt_vars(default = character(0), min_levels = 2L),
  weights = jaspNg::opt_var(default = NULL),
  posterior_summary_table = jaspNg::opt_bool(default = FALSE),
  effects_type = jaspNg::opt_enum(c("allModels", "matchedModels"), default = "allModels"),
  posterior_summary_plot = jaspNg::opt_bool(default = FALSE),
  posterior_summary_plot_without_intercept = jaspNg::opt_bool(default = FALSE),
  summary_type = jaspNg::opt_enum(c("best", "complex", "median", "averaged"), default = "averaged"),
  posterior_summary_plot_ci_level = jaspNg::opt_ci(default = 0.95),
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

.bas_glm_fit_impl <- function(
    safe_df, dep_s, w_s, f_full_str, f_inc_str, nuis_safe, n_preds,
    prior_coef, g_alpha, cch_a, cch_b, cch_s,
    m_prior, opts_mp, sampling_method, n_models, n_samples, seed_val = NULL) {
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  fit_env <- new.env(parent = asNamespace("stats"))
  fit_env$safe_df <- safe_df; fit_env$.w <- w_vec

  # BAS::bas.glm requires numeric 0/1 response
  safe_df[[dep_s]] <- as.integer(jaspNg::jasp_to_factor(safe_df[[dep_s]], ordered = FALSE)) - 1L
  f_full <- stats::as.formula(f_full_str, env = fit_env)
  f_inc <- stats::as.formula(f_inc_str, env = fit_env)

  beta_prior <- .bas_glm_beta_prior(prior_coef, nrow(safe_df), g_alpha, cch_a, cch_b, cch_s)
  meth_str <- if (sampling_method == "mcmc") "MCMC" else "BAS"
  bas_args <- list(
    formula = f_full, data = safe_df, family = stats::binomial(), betaprior = beta_prior,
    modelprior = .bas_model_prior(m_prior, n_preds, opts_mp),
    method = meth_str, renormalize = TRUE, include.always = f_inc
  )
  if (!is.null(w_vec)) bas_args$weights <- w_vec
  if (meth_str == "BAS" && !is.null(n_models) && n_models > 0L) bas_args$n.models <- as.integer(n_models)
  if (meth_str == "MCMC" && !is.null(n_samples) && n_samples > 0L) bas_args$MCMC.iterations <- as.integer(n_samples)

  refit_spec <- list(
    is_logistic = TRUE, formula_str = f_full_str, inc_str = f_inc_str,
    safe_df = safe_df, w_vec = w_vec, prior_coef = prior_coef,
    g_alpha = g_alpha, cch_a = cch_a, cch_b = cch_b, cch_s = cch_s,
    m_prior = m_prior, n_preds = n_preds, opts_mp = opts_mp
  )
  .bas_run_and_filter(BAS::bas.glm, bas_args, f_full, safe_df, nuis_safe, m_prior,
                      opts_mp, meth_str, seed_val, refit_spec, extra = list(y01 = safe_df[[dep_s]]))
}

.bas_glm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, dep_s, w_s, f_full_str, f_inc_str, nuis_safe, n_preds,
    prior_coef, g_alpha, cch_a, cch_b, cch_s, m_prior, opts_mp, n_models) {
  .bas_glm_fit_impl(
    safe_df, dep_s, w_s, f_full_str, f_inc_str, nuis_safe, n_preds,
    prior_coef, g_alpha, cch_a, cch_b, cch_s, m_prior, opts_mp,
    sampling_method = "bas", n_models = n_models, n_samples = NULL, seed_val = NULL
  )
}

.bas_glm_mcmc_step <- jaspNg::jasp_step(cache = "always") %jasp% function(
    safe_df, dep_s, w_s, f_full_str, f_inc_str, nuis_safe, n_preds,
    prior_coef, g_alpha, cch_a, cch_b, cch_s, m_prior, opts_mp, n_samples, seed_val) {
  .bas_glm_fit_impl(
    safe_df, dep_s, w_s, f_full_str, f_inc_str, nuis_safe, n_preds,
    prior_coef, g_alpha, cch_a, cch_b, cch_s, m_prior, opts_mp,
    sampling_method = "mcmc", n_models = NULL, n_samples = n_samples, seed_val = seed_val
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
  df <- ext$df; rids <- ext$row_ids
  if (nrow(df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations for Bayesian logistic regression.")
  }

  df[[dep]] <- droplevels(jaspNg::jasp_to_factor(df[[dep]], ordered = FALSE))
  if (nlevels(df[[dep]]) != 2L) {
    jaspNg::jasp_validation_error(
      "Dependent variable must have exactly 2 levels.",
      option = "dependent", variable = .col_disp(data, dep)
    )
  }
  df <- .normalize_factors(df, facs)
  if (!is.null(w_col)) {
    df[[w_col]] <- jaspNg::jasp_coerce_numeric(
      df[[w_col]], label = .col_disp(data, w_col), allow_ordinal_labels = FALSE, allow_inf = FALSE, option = "weights"
    )
  }

  amap <- .make_alias_map(df, used_vars, data)
  dep_s <- amap$o2s[[dep]]
  w_s <- if (!is.null(w_col)) amap$o2s[[w_col]] else NULL
  prep <- .bas_prepare_formulas(dep, parsed, amap)

  prior_coef <- opts$prior_regression_coefficients
  g_alpha <- if (identical(prior_coef, "gPrior")) opts$g_prior_alpha else NULL
  cch_a <- if (identical(prior_coef, "cch")) opts$cch_prior_alpha else NULL
  cch_b <- if (identical(prior_coef, "cch")) opts$cch_prior_beta else NULL
  cch_s <- if (identical(prior_coef, "cch")) opts$cch_prior_s else NULL
  opts_mp <- .normalize_bas_mp(opts$model_prior, opts)

  bas_res <- if (identical(opts$sampling_method, "mcmc")) {
    n_samp <- if (opts$samples > 0L) as.integer(opts$samples) else NULL
    if (isTRUE(opts$set_seed)) {
      .bas_glm_mcmc_step(
        safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s, f_full_str = prep$f_full_str,
        f_inc_str = prep$f_inc_str, nuis_safe = prep$nuis_safe, n_preds = prep$n_preds,
        prior_coef = prior_coef, g_alpha = g_alpha, cch_a = cch_a, cch_b = cch_b, cch_s = cch_s,
        m_prior = opts$model_prior, opts_mp = opts_mp,
        n_samples = n_samp, seed_val = as.integer(opts$seed)
      )
    } else {
      .bas_glm_fit_impl(
        safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s, f_full_str = prep$f_full_str,
        f_inc_str = prep$f_inc_str, nuis_safe = prep$nuis_safe, n_preds = prep$n_preds,
        prior_coef = prior_coef, g_alpha = g_alpha, cch_a = cch_a, cch_b = cch_b, cch_s = cch_s,
        m_prior = opts$model_prior, opts_mp = opts_mp,
        sampling_method = "mcmc", n_models = NULL, n_samples = n_samp, seed_val = NULL
      )
    }
  } else {
    n_mod <- if (opts$number_of_models > 0L) as.integer(opts$number_of_models) else NULL
    .bas_glm_fit_step(
      safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s, f_full_str = prep$f_full_str,
      f_inc_str = prep$f_inc_str, nuis_safe = prep$nuis_safe, n_preds = prep$n_preds,
      prior_coef = prior_coef, g_alpha = g_alpha, cch_a = cch_a, cch_b = cch_b, cch_s = cch_s,
      m_prior = opts$model_prior, opts_mp = opts_mp, n_models = n_mod
    )
  }

  .bas_emit_report(
    report = report, bas_res = bas_res, opts = opts, data = data, amap = amap,
    dep = dep, rids = rids, y_obs = as.numeric(bas_res$y01), covs = covs,
    facs = facs, is_logistic = TRUE, raw_df = if (isTRUE(opts$descriptives)) df else NULL
  )
}
