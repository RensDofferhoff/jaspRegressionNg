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
  n_obs <- nrow(safe_df)
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  fit_env <- new.env(parent = asNamespace("stats"))
  fit_env$safe_df <- safe_df
  fit_env$.w <- w_vec

  # BAS::bas.glm requires numeric 0/1 response
  safe_df[[dep_s]] <- as.integer(factor(safe_df[[dep_s]])) - 1L

  f_full <- stats::as.formula(f_full_str, env = fit_env)
  f_inc <- stats::as.formula(f_inc_str, env = fit_env)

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
  if (meth_str == "BAS" && !is.null(n_models) && n_models > 0L) bas_args$n.models <- as.integer(n_models)
  if (meth_str == "MCMC" && !is.null(n_samples) && n_samples > 0L) bas_args$MCMC.iterations <- as.integer(n_samples)

  bas_obj <- if (!is.null(seed_val)) {
    jaspNg::jasp_with_seed(as.integer(seed_val), do.call(BAS::bas.glm, bas_args))
  } else if (identical(meth_str, "BAS")) {
    jaspNg::jasp_with_seed(1L, do.call(BAS::bas.glm, bas_args))
  } else {
    do.call(BAS::bas.glm, bas_args)
  }
  filt <- .bas_filter_heredity_and_groups(
    bas_obj = bas_obj,
    f_full = f_full,
    safe_df = safe_df,
    nuis_safe = nuis_safe,
    m_prior = m_prior,
    opts_mp = opts_mp
  )
  filt$bas_obj <- jaspNg::jasp_strip_model_env(filt$bas_obj)

  refit_spec <- list(
    is_logistic = TRUE,
    formula_str = f_full_str,
    inc_str = f_inc_str,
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
    log_prior_probs = filt$log_prior_probs,
    log_post_probs = filt$log_post_probs,
    log_bf_m = filt$log_bf_m,
    exact_prior_incl = filt$exact_prior_incl,
    nuis_flags = filt$nuis_flags,
    col_groups = filt$col_groups,
    refit_spec = refit_spec,
    y01 = safe_df[[dep_s]]
  )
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
  df <- ext$df
  rids <- ext$row_ids
  if (nrow(df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations for Bayesian logistic regression.")
  }

  df[[dep]] <- factor(df[[dep]])
  if (nlevels(df[[dep]]) != 2L) {
    jaspNg::jasp_validation_error(
      "Dependent variable must have exactly 2 levels.",
      option = "dependent",
      variable = .col_disp(data, dep)
    )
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
  dep_s <- amap$o2s[[dep]]
  w_s <- if (!is.null(w_col)) amap$o2s[[w_col]] else NULL
  f_full_str <- paste(deparse(.build_safe_formula(dep, parsed$terms, amap$o2s, intercept = TRUE, env = baseenv())), collapse = " ")
  nuis_terms <- parsed$terms[parsed$nuisance]
  nuis_safe <- if (length(nuis_terms) > 0L) {
    vapply(nuis_terms, .term_to_safe, character(1L), o2s = amap$o2s)
  } else character(0)
  f_inc_str <- if (length(nuis_safe) > 0L) paste("~", paste(nuis_safe, collapse = " + ")) else "~ 1"
  n_preds <- sum(!parsed$nuisance)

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
        safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s, f_full_str = f_full_str,
        f_inc_str = f_inc_str, nuis_safe = nuis_safe, n_preds = n_preds,
        prior_coef = prior_coef, g_alpha = g_alpha, cch_a = cch_a, cch_b = cch_b, cch_s = cch_s,
        m_prior = opts$model_prior, opts_mp = opts_mp,
        n_samples = n_samp, seed_val = as.integer(opts$seed)
      )
    } else {
      .bas_glm_fit_impl(
        safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s, f_full_str = f_full_str,
        f_inc_str = f_inc_str, nuis_safe = nuis_safe, n_preds = n_preds,
        prior_coef = prior_coef, g_alpha = g_alpha, cch_a = cch_a, cch_b = cch_b, cch_s = cch_s,
        m_prior = opts$model_prior, opts_mp = opts_mp,
        sampling_method = "mcmc", n_models = NULL, n_samples = n_samp, seed_val = NULL
      )
    }
  } else {
    n_mod <- if (opts$number_of_models > 0L) as.integer(opts$number_of_models) else NULL
    .bas_glm_fit_step(
      safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s, f_full_str = f_full_str,
      f_inc_str = f_inc_str, nuis_safe = nuis_safe, n_preds = n_preds,
      prior_coef = prior_coef, g_alpha = g_alpha, cch_a = cch_a, cch_b = cch_b, cch_s = cch_s,
      m_prior = opts$model_prior, opts_mp = opts_mp, n_models = n_mod
    )
  }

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
    is_logistic = TRUE,
    raw_df = if (isTRUE(opts$descriptives)) df else NULL
  )
}
