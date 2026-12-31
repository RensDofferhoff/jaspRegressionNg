# Generalized Linear Model (GLM, VGAM Multinomial/Ordinal, Firth, EMMs, Diagnostics)

GeneralizedLinearModelOptions <- jaspNg::jasp_options(
  dependent = jaspNg::opt_var(default = NULL),
  covariates = jaspNg::opt_vars(default = character(0)),
  factors = jaspNg::opt_vars(default = character(0)),
  weights = jaspNg::opt_var(default = NULL),
  offset = jaspNg::opt_var(default = NULL),
  family = jaspNg::opt_enum(
    c("bernoulli", "binomial", "gaussian", "gamma", "inverseGaussian", "poisson", "other"),
    default = "gaussian"
  ),
  link = jaspNg::opt_enum(
    c("logit", "probit", "cauchit", "cloglog", "identity", "log", "sqrt", "inverse", "1/mu^2"),
    default = "identity"
  ),
  other_glm_model = jaspNg::opt_enum(
    c("multinomialLogistic", "ordinalLogistic", "firthLogistic"),
    default = "multinomialLogistic"
  ),
  model_terms = jaspNg::opt_terms(default = list(), include_nuisance = TRUE),
  intercept_term = jaspNg::opt_bool(default = TRUE),
  deviance_goodness_of_fit = jaspNg::opt_bool(default = FALSE),
  pearson_goodness_of_fit = jaspNg::opt_bool(default = FALSE),
  coefficient_estimate = jaspNg::opt_bool(default = TRUE),
  coefficient_ci = jaspNg::opt_bool(default = FALSE),
  coefficient_ci_level = jaspNg::opt_ci(default = 0.95),
  quantile_residual_outlier_table = jaspNg::opt_bool(default = FALSE),
  quantile_residual_outlier_table_top_n = jaspNg::opt_int(default = 3L, min = 1L),
  standardized_residual_outlier_table = jaspNg::opt_bool(default = FALSE),
  standardized_residual_outlier_table_top_n = jaspNg::opt_int(default = 3L, min = 1L),
  studentized_residual_outlier_table = jaspNg::opt_bool(default = FALSE),
  studentized_residual_outlier_table_top_n = jaspNg::opt_int(default = 3L, min = 1L),
  tolerance = jaspNg::opt_bool(default = FALSE),
  vif = jaspNg::opt_bool(default = FALSE),
  marginal_means_vars = jaspNg::opt_vars(default = character(0)),
  marginal_means_ci = jaspNg::opt_bool(default = FALSE),
  marginal_means_ci_width = jaspNg::opt_ci(default = 0.95),
  marginal_means_sd = jaspNg::opt_number(default = 1.0, min = 0.0),
  marginal_means_comparison = jaspNg::opt_bool(default = FALSE),
  marginal_means_comparison_with = jaspNg::opt_number(default = 0.0),
  marginal_means_response = jaspNg::opt_bool(default = TRUE),
  marginal_means_contrast = jaspNg::opt_bool(default = FALSE),
  marginal_means_p_adjustment = jaspNg::opt_enum(
    c("holm", "mvt", "scheffe", "tukey", "none", "bonferroni", "hommel"),
    default = "holm"
  ),
  contrasts = jaspNg::opt_list(default = list()),
  deviance_residual_vs_fitted_plot = jaspNg::opt_bool(default = FALSE),
  deviance_residual_vs_predictor_plot = jaspNg::opt_bool(default = FALSE),
  deviance_residual_qq_plot = jaspNg::opt_bool(default = FALSE),
  pearson_residual_vs_fitted_plot = jaspNg::opt_bool(default = FALSE),
  pearson_residual_vs_predictor_plot = jaspNg::opt_bool(default = FALSE),
  pearson_residual_qq_plot = jaspNg::opt_bool(default = FALSE),
  quantile_residual_vs_fitted_plot = jaspNg::opt_bool(default = FALSE),
  quantile_residual_vs_predictor_plot = jaspNg::opt_bool(default = FALSE),
  quantile_residual_qq_plot = jaspNg::opt_bool(default = FALSE),
  partial_residual_plot = jaspNg::opt_bool(default = FALSE),
  working_response_vs_linear_predictor_plot = jaspNg::opt_bool(default = FALSE),
  residuals_saved_to_data = jaspNg::opt_bool(default = FALSE),
  residuals_saved_to_data_column = jaspNg::opt_string(default = ""),
  residuals_saved_to_data_type = jaspNg::opt_enum(c("raw", "standard", "student"), default = "raw"),
  predictions_saved_to_data = jaspNg::opt_bool(default = FALSE),
  predictions_saved_to_data_column = jaspNg::opt_string(default = ""),
  residual_statistic = jaspNg::opt_bool(default = FALSE),
  residual_casewise_diagnostic = jaspNg::opt_bool(default = FALSE),
  residual_casewise_diagnostic_type = jaspNg::opt_enum(c("outliersOutside", "cooksDistance", "allCases"), default = "outliersOutside"),
  residual_casewise_diagnostic_z_threshold = jaspNg::opt_number(default = 3.0),
  residual_casewise_diagnostic_cooks_distance_threshold = jaspNg::opt_number(default = 1.0),
  dfbetas = jaspNg::opt_bool(default = FALSE),
  dffits = jaspNg::opt_bool(default = FALSE),
  covariance_ratio = jaspNg::opt_bool(default = FALSE),
  leverage = jaspNg::opt_bool(default = FALSE),
  mahalanobis = jaspNg::opt_bool(default = FALSE),
  set_seed = jaspNg::opt_bool(default = FALSE),
  seed = jaspNg::opt_int(default = 1L)
)

.glm_make_family <- function(family_name, link_name) {
  fam <- switch(
    family_name,
    bernoulli = tryCatch(stats::binomial(link = link_name), error = function(e) NULL),
    binomial = tryCatch(stats::binomial(link = link_name), error = function(e) NULL),
    gaussian = tryCatch(stats::gaussian(link = link_name), error = function(e) NULL),
    gamma = tryCatch(stats::Gamma(link = link_name), error = function(e) NULL),
    inverseGaussian = tryCatch(stats::inverse.gaussian(link = link_name), error = function(e) NULL),
    poisson = tryCatch(stats::poisson(link = link_name), error = function(e) NULL),
    NULL
  )
  if (is.null(fam)) jaspNg::jasp_validation_error(paste0("Unsupported link '", link_name, "' for family '", family_name, "'."))
  fam
}

# S4-aware wrapper for VGAM vglm objects (`jasp_strip_model_env` skips S4 slots).
.strip_vglm_env <- function(fit) {
  if (methods::is(fit, "vglm")) {
    for (sn in intersect(methods::slotNames(fit), c("terms", "model", "misc"))) {
      methods::slot(fit, sn) <- jaspNg::jasp_strip_model_env(methods::slot(fit, sn))
    }
  }
  fit
}

# Cached GLM / VGAM / Firth fitting step.
.glm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, dep_s, w_s, f_null_str, f_full_str, family_name, link_name, other_model) {
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  fit_env <- new.env(parent = asNamespace("stats"))
  fit_env$safe_df <- safe_df; fit_env$.w <- w_vec
  f_null <- stats::as.formula(f_null_str, env = fit_env)
  f_full <- stats::as.formula(f_full_str, env = fit_env)

  if (family_name != "other") {
    fam <- .glm_make_family(family_name, link_name)
    fit_glm <- function(f) if (is.null(w_vec)) stats::glm(f, data = safe_df, family = fam) else stats::glm(f, data = safe_df, family = fam, weights = .w)
    m_null <- fit_glm(f_null); m_full <- fit_glm(f_full)
    sm_full <- summary(m_full)
    uses_f <- family_name %in% c("gaussian", "gamma", "inverseGaussian")
    an <- tryCatch(stats::anova(m_null, m_full, test = if (uses_f) "F" else "Chisq"), error = function(e) NULL)
    p_col <- grep("^Pr\\(>", names(an), value = TRUE)
    p_full <- if (!is.null(an) && length(p_col) > 0L && nrow(an) >= 2L) as.numeric(an[[p_col[1L]]][2L]) else NA_real_
    stat_val <- if (uses_f) {
      if (!is.null(an) && "F" %in% names(an) && nrow(an) >= 2L) as.numeric(an$F[2L]) else NA_real_
    } else if (!is.null(an) && "Deviance" %in% names(an) && nrow(an) >= 2L) {
      as.numeric(an$Deviance[2L])
    } else (m_null$deviance - m_full$deviance)

    pear_res <- as.numeric(stats::residuals(m_full, type = "pearson"))
    dev_res <- as.numeric(stats::residuals(m_full, type = "deviance"))
    n_obs <- length(pear_res)

    return(list(
      kind = "glm", family_name = family_name, link_name = link_name, uses_f = uses_f,
      null_deviance = m_null$deviance, null_aic = stats::AIC(m_null), null_bic = stats::BIC(m_null), null_df = as.integer(m_null$df.residual),
      full_deviance = m_full$deviance, full_aic = stats::AIC(m_full), full_bic = stats::BIC(m_full), full_df = as.integer(m_full$df.residual),
      chi = stat_val, ddf = as.integer(m_null$df.residual - m_full$df.residual), p_mod = p_full,
      pearson_stat = sum(pear_res^2), coef_mat = sm_full$coefficients, xlevels = m_full$xlevels,
      vifs = .vif_default(m_full, adjust_multi_df = FALSE),
      fitted = as.numeric(stats::fitted(m_full)), linear_pred = as.numeric(m_full$linear.predictors),
      residuals_raw = as.numeric(stats::residuals(m_full, type = "response")),
      residuals_dev = dev_res, residuals_pear = pear_res,
      residuals_work = as.numeric(stats::residuals(m_full, type = "working")),
      residuals_partial = tryCatch(as.matrix(stats::residuals(m_full, type = "partial")), error = function(e) NULL),
      rstandard_dev = tryCatch(as.numeric(stats::rstandard(m_full, type = "deviance")), error = function(e) rep(NA_real_, n_obs)),
      rstandard_pear = tryCatch(as.numeric(stats::rstandard(m_full, type = "pearson")), error = function(e) rep(NA_real_, n_obs)),
      rstudent = tryCatch(as.numeric(stats::rstudent(m_full)), error = function(e) rep(NA_real_, n_obs)),
      cooks = tryCatch(as.numeric(stats::cooks.distance(m_full)), error = function(e) rep(NA_real_, n_obs)),
      hat = tryCatch(as.numeric(stats::hatvalues(m_full)), error = function(e) rep(NA_real_, n_obs)),
      covratio = tryCatch(as.numeric(stats::covratio(m_full)), error = function(e) rep(NA_real_, n_obs)),
      dffits = tryCatch(as.numeric(stats::dffits(m_full)), error = function(e) rep(NA_real_, n_obs)),
      dfbetas = tryCatch(as.matrix(stats::dfbetas(m_full)), error = function(e) NULL),
      fit_obj = jaspNg::jasp_strip_model_env(m_full)
    ))
  }

  n_obs <- nrow(safe_df); na_vec <- rep(NA_real_, n_obs)
  if (other_model %in% c("multinomialLogistic", "ordinalLogistic")) {
    fam_vg <- if (other_model == "multinomialLogistic") VGAM::multinomial() else VGAM::cumulative(parallel = TRUE)
    vg_fits <- jaspNg::jasp_with_sandbox_guards(
      list(null = VGAM::vglm(f_null, data = safe_df, family = fam_vg),
           full = VGAM::vglm(f_full, data = safe_df, family = fam_vg)),
      single_core = TRUE, null_device = TRUE, suppress_warnings = TRUE
    )
    m_null <- vg_fits$null; m_full <- vg_fits$full
    d0 <- VGAM::deviance(m_null); d1 <- VGAM::deviance(m_full)
    df0 <- VGAM::df.residual(m_null); df1 <- VGAM::df.residual(m_full)
    chi_v <- d0 - d1; df_d <- df0 - df1
    ll0 <- as.numeric(VGAM::logLik(m_null)); ll1 <- as.numeric(VGAM::logLik(m_full))
    k0 <- length(VGAM::coef(m_null)); k1 <- length(VGAM::coef(m_full))
    return(list(
      kind = other_model, family_name = "other", link_name = "logit", uses_f = FALSE,
      null_deviance = d0, null_aic = -2 * ll0 + 2 * k0, null_bic = -2 * ll0 + log(n_obs) * k0, null_df = as.integer(df0),
      full_deviance = d1, full_aic = -2 * ll1 + 2 * k1, full_bic = -2 * ll1 + log(n_obs) * k1, full_df = as.integer(df1),
      chi = chi_v, ddf = as.integer(df_d),
      p_mod = if (df_d > 0L) stats::pchisq(max(chi_v, 0), df = df_d, lower.tail = FALSE) else NA_real_,
      pearson_stat = NA_real_, coef_mat = VGAM::coef(VGAM::summaryvglm(m_full)), xlevels = m_full@xlevels, vifs = NULL,
      fitted = as.numeric(VGAM::fitted(m_full)[, 1L]),
      linear_pred = as.numeric(VGAM::predict(m_full, type = "link")[, 1L]),
      residuals_dev = na_vec, residuals_pear = na_vec, rstandard_dev = na_vec, rstudent = na_vec,
      cooks = na_vec, hat = na_vec, covratio = na_vec, dffits = na_vec,
      fit_obj = .strip_vglm_env(m_full)
    ))
  }

  # Firth's Penalized Logistic Regression
  safe_df[[dep_s]] <- as.integer(jaspNg::jasp_to_factor(safe_df[[dep_s]], ordered = FALSE)) - 1L
  fl_fits <- jaspNg::jasp_with_sandbox_guards(
    list(null = logistf::logistf(f_null, data = safe_df, pl = TRUE),
         full = logistf::logistf(f_full, data = safe_df, pl = TRUE)),
    single_core = TRUE, null_device = TRUE
  )
  m_null <- fl_fits$null; m_full <- fl_fits$full
  ll0 <- max(m_null$loglik); ll1 <- max(m_full$loglik)
  k0 <- length(m_null$coefficients); k1 <- length(m_full$coefficients)
  se_f <- sqrt(diag(m_full$var))
  coef_m <- cbind(Estimate = m_full$coefficients, `Std. Error` = se_f,
                  `z value` = m_full$coefficients / se_f, `Pr(>|z|)` = m_full$prob)
  rownames(coef_m) <- names(m_full$coefficients)
  chi_v <- 2 * (ll1 - ll0); df_d <- k1 - k0
  list(
    kind = "firthLogistic", family_name = "other", link_name = "logit", uses_f = FALSE,
    null_deviance = -2 * ll0, null_aic = -2 * ll0 + 2 * k0, null_bic = -2 * ll0 + log(n_obs) * k0, null_df = as.integer(n_obs - k0),
    full_deviance = -2 * ll1, full_aic = -2 * ll1 + 2 * k1, full_bic = -2 * ll1 + log(n_obs) * k1, full_df = as.integer(n_obs - k1),
    chi = chi_v, ddf = as.integer(df_d),
    p_mod = if (df_d > 0L) stats::pchisq(max(chi_v, 0), df = df_d, lower.tail = FALSE) else NA_real_,
    pearson_stat = NA_real_, coef_mat = coef_m, xlevels = list(), vifs = NULL,
    fitted = as.numeric(m_full$predict),
    linear_pred = as.numeric(stats::qlogis(pmin(pmax(m_full$predict, 1e-6), 1 - 1e-6))),
    residuals_dev = na_vec, residuals_pear = na_vec, rstandard_dev = na_vec, rstudent = na_vec,
    cooks = na_vec, hat = as.numeric(m_full$hat.diag), covratio = na_vec, dffits = na_vec,
    ci_direct = cbind(m_full$ci.lower, m_full$ci.upper),
    fit_obj = jaspNg::jasp_strip_model_env(m_full)
  )
}

# Cached profile-likelihood / Wald coefficient confidence intervals.
.glm_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(fit_res, ci_level) {
  cm <- fit_res$coef_mat
  if (fit_res$kind == "glm") {
    ci <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(stats::confint(fit_res$fit_obj, level = ci_level),
                                       single_core = FALSE, null_device = FALSE, quiet = TRUE, suppress_warnings = TRUE),
      error = function(e) NULL
    )
    if (!is.null(ci)) return(if (is.null(dim(ci))) matrix(ci, nrow = 1L) else ci)
  } else if (fit_res$kind == "firthLogistic" && !is.null(fit_res$ci_direct) && abs(ci_level - 0.95) < 1e-6) {
    return(fit_res$ci_direct)
  } else if (fit_res$kind %in% c("multinomialLogistic", "ordinalLogistic")) {
    ci <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(VGAM::confint(fit_res$fit_obj, level = ci_level),
                                       single_core = FALSE, null_device = FALSE, suppress_warnings = TRUE),
      error = function(e) NULL
    )
    if (!is.null(ci)) return(ci)
  }
  z <- stats::qnorm((1 + ci_level) / 2)
  cbind(cm[, 1L] - z * cm[, 2L], cm[, 1L] + z * cm[, 2L])
}

# Cached emmeans grid step (decoupled from CI width, comparison null, p-adjustment, and labels).
.glm_emm_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    fit_obj, safe_df, emm_s, sd_mult, on_response) {
  at_list <- list()
  for (s in emm_s) {
    if (is.numeric(safe_df[[s]])) {
      ms <- jaspStatsNg::js_safe_mean_and_std(safe_df[[s]])
      at_list[[s]] <- if (sd_mult > 0 && is.finite(ms$sd)) c(ms$mean - sd_mult * ms$sd, ms$mean, ms$mean + sd_mult * ms$sd) else ms$mean
    }
  }
  spec_f <- stats::as.formula(paste("~", paste(emm_s, collapse = " * ")), env = baseenv())
  tryCatch(
    emmeans::emmeans(fit_obj, specs = spec_f, data = safe_df, at = at_list,
                     type = if (isTRUE(on_response)) "response" else "link"),
    error = function(e) NULL
  )
}

# Stochastic quantile residuals helper + always-cached seeded wrapper.
.glm_qresid_impl <- function(fit_obj, seed_val = NULL) {
  jaspNg::jasp_with_optional_seed(!is.null(seed_val), seed_val, tryCatch(statmod::qresid(fit_obj), error = function(e) NULL))
}

.glm_qresid_step <- jaspNg::jasp_step(cache = "always") %jasp% function(fit_obj, seed_val) {
  .glm_qresid_impl(fit_obj, seed_val)
}

GeneralizedLinearModel <- jaspNg::jasp_analysis(
  name = "GeneralizedLinearModel",
  options = GeneralizedLinearModelOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  dep <- .safe_var(opts$dependent)
  covs <- unique(opts$covariates[nzchar(opts$covariates)])
  facs <- unique(opts$factors[nzchar(opts$factors)])
  w_col <- .safe_var(opts$weights)
  off_col <- .safe_var(opts$offset)

  report <- jaspNg::jasp_report()
  if (is.null(dep)) return(report)

  parsed <- .parse_flat_terms(opts$model_terms, covariates = covs, factors = facs)
  term_vars <- unique(unlist(parsed$terms, recursive = TRUE, use.names = FALSE))
  used_vars <- unique(c(dep, covs, facs, w_col, off_col, term_vars))
  used_vars <- used_vars[nzchar(used_vars)]

  ext <- .extract_df(data, used_vars, complete = TRUE, na_cols = used_vars)
  df <- ext$df; rids <- ext$row_ids
  if (nrow(df) < 3L) jaspNg::jasp_validation_error("Not enough complete observations to fit the generalized linear model.")

  # Validate family constraints
  if (opts$family == "bernoulli") {
    df[[dep]] <- droplevels(jaspNg::jasp_to_factor(df[[dep]], ordered = FALSE))
    if (nlevels(df[[dep]]) != 2L) {
      jaspNg::jasp_validation_error(
        "The Bernoulli family requires the dependent variable to have exactly 2 levels.",
        option = "dependent", variable = .col_disp(data, dep)
      )
    }
  } else if (opts$family == "other") {
    df[[dep]] <- droplevels(jaspNg::jasp_to_factor(df[[dep]], ordered = identical(opts$other_glm_model, "ordinalLogistic")))
  } else {
    df[[dep]] <- jaspNg::jasp_coerce_numeric(
      df[[dep]], label = .col_disp(data, dep), allow_ordinal_labels = FALSE, allow_inf = FALSE, option = "dependent"
    )
    if (opts$family == "binomial") {
      if (is.null(w_col) || any(df[[w_col]] <= 0) || any(abs(df[[w_col]] - round(df[[w_col]])) > 1e-8)) {
        jaspNg::jasp_validation_error("The Binomial family requires positive integer trial weights.")
      }
      if (any(df[[dep]] < 0 | df[[dep]] > 1)) {
        jaspNg::jasp_validation_error("The Binomial family requires proportions between 0 and 1.")
      }
    } else if (opts$family %in% c("gamma", "inverseGaussian") && any(df[[dep]] <= 0)) {
      jaspNg::jasp_validation_error("The Gamma and Inverse Gaussian families require a positive dependent variable.")
    } else if (opts$family == "poisson" && (any(df[[dep]] < 0) || any(abs(df[[dep]] - round(df[[dep]])) > 1e-8))) {
      jaspNg::jasp_validation_error("The Poisson family requires non-negative integer counts.")
    } else if (opts$family == "gaussian" && opts$link == "log" && any(df[[dep]] <= 0)) {
      jaspNg::jasp_validation_error("Gaussian family with log link requires a positive dependent variable.")
    }
  }

  df <- .normalize_factors(df, facs)
  if (!is.null(w_col)) {
    df[[w_col]] <- jaspNg::jasp_coerce_numeric(
      df[[w_col]], label = .col_disp(data, w_col), allow_ordinal_labels = FALSE, allow_inf = FALSE, option = "weights"
    )
  }
  if (!is.null(off_col)) {
    df[[off_col]] <- jaspNg::jasp_coerce_numeric(
      df[[off_col]], label = .col_disp(data, off_col), allow_ordinal_labels = FALSE, allow_inf = FALSE, option = "offset"
    )
  }

  amap <- .make_alias_map(df, used_vars, data)
  dep_s <- amap$o2s[[dep]]
  w_s <- if (!is.null(w_col)) amap$o2s[[w_col]] else NULL
  f_null_str <- paste(deparse(.build_safe_formula(
    dep, parsed$terms[parsed$nuisance], amap$o2s,
    intercept = isTRUE(opts$intercept_term), offset_orig = off_col, env = baseenv()
  )), collapse = " ")
  f_full_str <- paste(deparse(.build_safe_formula(
    dep, parsed$terms, amap$o2s,
    intercept = isTRUE(opts$intercept_term), offset_orig = off_col, env = baseenv()
  )), collapse = " ")

  fit_res <- .glm_fit_step(
    safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s,
    f_null_str = f_null_str, f_full_str = f_full_str,
    family_name = opts$family, link_name = opts$link,
    other_model = if (identical(opts$family, "other")) opts$other_glm_model else NULL
  )
  dep_disp <- .col_disp(data, dep)

  # 1. Model Summary Table
  uses_f <- isTRUE(fit_res$uses_f)
  sum_df <- data.frame(
    mod = c("H\u2080", "H\u2081"),
    dev = c(fit_res$null_deviance, fit_res$full_deviance),
    aic = c(fit_res$null_aic, fit_res$full_aic),
    bic = c(fit_res$null_bic, fit_res$full_bic),
    dof = c(fit_res$null_df, fit_res$full_df),
    chi = c(NA_real_, fit_res$chi),
    ddf = c(NA_integer_, fit_res$ddf),
    pvl = c(NA_real_, fit_res$p_mod),
    stringsAsFactors = FALSE
  )
  report$table("modelSummary", paste0("Model Summary - ", dep_disp), columns = list(
    jaspNg::jasp_col("mod", "Model", type = "string"),
    jaspNg::jasp_col("dev", "Deviance", type = "number"),
    jaspNg::jasp_col("aic", "AIC", type = "number"),
    jaspNg::jasp_col("bic", "BIC", type = "number"),
    jaspNg::jasp_col("dof", "df", type = "int"),
    jaspNg::jasp_col("chi", if (uses_f) "F" else "\u03a7\u00b2", type = "number"),
    jaspNg::jasp_col("ddf", "df", type = "int"),
    jaspNg::jasp_col("pvl", "p", type = "pvalue")
  ), rows = sum_df, footnotes = if (uses_f) "The F-test uses df and the residual df of H\u2081 as its degrees of freedom." else NULL)

  # 2. Goodness-of-Fit Table
  gof_rows <- list()
  if (isTRUE(opts$deviance_goodness_of_fit)) {
    p_d <- if (fit_res$full_df > 0L) stats::pchisq(fit_res$full_deviance, fit_res$full_df, lower.tail = FALSE) else NA_real_
    gof_rows[[length(gof_rows) + 1L]] <- list(gofType = "Deviance", gof = fit_res$full_deviance, dof = fit_res$full_df, pval = p_d)
  }
  if (isTRUE(opts$pearson_goodness_of_fit) && is.finite(fit_res$pearson_stat)) {
    p_p <- if (fit_res$full_df > 0L) stats::pchisq(fit_res$pearson_stat, fit_res$full_df, lower.tail = FALSE) else NA_real_
    gof_rows[[length(gof_rows) + 1L]] <- list(gofType = "Pearson", gof = fit_res$pearson_stat, dof = fit_res$full_df, pval = p_p)
  }
  if (length(gof_rows) > 0L) {
    report$table("modelFitTable", "Model Fit", columns = list(
      jaspNg::jasp_col("gofType", "", type = "string"),
      jaspNg::jasp_col("gof", "Statistic", type = "number"),
      jaspNg::jasp_col("dof", "df", type = "int"),
      jaspNg::jasp_col("pval", "p", type = "pvalue")
    ), rows = gof_rows)
  }

  # 3. Parameter Estimates Table
  if (isTRUE(opts$coefficient_estimate)) {
    cm <- fit_res$coef_mat
    disp_lbls <- .format_coef_labels(rownames(cm), amap$s2d, amap$safe_df, fit_res$xlevels, style = "raw",
                                     s2o = amap$s2o, data = amap$data)
    ci_mat <- if (isTRUE(opts$coefficient_ci)) .glm_ci_step(fit_res, opts$coefficient_ci_level) else NULL
    ci_over <- sprintf("%g%% CI", round(opts$coefficient_ci_level * 100))
    stat_lbl <- if (opts$family %in% c("gaussian", "gamma", "inverseGaussian")) "t" else "z"

    est_cols <- list(
      jaspNg::jasp_col("param", "", type = "string"),
      jaspNg::jasp_col("est", "Estimate", type = "number"),
      jaspNg::jasp_col("se", "Standard Error", type = "number"),
      jaspNg::jasp_col("testStat", stat_lbl, type = "number"),
      jaspNg::jasp_col("pval", "p", type = "pvalue")
    )
    est_df <- data.frame(param = disp_lbls, est = cm[, 1L], se = cm[, 2L], testStat = cm[, 3L], pval = cm[, 4L], stringsAsFactors = FALSE)
    if (isTRUE(opts$coefficient_ci)) {
      est_cols <- c(est_cols, list(
        jaspNg::jasp_col("ciLow", "Lower", type = "number", overtitle = ci_over),
        jaspNg::jasp_col("ciUpp", "Upper", type = "number", overtitle = ci_over)
      ))
      est_df$ciLow <- ci_mat[, 1L]; est_df$ciUpp <- ci_mat[, 2L]
    }
    report$table("estimatesTable", "Coefficients", columns = est_cols, rows = est_df)
  }

  # 4. Multicollinearity (Tolerance / VIF)
  if ((isTRUE(opts$vif) || isTRUE(opts$tolerance)) && !is.null(fit_res$vifs)) {
    v_vals <- unname(as.numeric(fit_res$vifs))
    mc_cols <- list(jaspNg::jasp_col("var", "", type = "string"))
    mc_df <- data.frame(
      var = .format_coef_labels(names(fit_res$vifs), amap$s2d, amap$safe_df, fit_res$xlevels, style = "paren",
                                s2o = amap$s2o, data = amap$data),
      stringsAsFactors = FALSE
    )
    if (isTRUE(opts$tolerance)) { mc_cols[[length(mc_cols) + 1L]] <- jaspNg::jasp_col("tolerance", "Tolerance", type = "number"); mc_df$tolerance <- 1 / v_vals }
    if (isTRUE(opts$vif)) { mc_cols[[length(mc_cols) + 1L]] <- jaspNg::jasp_col("VIF", "VIF", type = "number"); mc_df$VIF <- v_vals }
    report$table("multicolliTable", "Multicollinearity Diagnostics", columns = mc_cols, rows = mc_df)
  }

  # 5. Estimated Marginal Means & Contrasts
  emm_vars <- intersect(unique(opts$marginal_means_vars[nzchar(opts$marginal_means_vars)]), used_vars)
  if (length(emm_vars) > 0L && fit_res$kind == "glm") {
    emm_s <- unname(amap$o2s[emm_vars])
    has_num_emm <- any(vapply(emm_s, function(s) is.numeric(amap$safe_df[[s]]), logical(1L)))
    em_obj <- .glm_emm_step(
      fit_obj = fit_res$fit_obj, safe_df = amap$safe_df, emm_s = emm_s,
      sd_mult = if (has_num_emm) opts$marginal_means_sd else NULL,
      on_response = isTRUE(opts$marginal_means_response)
    )
    if (!is.null(em_obj)) {
      sm <- as.data.frame(summary(em_obj, level = opts$marginal_means_ci_width))
      est_col <- intersect(c("emmean", "prob", "rate", "response", "mu"), names(sm))[1L]
      lo_col <- intersect(c("lower.CL", "asymp.LCL"), names(sm))[1L]
      hi_col <- intersect(c("upper.CL", "asymp.UCL"), names(sm))[1L]
      comp_res <- if (isTRUE(opts$marginal_means_comparison)) {
        as.data.frame(summary(em_obj, null = opts$marginal_means_comparison_with,
                              adjust = opts$marginal_means_p_adjustment, infer = c(TRUE, TRUE)))
      } else NULL
      stat_col <- intersect(c("t.ratio", "z.ratio"), names(comp_res %||% sm))[1L]

      ci_over <- sprintf("%g%% CI", round(opts$marginal_means_ci_width * 100))
      emm_cols <- c(
        lapply(seq_along(emm_s), function(j) jaspNg::jasp_col(paste0("f", j), amap$s2d[[emm_s[j]]], type = "string")),
        list(
          jaspNg::jasp_col("estimate", "Marginal Mean", type = "number"),
          jaspNg::jasp_col("se", "SE", type = "number"),
          jaspNg::jasp_col("lowerCI", "Lower", type = "number", overtitle = ci_over),
          jaspNg::jasp_col("upperCI", "Upper", type = "number", overtitle = ci_over)
        )
      )
      emm_df <- data.frame(
        estimate = sm[[est_col]], se = sm$SE, lowerCI = sm[[lo_col]], upperCI = sm[[hi_col]],
        stringsAsFactors = FALSE
      )
      for (j in seq_along(emm_s)) emm_df[[paste0("f", j)]] <- vapply(sm[[emm_s[j]]], jaspNg::jasp_format_level, character(1L))
      if (isTRUE(opts$marginal_means_comparison) && !is.null(comp_res)) {
        emm_cols <- c(emm_cols, list(jaspNg::jasp_col("stat", "Statistic", type = "number"), jaspNg::jasp_col("p", "p", type = "pvalue")))
        emm_df$stat <- comp_res[[stat_col]]; emm_df$p <- comp_res$p.value
      }
      report$table("emmSummary", "Estimated Marginal Means", columns = emm_cols, rows = emm_df)

      if (isTRUE(opts$marginal_means_contrast)) {
        pw <- tryCatch(emmeans::contrast(em_obj, method = "pairwise", adjust = opts$marginal_means_p_adjustment), error = function(e) NULL)
        if (!is.null(pw)) {
          pw_sm <- as.data.frame(summary(pw))
          est_pw <- intersect(c("estimate", "odds.ratio", "ratio"), names(pw_sm))[1L]
          stat_pw <- intersect(c("t.ratio", "z.ratio"), names(pw_sm))[1L]
          c_df <- data.frame(
            contrast = as.character(pw@grid$contrast),
            estimate = pw_sm[[est_pw]], se = pw_sm$SE, stat = pw_sm[[stat_pw]], p = pw_sm$p.value,
            stringsAsFactors = FALSE
          )
          report$table("emmContrasts", "Contrasts", columns = list(
            jaspNg::jasp_col("contrast", "Contrast", type = "string"),
            jaspNg::jasp_col("estimate", "Estimate", type = "number"),
            jaspNg::jasp_col("se", "SE", type = "number"),
            jaspNg::jasp_col("stat", "Statistic", type = "number"),
            jaspNg::jasp_col("p", "p", type = "pvalue")
          ), rows = c_df)
        }
      }
    }
  }

  # 6. Quantile residuals (seeded) & Outlier Top-N tables
  need_qresid <- any(
    isTRUE(opts$quantile_residual_outlier_table), isTRUE(opts$quantile_residual_vs_fitted_plot),
    isTRUE(opts$quantile_residual_vs_predictor_plot), isTRUE(opts$quantile_residual_qq_plot)
  )
  qres <- if (need_qresid && fit_res$kind == "glm") {
    raw_qr <- if (isTRUE(opts$set_seed)) .glm_qresid_step(fit_res$fit_obj, as.integer(opts$seed)) else .glm_qresid_impl(fit_res$fit_obj, seed_val = NULL)
    raw_qr %||% fit_res$residuals_dev
  } else NULL
  qres_std <- if (!is.null(qres) && fit_res$kind == "glm") qres / sqrt(pmax(1.0 - fit_res$hat, 1e-12)) else NULL

  emit_top_outliers <- function(id, title, vec, top_n) {
    if (length(vec) == 0L || all(!is.finite(vec))) return()
    ord <- order(abs(vec), decreasing = TRUE)[seq_len(min(length(vec), top_n))]
    report$table(id, title, columns = list(
      jaspNg::jasp_col("case", "Case Number", type = "int"),
      jaspNg::jasp_col("residual", "Residual", type = "number")
    ), rows = data.frame(case = as.integer(rids[ord] + 1L), residual = as.numeric(vec[ord]), stringsAsFactors = FALSE))
  }
  if (isTRUE(opts$quantile_residual_outlier_table) && !is.null(qres)) {
    emit_top_outliers("quantileOutliers", "Quantile Residual Outliers", qres, opts$quantile_residual_outlier_table_top_n)
  }
  if (isTRUE(opts$standardized_residual_outlier_table)) {
    emit_top_outliers("stdOutliers", "Standardized Deviance Residual Outliers", fit_res$rstandard_dev, opts$standardized_residual_outlier_table_top_n)
  }
  if (isTRUE(opts$studentized_residual_outlier_table)) {
    emit_top_outliers("studOutliers", "Studentized Deviance Residual Outliers", fit_res$rstudent, opts$studentized_residual_outlier_table_top_n)
  }

  # 6b. Casewise Diagnostics (Influential Cases)
  if (isTRUE(opts$residual_casewise_diagnostic) && fit_res$kind == "glm") {
    dep_is_str <- opts$family == "bernoulli"
    .emit_casewise_table(
      report = report, fit_obj = fit_res$fit_obj, rids = rids, std_res = fit_res$rstandard_dev,
      observed = if (dep_is_str) as.character(df[[dep]]) else as.numeric(df[[dep]]),
      observed_is_str = dep_is_str, dep_disp = dep_disp,
      predicted = fit_res$fitted, residual = fit_res$residuals_work, cooks = fit_res$cooks,
      dffits = fit_res$dffits, covratio = fit_res$covratio, hat = fit_res$hat,
      dfbetas = fit_res$dfbetas, xlevels = fit_res$xlevels, amap = amap, opts = opts, key_style = "glm"
    )
  }

  # 7. Diagnostic Plots (constant-information fitted transform, standardized residuals, factor & predictor plots)
  if (fit_res$kind == "glm") {
    mu_hat <- fit_res$fitted
    ci_x <- switch(
      opts$family,
      bernoulli = list(vals = asin(sqrt(pmin(pmax(mu_hat, 0.0), 1.0))), lbl = "arcsin(sqrt(Fitted values))"),
      binomial = list(vals = asin(sqrt(pmin(pmax(mu_hat, 0.0), 1.0))), lbl = "arcsin(sqrt(Fitted values))"),
      poisson = list(vals = sqrt(pmax(mu_hat, 0.0)), lbl = "sqrt(Fitted values)"),
      gamma = list(vals = log(pmax(mu_hat, 1e-12)), lbl = "log(Fitted values)"),
      inverseGaussian = list(vals = 1.0 / sqrt(pmax(mu_hat, 1e-12)), lbl = "1/sqrt(Fitted values)"),
      list(vals = mu_hat, lbl = "Fitted values")
    )
    all_preds <- unique(c(covs, facs))
    emit_pred_resid <- function(pv, y_vec, y_lbl, pid, ptitle, add_hline = TRUE) {
      if (!(pv %in% names(amap$o2s))) return()
      cs <- amap$o2s[[pv]]; pv_disp <- .col_disp(data, pv)
      p <- if (pv %in% facs) {
        .plot_factor_residuals(amap$safe_df[[cs]], y_vec, row_ids = rids, x_label = pv_disp, y_label = y_lbl)
      } else {
        .plot_diag_scatter(amap$safe_df[[cs]], y_vec, row_ids = rids, x_label = pv_disp, y_label = y_lbl, add_hline = add_hline)
      }
      if (!is.null(p)) report$plot(pid, ptitle, p)
    }

    resid_families <- list(
      list(vec = fit_res$rstandard_dev, name = "Deviance", short = "dev",
           do_fit = opts$deviance_residual_vs_fitted_plot,
           do_pred = opts$deviance_residual_vs_predictor_plot,
           do_qq = opts$deviance_residual_qq_plot),
      list(vec = fit_res$rstandard_pear, name = "Pearson", short = "pear",
           do_fit = opts$pearson_residual_vs_fitted_plot,
           do_pred = opts$pearson_residual_vs_predictor_plot,
           do_qq = opts$pearson_residual_qq_plot),
      list(vec = qres_std, name = "Quantile", short = "quant",
           do_fit = opts$quantile_residual_vs_fitted_plot,
           do_pred = opts$quantile_residual_vs_predictor_plot,
           do_qq = opts$quantile_residual_qq_plot)
    )
    for (rf in resid_families) {
      if (is.null(rf$vec)) next
      y_lbl <- paste0("Standardized ", rf$name, " Residual")
      if (isTRUE(rf$do_fit)) {
        p <- .plot_diag_scatter(ci_x$vals, rf$vec, row_ids = rids, x_label = ci_x$lbl, y_label = y_lbl)
        if (!is.null(p)) report$plot(paste0(rf$short, "VsFitted"), paste0(rf$name, " Residuals vs. Fitted"), p)
      }
      if (isTRUE(rf$do_pred)) {
        for (j in seq_along(all_preds)) {
          emit_pred_resid(all_preds[j], rf$vec, y_lbl, paste0(rf$short, "VsPred_", j),
                          paste0(rf$name, " Residuals vs. ", .col_disp(data, all_preds[j])))
        }
      }
      if (isTRUE(rf$do_qq) && sum(is.finite(rf$vec)) >= 2L) {
        p <- jaspGraphsNg::jg_qq_plot(rf$vec, row_ids = rids, y_label = paste0("Std. ", rf$name, " Residuals"), standardize = FALSE)
        report$plot(paste0(rf$short, "Qq"), paste0(rf$name, " Residual Q-Q Plot"), p)
      }
    }

    if (isTRUE(opts$working_response_vs_linear_predictor_plot)) {
      p <- .plot_diag_scatter(fit_res$linear_pred, fit_res$linear_pred + fit_res$residuals_work,
                              row_ids = rids, x_label = "Linear Predictor", y_label = "Working Response", add_hline = FALSE)
      if (!is.null(p)) report$plot("workingRespPlot", "Working Response vs. Linear Predictor", p)
    }
    if (isTRUE(opts$partial_residual_plot) && !is.null(fit_res$residuals_partial)) {
      part_mat <- fit_res$residuals_partial; pr_idx <- 0L
      for (pv in all_preds) {
        if (!(pv %in% names(amap$o2s)) || !(amap$o2s[[pv]] %in% colnames(part_mat))) next
        pr_idx <- pr_idx + 1L; pv_disp <- .col_disp(data, pv)
        emit_pred_resid(pv, as.numeric(part_mat[, amap$o2s[[pv]]]), paste0("Partial residual for ", pv_disp),
                        paste0("glmPartialPlot_", pr_idx), paste0("Partial Plot: ", pv_disp), add_hline = FALSE)
      }
    }
  }

  # 8. Export Residuals & Predictions
  r_save <- switch(
    opts$residuals_saved_to_data_type,
    raw = fit_res$residuals_raw %||% fit_res$residuals_dev,
    standard = fit_res$rstandard_dev,
    student = fit_res$rstudent
  )
  .save_scale_col(report, data, opts$residuals_saved_to_data, opts$residuals_saved_to_data_column,
                  "residualsSaved", r_save, rids, paste0("GLM residuals (", opts$residuals_saved_to_data_type, ")"))
  .save_scale_col(report, data, opts$predictions_saved_to_data, opts$predictions_saved_to_data_column,
                  "predictionsSaved", fit_res$fitted, rids, "GLM predicted values")

  report
}
