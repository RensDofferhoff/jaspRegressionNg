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
  model_terms = jaspNg::opt_list(default = list()),
  intercept_term = jaspNg::opt_bool(default = TRUE),
  deviance_goodness_of_fit = jaspNg::opt_bool(default = FALSE),
  pearson_goodness_of_fit = jaspNg::opt_bool(default = FALSE),
  coefficient_estimate = jaspNg::opt_bool(default = TRUE),
  coefficient_ci = jaspNg::opt_bool(default = FALSE),
  coefficient_ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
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
  marginal_means_ci_width = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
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
  if (is.null(fam)) {
    jaspNg::jasp_validation_error(paste0("Unsupported link '", link_name, "' for family '", family_name, "'."))
  }
  fam
}

.strip_vglm_env <- function(fit) {
  if (methods::is(fit, "vglm")) {
    if (is.list(fit@terms)) {
      for (nm in names(fit@terms)) {
        if (!is.null(attr(fit@terms[[nm]], ".Environment"))) {
          attr(fit@terms[[nm]], ".Environment") <- baseenv()
        }
      }
    }
    if (!is.null(attr(fit@terms, ".Environment"))) {
      attr(fit@terms, ".Environment") <- baseenv()
    }
    if (!is.null(fit@model)) {
      mt <- attr(fit@model, "terms")
      if (!is.null(mt)) {
        attr(mt, ".Environment") <- baseenv()
        attr(fit@model, "terms") <- mt
      }
    }
    if (is.list(fit@misc) && inherits(fit@misc$formula, "formula")) {
      environment(fit@misc$formula) <- baseenv()
    }
  }
  fit
}

# Cached GLM / VGAM / Firth fitting step.
.glm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, dep_s, w_s, f_null_str, f_full_str,
    family_name, link_name, other_model) {
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL

  fit_env <- new.env(parent = asNamespace("stats"))
  fit_env$safe_df <- safe_df
  fit_env$.w <- w_vec

  f_null <- stats::as.formula(f_null_str, env = fit_env)
  f_full <- stats::as.formula(f_full_str, env = fit_env)

  if (family_name != "other") {
    fam <- .glm_make_family(family_name, link_name)
    m_null <- if (is.null(w_vec)) {
      stats::glm(f_null, data = safe_df, family = fam)
    } else {
      stats::glm(f_null, data = safe_df, family = fam, weights = .w)
    }
    m_full <- if (is.null(w_vec)) {
      stats::glm(f_full, data = safe_df, family = fam)
    } else {
      stats::glm(f_full, data = safe_df, family = fam, weights = .w)
    }
    sm_full <- summary(m_full)
    uses_f <- family_name %in% c("gaussian", "gamma", "inverseGaussian")
    test_type <- if (uses_f) "F" else "Chisq"
    an <- tryCatch(stats::anova(m_null, m_full, test = test_type), error = function(e) NULL)
    p_col <- grep("^Pr\\(>", names(an), value = TRUE)
    p_full <- if (!is.null(an) && length(p_col) > 0L && nrow(an) >= 2L) as.numeric(an[[p_col[1L]]][2L]) else NA_real_
    stat_val <- if (uses_f) {
      if (!is.null(an) && "F" %in% names(an) && nrow(an) >= 2L) as.numeric(an$F[2L]) else NA_real_
    } else {
      if (!is.null(an) && "Deviance" %in% names(an) && nrow(an) >= 2L) as.numeric(an$Deviance[2L]) else (m_null$deviance - m_full$deviance)
    }
    ddf_val <- as.integer(m_null$df.residual - m_full$df.residual)

    pear_res <- as.numeric(stats::residuals(m_full, type = "pearson"))
    dev_res <- as.numeric(stats::residuals(m_full, type = "deviance"))
    n_obs <- length(pear_res)

    return(list(
      kind = "glm",
      family_name = family_name,
      link_name = link_name,
      uses_f = uses_f,
      null_deviance = m_null$deviance,
      null_aic = stats::AIC(m_null),
      null_bic = stats::BIC(m_null),
      null_df = as.integer(m_null$df.residual),
      full_deviance = m_full$deviance,
      full_aic = stats::AIC(m_full),
      full_bic = stats::BIC(m_full),
      full_df = as.integer(m_full$df.residual),
      chi = stat_val,
      ddf = ddf_val,
      p_mod = p_full,
      pearson_stat = sum(pear_res^2),
      coef_mat = sm_full$coefficients,
      xlevels = m_full$xlevels,
      vifs = .vif_default(m_full, adjust_multi_df = FALSE),
      fitted = as.numeric(stats::fitted(m_full)),
      linear_pred = as.numeric(m_full$linear.predictors),
      residuals_raw = as.numeric(stats::residuals(m_full, type = "response")),
      residuals_dev = dev_res,
      residuals_pear = pear_res,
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

  # Other GLM models: Multinomial, Ordinal, Firth Logistic
  if (other_model %in% c("multinomialLogistic", "ordinalLogistic")) {
    fam_vg <- if (other_model == "multinomialLogistic") {
      VGAM::multinomial()
    } else {
      VGAM::cumulative(parallel = TRUE)
    }
    m_null <- suppressWarnings(VGAM::vglm(f_null, data = safe_df, family = fam_vg))
    m_full <- suppressWarnings(VGAM::vglm(f_full, data = safe_df, family = fam_vg))
    sm_f <- VGAM::summaryvglm(m_full)
    d0 <- VGAM::deviance(m_null); d1 <- VGAM::deviance(m_full)
    df0 <- VGAM::df.residual(m_null); df1 <- VGAM::df.residual(m_full)
    chi_v <- d0 - d1
    df_d <- df0 - df1
    p_v <- if (df_d > 0L) stats::pchisq(max(chi_v, 0), df = df_d, lower.tail = FALSE) else NA_real_
    ll1 <- as.numeric(VGAM::logLik(m_full))
    ll0 <- as.numeric(VGAM::logLik(m_null))
    k1 <- length(VGAM::coef(m_full)); k0 <- length(VGAM::coef(m_null))
    n_obs <- nrow(safe_df)
    return(list(
      kind = other_model,
      family_name = "other",
      link_name = "logit",
      uses_f = FALSE,
      null_deviance = d0,
      null_aic = -2 * ll0 + 2 * k0,
      null_bic = -2 * ll0 + log(n_obs) * k0,
      null_df = as.integer(df0),
      full_deviance = d1,
      full_aic = -2 * ll1 + 2 * k1,
      full_bic = -2 * ll1 + log(n_obs) * k1,
      full_df = as.integer(df1),
      chi = chi_v,
      ddf = as.integer(df_d),
      p_mod = p_v,
      pearson_stat = NA_real_,
      coef_mat = VGAM::coef(sm_f),
      xlevels = m_full@xlevels,
      vifs = NULL,
      fitted = as.numeric(VGAM::fitted(m_full)[, 1L]),
      linear_pred = as.numeric(VGAM::predict(m_full, type = "link")[, 1L]),
      residuals_dev = rep(NA_real_, n_obs),
      residuals_pear = rep(NA_real_, n_obs),
      rstandard_dev = rep(NA_real_, n_obs),
      rstudent = rep(NA_real_, n_obs),
      cooks = rep(NA_real_, n_obs),
      hat = rep(NA_real_, n_obs),
      covratio = rep(NA_real_, n_obs),
      dffits = rep(NA_real_, n_obs),
      fit_obj = .strip_vglm_env(m_full)
    ))
  }

  # Firth's Penalized Logistic Regression
  safe_df[[dep_s]] <- as.integer(factor(safe_df[[dep_s]])) - 1L
  m_null <- logistf::logistf(f_null, data = safe_df, pl = TRUE)
  m_full <- logistf::logistf(f_full, data = safe_df, pl = TRUE)
  ll0 <- max(m_null$loglik); ll1 <- max(m_full$loglik)
  k0 <- length(m_null$coefficients); k1 <- length(m_full$coefficients)
  n_obs <- nrow(safe_df)
  se_f <- sqrt(diag(m_full$var))
  coef_m <- cbind(
    Estimate = m_full$coefficients,
    `Std. Error` = se_f,
    `z value` = m_full$coefficients / se_f,
    `Pr(>|z|)` = m_full$prob
  )
  rownames(coef_m) <- names(m_full$coefficients)
  chi_v <- 2 * (ll1 - ll0)
  df_d <- k1 - k0
  p_v <- if (df_d > 0L) stats::pchisq(max(chi_v, 0), df = df_d, lower.tail = FALSE) else NA_real_
  list(
    kind = "firthLogistic",
    family_name = "other",
    link_name = "logit",
    uses_f = FALSE,
    null_deviance = -2 * ll0,
    null_aic = -2 * ll0 + 2 * k0,
    null_bic = -2 * ll0 + log(n_obs) * k0,
    null_df = as.integer(n_obs - k0),
    full_deviance = -2 * ll1,
    full_aic = -2 * ll1 + 2 * k1,
    full_bic = -2 * ll1 + log(n_obs) * k1,
    full_df = as.integer(n_obs - k1),
    chi = chi_v,
    ddf = as.integer(df_d),
    p_mod = p_v,
    pearson_stat = NA_real_,
    coef_mat = coef_m,
    xlevels = list(),
    vifs = NULL,
    fitted = as.numeric(m_full$predict),
    linear_pred = as.numeric(stats::qlogis(pmin(pmax(m_full$predict, 1e-6), 1 - 1e-6))),
    residuals_dev = rep(NA_real_, n_obs),
    residuals_pear = rep(NA_real_, n_obs),
    rstandard_dev = rep(NA_real_, n_obs),
    rstudent = rep(NA_real_, n_obs),
    cooks = rep(NA_real_, n_obs),
    hat = as.numeric(m_full$hat.diag),
    covratio = rep(NA_real_, n_obs),
    dffits = rep(NA_real_, n_obs),
    ci_direct = cbind(m_full$ci.lower, m_full$ci.upper),
    fit_obj = jaspNg::jasp_strip_model_env(m_full)
  )
}

# Cached profile-likelihood / Wald coefficient confidence intervals.
.glm_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(fit_res, ci_level) {
  cm <- fit_res$coef_mat
  if (fit_res$kind == "glm") {
    ci <- tryCatch(
      suppressMessages(suppressWarnings(stats::confint(fit_res$fit_obj, level = ci_level))),
      error = function(e) NULL
    )
    if (!is.null(ci)) {
      if (is.null(dim(ci))) ci <- matrix(ci, nrow = 1L)
      return(ci)
    }
  } else if (fit_res$kind == "firthLogistic" && !is.null(fit_res$ci_direct) && abs(ci_level - 0.95) < 1e-6) {
    return(fit_res$ci_direct)
  } else if (fit_res$kind %in% c("multinomialLogistic", "ordinalLogistic")) {
    ci <- tryCatch(suppressWarnings(VGAM::confint(fit_res$fit_obj, level = ci_level)), error = function(e) NULL)
    if (!is.null(ci)) return(ci)
  }
  z <- stats::qnorm((1 + ci_level) / 2)
  est <- cm[, 1L]; se <- cm[, 2L]
  cbind(est - z * se, est + z * se)
}

# Cached emmeans grid step (decoupled from CI width, comparison null, p-adjustment, and labels).
.glm_emm_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    fit_obj, safe_df, emm_s, sd_mult, on_response) {
  at_list <- list()
  for (s in emm_s) {
    if (is.numeric(safe_df[[s]])) {
      m <- mean(safe_df[[s]], na.rm = TRUE)
      sdv <- stats::sd(safe_df[[s]], na.rm = TRUE)
      at_list[[s]] <- if (sd_mult > 0 && is.finite(sdv)) c(m - sd_mult * sdv, m, m + sd_mult * sdv) else m
    }
  }
  spec_f <- stats::as.formula(paste("~", paste(emm_s, collapse = " * ")), env = baseenv())
  tryCatch(
    emmeans::emmeans(
      fit_obj,
      specs = spec_f,
      data = safe_df,
      at = at_list,
      type = if (isTRUE(on_response)) "response" else "link"
    ),
    error = function(e) NULL
  )
}

# Stochastic quantile residuals helper + always-cached seeded wrapper.
.glm_qresid_impl <- function(fit_obj, seed_val = NULL) {
  run <- function() tryCatch(statmod::qresid(fit_obj), error = function(e) NULL)
  if (!is.null(seed_val)) {
    jaspNg::jasp_with_seed(as.integer(seed_val), run())
  } else {
    run()
  }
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
  df <- ext$df
  rids <- ext$row_ids
  if (nrow(df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations to fit the generalized linear model.")
  }

  # Validate family constraints
  if (opts$family == "bernoulli") {
    df[[dep]] <- factor(df[[dep]])
    if (nlevels(df[[dep]]) != 2L) {
      jaspNg::jasp_validation_error(
        "The Bernoulli family requires the dependent variable to have exactly 2 levels.",
        option = "dependent",
        variable = .col_disp(data, dep)
      )
    }
  } else if (opts$family == "binomial") {
    if (is.null(w_col) || any(df[[w_col]] <= 0) || any(abs(df[[w_col]] - round(df[[w_col]])) > 1e-8)) {
      jaspNg::jasp_validation_error("The Binomial family requires positive integer trial weights.")
    }
    if (any(df[[dep]] < 0 | df[[dep]] > 1)) {
      jaspNg::jasp_validation_error("The Binomial family requires proportions between 0 and 1.")
    }
  } else if (opts$family %in% c("gamma", "inverseGaussian")) {
    if (any(df[[dep]] <= 0)) {
      jaspNg::jasp_validation_error("The Gamma and Inverse Gaussian families require a positive dependent variable.")
    }
  } else if (opts$family == "poisson") {
    if (any(df[[dep]] < 0) || any(abs(df[[dep]] - round(df[[dep]])) > 1e-8)) {
      jaspNg::jasp_validation_error("The Poisson family requires non-negative integer counts.")
    }
  } else if (opts$family == "gaussian" && opts$link == "log" && any(df[[dep]] <= 0)) {
    jaspNg::jasp_validation_error("Gaussian family with log link requires a positive dependent variable.")
  } else if (opts$family == "other") {
    df[[dep]] <- factor(df[[dep]], ordered = (opts$other_glm_model == "ordinalLogistic"))
  }

  # Unset ordered polynomial contrasts (contr.poly) and enforce treatment contrasts matching Classic & Python NG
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
  off_orig <- if (!is.null(off_col)) off_col else NULL
  f_null_str <- paste(deparse(.build_safe_formula(
    dep, parsed$terms[parsed$nuisance], amap$o2s,
    intercept = isTRUE(opts$intercept_term), offset_orig = off_orig, env = baseenv()
  )), collapse = " ")
  f_full_str <- paste(deparse(.build_safe_formula(
    dep, parsed$terms, amap$o2s,
    intercept = isTRUE(opts$intercept_term), offset_orig = off_orig, env = baseenv()
  )), collapse = " ")

  fit_res <- .glm_fit_step(
    safe_df = amap$safe_df,
    dep_s = dep_s,
    w_s = w_s,
    f_null_str = f_null_str,
    f_full_str = f_full_str,
    family_name = opts$family,
    link_name = opts$link,
    other_model = if (identical(opts$family, "other")) opts$other_glm_model else NULL
  )

  dep_disp <- .col_disp(data, dep)

  # 1. Model Summary Table (ANOVA F-test for dispersion families + ddf column)
  uses_f <- isTRUE(fit_res$uses_f)
  sum_fns <- if (uses_f) {
    list(jaspNg::jasp_footnote("f_df", "The F-test uses df and the residual df of H\u2081 as its degrees of freedom."))
  } else list()
  report$table("modelSummary", paste0("Model Summary - ", dep_disp), columns = list(
    jaspNg::jasp_col("mod", "Model", type = "string"),
    jaspNg::jasp_col("dev", "Deviance", type = "number"),
    jaspNg::jasp_col("aic", "AIC", type = "number"),
    jaspNg::jasp_col("bic", "BIC", type = "number"),
    jaspNg::jasp_col("dof", "df", type = "int"),
    jaspNg::jasp_col("chi", if (uses_f) "F" else "\u03a7\u00b2", type = "number"),
    jaspNg::jasp_col("ddf", "df", type = "int"),
    jaspNg::jasp_col("pvl", "p", type = "pvalue")
  ), rows = list(
    list(mod = "H\u2080", dev = fit_res$null_deviance, aic = fit_res$null_aic, bic = fit_res$null_bic, dof = fit_res$null_df, chi = NA_real_, ddf = NA_integer_, pvl = NA_real_),
    list(mod = "H\u2081", dev = fit_res$full_deviance, aic = fit_res$full_aic, bic = fit_res$full_bic, dof = fit_res$full_df, chi = fit_res$chi, ddf = fit_res$ddf, pvl = fit_res$p_mod)
  ), footnotes = sum_fns)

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
    disp_lbls <- .format_coef_labels(rownames(cm), amap$s2d, amap$safe_df, fit_res$xlevels, style = "raw")
    ci_mat <- if (isTRUE(opts$coefficient_ci)) .glm_ci_step(fit_res, opts$coefficient_ci_level) else NULL
    ci_pct <- round(opts$coefficient_ci_level * 100)
    ci_over <- sprintf("%g%% CI", ci_pct)
    stat_lbl <- if (opts$family %in% c("gaussian", "gamma", "inverseGaussian")) "t" else "z"

    est_cols <- list(
      jaspNg::jasp_col("param", "", type = "string"),
      jaspNg::jasp_col("est", "Estimate", type = "number"),
      jaspNg::jasp_col("se", "Standard Error", type = "number"),
      jaspNg::jasp_col("testStat", stat_lbl, type = "number"),
      jaspNg::jasp_col("pval", "p", type = "pvalue")
    )
    if (isTRUE(opts$coefficient_ci)) {
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("ciLow", "Lower", type = "number", overtitle = ci_over)
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("ciUpp", "Upper", type = "number", overtitle = ci_over)
    }

    est_rows <- lapply(seq_len(nrow(cm)), function(k) {
      row <- list(
        param = disp_lbls[k],
        est = cm[k, 1L],
        se = cm[k, 2L],
        testStat = cm[k, 3L],
        pval = cm[k, 4L]
      )
      if (isTRUE(opts$coefficient_ci)) {
        row$ciLow <- ci_mat[k, 1L]
        row$ciUpp <- ci_mat[k, 2L]
      }
      row
    })
    report$table("estimatesTable", "Coefficients", columns = est_cols, rows = est_rows)
  }

  # 4. Multicollinearity (Tolerance / VIF)
  if ((isTRUE(opts$vif) || isTRUE(opts$tolerance)) && !is.null(fit_res$vifs)) {
    v_lbls <- .format_coef_labels(names(fit_res$vifs), amap$s2d, amap$safe_df, fit_res$xlevels, style = "paren")
    mc_cols <- list(jaspNg::jasp_col("var", "", type = "string"))
    if (isTRUE(opts$tolerance)) mc_cols[[length(mc_cols) + 1L]] <- jaspNg::jasp_col("tolerance", "Tolerance", type = "number")
    if (isTRUE(opts$vif)) mc_cols[[length(mc_cols) + 1L]] <- jaspNg::jasp_col("VIF", "VIF", type = "number")
    mc_rows <- lapply(seq_along(fit_res$vifs), function(k) {
      v <- unname(fit_res$vifs[k])
      row <- list(var = v_lbls[k])
      if (isTRUE(opts$tolerance)) row$tolerance <- 1 / v
      if (isTRUE(opts$vif)) row$VIF <- v
      row
    })
    report$table("multicolliTable", "Multicollinearity Diagnostics", columns = mc_cols, rows = mc_rows)
  }

  # 5. Estimated Marginal Means & Contrasts
  emm_vars <- intersect(unique(opts$marginal_means_vars[nzchar(opts$marginal_means_vars)]), used_vars)
  if (length(emm_vars) > 0L && fit_res$kind == "glm") {
    emm_s <- unname(amap$o2s[emm_vars])
    has_num_emm <- any(vapply(emm_s, function(s) is.numeric(amap$safe_df[[s]]), logical(1L)))
    em_obj <- .glm_emm_step(
      fit_obj = fit_res$fit_obj,
      safe_df = amap$safe_df,
      emm_s = emm_s,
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
      stat_col <- if (!is.null(comp_res)) {
        intersect(c("t.ratio", "z.ratio"), names(comp_res))[1L]
      } else {
        intersect(c("t.ratio", "z.ratio"), names(sm))[1L]
      }
      pw_df <- NULL
      if (isTRUE(opts$marginal_means_contrast)) {
        pw <- tryCatch(emmeans::contrast(em_obj, method = "pairwise", adjust = opts$marginal_means_p_adjustment), error = function(e) NULL)
        if (!is.null(pw)) {
          pw_df <- list(summary = as.data.frame(summary(pw)), grid = pw@grid)
        }
      }
      em_res <- list(
        sm = sm, emm_s = emm_s, est_col = est_col, lo_col = lo_col, hi_col = hi_col,
        comp_res = comp_res, stat_col = stat_col, pw = pw_df
      )
      sm <- em_res$sm
      emm_cols <- lapply(seq_along(em_res$emm_s), function(j) {
        s <- em_res$emm_s[j]
        jaspNg::jasp_col(paste0("f", j), amap$s2d[[s]], type = "string")
      })
      ci_pct <- round(opts$marginal_means_ci_width * 100)
      ci_over <- sprintf("%g%% CI", ci_pct)
      emm_cols <- c(emm_cols, list(
        jaspNg::jasp_col("estimate", "Marginal Mean", type = "number"),
        jaspNg::jasp_col("se", "SE", type = "number"),
        jaspNg::jasp_col("lowerCI", "Lower", type = "number", overtitle = ci_over),
        jaspNg::jasp_col("upperCI", "Upper", type = "number", overtitle = ci_over)
      ))
      if (isTRUE(opts$marginal_means_comparison) && !is.null(em_res$comp_res)) {
        emm_cols[[length(emm_cols) + 1L]] <- jaspNg::jasp_col("stat", "Statistic", type = "number")
        emm_cols[[length(emm_cols) + 1L]] <- jaspNg::jasp_col("p", "p", type = "pvalue")
      }
      emm_rows <- lapply(seq_len(nrow(sm)), function(r) {
        row <- list(
          estimate = sm[[em_res$est_col]][r],
          se = sm$SE[r],
          lowerCI = sm[[em_res$lo_col]][r],
          upperCI = sm[[em_res$hi_col]][r]
        )
        for (j in seq_along(em_res$emm_s)) row[[paste0("f", j)]] <- as.character(sm[[em_res$emm_s[j]]][r])
        if (isTRUE(opts$marginal_means_comparison) && !is.null(em_res$comp_res)) {
          row$stat <- em_res$comp_res[[em_res$stat_col]][r]
          row$p <- em_res$comp_res$p.value[r]
        }
        row
      })
      report$table("emmSummary", "Estimated Marginal Means", columns = emm_cols, rows = emm_rows)

      # Contrasts / Pairwise comparisons
      if (isTRUE(opts$marginal_means_contrast) && !is.null(em_res$pw)) {
        pw_sm <- em_res$pw$summary
        pw_grid <- em_res$pw$grid
        est_pw <- intersect(c("estimate", "odds.ratio", "ratio"), names(pw_sm))[1L]
        stat_pw <- intersect(c("t.ratio", "z.ratio"), names(pw_sm))[1L]
        c_rows <- lapply(seq_len(nrow(pw_sm)), function(r) {
          lbl <- as.character(pw_grid$contrast[r])
          list(
            contrast = lbl,
            estimate = pw_sm[[est_pw]][r],
            se = pw_sm$SE[r],
            stat = pw_sm[[stat_pw]][r],
            p = pw_sm$p.value[r]
          )
        })
        report$table("emmContrasts", "Contrasts", columns = list(
          jaspNg::jasp_col("contrast", "Contrast", type = "string"),
          jaspNg::jasp_col("estimate", "Estimate", type = "number"),
          jaspNg::jasp_col("se", "SE", type = "number"),
          jaspNg::jasp_col("stat", "Statistic", type = "number"),
          jaspNg::jasp_col("p", "p", type = "pvalue")
        ), rows = c_rows)
      }
    }
  }

  # 6. Quantile residuals (seeded) & Outlier Top-N tables
  need_qresid <- any(
    isTRUE(opts$quantile_residual_outlier_table),
    isTRUE(opts$quantile_residual_vs_fitted_plot),
    isTRUE(opts$quantile_residual_vs_predictor_plot),
    isTRUE(opts$quantile_residual_qq_plot)
  )
  qres <- if (need_qresid && fit_res$kind == "glm") {
    raw_qr <- if (isTRUE(opts$set_seed)) {
      .glm_qresid_step(fit_res$fit_obj, as.integer(opts$seed))
    } else {
      .glm_qresid_impl(fit_res$fit_obj, seed_val = NULL)
    }
    if (is.null(raw_qr)) fit_res$residuals_dev else raw_qr
  } else NULL
  qres_std <- if (!is.null(qres) && fit_res$kind == "glm") {
    qres / sqrt(pmax(1.0 - fit_res$hat, 1e-12))
  } else NULL

  emit_top_outliers <- function(id, title, vec, top_n) {
    if (length(vec) == 0L || all(!is.finite(vec))) return()
    ord <- order(abs(vec), decreasing = TRUE)[seq_len(min(length(vec), top_n))]
    rows <- lapply(ord, function(k) {
      list(case = as.integer(rids[k] + 1L), residual = vec[k])
    })
    report$table(id, title, columns = list(
      jaspNg::jasp_col("case", "Case Number", type = "int"),
      jaspNg::jasp_col("residual", "Residual", type = "number")
    ), rows = rows)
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

  # 6b. Casewise Diagnostics (Influential Cases) matching Classic .glmInfluenceTable & Python NG
  if (isTRUE(opts$residual_casewise_diagnostic) && fit_res$kind == "glm") {
    n_obs <- length(fit_res$fitted)
    r_std <- fit_res$rstandard_dev
    mahal <- tryCatch({
      X_m <- stats::model.matrix(fit_res$fit_obj)
      if (identical(colnames(X_m)[1L], "(Intercept)")) X_m <- X_m[, -1L, drop = FALSE]
      if (ncol(X_m) >= 1L) stats::mahalanobis(X_m, colMeans(X_m), stats::cov(X_m)) else rep(NA_real_, n_obs)
    }, error = function(e) rep(NA_real_, n_obs))

    idx_keep <- switch(
      opts$residual_casewise_diagnostic_type,
      outliersOutside = which(abs(r_std) > opts$residual_casewise_diagnostic_z_threshold),
      cooksDistance = which(fit_res$cooks > opts$residual_casewise_diagnostic_cooks_distance_threshold),
      allCases = seq_len(n_obs)
    )
    dep_is_str <- opts$family == "bernoulli"
    dep_vals_cw <- if (dep_is_str) as.character(df[[dep]]) else as.numeric(df[[dep]])
    cw_cols <- list(
      jaspNg::jasp_col("caseN", "Case Number", type = "int"),
      jaspNg::jasp_col("stdResidual", "Std. Residual", type = "number"),
      jaspNg::jasp_col("dependent", dep_disp, type = if (dep_is_str) "string" else "number"),
      jaspNg::jasp_col("predicted", "Predicted Value", type = "number"),
      jaspNg::jasp_col("residual", "Residual", type = "number"),
      jaspNg::jasp_col("cooksDistance", "Cook's Distance", type = "number")
    )
    if (isTRUE(opts$dffits)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("dffits", "DFFITS", type = "number")
    if (isTRUE(opts$covariance_ratio)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("covarianceRatio", "Covariance Ratio", type = "number")
    if (isTRUE(opts$leverage)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("leverage", "Leverage", type = "number")
    if (isTRUE(opts$mahalanobis)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("mahalanobis", "Mahalanobis", type = "number")
    dfb_mat <- if (isTRUE(opts$dfbetas) && !is.null(fit_res$dfbetas)) fit_res$dfbetas else NULL
    if (!is.null(dfb_mat)) {
      dfb_lbls <- .format_coef_labels(colnames(dfb_mat), amap$s2d, amap$safe_df, fit_res$xlevels, style = "paren")
      for (k in seq_along(dfb_lbls)) {
        cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col(paste0("dfbeta_", k), paste0("DFBETA (", dfb_lbls[k], ")"), type = "number")
      }
    }
    cw_rows <- lapply(idx_keep, function(idx) {
      row <- list(
        caseN = as.integer(rids[idx] + 1L),
        stdResidual = r_std[idx],
        dependent = dep_vals_cw[idx],
        predicted = fit_res$fitted[idx],
        residual = fit_res$residuals_work[idx],
        cooksDistance = fit_res$cooks[idx]
      )
      if (isTRUE(opts$dffits)) row$dffits <- fit_res$dffits[idx]
      if (isTRUE(opts$covariance_ratio)) row$covarianceRatio <- fit_res$covratio[idx]
      if (isTRUE(opts$leverage)) row$leverage <- fit_res$hat[idx]
      if (isTRUE(opts$mahalanobis)) row$mahalanobis <- mahal[idx]
      if (!is.null(dfb_mat)) {
        for (k in seq_len(ncol(dfb_mat))) row[[paste0("dfbeta_", k)]] <- dfb_mat[idx, k]
      }
      row
    })
    report$table("casewiseTable", "Casewise Diagnostics", columns = cw_cols, rows = cw_rows)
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
    emit_pred_resid <- function(pv, y_vec, y_lbl, pid, ptitle) {
      if (!(pv %in% names(amap$o2s))) return()
      cs <- amap$o2s[[pv]]
      pv_disp <- .col_disp(data, pv)
      p <- if (pv %in% facs) {
        .plot_factor_residuals(amap$safe_df[[cs]], y_vec, row_ids = rids,
                               x_label = pv_disp, y_label = y_lbl)
      } else {
        .plot_diag_scatter(amap$safe_df[[cs]], y_vec, row_ids = rids,
                           x_label = pv_disp, y_label = y_lbl)
      }
      if (!is.null(p)) report$plot(pid, ptitle, p)
    }

    if (isTRUE(opts$deviance_residual_vs_fitted_plot)) {
      p <- .plot_diag_scatter(ci_x$vals, fit_res$rstandard_dev, row_ids = rids,
                              x_label = ci_x$lbl, y_label = "Standardized Deviance Residual")
      if (!is.null(p)) report$plot("devVsFitted", "Deviance Residuals vs. Fitted", p)
    }
    if (isTRUE(opts$deviance_residual_vs_predictor_plot)) {
      for (j in seq_along(all_preds)) {
        pv <- all_preds[j]
        emit_pred_resid(pv, fit_res$rstandard_dev, "Standardized Deviance Residual",
                        paste0("devVsPred_", j), paste0("Deviance Residuals vs. ", .col_disp(data, pv)))
      }
    }
    if (isTRUE(opts$deviance_residual_qq_plot) && sum(is.finite(fit_res$rstandard_dev)) >= 2L) {
      p <- jaspGraphsNg::jg_qq_plot(fit_res$rstandard_dev, row_ids = rids, y_label = "Std. Deviance Residuals", standardize = FALSE)
      report$plot("devQq", "Deviance Residual Q-Q Plot", p)
    }
    if (isTRUE(opts$pearson_residual_vs_fitted_plot)) {
      p <- .plot_diag_scatter(ci_x$vals, fit_res$rstandard_pear, row_ids = rids,
                              x_label = ci_x$lbl, y_label = "Standardized Pearson Residual")
      if (!is.null(p)) report$plot("pearVsFitted", "Pearson Residuals vs. Fitted", p)
    }
    if (isTRUE(opts$pearson_residual_vs_predictor_plot)) {
      for (j in seq_along(all_preds)) {
        pv <- all_preds[j]
        emit_pred_resid(pv, fit_res$rstandard_pear, "Standardized Pearson Residual",
                        paste0("pearVsPred_", j), paste0("Pearson Residuals vs. ", .col_disp(data, pv)))
      }
    }
    if (isTRUE(opts$pearson_residual_qq_plot) && sum(is.finite(fit_res$rstandard_pear)) >= 2L) {
      p <- jaspGraphsNg::jg_qq_plot(fit_res$rstandard_pear, row_ids = rids, y_label = "Std. Pearson Residuals", standardize = FALSE)
      report$plot("pearQq", "Pearson Residual Q-Q Plot", p)
    }
    if (isTRUE(opts$quantile_residual_vs_fitted_plot) && !is.null(qres_std)) {
      p <- .plot_diag_scatter(ci_x$vals, qres_std, row_ids = rids,
                              x_label = ci_x$lbl, y_label = "Standardized Quantile Residual")
      if (!is.null(p)) report$plot("quantVsFitted", "Quantile Residuals vs. Fitted", p)
    }
    if (isTRUE(opts$quantile_residual_vs_predictor_plot) && !is.null(qres_std)) {
      for (j in seq_along(all_preds)) {
        pv <- all_preds[j]
        emit_pred_resid(pv, qres_std, "Standardized Quantile Residual",
                        paste0("quantVsPred_", j), paste0("Quantile Residuals vs. ", .col_disp(data, pv)))
      }
    }
    if (isTRUE(opts$quantile_residual_qq_plot) && !is.null(qres_std) && sum(is.finite(qres_std)) >= 2L) {
      p <- jaspGraphsNg::jg_qq_plot(qres_std, row_ids = rids, y_label = "Std. Quantile Residuals", standardize = FALSE)
      report$plot("quantQq", "Quantile Residual Q-Q Plot", p)
    }
    if (isTRUE(opts$working_response_vs_linear_predictor_plot)) {
      z_work <- fit_res$linear_pred + fit_res$residuals_work
      p <- .plot_diag_scatter(fit_res$linear_pred, z_work, row_ids = rids,
                              x_label = "Linear Predictor", y_label = "Working Response", add_hline = FALSE)
      if (!is.null(p)) report$plot("workingRespPlot", "Working Response vs. Linear Predictor", p)
    }
    if (isTRUE(opts$partial_residual_plot) && !is.null(fit_res$residuals_partial)) {
      part_mat <- fit_res$residuals_partial
      pr_idx <- 0L
      for (pv in all_preds) {
        if (!(pv %in% names(amap$o2s))) next
        cs <- amap$o2s[[pv]]
        if (!(cs %in% colnames(part_mat))) next
        pr_idx <- pr_idx + 1L
        pv_disp <- .col_disp(data, pv)
        pr_y <- as.numeric(part_mat[, cs])
        y_lbl_p <- paste0("Partial residual for ", pv_disp)
        p <- if (pv %in% facs) {
          .plot_factor_residuals(amap$safe_df[[cs]], pr_y, row_ids = rids,
                                 x_label = pv_disp, y_label = y_lbl_p, add_hline = FALSE)
        } else {
          .plot_diag_scatter(amap$safe_df[[cs]], pr_y, row_ids = rids,
                             x_label = pv_disp, y_label = y_lbl_p, add_hline = FALSE, add_smooth = TRUE)
        }
        if (!is.null(p)) report$plot(paste0("glmPartialPlot_", pr_idx), paste0("Partial Plot: ", pv_disp), p)
      }
    }
  }

  # 8. Export Residuals & Predictions
  if (isTRUE(opts$residuals_saved_to_data) && nzchar(trimws(opts$residuals_saved_to_data_column))) {
    r_save <- switch(
      opts$residuals_saved_to_data_type,
      raw = if (!is.null(fit_res$residuals_raw)) fit_res$residuals_raw else fit_res$residuals_dev,
      standard = fit_res$rstandard_dev,
      student = fit_res$rstudent
    )
    report$output_column(
      key = "residualsSaved",
      name = trimws(opts$residuals_saved_to_data_column),
      values = as.numeric(r_save),
      target = data,
      column_type = "scale",
      row_ids = rids,
      description = paste0("GLM residuals (", opts$residuals_saved_to_data_type, ")")
    )
  }
  if (isTRUE(opts$predictions_saved_to_data) && nzchar(trimws(opts$predictions_saved_to_data_column))) {
    report$output_column(
      key = "predictionsSaved",
      name = trimws(opts$predictions_saved_to_data_column),
      values = as.numeric(fit_res$fitted),
      target = data,
      column_type = "scale",
      row_ids = rids,
      description = "GLM predicted values"
    )
  }

  report
}
