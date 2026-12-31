# Linear Regression (Hierarchical/Stepwise OLS/WLS, Diagnostics, Optimizer, Plots)

RegressionLinearOptions <- jaspNg::jasp_options(
  dependent = jaspNg::opt_var(default = NULL),
  method = jaspNg::opt_enum(c("enter", "backward", "forward", "stepwise"), default = "enter"),
  covariates = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  factors = jaspNg::opt_vars(default = character(0), min_levels = 2L),
  weights = jaspNg::opt_var(default = NULL),
  model_terms = jaspNg::opt_list(default = list()),
  nested = jaspNg::opt_bool(default = TRUE),
  intercept_term = jaspNg::opt_bool(default = TRUE),
  quadratic_terms = jaspNg::opt_bool(default = FALSE),
  r_squared_change = jaspNg::opt_bool(default = FALSE),
  f_change = jaspNg::opt_bool(default = FALSE),
  model_aicbic = jaspNg::opt_bool(default = FALSE, alias = "modelAICBIC"),
  residual_durbin_watson = jaspNg::opt_bool(default = FALSE),
  coefficient_estimate = jaspNg::opt_bool(default = TRUE),
  coefficient_bootstrap = jaspNg::opt_bool(default = FALSE),
  coefficient_bootstrap_samples = jaspNg::opt_int(default = 5000L, min = 100L),
  coefficient_ci = jaspNg::opt_bool(default = FALSE),
  coefficient_ci_level = jaspNg::opt_ci(default = 0.95),
  collinearity_statistic = jaspNg::opt_bool(default = FALSE),
  vovk_sellke = jaspNg::opt_bool(default = FALSE),
  model_fit = jaspNg::opt_bool(default = FALSE),
  descriptives = jaspNg::opt_bool(default = FALSE),
  part_and_partial_correlation = jaspNg::opt_bool(default = FALSE),
  covariance_matrix = jaspNg::opt_bool(default = FALSE),
  collinearity_diagnostic = jaspNg::opt_bool(default = FALSE),
  equation_table = jaspNg::opt_bool(default = FALSE),
  stepping_method_criteria_type = jaspNg::opt_enum(c("pValue", "fValue"), default = "pValue"),
  stepping_method_criteria_p_entry = jaspNg::opt_number(default = 0.05, min = 0.0, max = 1.0),
  stepping_method_criteria_p_removal = jaspNg::opt_number(default = 0.10, min = 0.0, max = 1.0),
  stepping_method_criteria_f_entry = jaspNg::opt_number(default = 3.84, min = 0.0),
  stepping_method_criteria_f_removal = jaspNg::opt_number(default = 2.71, min = 0.0),
  na_action = jaspNg::opt_enum(c("listwise", "pairwise"), default = "listwise"),
  residual_vs_dependent_plot = jaspNg::opt_bool(default = FALSE),
  residual_vs_covariate_plot = jaspNg::opt_bool(default = FALSE),
  residual_vs_fitted_plot = jaspNg::opt_bool(default = FALSE),
  residual_histogram_plot = jaspNg::opt_bool(default = FALSE),
  residual_histogram_standardized_plot = jaspNg::opt_bool(default = FALSE),
  residual_qq_plot = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level = jaspNg::opt_ci(default = 0.95),
  partial_residual_plot = jaspNg::opt_bool(default = FALSE),
  partial_residual_plot_ci = jaspNg::opt_bool(default = FALSE),
  partial_residual_plot_ci_level = jaspNg::opt_ci(default = 0.95),
  partial_residual_plot_prediction_interval = jaspNg::opt_bool(default = FALSE),
  partial_residual_plot_prediction_interval_level = jaspNg::opt_ci(default = 0.95),
  marginal_plot = jaspNg::opt_bool(default = FALSE),
  marginal_plot_ci = jaspNg::opt_bool(default = FALSE),
  marginal_plot_ci_level = jaspNg::opt_ci(default = 0.95),
  marginal_plot_prediction_interval = jaspNg::opt_bool(default = FALSE),
  marginal_plot_prediction_interval_level = jaspNg::opt_ci(default = 0.95),
  descriptive_plot_horizontal_axis = jaspNg::opt_var(default = NULL),
  descriptive_plot_separate_lines = jaspNg::opt_var(default = NULL),
  descriptive_plot_separate_plot = jaspNg::opt_var(default = NULL),
  descriptive_plot_scale_grouping_method = jaspNg::opt_enum(c("sd", "percentile"), default = "sd"),
  descriptive_plot_scale_groups = jaspNg::opt_int(default = 3L, min = 2L, max = 10L),
  descriptive_plot_error_bar = jaspNg::opt_bool(default = TRUE),
  descriptive_plot_error_bar_type = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
  descriptive_plot_ci_level = jaspNg::opt_ci(default = 0.95),
  optimization_solution_table = jaspNg::opt_bool(default = FALSE),
  optimization_plot = jaspNg::opt_bool(default = FALSE),
  optimization_plot_custom_parameters = jaspNg::opt_bool(default = FALSE),
  optimization_plot_custom_parameter_values = jaspNg::opt_list(default = list()),
  value = jaspNg::opt_any(default = NULL),
  response_optimizer_manual_bounds = jaspNg::opt_bool(default = FALSE),
  response_optimizer_lower_bound = jaspNg::opt_number(default = 0.0),
  response_optimizer_upper_bound = jaspNg::opt_number(default = 1.0),
  response_optimizer_manual_target = jaspNg::opt_bool(default = FALSE),
  response_optimizer_target = jaspNg::opt_number(default = 0.5),
  response_optimizer_goal = jaspNg::opt_enum(c("maximize", "minimize", "target"), default = "maximize"),
  response_optimizer_weight = jaspNg::opt_number(default = 1.0, min = 0.1, max = 10.0),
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
  mahalanobis = jaspNg::opt_bool(default = FALSE)
)

# Models are always numbered M0, M1, M2, ... matching Classic JASP & Python NG.
.lm_model_label <- function(idx, first_is_empty = TRUE) {
  digits <- strsplit(as.character(as.integer(idx) - 1L), "")[[1L]]
  subs <- c("\u2080", "\u2081", "\u2082", "\u2083", "\u2084", "\u2085", "\u2086", "\u2087", "\u2088", "\u2089")
  paste0("M", paste(subs[as.integer(digits) + 1L], collapse = ""))
}

# Cached linear model fitting step (handles hierarchical blocks & stepping methods; no o2s).
.lm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, dep_s, w_s, safe_blocks, intercept, method,
    crit_type, p_entry, p_rem, f_entry, f_rem) {
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  id_o2s <- stats::setNames(names(safe_df), names(safe_df))
  fit_one <- function(tlist) {
    fit_env <- new.env(parent = asNamespace("stats"))
    fit_env$safe_df <- safe_df; fit_env$.w <- w_vec
    f <- .build_safe_formula(dep_s, tlist, id_o2s, intercept = intercept, env = fit_env)
    if (is.null(w_vec)) stats::lm(f, data = safe_df) else stats::lm(f, data = safe_df, weights = .w)
  }

  models <- if (method == "enter" || length(safe_blocks) == 0L) {
    lapply(safe_blocks, function(bl) { jaspNg::jasp_check_cancelled(); list(terms = bl, fit = fit_one(bl)) })
  } else {
    nuis_terms <- if (length(safe_blocks) >= 2L) safe_blocks[[1L]] else list()
    .step_lm_models(
      dep_s = dep_s, cand_terms = safe_blocks[[length(safe_blocks)]], nuis_terms = nuis_terms,
      o2s = id_o2s, safe_df = safe_df, w_vec = w_vec, intercept = intercept,
      method = method, crit_type = crit_type,
      p_entry = p_entry %||% 0.05, p_rem = p_rem %||% 0.10,
      f_entry = f_entry %||% 3.84, f_rem = f_rem %||% 2.71
    )
  }

  out <- vector("list", length(models))
  for (i in seq_along(models)) {
    jaspNg::jasp_check_cancelled()
    m <- models[[i]]$fit; sm <- summary(m)
    y <- stats::model.response(stats::model.frame(m))
    r <- stats::residuals(m); fval <- stats::fitted(m)
    w <- if (!is.null(w_vec)) w_vec else rep(1, length(y))
    ss_resid <- sum(w * r^2)
    ss_tot <- if (intercept) sum(w * (y - stats::weighted.mean(y, w))^2) else sum(w * y^2)
    ss_reg <- ss_tot - ss_resid
    df_resid <- m$df.residual; n_obs <- length(y)
    df_tot <- if (intercept) n_obs - 1L else n_obs
    df_reg <- df_tot - df_resid
    r2_val <- if (df_reg == 0L || ss_tot <= 0) 0 else max(0, ss_reg / ss_tot)
    f_stat <- if (df_reg > 0L && df_resid > 0L && ss_resid > 0) (ss_reg / df_reg) / (ss_resid / df_resid) else NA_real_

    out[[i]] <- list(
      terms = models[[i]]$terms,
      fit = jaspNg::jasp_strip_model_env(m),
      coef_mat = sm$coefficients,
      vcov = stats::vcov(m),
      xlevels = m$xlevels,
      assign = attr(stats::model.matrix(m), "assign"),
      term_labels = attr(stats::terms(m), "term.labels"),
      y = as.numeric(y),
      fitted = as.numeric(fval),
      residuals = as.numeric(r),
      rstandard = tryCatch(as.numeric(stats::rstandard(m)), error = function(e) rep(NA_real_, n_obs)),
      rstudent = tryCatch(as.numeric(stats::rstudent(m)), error = function(e) rep(NA_real_, n_obs)),
      cooks = tryCatch(as.numeric(stats::cooks.distance(m)), error = function(e) rep(NA_real_, n_obs)),
      hat = tryCatch(as.numeric(stats::hatvalues(m)), error = function(e) rep(NA_real_, n_obs)),
      covratio = tryCatch(as.numeric(stats::covratio(m)), error = function(e) rep(NA_real_, n_obs)),
      dffits = tryCatch(as.numeric(stats::dffits(m)), error = function(e) rep(NA_real_, n_obs)),
      dfbetas = tryCatch(as.matrix(stats::dfbetas(m)), error = function(e) NULL),
      R = sqrt(r2_val), R2 = r2_val, adjR2 = if (df_reg == 0L) 0 else sm$adj.r.squared,
      RMSE = sm$sigma, AIC = stats::AIC(m), BIC = stats::BIC(m),
      ss_reg = ss_reg, ss_resid = ss_resid, ss_tot = ss_tot,
      df_reg = as.integer(df_reg), df_resid = as.integer(df_resid), df_tot = as.integer(df_tot),
      F = f_stat, p = if (is.finite(f_stat)) stats::pf(f_stat, df_reg, df_resid, lower.tail = FALSE) else NA_real_,
      dw = .durbin_watson(m), vifs = .vif_default(m), colldiag = .collinearity_diagnostics(m)
    )
  }
  out
}

# Always-cached seeded bootstrap draws for a single model block (decoupled from ci_level & o2s).
.lm_boot_block_step <- jaspNg::jasp_step(cache = "always") %jasp% function(
    safe_df, formula_str, w_s, R_boot) {
  f <- stats::as.formula(formula_str, env = new.env(parent = asNamespace("stats")))
  bfn <- .make_fn(function(d, idx) {
    jaspNg::jasp_check_cancelled()
    dd <- d[idx, , drop = FALSE]
    stats::coef(if (is.null(w_c)) stats::lm(form, data = dd) else stats::lm(form, data = dd, weights = dd[[w_c]]))
  }, form = f, w_c = w_s)
  jaspNg::jasp_with_seed(1L, tryCatch(boot::boot(safe_df, bfn, R = as.integer(R_boot)), error = function(e) NULL))
}

RegressionLinear <- jaspNg::jasp_analysis(
  name = "RegressionLinear",
  options = RegressionLinearOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  dep <- .safe_var(opts$dependent)
  covs <- unique(opts$covariates[nzchar(opts$covariates)])
  facs <- unique(opts$factors[nzchar(opts$factors)])
  w_col <- .safe_var(opts$weights)

  report <- jaspNg::jasp_report()
  if (is.null(dep)) return(report)

  blocks <- .parse_reg_blocks(
    opts$model_terms, covariates = covs, factors = facs,
    quadratic_terms = isTRUE(opts$quadratic_terms), nested = isTRUE(opts$nested)
  )
  term_vars <- unique(unlist(blocks, recursive = TRUE, use.names = FALSE))
  used_vars <- unique(c(dep, covs, facs, w_col, term_vars))
  used_vars <- used_vars[nzchar(used_vars)]
  if (length(covs) == 0L && length(facs) == 0L && length(term_vars) == 0L) return(report)

  ext <- .extract_df(data, used_vars, complete = TRUE, na_cols = used_vars)
  df <- ext$df; rids <- ext$row_ids
  if (nrow(df) < 2L) jaspNg::jasp_validation_error("Not enough complete observations to fit the regression model.")

  df <- .normalize_factors(df, facs)
  df[[dep]] <- jaspNg::jasp_coerce_numeric(
    df[[dep]], label = .col_disp(data, dep), allow_ordinal_labels = FALSE, allow_inf = FALSE, option = "dependent"
  )
  if (!is.null(w_col)) {
    df[[w_col]] <- jaspNg::jasp_coerce_numeric(
      df[[w_col]], label = .col_disp(data, w_col), allow_ordinal_labels = FALSE, allow_inf = FALSE, option = "weights"
    )
    if (any(df[[w_col]] <= 0, na.rm = TRUE)) jaspNg::jasp_validation_error("WLS weights must be strictly positive.")
  }

  amap <- .make_alias_map(df, used_vars, data)
  dep_s <- amap$o2s[[dep]]
  w_s <- if (!is.null(w_col)) amap$o2s[[w_col]] else NULL
  safe_blocks <- lapply(blocks, function(bl) lapply(bl, function(t) unname(amap$o2s[t])))

  is_stepwise <- !identical(opts$method, "enter")
  crit_type <- if (is_stepwise) opts$stepping_method_criteria_type else NULL
  fitted_models <- .lm_fit_step(
    safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s, safe_blocks = safe_blocks,
    intercept = isTRUE(opts$intercept_term), method = opts$method, crit_type = crit_type,
    p_entry = if (is_stepwise && identical(crit_type, "pValue")) opts$stepping_method_criteria_p_entry else NULL,
    p_rem = if (is_stepwise && identical(crit_type, "pValue")) opts$stepping_method_criteria_p_removal else NULL,
    f_entry = if (is_stepwise && identical(crit_type, "fValue")) opts$stepping_method_criteria_f_entry else NULL,
    f_rem = if (is_stepwise && identical(crit_type, "fValue")) opts$stepping_method_criteria_f_removal else NULL
  )
  for (i in seq_along(fitted_models)) {
    fitted_models[[i]]$safe_terms <- fitted_models[[i]]$terms
    fitted_models[[i]]$terms <- lapply(fitted_models[[i]]$safe_terms, function(t) unname(amap$s2o[t]))
  }

  n_mod <- length(fitted_models)
  mod_lbls <- vapply(seq_len(n_mod), .lm_model_label, character(1L),
                     first_is_empty = (length(fitted_models[[1L]]$terms) == 0L))
  dep_disp <- .col_disp(data, dep)

  # 1. Model Summary Table
  sum_cols <- list(
    jaspNg::jasp_col("model", "Model", type = "string"),
    jaspNg::jasp_col("R", "R", type = "number"),
    jaspNg::jasp_col("R2", "R\u00b2", type = "number"),
    jaspNg::jasp_col("adjR2", "Adjusted R\u00b2", type = "number"),
    jaspNg::jasp_col("RMSE", "RMSE", type = "number")
  )
  if (isTRUE(opts$r_squared_change)) sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("R2c", "R\u00b2 Change", type = "number")
  if (isTRUE(opts$f_change)) sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("Fc", "F Change", type = "number")
  if (isTRUE(opts$r_squared_change) || isTRUE(opts$f_change)) {
    sum_cols <- c(sum_cols, list(
      jaspNg::jasp_col("df1", "df1", type = "int"),
      jaspNg::jasp_col("df2", "df2", type = "int"),
      jaspNg::jasp_col("p", "p", type = "pvalue")
    ))
  }
  if (isTRUE(opts$model_aicbic)) {
    sum_cols <- c(sum_cols, list(jaspNg::jasp_col("AIC", "AIC", type = "number"), jaspNg::jasp_col("BIC", "BIC", type = "number")))
  }
  if (isTRUE(opts$residual_durbin_watson)) {
    sum_cols <- c(sum_cols, list(
      jaspNg::jasp_col("DW_ac", "Autocorrelation", type = "number", overtitle = "Durbin-Watson"),
      jaspNg::jasp_col("DW", "Statistic", type = "number", overtitle = "Durbin-Watson"),
      jaspNg::jasp_col("DW_p", "p", type = "pvalue", overtitle = "Durbin-Watson")
    ))
  }

  sum_rows <- lapply(seq_len(n_mod), function(i) {
    mi <- fitted_models[[i]]
    row <- list(model = mod_lbls[i], R = mi$R, R2 = mi$R2, adjR2 = mi$adjR2, RMSE = mi$RMSE)
    if (i == 1L) {
      r2c <- mi$R2; fc <- if (mi$df_reg > 0L) mi$F else NA_real_
      df1 <- mi$df_reg; df2 <- mi$df_resid; pc <- mi$p
    } else {
      prev <- fitted_models[[i - 1L]]
      r2c <- mi$R2 - prev$R2; df1 <- as.integer(abs(prev$df_resid - mi$df_resid)); df2 <- mi$df_resid
      an <- tryCatch(stats::anova(prev$fit, mi$fit), error = function(e) NULL)
      fc <- if (!is.null(an) && nrow(an) >= 2L) as.numeric(an$F[2L]) else NA_real_
      pc <- if (!is.null(an) && nrow(an) >= 2L) as.numeric(an[["Pr(>F)"]][2L]) else NA_real_
    }
    if (isTRUE(opts$r_squared_change)) row$R2c <- r2c
    if (isTRUE(opts$f_change)) row$Fc <- fc
    if (isTRUE(opts$r_squared_change) || isTRUE(opts$f_change)) { row$df1 <- df1; row$df2 <- df2; row$p <- pc }
    if (isTRUE(opts$model_aicbic)) { row$AIC <- mi$AIC; row$BIC <- mi$BIC }
    if (isTRUE(opts$residual_durbin_watson)) { row$DW_ac <- mi$dw$ac; row$DW <- mi$dw$dw; row$DW_p <- mi$dw$p }
    row
  })
  report$table("summaryTable", paste0("Model Summary - ", dep_disp), columns = sum_cols, rows = sum_rows)

  # 2. ANOVA table (when model_fit = TRUE)
  if (isTRUE(opts$model_fit)) {
    anova_rows <- list()
    for (i in seq_len(n_mod)) {
      mi <- fitted_models[[i]]
      if (mi$df_reg == 0L) next
      ms_res <- if (mi$df_resid > 0L) mi$ss_resid / mi$df_resid else NA_real_
      anova_rows <- c(anova_rows, list(
        list(model = mod_lbls[i], cases = "Regression", SS = mi$ss_reg, df = mi$df_reg, MS = mi$ss_reg / mi$df_reg, F = mi$F, p = mi$p),
        list(model = mod_lbls[i], cases = "Residual", SS = mi$ss_resid, df = mi$df_resid, MS = ms_res, F = NA_real_, p = NA_real_),
        list(model = mod_lbls[i], cases = "Total", SS = mi$ss_tot, df = mi$df_tot, MS = NA_real_, F = NA_real_, p = NA_real_)
      ))
    }
    if (length(anova_rows) > 0L) {
      report$table("anovaTable", "ANOVA", columns = list(
        jaspNg::jasp_col("model", "Model", type = "string"),
        jaspNg::jasp_col("cases", "", type = "string"),
        jaspNg::jasp_col("SS", "Sum of Squares", type = "number"),
        jaspNg::jasp_col("df", "df", type = "int"),
        jaspNg::jasp_col("MS", "Mean Square", type = "number"),
        jaspNg::jasp_col("F", "F", type = "number"),
        jaspNg::jasp_col("p", "p", type = "pvalue")
      ), rows = anova_rows)
    }
  }

  # 3. Coefficients table (with optional bootstrap, CIs, Standardized, Collinearity, VS-MPR)
  if (isTRUE(opts$coefficient_estimate)) {
    boot_res <- if (isTRUE(opts$coefficient_bootstrap)) {
      id_o2s <- stats::setNames(names(amap$safe_df), names(amap$safe_df))
      lapply(fitted_models, function(mi) {
        jaspNg::jasp_check_cancelled()
        f_str <- paste(deparse(.build_safe_formula(
          dep_s, mi$safe_terms, id_o2s, intercept = isTRUE(opts$intercept_term), env = baseenv()
        )), collapse = " ")
        b_obj <- .lm_boot_block_step(amap$safe_df, f_str, w_s, as.integer(opts$coefficient_bootstrap_samples))
        .boot_coef_ci_summary(b_obj, opts$coefficient_ci_level)
      })
    } else NULL

    ci_over <- sprintf("%g%% CI", round(opts$coefficient_ci_level * 100))
    coef_cols <- list(
      jaspNg::jasp_col("model", "Model", type = "string"),
      jaspNg::jasp_col("name", "", type = "string"),
      jaspNg::jasp_col("unstandCoeff", "Unstandardized", type = "number"),
      jaspNg::jasp_col("SE", "Standard Error", type = "number"),
      jaspNg::jasp_col("standCoeff", "Standardized", type = "number"),
      jaspNg::jasp_col("t", "t", type = "number"),
      jaspNg::jasp_col("p", "p", type = "pvalue")
    )
    if (isTRUE(opts$vovk_sellke)) coef_cols[[length(coef_cols) + 1L]] <- jaspNg::jasp_col("vsmpr", "VS-MPR", type = "number")
    if (isTRUE(opts$coefficient_ci)) {
      coef_cols <- c(coef_cols, list(
        jaspNg::jasp_col("lower", "Lower", type = "number", overtitle = ci_over),
        jaspNg::jasp_col("upper", "Upper", type = "number", overtitle = ci_over)
      ))
    }
    if (isTRUE(opts$collinearity_statistic)) {
      coef_cols <- c(coef_cols, list(
        jaspNg::jasp_col("tolerance", "Tolerance", type = "number", overtitle = "Collinearity Statistics"),
        jaspNg::jasp_col("VIF", "VIF", type = "number", overtitle = "Collinearity Statistics")
      ))
    }

    sd_for_std <- if (!is.null(w_col)) {
      w_vals <- as.numeric(df[[w_col]]); w_sum <- sum(w_vals)
      function(v) {
        if (is.null(v) || !is.numeric(v) || !is.finite(w_sum) || w_sum <= 0) return(NA_real_)
        mu_w <- stats::weighted.mean(v, w_vals)
        sqrt(max(sum(w_vals * (v - mu_w)^2) / w_sum, 0))
      }
    } else function(v) if (is.null(v) || !is.numeric(v)) NA_real_ else stats::sd(v)
    y_sd <- sd_for_std(as.numeric(df[[dep]]))

    coef_rows <- list()
    for (i in seq_len(n_mod)) {
      mi <- fitted_models[[i]]; cm <- mi$coef_mat; rnames <- rownames(cm)
      disp_lbls <- .format_coef_labels(rnames, amap$s2d, amap$safe_df, mi$xlevels, style = "paren",
                                       s2o = amap$s2o, data = amap$data)
      t_crit <- stats::qt((1 + opts$coefficient_ci_level) / 2, max(mi$df_resid, 1L))
      b_i <- if (!is.null(boot_res)) boot_res[[i]] else NULL
      seen_vif_terms <- integer(0)

      for (k in seq_len(nrow(cm))) {
        est <- cm[k, 1L]; se <- if (!is.null(b_i)) b_i$se[k] else cm[k, 2L]
        tval <- cm[k, 3L]; pval <- cm[k, 4L]; nm_raw <- rnames[k]
        std_b <- NA_real_
        if (is.finite(y_sd) && y_sd > 0 && is.finite(est)) {
          if (nm_raw %in% names(amap$safe_df) && is.numeric(amap$safe_df[[nm_raw]])) {
            x_sd <- sd_for_std(amap$safe_df[[nm_raw]])
            if (is.finite(x_sd)) std_b <- est * (x_sd / y_sd)
          } else if (grepl(":", nm_raw, fixed = TRUE) && !grepl("^I\\(", nm_raw)) {
            parts <- strsplit(nm_raw, ":", fixed = TRUE)[[1L]]
            if (all(parts %in% names(amap$safe_df)) && all(vapply(parts, function(pt) is.numeric(amap$safe_df[[pt]]), logical(1L)))) {
              x_sd <- sd_for_std(Reduce(`*`, lapply(parts, function(pt) as.numeric(amap$safe_df[[pt]]))))
              if (is.finite(x_sd)) std_b <- est * (x_sd / y_sd)
            }
          }
        }
        vif_k <- NA_real_; tol_k <- NA_real_
        if (!is.null(mi$vifs) && length(mi$assign) >= k) {
          a_idx <- mi$assign[k]
          if (a_idx > 0L && a_idx <= length(mi$term_labels) && !(a_idx %in% seen_vif_terms)) {
            seen_vif_terms <- c(seen_vif_terms, a_idx)
            t_lbl <- mi$term_labels[a_idx]
            if (t_lbl %in% names(mi$vifs)) {
              vif_k <- unname(mi$vifs[[t_lbl]])
              tol_k <- if (is.finite(vif_k) && vif_k > 0) 1 / vif_k else NA_real_
            }
          }
        }
        row <- list(model = mod_lbls[i], name = disp_lbls[k], unstandCoeff = est, SE = se, standCoeff = std_b, t = tval, p = pval)
        if (isTRUE(opts$vovk_sellke)) row$vsmpr <- jaspStatsNg::js_vovk_sellke_mpr(pval)
        if (isTRUE(opts$coefficient_ci)) {
          row$lower <- if (!is.null(b_i)) b_i$lo[k] else est - t_crit * cm[k, 2L]
          row$upper <- if (!is.null(b_i)) b_i$hi[k] else est + t_crit * cm[k, 2L]
        }
        if (isTRUE(opts$collinearity_statistic)) { row$tolerance <- tol_k; row$VIF <- vif_k }
        coef_rows[[length(coef_rows) + 1L]] <- row
      }
    }
    report$table("coeffTable", "Coefficients", columns = coef_cols, rows = coef_rows)
  }

  # 4. Part & Partial correlations (computed per non-null model)
  if (isTRUE(opts$part_and_partial_correlation)) {
    pp_rows <- list()
    for (i in seq_len(n_mod)) {
      mi <- fitted_models[[i]]
      if (length(mi$term_labels) == 0L) next
      d1 <- tryCatch(stats::drop1(mi$fit, test = "F"), error = function(e) NULL)
      for (t_lbl in mi$term_labels) {
        t_disp <- .format_coef_labels(t_lbl, amap$s2d, amap$safe_df, mi$xlevels, style = "paren",
                                      s2o = amap$s2o, data = amap$data)
        sub_idx <- which(mi$assign == match(t_lbl, mi$term_labels))
        part_v <- NA_real_; partial_v <- NA_real_
        if (length(sub_idx) == 1L && sub_idx <= nrow(mi$coef_mat)) {
          tval <- mi$coef_mat[sub_idx, 3L]
          partial_v <- sign(tval) * sqrt(tval^2 / (tval^2 + mi$df_resid))
          part_v <- tval * sqrt((1 - mi$R2) / mi$df_resid)
        } else if (!is.null(d1) && t_lbl %in% rownames(d1)) {
          ss_t <- d1[t_lbl, "Sum of Sq"]
          partial_v <- sqrt(ss_t / (ss_t + mi$ss_resid)); part_v <- sqrt(ss_t / mi$ss_tot)
        }
        pp_rows[[length(pp_rows) + 1L]] <- list(model = mod_lbls[i], name = t_disp, partial = partial_v, part = part_v)
      }
    }
    if (length(pp_rows) > 0L) {
      report$table("partialCorTable", "Part And Partial Correlations", columns = list(
        jaspNg::jasp_col("model", "Model", type = "string"),
        jaspNg::jasp_col("name", "", type = "string"),
        jaspNg::jasp_col("partial", "Partial", type = "number"),
        jaspNg::jasp_col("part", "Part", type = "number")
      ), rows = pp_rows)
    }
  }

  # 5. Descriptives table
  if (isTRUE(opts$descriptives)) {
    report$table("descriptivesTable", "Descriptives", columns = list(
      jaspNg::jasp_col("var", "Variable", type = "string"),
      jaspNg::jasp_col("N", "N", type = "int"),
      jaspNg::jasp_col("mean", "Mean", type = "number"),
      jaspNg::jasp_col("SD", "SD", type = "number"),
      jaspNg::jasp_col("SE", "SE", type = "number")
    ), rows = .numeric_descriptives(df, c(dep, covs), data))
  }

  # 6. Regression Equation table
  if (isTRUE(opts$equation_table)) {
    eq_df <- data.frame(
      model = mod_lbls,
      equation = vapply(fitted_models, function(mi) {
        .format_equation(dep_disp, stats::setNames(mi$coef_mat[, 1L], rownames(mi$coef_mat)),
                         amap$s2d, amap$safe_df, mi$xlevels, s2o = amap$s2o, data = amap$data)
      }, character(1L)),
      stringsAsFactors = FALSE
    )
    report$table("equationTable", "Regression Equation", columns = list(
      jaspNg::jasp_col("model", "Model", type = "string"),
      jaspNg::jasp_col("equation", "Equation", type = "string")
    ), rows = eq_df)
  }

  final <- fitted_models[[n_mod]]
  non_null_idx <- which(vapply(fitted_models, function(m) length(m$term_labels) > 0L, logical(1L)))

  # 7. Coefficient Covariance Matrix (all non-null hierarchical/stepwise models)
  if (isTRUE(opts$covariance_matrix) && length(non_null_idx) > 0L) {
    all_raw <- character(0); all_xlevels <- list()
    for (i in non_null_idx) {
      all_raw <- unique(c(all_raw, setdiff(rownames(fitted_models[[i]]$vcov), "(Intercept)")))
      for (xl in names(fitted_models[[i]]$xlevels)) all_xlevels[[xl]] <- fitted_models[[i]]$xlevels[[xl]]
    }
    if (length(all_raw) > 0L) {
      v_lbls <- .format_coef_labels(all_raw, amap$s2d, amap$safe_df, all_xlevels, style = "paren",
                                    s2o = amap$s2o, data = amap$data)
      cov_cols <- c(
        list(jaspNg::jasp_col("model", "Model", type = "string"), jaspNg::jasp_col("name", "", type = "string")),
        lapply(seq_along(v_lbls), function(j) jaspNg::jasp_col(paste0("c", j), v_lbls[j], type = "number"))
      )
      cov_rows <- list()
      for (i in non_null_idx) {
        vc <- fitted_models[[i]]$vcov; rn_i <- setdiff(rownames(vc), "(Intercept)")
        if (length(rn_i) == 0L) next
        vc_sub <- vc[rn_i, rn_i, drop = FALSE]
        for (r_raw in rn_i) {
          r_pos <- match(r_raw, all_raw)
          row <- list(model = mod_lbls[i], name = v_lbls[r_pos])
          for (c_idx in seq_along(all_raw)) {
            c_raw <- all_raw[c_idx]
            row[[paste0("c", c_idx)]] <- if (c_idx >= r_pos && (c_raw %in% rn_i)) vc_sub[r_raw, c_raw] else NA_real_
          }
          cov_rows[[length(cov_rows) + 1L]] <- row
        }
      }
      if (length(cov_rows) > 0L) report$table("covarianceMatrixTable", "Coefficients Covariance Matrix", columns = cov_cols, rows = cov_rows)
    }
  }

  # 8. Collinearity Diagnostics (all non-null hierarchical/stepwise models)
  if (isTRUE(opts$collinearity_diagnostic) && length(non_null_idx) > 0L) {
    all_cd_raw <- character(0); all_cd_xlevels <- list()
    for (i in non_null_idx) {
      cd <- fitted_models[[i]]$colldiag
      if (!is.null(cd)) {
        all_cd_raw <- unique(c(all_cd_raw, colnames(cd$var_proportions)))
        for (xl in names(fitted_models[[i]]$xlevels)) all_cd_xlevels[[xl]] <- fitted_models[[i]]$xlevels[[xl]]
      }
    }
    if (length(all_cd_raw) > 0L) {
      vp_lbls <- .format_coef_labels(all_cd_raw, amap$s2d, amap$safe_df, all_cd_xlevels, style = "paren",
                                     s2o = amap$s2o, data = amap$data)
      cd_cols <- c(
        list(
          jaspNg::jasp_col("model", "Model", type = "string"),
          jaspNg::jasp_col("dim", "Dimension", type = "int"),
          jaspNg::jasp_col("eig", "Eigenvalue", type = "number"),
          jaspNg::jasp_col("ci", "Condition Index", type = "number")
        ),
        lapply(seq_along(vp_lbls), function(j) jaspNg::jasp_col(paste0("vp", j), vp_lbls[j], type = "number", overtitle = "Variance Proportions"))
      )
      cd_rows <- list()
      for (i in non_null_idx) {
        cd <- fitted_models[[i]]$colldiag
        if (is.null(cd)) next
        cn_i <- colnames(cd$var_proportions)
        for (k in seq_along(cd$eigenvalue)) {
          row <- list(model = mod_lbls[i], dim = as.integer(k), eig = cd$eigenvalue[k], ci = cd$cond_index[k])
          for (j in seq_along(all_cd_raw)) {
            row[[paste0("vp", j)]] <- if (all_cd_raw[j] %in% cn_i) cd$var_proportions[k, all_cd_raw[j]] else NA_real_
          }
          cd_rows[[length(cd_rows) + 1L]] <- row
        }
      }
      if (length(cd_rows) > 0L) report$table("collinearityDiagTable", "Collinearity Diagnostics", columns = cd_cols, rows = cd_rows)
    }
  }

  # 9. Residuals Statistics & Casewise Diagnostics (final model)
  if (isTRUE(opts$residual_statistic)) {
    rs_vecs <- list(
      "Predicted Value" = final$fitted,
      "Residual" = final$residuals,
      "Std. Predicted Value" = as.numeric(scale(final$fitted)),
      "Std. Residual" = final$rstandard
    )
    rs_df <- do.call(rbind, lapply(names(rs_vecs), function(nm) {
      v <- rs_vecs[[nm]][is.finite(rs_vecs[[nm]])]
      ms <- jaspStatsNg::js_safe_mean_and_std(v)
      data.frame(stat = nm, min = min(v), max = max(v), mean = ms$mean, sd = ms$sd, n = as.integer(ms$n), stringsAsFactors = FALSE)
    }))
    report$table("residualStatisticsTable", "Residuals Statistics", columns = list(
      jaspNg::jasp_col("stat", "", type = "string"),
      jaspNg::jasp_col("min", "Minimum", type = "number"),
      jaspNg::jasp_col("max", "Maximum", type = "number"),
      jaspNg::jasp_col("mean", "Mean", type = "number"),
      jaspNg::jasp_col("sd", "SD", type = "number"),
      jaspNg::jasp_col("n", "N", type = "int")
    ), rows = rs_df)
  }

  if (isTRUE(opts$residual_casewise_diagnostic)) {
    .emit_casewise_table(
      report = report, fit_obj = final$fit, rids = rids, std_res = final$rstandard,
      observed = final$y, observed_is_str = FALSE, dep_disp = dep_disp,
      predicted = final$fitted, residual = final$residuals, cooks = final$cooks,
      dffits = final$dffits, covratio = final$covratio, hat = final$hat,
      dfbetas = NULL, xlevels = final$xlevels, amap = amap, opts = opts, key_style = "reg"
    )
  }

  # 10. Response Optimizer (Solution Table & Curve Plots)
  if (isTRUE(opts$optimization_solution_table) || isTRUE(opts$optimization_plot)) {
    pred_covs <- intersect(covs, term_vars)
    if (length(pred_covs) >= 1L) {
      lo_y <- if (isTRUE(opts$response_optimizer_manual_bounds)) opts$response_optimizer_lower_bound else min(final$y)
      hi_y <- if (isTRUE(opts$response_optimizer_manual_bounds)) opts$response_optimizer_upper_bound else max(final$y)
      tgt_y <- if (isTRUE(opts$response_optimizer_manual_target)) opts$response_optimizer_target else mean(c(lo_y, hi_y))
      wt <- opts$response_optimizer_weight; goal <- opts$response_optimizer_goal

      desir_fn <- function(yv) {
        if (goal == "maximize") pmax(0, pmin(1, ((yv - lo_y) / max(hi_y - lo_y, 1e-8))^wt))
        else if (goal == "minimize") pmax(0, pmin(1, ((hi_y - yv) / max(hi_y - lo_y, 1e-8))^wt))
        else ifelse(yv <= tgt_y, pmax(0, pmin(1, ((yv - lo_y) / max(tgt_y - lo_y, 1e-8))^wt)),
                    pmax(0, pmin(1, ((hi_y - yv) / max(hi_y - tgt_y, 1e-8))^wt)))
      }

      covs_s <- unname(amap$o2s[pred_covs])
      lb <- vapply(covs_s, function(s) min(amap$safe_df[[s]]), numeric(1L))
      ub <- vapply(covs_s, function(s) max(amap$safe_df[[s]]), numeric(1L))
      fac_s <- unname(amap$o2s[intersect(facs, term_vars)])
      base_fac <- stats::setNames(lapply(fac_s, function(s) levels(amap$safe_df[[s]])[1L]), fac_s)

      make_nd <- function(par) {
        nd <- as.data.frame(as.list(stats::setNames(par, covs_s)))
        for (fs in fac_s) nd[[fs]] <- factor(base_fac[[fs]], levels = levels(amap$safe_df[[fs]]))
        nd
      }
      opt_res <- stats::optim((lb + ub) / 2, function(par) -desir_fn(as.numeric(stats::predict(final$fit, newdata = make_nd(par)))),
                              method = "L-BFGS-B", lower = lb, upper = ub)
      nd_opt <- make_nd(opt_res$par)
      y_opt <- as.numeric(stats::predict(final$fit, newdata = nd_opt))

      if (isTRUE(opts$optimization_solution_table)) {
        opt_cols <- c(
          lapply(seq_along(pred_covs), function(j) jaspNg::jasp_col(paste0("p", j), .col_disp(data, pred_covs[j]), type = "number")),
          list(jaspNg::jasp_col("fit", paste0(dep_disp, " Fit"), type = "number"),
               jaspNg::jasp_col("desir", "Desirability", type = "number"))
        )
        opt_row <- c(stats::setNames(as.list(opt_res$par), paste0("p", seq_along(pred_covs))),
                     list(fit = y_opt, desir = desir_fn(y_opt)))
        report$table("optimizationSolutionTable", "Response Optimization Solution", columns = opt_cols, rows = list(opt_row))
      }

      if (isTRUE(opts$optimization_plot)) {
        for (j in seq_along(pred_covs)) {
          gx <- seq(lb[j], ub[j], length.out = 50L)
          nd_grid <- nd_opt[rep(1L, 50L), , drop = FALSE]; nd_grid[[covs_s[j]]] <- gx
          gy <- as.numeric(stats::predict(final$fit, newdata = nd_grid))
          p_disp <- .col_disp(data, pred_covs[j])
          plt_o <- jaspGraphsNg::jg_curve_with_bands(
            df = data.frame(x = gx, y = gy),
            points_df = data.frame(x = opt_res$par[j], y = y_opt),
            x_label = p_disp, y_label = paste0("Predicted ", dep_disp),
            width = 400L, height = 280L
          )
          report$plot(paste0("optimizationPlot_", j), paste0("Optimization Plot: ", p_disp), plt_o, width = 400L, height = 280L)
        }
      }
    }
  }

  # 11. Diagnostic & Descriptive Plots (Vega-Lite v6)
  if (isTRUE(opts$residual_vs_fitted_plot)) {
    p <- .plot_diag_scatter(final$fitted, final$residuals, row_ids = rids, x_label = "Predicted Value", y_label = "Residuals")
    if (!is.null(p)) report$plot("residualVsFittedPlot", "Residuals vs. Predicted", p, width = 460L, height = 320L)
  }
  if (isTRUE(opts$residual_vs_dependent_plot)) {
    p <- .plot_diag_scatter(final$y, final$residuals, row_ids = rids, x_label = dep_disp, y_label = "Residuals")
    if (!is.null(p)) report$plot("residualVsDependentPlot", "Residuals vs. Dependent", p, width = 460L, height = 320L)
  }
  if (isTRUE(opts$residual_vs_covariate_plot)) {
    for (j in seq_along(covs)) {
      p <- .plot_diag_scatter(amap$safe_df[[amap$o2s[[covs[j]]]]], final$residuals, row_ids = rids,
                              x_label = .col_disp(data, covs[j]), y_label = "Residuals")
      if (!is.null(p)) report$plot(paste0("residualVsCovariatePlot_", j), paste0("Residuals vs. ", .col_disp(data, covs[j])), p, width = 460L, height = 320L)
    }
  }
  if (isTRUE(opts$residual_histogram_plot)) {
    use_std <- isTRUE(opts$residual_histogram_standardized_plot)
    vals <- if (use_std) final$rstandard else final$residuals
    lbl <- if (use_std) "Standardized Residuals" else "Residuals"
    vals_fin <- as.numeric(vals)[is.finite(as.numeric(vals))]
    hist_breaks <- if (length(vals_fin) >= 2L && is.finite(stats::sd(vals_fin)) && stats::sd(vals_fin) > 0) {
      jaspGraphsNg::jg_histogram_bin_edges(vals_fin, bin_width_type = "sturges")$edges
    } else NULL
    p <- jaspGraphsNg::jg_histogram(vals, breaks = hist_breaks, x_label = lbl, show_density = TRUE, width = 440L, height = 300L)
    report$plot("residualHistogramPlot", paste0("Histogram of ", lbl), p, width = 440L, height = 300L)
  }
  if (isTRUE(opts$residual_qq_plot) && sum(is.finite(final$rstandard)) >= 2L) {
    p <- jaspGraphsNg::jg_qq_plot(
      final$rstandard, row_ids = rids, x_label = "Theoretical Quantiles", y_label = "Standardized Residuals",
      standardize = FALSE, ci_level = if (isTRUE(opts$qq_plot_ci)) opts$qq_plot_ci_level else NULL,
      width = 440L, height = 320L
    )
    report$plot("residualQqPlot", "Q-Q Plot Standardized Residuals", p, width = 440L, height = 320L)
  }

  # Added-variable Partial Regression Plots (resid(y ~ X_{-j}) vs resid(x_j ~ X_{-j}))
  if (isTRUE(opts$partial_residual_plot)) {
    if (any(vapply(final$terms, function(t) length(unique(t)) > 1L, logical(1L)))) {
      report$callout("partialPlotsNotSupported", "Partial plots are not supported for models containing interaction terms.", level = "info")
    } else {
      X_full <- tryCatch(stats::model.matrix(final$fit), error = function(e) NULL)
      w_use <- if (!is.null(w_s)) as.numeric(amap$safe_df[[w_s]]) else rep(1.0, length(final$y))
      p_idx_c <- 0L
      if (!is.null(X_full)) {
        for (t_vars in final$terms) {
          if (length(t_vars) != 1L) next
          pv <- t_vars[1L]
          if (pv %in% facs) {
            report$callout(paste0("partialPlotFactor_", match(pv, facs)),
                           paste0("Partial plots are not supported for factors (", .col_disp(data, pv), ")."), level = "info")
            next
          }
          if (!(pv %in% covs)) next
          cs <- amap$o2s[[pv]]; t_idx <- match(cs, final$term_labels)
          if (is.na(t_idx)) next
          p_idx_c <- p_idx_c + 1L
          other_cols <- which(final$assign != t_idx)
          xv <- as.numeric(amap$safe_df[[cs]]); yv <- final$y
          if (length(other_cols) > 0L) {
            X_oth <- X_full[, other_cols, drop = FALSE]
            res_dep <- as.numeric(stats::lm.wfit(X_oth, yv, w = w_use)$residuals)
            res_pred <- as.numeric(stats::lm.wfit(X_oth, xv, w = w_use)$residuals)
          } else {
            res_dep <- yv - stats::weighted.mean(yv, w_use); res_pred <- xv - stats::weighted.mean(xv, w_use)
          }
          p <- .plot_scatter_with_pi(
            x = res_pred, y = res_dep, row_ids = rids,
            x_label = paste0("Residuals ", .col_disp(data, pv)), y_label = paste0("Residuals ", dep_disp),
            regression_type = "linear", show_ci = isTRUE(opts$partial_residual_plot_ci),
            ci_level = opts$partial_residual_plot_ci_level,
            show_pi = isTRUE(opts$partial_residual_plot_prediction_interval),
            pi_level = opts$partial_residual_plot_prediction_interval_level, width = 460L, height = 340L
          )
          if (!is.null(p)) report$plot(paste0("partialResidualPlot_", p_idx_c), paste0("Partial Plot: ", .col_disp(data, pv)), p, width = 460L, height = 340L)
        }
      }
    }
  }

  if (isTRUE(opts$marginal_plot)) {
    final_tvars <- unique(unlist(final$terms, recursive = TRUE, use.names = FALSE))
    mp_vars <- intersect(unique(c(covs, facs)), final_tvars)
    t_ci_m <- stats::qt((1 + opts$marginal_plot_ci_level) / 2, max(final$df_resid, 1L))
    t_pi_m <- stats::qt((1 + opts$marginal_plot_prediction_interval_level) / 2, max(final$df_resid, 1L))
    sigma2_m <- if (length(final$RMSE) == 1L && is.finite(final$RMSE)) final$RMSE^2 else NA_real_
    for (j in seq_along(mp_vars)) {
      pv <- mp_vars[j]; cs <- amap$o2s[[pv]]; pv_disp <- .col_disp(data, pv)
      if (pv %in% facs) {
        lvls_mp <- jaspNg::jasp_factor_levels(amap$safe_df[[cs]], observed_only = TRUE)
        if (length(lvls_mp) == 0L) next
        pr <- tryCatch(stats::predict(final$fit, newdata = .make_pred_grid(amap$safe_df, cs, lvls_mp), se.fit = TRUE), error = function(e) NULL)
        if (!is.null(pr)) {
          fit_v <- as.numeric(pr$fit); se_v <- as.numeric(pr$se.fit)
          p <- jaspGraphsNg::jg_descriptives_interval(
            groups = lvls_mp, estimates = fit_v,
            ci_lower = if (isTRUE(opts$marginal_plot_ci)) fit_v - t_ci_m * se_v else fit_v,
            ci_upper = if (isTRUE(opts$marginal_plot_ci)) fit_v + t_ci_m * se_v else fit_v,
            group_label = pv_disp, value_label = dep_disp,
            interval_label = if (isTRUE(opts$marginal_plot_ci)) sprintf("%g%% CI", round(opts$marginal_plot_ci_level * 100)) else "",
            connect_groups = TRUE, width = 460L, height = 320L
          )
          report$plot(paste0("marginalPlot_", j), paste0("Marginal Plot: ", pv_disp), p, width = 460L, height = 320L)
        }
      } else {
        x_obs <- as.numeric(amap$safe_df[[cs]])
        gx <- seq(min(x_obs, na.rm = TRUE), max(x_obs, na.rm = TRUE), length.out = 60L)
        pr <- tryCatch(stats::predict(final$fit, newdata = .make_pred_grid(amap$safe_df, cs, gx), se.fit = TRUE), error = function(e) NULL)
        if (!is.null(pr)) {
          fit_v <- as.numeric(pr$fit); se_v <- as.numeric(pr$se.fit)
          pred_df <- data.frame(x = gx, fit = fit_v, lo = fit_v - t_ci_m * se_v, hi = fit_v + t_ci_m * se_v)
          has_pi <- isTRUE(opts$marginal_plot_prediction_interval) && is.finite(sigma2_m)
          se_pred <- if (has_pi) sqrt(pmax(sigma2_m + se_v^2, 0.0)) else NULL
          p <- .plot_pred_curve(
            pred_df = pred_df, x_obs = x_obs, y_obs = as.numeric(final$y), row_ids = rids,
            x_label = pv_disp, y_label = dep_disp, show_points = TRUE, show_ci = isTRUE(opts$marginal_plot_ci),
            pi_lo = if (has_pi) fit_v - t_pi_m * se_pred else NULL,
            pi_hi = if (has_pi) fit_v + t_pi_m * se_pred else NULL,
            width = 460L, height = 320L
          )
          report$plot(paste0("marginalPlot_", j), paste0("Marginal Plot: ", pv_disp), p, width = 460L, height = 320L)
        }
      }
    }
  }

  # Descriptive plots
  h_axis <- .safe_var(opts$descriptive_plot_horizontal_axis)
  if (!is.null(h_axis) && h_axis %in% names(df)) {
    sep_l <- .safe_var(opts$descriptive_plot_separate_lines)
    bin_var <- function(v) {
      if (is.factor(v)) return(jaspNg::jasp_to_factor(v, ordered = FALSE))
      k <- opts$descriptive_plot_scale_groups
      if (opts$descriptive_plot_scale_grouping_method == "sd") {
        brks <- mean(v, na.rm = TRUE) + seq(-1.5, 1.5, length.out = k + 1L) * stats::sd(v, na.rm = TRUE)
        cut(v, breaks = unique(c(-Inf, brks, Inf)), include.lowest = TRUE)
      } else {
        b <- jaspGraphsNg::jg_bin_continuous(v, n_bins = k)
        factor(ifelse(nzchar(b$values), b$values, NA_character_), levels = b$labels)
      }
    }
    if (!is.factor(df[[h_axis]])) {
      xv <- as.numeric(df[[h_axis]]); yv <- as.numeric(df[[dep]])
      has_grp <- !is.null(sep_l) && sep_l %in% names(df) && !identical(sep_l, h_axis)
      gv <- if (has_grp) bin_var(df[[sep_l]]) else NULL
      ok_p <- if (has_grp) is.finite(xv) & is.finite(yv) & !is.na(gv) else is.finite(xv) & is.finite(yv)
      if (sum(ok_p) >= 2L) {
        h_disp <- .col_disp(data, h_axis)
        plt_d <- jaspGraphsNg::jg_scatter(
          x = xv[ok_p], y = yv[ok_p], row_ids = as.integer(rids[ok_p]),
          groups = if (has_grp) as.character(gv[ok_p]) else NULL,
          group_order = if (has_grp) levels(droplevels(gv[ok_p])) else NULL,
          x_label = h_disp, y_label = dep_disp,
          group_label = if (has_grp) .col_disp(data, sep_l) else "Group",
          regression = TRUE, regression_type = "linear",
          regression_ci = isTRUE(opts$descriptive_plot_error_bar), ci_level = opts$descriptive_plot_ci_level,
          width = 460L, height = 340L
        )
        report$plot("descriptivePlot", paste0(h_disp, " - ", dep_disp), plt_d, width = 460L, height = 340L)
      }
    } else {
      grp_df <- data.frame(y = df[[dep]], x = bin_var(df[[h_axis]]), stringsAsFactors = FALSE)
      grp_cols <- "x"
      if (!is.null(sep_l) && sep_l %in% names(df) && !identical(sep_l, h_axis)) {
        grp_df$grp <- bin_var(df[[sep_l]]); grp_cols <- c("x", "grp")
      }
      sm <- .summary_se(grp_df, "y", grp_cols, conf_interval = opts$descriptive_plot_ci_level)
      if (nrow(sm) > 0L) {
        err_w <- if (opts$descriptive_plot_error_bar_type == "se") sm$se else sm$ci
        sm$estimate <- sm$mean
        sm$lo <- sm$mean - ifelse(isTRUE(opts$descriptive_plot_error_bar), err_w, 0)
        sm$hi <- sm$mean + ifelse(isTRUE(opts$descriptive_plot_error_bar), err_w, 0)
        ci_lbl_d <- if (isTRUE(opts$descriptive_plot_error_bar)) sprintf("%g%% CI", round(opts$descriptive_plot_ci_level * 100)) else ""
        plt_d <- .plot_multi_interval(
          sm, x_col = "x", grp_col = if ("grp" %in% names(sm)) "grp" else NULL,
          x_label = .col_disp(data, h_axis), y_label = dep_disp,
          grp_label = if (!is.null(sep_l)) .col_disp(data, sep_l) else NULL,
          interval_label = ci_lbl_d, width = 460L, height = 320L
        )
        if (!is.null(plt_d)) report$plot("descriptivePlot", "Descriptive Plot", plt_d, width = 460L, height = 320L)
      }
    }
  }

  # 12. Save Residuals & Predictions back to dataset
  res_vec <- switch(opts$residuals_saved_to_data_type, raw = final$residuals, standard = final$rstandard, student = final$rstudent)
  .save_scale_col(report, data, opts$residuals_saved_to_data, opts$residuals_saved_to_data_column,
                  "residualsSaved", res_vec, rids, paste0("Linear regression residuals (", opts$residuals_saved_to_data_type, ")"))
  .save_scale_col(report, data, opts$predictions_saved_to_data, opts$predictions_saved_to_data_column,
                  "predictionsSaved", final$fitted, rids, "Linear regression predicted values")

  report
}
