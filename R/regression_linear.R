# Linear Regression (Hierarchical/Stepwise OLS/WLS, Diagnostics, Optimizer, Plots)

RegressionLinearOptions <- jaspNg::jasp_options(
  dependent = jaspNg::opt_var(default = NULL),
  method = jaspNg::opt_enum(c("enter", "backward", "forward", "stepwise"), default = "enter"),
  covariates = jaspNg::opt_vars(default = character(0)),
  factors = jaspNg::opt_vars(default = character(0)),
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
  coefficient_ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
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
  qq_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
  partial_residual_plot = jaspNg::opt_bool(default = FALSE),
  partial_residual_plot_ci = jaspNg::opt_bool(default = FALSE),
  partial_residual_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
  partial_residual_plot_prediction_interval = jaspNg::opt_bool(default = FALSE),
  partial_residual_plot_prediction_interval_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
  marginal_plot = jaspNg::opt_bool(default = FALSE),
  marginal_plot_ci = jaspNg::opt_bool(default = FALSE),
  marginal_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
  marginal_plot_prediction_interval = jaspNg::opt_bool(default = FALSE),
  marginal_plot_prediction_interval_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
  descriptive_plot_horizontal_axis = jaspNg::opt_var(default = NULL),
  descriptive_plot_separate_lines = jaspNg::opt_var(default = NULL),
  descriptive_plot_separate_plot = jaspNg::opt_var(default = NULL),
  descriptive_plot_scale_grouping_method = jaspNg::opt_enum(c("sd", "percentile"), default = "sd"),
  descriptive_plot_scale_groups = jaspNg::opt_int(default = 3L, min = 2L, max = 10L),
  descriptive_plot_error_bar = jaspNg::opt_bool(default = TRUE),
  descriptive_plot_error_bar_type = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
  descriptive_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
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

# Models are always numbered M0, M1, M2, ... matching Classic JASP & Python NG
# (even when block 0 is non-empty, e.g., hierarchical or backward elimination).
.lm_model_label <- function(idx, first_is_empty = TRUE) {
  sub_idx <- as.integer(idx) - 1L
  digits <- strsplit(as.character(sub_idx), "")[[1L]]
  subs <- c("\u2080","\u2081","\u2082","\u2083","\u2084","\u2085","\u2086","\u2087","\u2088","\u2089")
  paste0("M", paste(subs[as.integer(digits) + 1L], collapse = ""))
}

# Cached linear model fitting step (handles hierarchical blocks & stepping methods).
.lm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, dep_s, w_s, blocks, o2s, intercept, method,
    crit_type, p_entry, p_rem, f_entry, f_rem) {
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  fit_one <- function(tlist) {
    fit_env <- new.env(parent = asNamespace("stats"))
    fit_env$safe_df <- safe_df
    fit_env$.w <- w_vec
    f <- .build_safe_formula(names(o2s)[o2s == dep_s], tlist, o2s, intercept = intercept, env = fit_env)
    m <- if (is.null(w_vec)) {
      stats::lm(f, data = safe_df)
    } else {
      stats::lm(f, data = safe_df, weights = .w)
    }
    m
  }

  models <- list()
  if (method == "enter" || length(blocks) == 0L) {
    for (i in seq_along(blocks)) {
      jaspNg::jasp_check_cancelled()
      fit_i <- fit_one(blocks[[i]])
      models[[i]] <- list(terms = blocks[[i]], fit = fit_i)
    }
  } else {
    nuis_terms <- if (length(blocks) >= 2L) blocks[[1L]] else list()
    cand_terms <- blocks[[length(blocks)]]
    models <- .step_lm_models(
      dep_s = names(o2s)[o2s == dep_s],
      cand_terms = cand_terms,
      nuis_terms = nuis_terms,
      o2s = o2s,
      safe_df = safe_df,
      w_vec = w_vec,
      intercept = intercept,
      method = method,
      crit_type = crit_type,
      p_entry = p_entry, p_rem = p_rem, f_entry = f_entry, f_rem = f_rem
    )
  }

  # Precompute summary metrics & model-env stripping where safe (keep fitted/resid/terms)
  out <- vector("list", length(models))
  for (i in seq_along(models)) {
    jaspNg::jasp_check_cancelled()
    m <- models[[i]]$fit
    sm <- summary(m)
    dw <- .durbin_watson(m)
    vifs <- .vif_default(m)
    cdiag <- .collinearity_diagnostics(m)
    y <- stats::model.response(stats::model.frame(m))
    r <- stats::residuals(m)
    fval <- stats::fitted(m)
    w <- if (!is.null(w_vec)) w_vec else rep(1, length(y))
    ss_resid <- sum(w * r^2)
    ss_tot <- if (intercept) sum(w * (y - stats::weighted.mean(y, w))^2) else sum(w * y^2)
    ss_reg <- ss_tot - ss_resid
    df_resid <- m$df.residual
    n_obs <- length(y)
    df_tot <- if (intercept) n_obs - 1L else n_obs
    df_reg <- df_tot - df_resid
    r2 <- if (ss_tot > 0) ss_reg / ss_tot else 0
    r2_val <- if (df_reg == 0L) 0 else max(0, r2)
    adj_r2 <- if (df_reg == 0L) 0 else sm$adj.r.squared
    f_stat <- if (df_reg > 0L && df_resid > 0L && ss_resid > 0) (ss_reg / df_reg) / (ss_resid / df_resid) else NA_real_
    p_mod <- if (is.finite(f_stat)) stats::pf(f_stat, df_reg, df_resid, lower.tail = FALSE) else NA_real_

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
      R = sqrt(r2_val),
      R2 = r2_val,
      adjR2 = adj_r2,
      RMSE = sm$sigma,
      AIC = stats::AIC(m),
      BIC = stats::BIC(m),
      ss_reg = ss_reg, ss_resid = ss_resid, ss_tot = ss_tot,
      df_reg = as.integer(df_reg), df_resid = as.integer(df_resid), df_tot = as.integer(df_tot),
      F = f_stat, p = p_mod,
      dw = dw,
      vifs = vifs,
      colldiag = cdiag
    )
  }
  out
}

# Cached bootstrap SE/CI step for coefficients of final model(s).
.lm_boot_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, dep_orig, blocks_terms, o2s, w_s, intercept, R_boot, ci_level) {
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  out <- vector("list", length(blocks_terms))
  for (i in seq_along(blocks_terms)) {
    jaspNg::jasp_check_cancelled()
    tlist <- blocks_terms[[i]]
    f_env <- new.env(parent = asNamespace("stats"))
    f <- .build_safe_formula(dep_orig, tlist, o2s, intercept = intercept, env = f_env)
    bfn <- .make_fn(function(d, idx) {
      jaspNg::jasp_check_cancelled()
      dd <- d[idx, , drop = FALSE]
      fit_b <- if (is.null(w_c)) {
        stats::lm(form, data = dd)
      } else {
        stats::lm(form, data = dd, weights = dd[[w_c]])
      }
      stats::coef(fit_b)
    }, form = f, w_c = w_s)
    b <- jaspNg::jasp_with_seed(1L, tryCatch(boot::boot(safe_df, bfn, R = R_boot), error = function(e) NULL))
    if (is.null(b)) {
      out[[i]] <- NULL
      next
    }
    p <- length(b$t0)
    b_se <- apply(b$t, 2L, stats::sd, na.rm = TRUE)
    lo <- rep(NA_real_, p); hi <- rep(NA_real_, p)
    for (k in seq_len(p)) {
      ci_k <- tryCatch(boot::boot.ci(b, index = k, conf = ci_level, type = c("bca", "perc")), error = function(e) NULL)
      if (!is.null(ci_k$bca)) {
        lo[k] <- ci_k$bca[4L]; hi[k] <- ci_k$bca[5L]
      } else if (!is.null(ci_k$percent)) {
        lo[k] <- ci_k$percent[4L]; hi[k] <- ci_k$percent[5L]
      }
    }
    out[[i]] <- list(mean = colMeans(b$t, na.rm = TRUE), bias = colMeans(b$t, na.rm = TRUE) - b$t0,
                      se = b_se, lo = lo, hi = hi)
  }
  out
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
    quadratic_terms = isTRUE(opts$quadratic_terms),
    nested = isTRUE(opts$nested)
  )
  # Check that at least one variable is selected
  term_vars <- unique(unlist(blocks, recursive = TRUE, use.names = FALSE))
  used_vars <- unique(c(dep, covs, facs, w_col, term_vars))
  used_vars <- used_vars[nzchar(used_vars)]

  if (length(covs) == 0L && length(facs) == 0L && length(term_vars) == 0L) {
    return(report)
  }

  ext <- .extract_df(data, used_vars, complete = TRUE, na_cols = used_vars)
  df <- ext$df
  rids <- ext$row_ids

  if (nrow(df) < 2L) {
    jaspNg::jasp_validation_error("Not enough complete observations to fit the regression model.")
  }

  # Ensure factors are unordered R factors with treatment contrasts (preserving level order)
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
  if (!is.numeric(df[[dep]])) {
    jaspNg::jasp_validation_error("Dependent variable must be continuous / numeric.")
  }
  if (!is.null(w_col) && any(df[[w_col]] <= 0, na.rm = TRUE)) {
    jaspNg::jasp_validation_error("WLS weights must be strictly positive.")
  }

  amap <- .make_alias_map(df, used_vars, data)
  dep_s <- amap$o2s[[dep]]
  w_s <- if (!is.null(w_col)) amap$o2s[[w_col]] else NULL

  fitted_models <- .lm_fit_step(
    safe_df = amap$safe_df,
    dep_s = dep_s,
    w_s = w_s,
    blocks = blocks,
    o2s = amap$o2s,
    intercept = isTRUE(opts$intercept_term),
    method = opts$method,
    crit_type = opts$stepping_method_criteria_type,
    p_entry = opts$stepping_method_criteria_p_entry,
    p_rem = opts$stepping_method_criteria_p_removal,
    f_entry = opts$stepping_method_criteria_f_entry,
    f_rem = opts$stepping_method_criteria_f_removal
  )

  n_mod <- length(fitted_models)
  first_empty <- (length(fitted_models[[1L]]$terms) == 0L)
  mod_lbls <- vapply(seq_len(n_mod), .lm_model_label, character(1L), first_is_empty = first_empty)
  dep_disp <- .col_disp(data, dep)

  # 1. Model Summary Table
  sum_cols <- list(
    jaspNg::jasp_col("model", "Model", type = "string"),
    jaspNg::jasp_col("R", "R", type = "number"),
    jaspNg::jasp_col("R2", "R\u00b2", type = "number"),
    jaspNg::jasp_col("adjR2", "Adjusted R\u00b2", type = "number"),
    jaspNg::jasp_col("RMSE", "RMSE", type = "number")
  )
  if (isTRUE(opts$r_squared_change)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("R2c", "R\u00b2 Change", type = "number")
  }
  if (isTRUE(opts$f_change)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("Fc", "F Change", type = "number")
  }
  if (isTRUE(opts$r_squared_change) || isTRUE(opts$f_change)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("df1", "df1", type = "int")
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("df2", "df2", type = "int")
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("p", "p", type = "pvalue")
  }
  if (isTRUE(opts$model_aicbic)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("AIC", "AIC", type = "number")
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("BIC", "BIC", type = "number")
  }
  if (isTRUE(opts$residual_durbin_watson)) {
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("DW_ac", "Autocorrelation", type = "number", overtitle = "Durbin-Watson")
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("DW", "Statistic", type = "number", overtitle = "Durbin-Watson")
    sum_cols[[length(sum_cols) + 1L]] <- jaspNg::jasp_col("DW_p", "p", type = "pvalue", overtitle = "Durbin-Watson")
  }

  sum_rows <- list()
  for (i in seq_len(n_mod)) {
    mi <- fitted_models[[i]]
    row <- list(model = mod_lbls[i], R = mi$R, R2 = mi$R2, adjR2 = mi$adjR2, RMSE = mi$RMSE)
    if (i == 1L) {
      r2c <- mi$R2
      fc <- if (mi$df_reg > 0L) mi$F else NA_real_
      df1 <- mi$df_reg
      df2 <- mi$df_resid
      pc <- mi$p
    } else {
      prev <- fitted_models[[i - 1L]]
      r2c <- mi$R2 - prev$R2
      df1 <- as.integer(abs(prev$df_resid - mi$df_resid))
      df2 <- mi$df_resid
      an <- tryCatch(stats::anova(prev$fit, mi$fit), error = function(e) NULL)
      fc <- if (!is.null(an) && nrow(an) >= 2L) as.numeric(an$F[2L]) else NA_real_
      pc <- if (!is.null(an) && nrow(an) >= 2L) as.numeric(an[["Pr(>F)"]][2L]) else NA_real_
    }
    if (isTRUE(opts$r_squared_change)) row$R2c <- r2c
    if (isTRUE(opts$f_change)) row$Fc <- fc
    if (isTRUE(opts$r_squared_change) || isTRUE(opts$f_change)) {
      row$df1 <- df1; row$df2 <- df2; row$p <- pc
    }
    if (isTRUE(opts$model_aicbic)) {
      row$AIC <- mi$AIC; row$BIC <- mi$BIC
    }
    if (isTRUE(opts$residual_durbin_watson)) {
      row$DW_ac <- mi$dw$ac; row$DW <- mi$dw$dw; row$DW_p <- mi$dw$p
    }
    sum_rows[[i]] <- row
  }
  report$table("summaryTable", paste0("Model Summary - ", dep_disp), columns = sum_cols, rows = sum_rows)

  # 2. ANOVA table (when model_fit = TRUE)
  if (isTRUE(opts$model_fit)) {
    anova_cols <- list(
      jaspNg::jasp_col("model", "Model", type = "string"),
      jaspNg::jasp_col("cases", "", type = "string"),
      jaspNg::jasp_col("SS", "Sum of Squares", type = "number"),
      jaspNg::jasp_col("df", "df", type = "int"),
      jaspNg::jasp_col("MS", "Mean Square", type = "number"),
      jaspNg::jasp_col("F", "F", type = "number"),
      jaspNg::jasp_col("p", "p", type = "pvalue")
    )
    anova_rows <- list()
    for (i in seq_len(n_mod)) {
      mi <- fitted_models[[i]]
      if (mi$df_reg == 0L) next
      ms_reg <- mi$ss_reg / mi$df_reg
      ms_res <- if (mi$df_resid > 0L) mi$ss_resid / mi$df_resid else NA_real_
      anova_rows[[length(anova_rows) + 1L]] <- list(model = mod_lbls[i], cases = "Regression", SS = mi$ss_reg, df = mi$df_reg, MS = ms_reg, F = mi$F, p = mi$p)
      anova_rows[[length(anova_rows) + 1L]] <- list(model = mod_lbls[i], cases = "Residual", SS = mi$ss_resid, df = mi$df_resid, MS = ms_res, F = NA_real_, p = NA_real_)
      anova_rows[[length(anova_rows) + 1L]] <- list(model = mod_lbls[i], cases = "Total", SS = mi$ss_tot, df = mi$df_tot, MS = NA_real_, F = NA_real_, p = NA_real_)
    }
    if (length(anova_rows) > 0L) {
      report$table("anovaTable", "ANOVA", columns = anova_cols, rows = anova_rows)
    }
  }

  # 3. Coefficients table (with optional bootstrap, CIs, Standardized, Collinearity, VS-MPR)
  if (isTRUE(opts$coefficient_estimate)) {
    boot_res <- if (isTRUE(opts$coefficient_bootstrap)) {
      .lm_boot_step(
        safe_df = amap$safe_df,
        dep_orig = dep,
        blocks_terms = lapply(fitted_models, `[[`, "terms"),
        o2s = amap$o2s,
        w_s = w_s,
        intercept = isTRUE(opts$intercept_term),
        R_boot = opts$coefficient_bootstrap_samples,
        ci_level = opts$coefficient_ci_level
      )
    } else NULL

    ci_pct <- round(opts$coefficient_ci_level * 100)
    coef_cols <- list(
      jaspNg::jasp_col("model", "Model", type = "string"),
      jaspNg::jasp_col("name", "", type = "string"),
      jaspNg::jasp_col("unstandCoeff", "Unstandardized", type = "number"),
      jaspNg::jasp_col("SE", "Standard Error", type = "number"),
      jaspNg::jasp_col("standCoeff", "Standardized", type = "number"),
      jaspNg::jasp_col("t", "t", type = "number"),
      jaspNg::jasp_col("p", "p", type = "pvalue")
    )
    if (isTRUE(opts$vovk_sellke)) {
      coef_cols[[length(coef_cols) + 1L]] <- jaspNg::jasp_col("vsmpr", "VS-MPR", type = "number")
    }
    if (isTRUE(opts$coefficient_ci)) {
      ci_over <- sprintf("%g%% CI", ci_pct)
      coef_cols[[length(coef_cols) + 1L]] <- jaspNg::jasp_col("lower", "Lower", type = "number", overtitle = ci_over)
      coef_cols[[length(coef_cols) + 1L]] <- jaspNg::jasp_col("upper", "Upper", type = "number", overtitle = ci_over)
    }
    if (isTRUE(opts$collinearity_statistic)) {
      coef_cols[[length(coef_cols) + 1L]] <- jaspNg::jasp_col("tolerance", "Tolerance", type = "number", overtitle = "Collinearity Statistics")
      coef_cols[[length(coef_cols) + 1L]] <- jaspNg::jasp_col("VIF", "VIF", type = "number", overtitle = "Collinearity Statistics")
    }

    # Weighted SD for WLS (matching Classic .linregGetStandardizedCoefficient), unweighted SD for OLS
    sd_for_std <- if (!is.null(w_col)) {
      w_vals <- as.numeric(df[[w_col]])
      w_sum <- sum(w_vals)
      function(v) {
        if (is.null(v) || !is.numeric(v) || !is.finite(w_sum) || w_sum <= 0) return(NA_real_)
        mu_w <- stats::weighted.mean(v, w_vals)
        sqrt(max(sum(w_vals * (v - mu_w)^2) / w_sum, 0))
      }
    } else {
      function(v) if (is.null(v) || !is.numeric(v)) NA_real_ else stats::sd(v)
    }
    y_sd <- sd_for_std(as.numeric(df[[dep]]))
    coef_rows <- list()
    for (i in seq_len(n_mod)) {
      mi <- fitted_models[[i]]
      cm <- mi$coef_mat
      rnames <- rownames(cm)
      disp_lbls <- .format_coef_labels(rnames, amap$s2d, amap$safe_df, mi$xlevels, style = "paren")
      t_crit <- stats::qt((1 + opts$coefficient_ci_level) / 2, max(mi$df_resid, 1L))
      b_i <- if (!is.null(boot_res)) boot_res[[i]] else NULL
      seen_vif_terms <- integer(0)

      for (k in seq_len(nrow(cm))) {
        est <- cm[k, 1L]
        se <- if (!is.null(b_i)) b_i$se[k] else cm[k, 2L]
        tval <- cm[k, 3L]
        pval <- cm[k, 4L]
        nm_raw <- rnames[k]
        # Standardized coefficient for continuous predictors (and continuous-only interactions)
        std_b <- NA_real_
        if (is.finite(y_sd) && y_sd > 0 && is.finite(est)) {
          if (nm_raw %in% names(amap$safe_df) && is.numeric(amap$safe_df[[nm_raw]])) {
            x_sd <- sd_for_std(amap$safe_df[[nm_raw]])
            if (is.finite(x_sd)) std_b <- est * (x_sd / y_sd)
          } else if (grepl(":", nm_raw, fixed = TRUE) && !grepl("^I\\(", nm_raw)) {
            parts <- strsplit(nm_raw, ":", fixed = TRUE)[[1L]]
            if (all(parts %in% names(amap$safe_df)) &&
                all(vapply(parts, function(pt) is.numeric(amap$safe_df[[pt]]), logical(1L)))) {
              prod_v <- Reduce(`*`, lapply(parts, function(pt) as.numeric(amap$safe_df[[pt]])))
              x_sd <- sd_for_std(prod_v)
              if (is.finite(x_sd)) std_b <- est * (x_sd / y_sd)
            }
          }
        }
        # Match VIF via assign index -> term_label (emit once on first dummy of multi-df factors)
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
        row <- list(
          model = mod_lbls[i],
          name = disp_lbls[k],
          unstandCoeff = est,
          SE = se,
          standCoeff = std_b,
          t = tval,
          p = pval
        )
        if (isTRUE(opts$vovk_sellke)) row$vsmpr <- .vovk_sellke_mpr(pval)
        if (isTRUE(opts$coefficient_ci)) {
          row$lower <- if (!is.null(b_i)) b_i$lo[k] else est - t_crit * cm[k, 2L]
          row$upper <- if (!is.null(b_i)) b_i$hi[k] else est + t_crit * cm[k, 2L]
        }
        if (isTRUE(opts$collinearity_statistic)) {
          row$tolerance <- tol_k; row$VIF <- vif_k
        }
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
      # Classic uses term-level drop1 F for multi-df factors or t-stat formula for 1-df terms
      d1 <- tryCatch(stats::drop1(mi$fit, test = "F"), error = function(e) NULL)
      for (t_lbl in mi$term_labels) {
        t_disp <- .format_coef_labels(t_lbl, amap$s2d, amap$safe_df, mi$xlevels, style = "paren")
        # Determine signed t or F-based magnitude
        sub_idx <- which(mi$assign == match(t_lbl, mi$term_labels))
        part_v <- NA_real_; partial_v <- NA_real_
        if (length(sub_idx) == 1L && sub_idx <= nrow(mi$coef_mat)) {
          tval <- mi$coef_mat[sub_idx, 3L]
          partial_v <- sign(tval) * sqrt(tval^2 / (tval^2 + mi$df_resid))
          part_v <- tval * sqrt((1 - mi$R2) / mi$df_resid)
        } else if (!is.null(d1) && t_lbl %in% rownames(d1)) {
          ss_t <- d1[t_lbl, "Sum of Sq"]
          partial_v <- sqrt(ss_t / (ss_t + mi$ss_resid))
          part_v <- sqrt(ss_t / mi$ss_tot)
        }
        pp_rows[[length(pp_rows) + 1L]] <- list(
          model = mod_lbls[i], name = t_disp, partial = partial_v, part = part_v
        )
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
    desc_vars <- c(dep, covs)
    d_rows <- .numeric_descriptives(df, desc_vars, data)
    report$table("descriptivesTable", "Descriptives", columns = list(
      jaspNg::jasp_col("var", "Variable", type = "string"),
      jaspNg::jasp_col("N", "N", type = "int"),
      jaspNg::jasp_col("mean", "Mean", type = "number"),
      jaspNg::jasp_col("SD", "SD", type = "number"),
      jaspNg::jasp_col("SE", "SE", type = "number")
    ), rows = d_rows)
  }

  # 6. Regression Equation table
  if (isTRUE(opts$equation_table)) {
    eq_rows <- lapply(seq_len(n_mod), function(i) {
      mi <- fitted_models[[i]]
      c_vec <- stats::setNames(mi$coef_mat[, 1L], rownames(mi$coef_mat))
      list(
        model = mod_lbls[i],
        equation = .format_equation(dep_disp, c_vec, amap$s2d, amap$safe_df, mi$xlevels)
      )
    })
    report$table("equationTable", "Regression Equation", columns = list(
      jaspNg::jasp_col("model", "Model", type = "string"),
      jaspNg::jasp_col("equation", "Equation", type = "string")
    ), rows = eq_rows)
  }

  final <- fitted_models[[n_mod]]
  final_lbl <- mod_lbls[n_mod]
  non_null_idx <- which(vapply(fitted_models, function(m) length(m$term_labels) > 0L, logical(1L)))

  # 7. Coefficient Covariance Matrix (all non-null hierarchical/stepwise models matching Classic)
  if (isTRUE(opts$covariance_matrix) && length(non_null_idx) > 0L) {
    all_raw <- character(0)
    all_xlevels <- list()
    for (i in non_null_idx) {
      rn <- setdiff(rownames(fitted_models[[i]]$vcov), "(Intercept)")
      all_raw <- unique(c(all_raw, rn))
      if (!is.null(fitted_models[[i]]$xlevels)) {
        for (xl in names(fitted_models[[i]]$xlevels)) all_xlevels[[xl]] <- fitted_models[[i]]$xlevels[[xl]]
      }
    }
    if (length(all_raw) > 0L) {
      v_lbls <- .format_coef_labels(all_raw, amap$s2d, amap$safe_df, all_xlevels, style = "paren")
      cov_cols <- c(
        list(
          jaspNg::jasp_col("model", "Model", type = "string"),
          jaspNg::jasp_col("name", "", type = "string")
        ),
        lapply(seq_along(v_lbls), function(j) jaspNg::jasp_col(paste0("c", j), v_lbls[j], type = "number"))
      )
      cov_rows <- list()
      for (i in non_null_idx) {
        mi <- fitted_models[[i]]
        vc <- mi$vcov
        rn_i <- setdiff(rownames(vc), "(Intercept)")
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
      if (length(cov_rows) > 0L) {
        report$table("covarianceMatrixTable", "Coefficients Covariance Matrix",
                     columns = cov_cols, rows = cov_rows)
      }
    }
  }

  # 8. Collinearity Diagnostics (all non-null hierarchical/stepwise models matching Classic)
  if (isTRUE(opts$collinearity_diagnostic) && length(non_null_idx) > 0L) {
    all_cd_raw <- character(0)
    all_cd_xlevels <- list()
    for (i in non_null_idx) {
      cd <- fitted_models[[i]]$colldiag
      if (!is.null(cd)) {
        all_cd_raw <- unique(c(all_cd_raw, colnames(cd$var_proportions)))
        if (!is.null(fitted_models[[i]]$xlevels)) {
          for (xl in names(fitted_models[[i]]$xlevels)) all_cd_xlevels[[xl]] <- fitted_models[[i]]$xlevels[[xl]]
        }
      }
    }
    if (length(all_cd_raw) > 0L) {
      vp_lbls <- .format_coef_labels(all_cd_raw, amap$s2d, amap$safe_df, all_cd_xlevels, style = "paren")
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
            c_raw <- all_cd_raw[j]
            row[[paste0("vp", j)]] <- if (c_raw %in% cn_i) cd$var_proportions[k, c_raw] else NA_real_
          }
          cd_rows[[length(cd_rows) + 1L]] <- row
        }
      }
      if (length(cd_rows) > 0L) {
        report$table("collinearityDiagTable", "Collinearity Diagnostics",
                     columns = cd_cols, rows = cd_rows)
      }
    }
  }

  # 9. Residuals Statistics & Casewise Diagnostics (final model)
  if (isTRUE(opts$residual_statistic)) {
    rs_cols <- list(
      jaspNg::jasp_col("stat", "", type = "string"),
      jaspNg::jasp_col("min", "Minimum", type = "number"),
      jaspNg::jasp_col("max", "Maximum", type = "number"),
      jaspNg::jasp_col("mean", "Mean", type = "number"),
      jaspNg::jasp_col("sd", "SD", type = "number"),
      jaspNg::jasp_col("n", "N", type = "int")
    )
    add_stat_row <- function(nm, vec) {
      v <- vec[is.finite(vec)]
      list(stat = nm, min = min(v), max = max(v), mean = mean(v), sd = stats::sd(v), n = as.integer(length(v)))
    }
    rs_rows <- list(
      add_stat_row("Predicted Value", final$fitted),
      add_stat_row("Residual", final$residuals),
      add_stat_row("Std. Predicted Value", as.numeric(scale(final$fitted))),
      add_stat_row("Std. Residual", final$rstandard)
    )
    report$table("residualStatisticsTable", "Residuals Statistics", columns = rs_cols, rows = rs_rows)
  }

  if (isTRUE(opts$residual_casewise_diagnostic)) {
    n_obs <- length(final$y)
    mahal <- tryCatch({
      X_m <- stats::model.matrix(final$fit)[, -1L, drop = FALSE]
      if (ncol(X_m) >= 1L) stats::mahalanobis(X_m, colMeans(X_m), stats::cov(X_m)) else rep(NA_real_, n_obs)
    }, error = function(e) rep(NA_real_, n_obs))

    idx_keep <- switch(
      opts$residual_casewise_diagnostic_type,
      outliersOutside = which(abs(final$rstandard) > opts$residual_casewise_diagnostic_z_threshold),
      cooksDistance = which(final$cooks > opts$residual_casewise_diagnostic_cooks_distance_threshold),
      allCases = seq_len(n_obs)
    )
    dfb_mat <- if (isTRUE(opts$dfbetas)) {
      tryCatch(stats::dfbetas(final$fit), error = function(e) NULL)
    } else NULL
    dfb_lbls <- if (!is.null(dfb_mat) && ncol(dfb_mat) > 0L) {
      .format_coef_labels(colnames(dfb_mat), amap$s2d, amap$safe_df, final$xlevels, style = "paren")
    } else character(0)

    cw_cols <- list(
      jaspNg::jasp_col("case", "Case Number", type = "int"),
      jaspNg::jasp_col("std_res", "Std. Residual", type = "number"),
      jaspNg::jasp_col("observed", dep_disp, type = "number"),
      jaspNg::jasp_col("predicted", "Predicted Value", type = "number"),
      jaspNg::jasp_col("residual", "Residual", type = "number"),
      jaspNg::jasp_col("cooks", "Cook's Distance", type = "number")
    )
    if (isTRUE(opts$dffits)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("dffits", "DFFITS", type = "number")
    if (isTRUE(opts$covariance_ratio)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("covratio", "Covariance Ratio", type = "number")
    if (isTRUE(opts$leverage)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("leverage", "Leverage", type = "number")
    if (isTRUE(opts$mahalanobis)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("mahal", "Mahalanobis", type = "number")
    if (length(dfb_lbls) > 0L) {
      for (ki in seq_along(dfb_lbls)) {
        cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col(
          paste0("dfb_", ki), sprintf("DFBETA (%s)", dfb_lbls[ki]), type = "number"
        )
      }
    }

    cw_rows <- lapply(idx_keep, function(idx) {
      row <- list(
        case = as.integer(rids[idx] + 1L),
        std_res = final$rstandard[idx],
        observed = final$y[idx],
        predicted = final$fitted[idx],
        residual = final$residuals[idx],
        cooks = final$cooks[idx]
      )
      if (isTRUE(opts$dffits)) row$dffits <- final$dffits[idx]
      if (isTRUE(opts$covariance_ratio)) row$covratio <- final$covratio[idx]
      if (isTRUE(opts$leverage)) row$leverage <- final$hat[idx]
      if (isTRUE(opts$mahalanobis)) row$mahal <- mahal[idx]
      if (length(dfb_lbls) > 0L) {
        for (ki in seq_along(dfb_lbls)) {
          row[[paste0("dfb_", ki)]] <- as.numeric(dfb_mat[idx, ki])
        }
      }
      row
    })
    report$table("casewiseTable", "Casewise Diagnostics", columns = cw_cols, rows = cw_rows)
  }

  # 10. Response Optimizer (Solution Table & Curve Plots)
  if (isTRUE(opts$optimization_solution_table) || isTRUE(opts$optimization_plot)) {
    pred_covs <- intersect(covs, term_vars)
    if (length(pred_covs) >= 1L) {
      lo_y <- if (isTRUE(opts$response_optimizer_manual_bounds)) opts$response_optimizer_lower_bound else min(final$y)
      hi_y <- if (isTRUE(opts$response_optimizer_manual_bounds)) opts$response_optimizer_upper_bound else max(final$y)
      tgt_y <- if (isTRUE(opts$response_optimizer_manual_target)) opts$response_optimizer_target else mean(c(lo_y, hi_y))
      wt <- opts$response_optimizer_weight
      goal <- opts$response_optimizer_goal

      desir_fn <- function(yv) {
        if (goal == "maximize") {
          pmax(0, pmin(1, ((yv - lo_y) / max(hi_y - lo_y, 1e-8))^wt))
        } else if (goal == "minimize") {
          pmax(0, pmin(1, ((hi_y - yv) / max(hi_y - lo_y, 1e-8))^wt))
        } else {
          ifelse(yv <= tgt_y,
                 pmax(0, pmin(1, ((yv - lo_y) / max(tgt_y - lo_y, 1e-8))^wt)),
                 pmax(0, pmin(1, ((hi_y - yv) / max(hi_y - tgt_y, 1e-8))^wt)))
        }
      }

      covs_s <- unname(amap$o2s[pred_covs])
      lb <- vapply(covs_s, function(s) min(amap$safe_df[[s]]), numeric(1L))
      ub <- vapply(covs_s, function(s) max(amap$safe_df[[s]]), numeric(1L))
      x0 <- (lb + ub) / 2
      fac_s <- unname(amap$o2s[intersect(facs, term_vars)])
      base_fac <- stats::setNames(lapply(fac_s, function(s) levels(amap$safe_df[[s]])[1L]), fac_s)

      obj_fn <- function(par) {
        nd <- as.data.frame(as.list(stats::setNames(par, covs_s)))
        for (fs in fac_s) nd[[fs]] <- factor(base_fac[[fs]], levels = levels(amap$safe_df[[fs]]))
        yhat <- as.numeric(stats::predict(final$fit, newdata = nd))
        -desir_fn(yhat)
      }
      opt_res <- stats::optim(x0, obj_fn, method = "L-BFGS-B", lower = lb, upper = ub)
      nd_opt <- as.data.frame(as.list(stats::setNames(opt_res$par, covs_s)))
      for (fs in fac_s) nd_opt[[fs]] <- factor(base_fac[[fs]], levels = levels(amap$safe_df[[fs]]))
      y_opt <- as.numeric(stats::predict(final$fit, newdata = nd_opt))
      d_opt <- desir_fn(y_opt)

      if (isTRUE(opts$optimization_solution_table)) {
        opt_cols <- c(
          lapply(seq_along(pred_covs), function(j) jaspNg::jasp_col(paste0("p", j), .col_disp(data, pred_covs[j]), type = "number")),
          list(
            jaspNg::jasp_col("fit", paste0(dep_disp, " Fit"), type = "number"),
            jaspNg::jasp_col("desir", "Desirability", type = "number")
          )
        )
        opt_row <- list(fit = y_opt, desir = d_opt)
        for (j in seq_along(pred_covs)) opt_row[[paste0("p", j)]] <- opt_res$par[j]
        report$table("optimizationSolutionTable", "Response Optimization Solution", columns = opt_cols, rows = list(opt_row))
      }

      if (isTRUE(opts$optimization_plot)) {
        for (j in seq_along(pred_covs)) {
          gx <- seq(lb[j], ub[j], length.out = 50L)
          nd_grid <- nd_opt[rep(1L, 50L), , drop = FALSE]
          nd_grid[[covs_s[j]]] <- gx
          gy <- as.numeric(stats::predict(final$fit, newdata = nd_grid))
          plt_o <- .plot_optimizer_curve(gx, gy, opt_res$par[j], y_opt,
                                         x_label = .col_disp(data, pred_covs[j]), y_label = paste0("Predicted ", dep_disp))
          report$plot(paste0("optimizationPlot_", j), paste0("Optimization Plot: ", .col_disp(data, pred_covs[j])), plt_o, width = 400L, height = 280L)
        }
      }
    }
  }

  # 11. Diagnostic & Descriptive Plots (Vega-Lite v6)
  if (isTRUE(opts$residual_vs_fitted_plot)) {
    p <- .plot_diag_scatter(final$fitted, final$residuals, row_ids = rids,
                            x_label = "Predicted Value", y_label = "Residuals")
    if (!is.null(p)) report$plot("residualVsFittedPlot", "Residuals vs. Predicted", p, width = 460L, height = 320L)
  }
  if (isTRUE(opts$residual_vs_dependent_plot)) {
    p <- .plot_diag_scatter(final$y, final$residuals, row_ids = rids,
                            x_label = dep_disp, y_label = "Residuals")
    if (!is.null(p)) report$plot("residualVsDependentPlot", "Residuals vs. Dependent", p, width = 460L, height = 320L)
  }
  if (isTRUE(opts$residual_vs_covariate_plot)) {
    for (j in seq_along(covs)) {
      cs <- amap$o2s[[covs[j]]]
      p <- .plot_diag_scatter(amap$safe_df[[cs]], final$residuals, row_ids = rids,
                              x_label = .col_disp(data, covs[j]), y_label = "Residuals")
      if (!is.null(p)) {
        report$plot(paste0("residualVsCovariatePlot_", j),
                    paste0("Residuals vs. ", .col_disp(data, covs[j])), p, width = 460L, height = 320L)
      }
    }
  }
  if (isTRUE(opts$residual_histogram_plot)) {
    use_std <- isTRUE(opts$residual_histogram_standardized_plot)
    vals <- if (use_std) final$rstandard else final$residuals
    lbl <- if (use_std) "Standardized Residuals" else "Residuals"
    p <- jaspGraphsNg::jg_histogram(vals, x_label = lbl, show_density = TRUE, width = 440L, height = 300L)
    report$plot("residualHistogramPlot", paste0("Histogram of ", lbl), p, width = 440L, height = 300L)
  }
  if (isTRUE(opts$residual_qq_plot)) {
    p <- jaspGraphsNg::jg_qq_plot(
      final$rstandard,
      row_ids = rids,
      x_label = "Theoretical Quantiles",
      y_label = "Standardized Residuals",
      standardize = FALSE,
      ci_level = if (isTRUE(opts$qq_plot_ci)) opts$qq_plot_ci_level else NULL,
      width = 440L, height = 320L
    )
    report$plot("residualQqPlot", "Q-Q Plot Standardized Residuals", p, width = 440L, height = 320L)
  }
  # Added-variable Partial Regression Plots (resid(y ~ X_{-j}) vs resid(x_j ~ X_{-j}))
  if (isTRUE(opts$partial_residual_plot)) {
    has_inter <- any(vapply(final$terms, function(t) length(unique(t)) > 1L, logical(1L)))
    if (has_inter) {
      report$callout(
        "partialPlotsNotSupported",
        "Partial plots are not supported for models containing interaction terms.",
        level = "info"
      )
    } else {
      X_full <- tryCatch(stats::model.matrix(final$fit), error = function(e) NULL)
      w_use <- if (!is.null(w_s)) as.numeric(amap$safe_df[[w_s]]) else rep(1.0, length(final$y))
      p_idx_c <- 0L
      if (!is.null(X_full)) {
        for (t_vars in final$terms) {
          if (length(t_vars) != 1L) next
          pv <- t_vars[1L]
          if (pv %in% facs) {
            report$callout(
              paste0("partialPlotFactor_", match(pv, facs)),
              paste0("Partial plots are not supported for factors (", .col_disp(data, pv), ")."),
              level = "info"
            )
            next
          }
          if (!(pv %in% covs)) next
          cs <- amap$o2s[[pv]]
          t_idx <- match(cs, final$term_labels)
          if (is.na(t_idx)) next
          p_idx_c <- p_idx_c + 1L
          other_cols <- which(final$assign != t_idx)
          xv <- as.numeric(amap$safe_df[[cs]])
          yv <- final$y
          if (length(other_cols) > 0L) {
            X_oth <- X_full[, other_cols, drop = FALSE]
            res_dep <- as.numeric(stats::lm.wfit(X_oth, yv, w = w_use)$residuals)
            res_pred <- as.numeric(stats::lm.wfit(X_oth, xv, w = w_use)$residuals)
          } else {
            res_dep <- yv - stats::weighted.mean(yv, w_use)
            res_pred <- xv - stats::weighted.mean(xv, w_use)
          }
          p <- jaspGraphsNg::jg_scatter(
            x = res_pred, y = res_dep, row_ids = rids,
            x_label = paste0("Residuals ", .col_disp(data, pv)),
            y_label = paste0("Residuals ", dep_disp),
            regression = TRUE, regression_type = "linear",
            regression_ci = isTRUE(opts$partial_residual_plot_ci),
            ci_level = opts$partial_residual_plot_ci_level,
            width = 440L, height = 320L
          )
          report$plot(paste0("partialResidualPlot_", p_idx_c),
                      paste0("Partial Plot: ", .col_disp(data, pv)), p, width = 440L, height = 320L)
        }
      }
    }
  }
  if (isTRUE(opts$marginal_plot)) {
    final_tvars <- unique(unlist(final$terms, recursive = TRUE, use.names = FALSE))
    mp_vars <- intersect(unique(c(covs, facs)), final_tvars)
    t_ci_m <- stats::qt((1 + opts$marginal_plot_ci_level) / 2, max(final$df_resid, 1L))
    for (j in seq_along(mp_vars)) {
      pv <- mp_vars[j]
      cs <- amap$o2s[[pv]]
      pv_disp <- .col_disp(data, pv)
      if (pv %in% facs) {
        lvls_mp <- jaspNg::jasp_factor_levels(amap$safe_df[[cs]], observed_only = TRUE)
        if (length(lvls_mp) == 0L) next
        nd <- amap$safe_df[rep(1L, length(lvls_mp)), , drop = FALSE]
        for (col_s in names(nd)) {
          if (is.numeric(amap$safe_df[[col_s]])) {
            nd[[col_s]] <- mean(amap$safe_df[[col_s]], na.rm = TRUE)
          } else if (is.factor(amap$safe_df[[col_s]])) {
            nd[[col_s]] <- factor(levels(amap$safe_df[[col_s]])[1L], levels = levels(amap$safe_df[[col_s]]))
          }
        }
        nd[[cs]] <- factor(lvls_mp, levels = levels(amap$safe_df[[cs]]))
        pr <- tryCatch(stats::predict(final$fit, newdata = nd, se.fit = TRUE), error = function(e) NULL)
        if (!is.null(pr)) {
          fit_v <- as.numeric(pr$fit)
          se_v <- as.numeric(pr$se.fit)
          lo_v <- if (isTRUE(opts$marginal_plot_ci)) fit_v - t_ci_m * se_v else fit_v
          hi_v <- if (isTRUE(opts$marginal_plot_ci)) fit_v + t_ci_m * se_v else fit_v
          p <- jaspGraphsNg::jg_descriptives_interval(
            groups = lvls_mp,
            estimates = fit_v,
            ci_lower = lo_v,
            ci_upper = hi_v,
            group_label = pv_disp,
            value_label = dep_disp,
            interval_label = if (isTRUE(opts$marginal_plot_ci)) sprintf("%g%% CI", round(opts$marginal_plot_ci_level * 100)) else "",
            connect_groups = TRUE,
            width = 440L, height = 320L
          )
          report$plot(paste0("marginalPlot_", j), paste0("Marginal Plot: ", pv_disp), p, width = 440L, height = 320L)
        }
      } else {
        x_obs <- as.numeric(amap$safe_df[[cs]])
        gx <- seq(min(x_obs, na.rm = TRUE), max(x_obs, na.rm = TRUE), length.out = 60L)
        nd <- amap$safe_df[rep(1L, length(gx)), , drop = FALSE]
        for (col_s in names(nd)) {
          if (is.numeric(amap$safe_df[[col_s]])) {
            nd[[col_s]] <- mean(amap$safe_df[[col_s]], na.rm = TRUE)
          } else if (is.factor(amap$safe_df[[col_s]])) {
            nd[[col_s]] <- factor(levels(amap$safe_df[[col_s]])[1L], levels = levels(amap$safe_df[[col_s]]))
          }
        }
        nd[[cs]] <- gx
        pr <- tryCatch(stats::predict(final$fit, newdata = nd, se.fit = TRUE), error = function(e) NULL)
        if (!is.null(pr)) {
          fit_v <- as.numeric(pr$fit)
          se_v <- as.numeric(pr$se.fit)
          pts_df <- data.frame(x = x_obs, y = as.numeric(final$y), `_row_id` = as.integer(rids), check.names = FALSE)
          pred_df <- data.frame(
            x = gx,
            fit = fit_v,
            lo = fit_v - t_ci_m * se_v,
            hi = fit_v + t_ci_m * se_v
          )
          ax_x <- jaspGraphsNg::vl_axis(title = pv_disp)
          ax_y <- jaspGraphsNg::vl_axis(title = dep_disp)
          sc_x <- jaspGraphsNg::vl_scale(zero = FALSE)
          sc_y <- jaspGraphsNg::vl_scale(zero = FALSE)
          mp_layers <- list(
            jaspGraphsNg::vl_chart(pts_df) |>
              jaspGraphsNg::vl_mark_point(filled = TRUE, size = 34, opacity = 0.55) |>
              jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
              jaspGraphsNg::vl_encode(
                x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
                y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y),
                tooltip = list(
                  jaspGraphsNg::vl_tooltip("_row_id", title = "Row", type = "quantitative"),
                  jaspGraphsNg::vl_tooltip("x", title = pv_disp, type = "quantitative"),
                  jaspGraphsNg::vl_tooltip("y", title = dep_disp, type = "quantitative")
                )
              )
          )
          if (isTRUE(opts$marginal_plot_ci)) {
            mp_layers[[length(mp_layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
              jaspGraphsNg::vl_mark_area(opacity = 0.2, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
                y = jaspGraphsNg::vl_q("lo", axis = ax_y, scale = sc_y),
                y2 = jaspGraphsNg::vl_field("hi")
              )
          }
          mp_layers[[length(mp_layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
            jaspGraphsNg::vl_mark_line(strokeWidth = 2, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
              y = jaspGraphsNg::vl_q("fit", axis = ax_y, scale = sc_y),
              tooltip = list(
                jaspGraphsNg::vl_tooltip("x", title = pv_disp, type = "quantitative"),
                jaspGraphsNg::vl_tooltip("fit", title = dep_disp, type = "quantitative")
              )
            )
          p <- do.call(jaspGraphsNg::vl_layer, mp_layers) |>
            jaspGraphsNg::vl_properties(width = 440L, height = 320L)
          report$plot(paste0("marginalPlot_", j), paste0("Marginal Plot: ", pv_disp), p, width = 440L, height = 320L)
        }
      }
    }
  }

  # Descriptive plots
  h_axis <- .safe_var(opts$descriptive_plot_horizontal_axis)
  if (!is.null(h_axis) && h_axis %in% names(df)) {
    sep_l <- .safe_var(opts$descriptive_plot_separate_lines)
    bin_var <- function(v) {
      if (is.factor(v)) return(factor(as.character(v), levels = jaspNg::jasp_factor_levels(v, observed_only = TRUE)))
      k <- opts$descriptive_plot_scale_groups
      if (opts$descriptive_plot_scale_grouping_method == "sd") {
        brks <- mean(v, na.rm = TRUE) + seq(-1.5, 1.5, length.out = k + 1L) * stats::sd(v, na.rm = TRUE)
        cut(v, breaks = unique(c(-Inf, brks, Inf)), include.lowest = TRUE)
      } else {
        qs <- stats::quantile(v, probs = seq(0, 1, length.out = k + 1L), na.rm = TRUE)
        cut(v, breaks = unique(qs), include.lowest = TRUE)
      }
    }
    if (!is.factor(df[[h_axis]])) {
      # Path 1 (Classic regressionlinear.R:2912-2940): numeric horizontal axis renders
      # scatter + per-group OLS linear regression lines instead of binning x.
      xv <- as.numeric(df[[h_axis]])
      yv <- as.numeric(df[[dep]])
      has_grp <- !is.null(sep_l) && sep_l %in% names(df) && !identical(sep_l, h_axis)
      gv <- if (has_grp) bin_var(df[[sep_l]]) else factor(rep("All", length(xv)))
      ok_p <- is.finite(xv) & is.finite(yv) & !is.na(gv)
      if (sum(ok_p) >= 2L) {
        h_disp <- .col_disp(data, h_axis)
        g_disp <- if (has_grp) .col_disp(data, sep_l) else NULL
        g_lvls <- levels(droplevels(gv[ok_p]))
        pts_d <- data.frame(
          x = xv[ok_p], y = yv[ok_p], grp = as.character(gv[ok_p]),
          `_row_id` = as.integer(rids[ok_p]), check.names = FALSE, stringsAsFactors = FALSE
        )
        line_rows <- list()
        for (gl in g_lvls) {
          sub_d <- pts_d[pts_d$grp == gl, , drop = FALSE]
          if (nrow(sub_d) >= 2L && length(unique(sub_d$x)) >= 2L) {
            fm_g <- tryCatch(stats::lm(y ~ x, data = sub_d), error = function(e) NULL)
            if (!is.null(fm_g)) {
              gxg <- seq(min(sub_d$x), max(sub_d$x), length.out = 50L)
              prg <- tryCatch(stats::predict(fm_g, newdata = data.frame(x = gxg), interval = "confidence",
                                             level = opts$descriptive_plot_ci_level),
                              error = function(e) NULL)
              if (!is.null(prg)) {
                line_rows[[length(line_rows) + 1L]] <- data.frame(
                  x = gxg, fit = as.numeric(prg[, "fit"]),
                  lo = as.numeric(prg[, "lwr"]), hi = as.numeric(prg[, "upr"]),
                  grp = rep(gl, length(gxg)), stringsAsFactors = FALSE
                )
              }
            }
          }
        }
        ax_x <- jaspGraphsNg::vl_axis(title = h_disp)
        ax_y <- jaspGraphsNg::vl_axis(title = dep_disp)
        sc_x <- jaspGraphsNg::vl_scale(zero = FALSE)
        sc_y <- jaspGraphsNg::vl_scale(zero = FALSE)
        d_layers <- list()
        if (has_grp) {
          col_enc <- jaspGraphsNg::vl_n("grp", title = g_disp, sort = g_lvls)
          d_layers[[1L]] <- jaspGraphsNg::vl_chart(pts_d) |>
            jaspGraphsNg::vl_mark_point(filled = TRUE, size = 34, opacity = 0.65) |>
            jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
            jaspGraphsNg::vl_encode(
              x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
              y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y),
              color = col_enc,
              tooltip = list(
                jaspGraphsNg::vl_tooltip("_row_id", title = "Row", type = "quantitative"),
                jaspGraphsNg::vl_tooltip("grp", title = g_disp, type = "nominal"),
                jaspGraphsNg::vl_tooltip("x", title = h_disp, type = "quantitative"),
                jaspGraphsNg::vl_tooltip("y", title = dep_disp, type = "quantitative")
              )
            )
          if (length(line_rows) > 0L) {
            l_df <- do.call(rbind, line_rows)
            if (isTRUE(opts$descriptive_plot_error_bar)) {
              d_layers[[length(d_layers) + 1L]] <- jaspGraphsNg::vl_chart(l_df) |>
                jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE) |>
                jaspGraphsNg::vl_encode(
                  x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
                  y = jaspGraphsNg::vl_q("lo", axis = ax_y, scale = sc_y),
                  y2 = jaspGraphsNg::vl_field("hi"),
                  color = col_enc
                )
            }
            d_layers[[length(d_layers) + 1L]] <- jaspGraphsNg::vl_chart(l_df) |>
              jaspGraphsNg::vl_mark_line(strokeWidth = 2, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
                y = jaspGraphsNg::vl_q("fit", axis = ax_y, scale = sc_y),
                color = col_enc
              )
          }
        } else {
          d_layers[[1L]] <- jaspGraphsNg::vl_chart(pts_d) |>
            jaspGraphsNg::vl_mark_point(filled = TRUE, size = 34, opacity = 0.65) |>
            jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
            jaspGraphsNg::vl_encode(
              x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
              y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y),
              tooltip = list(
                jaspGraphsNg::vl_tooltip("_row_id", title = "Row", type = "quantitative"),
                jaspGraphsNg::vl_tooltip("x", title = h_disp, type = "quantitative"),
                jaspGraphsNg::vl_tooltip("y", title = dep_disp, type = "quantitative")
              )
            )
          if (length(line_rows) > 0L) {
            l_df <- do.call(rbind, line_rows)
            if (isTRUE(opts$descriptive_plot_error_bar)) {
              d_layers[[length(d_layers) + 1L]] <- jaspGraphsNg::vl_chart(l_df) |>
                jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE) |>
                jaspGraphsNg::vl_encode(
                  x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
                  y = jaspGraphsNg::vl_q("lo", axis = ax_y, scale = sc_y),
                  y2 = jaspGraphsNg::vl_field("hi")
                )
            }
            d_layers[[length(d_layers) + 1L]] <- jaspGraphsNg::vl_chart(l_df) |>
              jaspGraphsNg::vl_mark_line(strokeWidth = 2, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
                y = jaspGraphsNg::vl_q("fit", axis = ax_y, scale = sc_y)
              )
          }
        }
        plt_d <- do.call(jaspGraphsNg::vl_layer, d_layers) |>
          jaspGraphsNg::vl_properties(width = 460L, height = 320L)
        report$plot("descriptivePlot", "Descriptive Plot", plt_d, width = 460L, height = 320L)
      }
    } else {
      grp_df <- data.frame(y = df[[dep]], x = bin_var(df[[h_axis]]), stringsAsFactors = FALSE)
      grp_cols <- "x"
      if (!is.null(sep_l) && sep_l %in% names(df) && !identical(sep_l, h_axis)) {
        grp_df$grp <- bin_var(df[[sep_l]])
        grp_cols <- c("x", "grp")
      }
      sm <- .summary_se(grp_df, "y", grp_cols, conf_interval = opts$descriptive_plot_ci_level)
      if (nrow(sm) > 0L) {
        err_w <- if (opts$descriptive_plot_error_bar_type == "se") sm$se else sm$ci
        sm$estimate <- sm$mean
        sm$lo <- sm$mean - ifelse(isTRUE(opts$descriptive_plot_error_bar), err_w, 0)
        sm$hi <- sm$mean + ifelse(isTRUE(opts$descriptive_plot_error_bar), err_w, 0)
        plt_d <- .plot_multi_interval(
          sm, x_col = "x", grp_col = if ("grp" %in% names(sm)) "grp" else NULL,
          x_label = .col_disp(data, h_axis), y_label = dep_disp,
          grp_label = if (!is.null(sep_l)) .col_disp(data, sep_l) else NULL
        )
        if (!is.null(plt_d)) report$plot("descriptivePlot", "Descriptive Plot", plt_d, width = 460L, height = 320L)
      }
    }
  }

  # 12. Save Residuals & Predictions back to dataset
  if (isTRUE(opts$residuals_saved_to_data) && nzchar(trimws(opts$residuals_saved_to_data_column))) {
    res_vec <- switch(
      opts$residuals_saved_to_data_type,
      raw = final$residuals,
      standard = final$rstandard,
      student = final$rstudent
    )
    report$output_column(
      key = "residualsSaved",
      name = trimws(opts$residuals_saved_to_data_column),
      values = as.numeric(res_vec),
      target = data,
      column_type = "scale",
      row_ids = rids,
      description = paste0("Linear regression residuals (", opts$residuals_saved_to_data_type, ")")
    )
  }
  if (isTRUE(opts$predictions_saved_to_data) && nzchar(trimws(opts$predictions_saved_to_data_column))) {
    report$output_column(
      key = "predictionsSaved",
      name = trimws(opts$predictions_saved_to_data_column),
      values = as.numeric(final$fitted),
      target = data,
      column_type = "scale",
      row_ids = rids,
      description = "Linear regression predicted values"
    )
  }

  report
}
