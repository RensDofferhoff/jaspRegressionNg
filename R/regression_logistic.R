# Logistic Regression (Hierarchical/Stepwise Binary GLM, Metrics, ROC/PR, Plots)

RegressionLogisticOptions <- jaspNg::jasp_options(
  dependent = jaspNg::opt_var(default = NULL),
  method = jaspNg::opt_enum(c("enter", "backward", "forward", "stepwise"), default = "enter"),
  covariates = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  factors = jaspNg::opt_vars(default = character(0), min_levels = 2L),
  weights = jaspNg::opt_var(default = NULL),
  model_terms = jaspNg::opt_list(default = list()),
  nested = jaspNg::opt_bool(default = TRUE),
  intercept_term = jaspNg::opt_bool(default = TRUE),
  quadratic_terms = jaspNg::opt_bool(default = FALSE),
  descriptives = jaspNg::opt_bool(default = FALSE),
  confusion_matrix = jaspNg::opt_bool(default = FALSE),
  coefficient_estimate = jaspNg::opt_bool(default = TRUE),
  coefficient_bootstrap = jaspNg::opt_bool(default = FALSE),
  coefficient_bootstrap_samples = jaspNg::opt_int(default = 5000L, min = 100L),
  coefficient_standardized = jaspNg::opt_bool(default = FALSE),
  odds_ratio = jaspNg::opt_bool(default = FALSE),
  coefficient_ci = jaspNg::opt_bool(default = FALSE),
  coefficient_ci_level = jaspNg::opt_ci(default = 0.95),
  coefficient_ci_as_odds_ratio = jaspNg::opt_bool(default = TRUE),
  robust_se = jaspNg::opt_bool(default = FALSE),
  vovk_sellke = jaspNg::opt_bool(default = FALSE),
  multicollinearity = jaspNg::opt_bool(default = FALSE),
  accuracy = jaspNg::opt_bool(default = FALSE),
  auc = jaspNg::opt_bool(default = FALSE),
  sensitivity = jaspNg::opt_bool(default = FALSE),
  specificity = jaspNg::opt_bool(default = FALSE),
  precision = jaspNg::opt_bool(default = FALSE),
  f_measure = jaspNg::opt_bool(default = FALSE),
  brier_score = jaspNg::opt_bool(default = FALSE),
  h_measure = jaspNg::opt_bool(default = FALSE),
  conditional_estimate_plot = jaspNg::opt_bool(default = FALSE),
  conditional_estimate_plot_ci = jaspNg::opt_ci(default = 0.95),
  conditional_estimate_plot_points = jaspNg::opt_bool(default = FALSE),
  residual_vs_fitted_plot = jaspNg::opt_bool(default = FALSE),
  residual_vs_predictor_plot = jaspNg::opt_bool(default = FALSE),
  squared_pearson_residual_vs_fitted_plot = jaspNg::opt_bool(default = FALSE),
  independent_vs_predicted_plot = jaspNg::opt_bool(default = FALSE),
  independent_vs_predicted_plot_include_interactions = jaspNg::opt_bool(default = TRUE),
  independent_vs_predicted_plot_use_logit = jaspNg::opt_bool(default = FALSE),
  residual_type = jaspNg::opt_enum(c("deviance", "pearson"), default = "deviance"),
  roc_plot = jaspNg::opt_bool(default = FALSE),
  roc_plot_cutoff_step = jaspNg::opt_number(default = 0.2, min = 0.001, max = 0.5),
  roc_plot_cutoff_label = jaspNg::opt_bool(default = FALSE),
  precision_recall_plot = jaspNg::opt_bool(default = FALSE),
  precision_recall_plot_cutoff_step = jaspNg::opt_number(default = 0.2, min = 0.001, max = 0.5),
  precision_recall_plot_cutoff_label = jaspNg::opt_bool(default = FALSE),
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

.logit_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    safe_df, dep_s, w_s, safe_blocks, intercept, method) {
  w_vec <- if (!is.null(w_s)) as.numeric(safe_df[[w_s]]) else NULL
  id_o2s <- stats::setNames(names(safe_df), names(safe_df))
  fit_one <- function(tlist) {
    fit_env <- new.env(parent = asNamespace("stats"))
    fit_env$safe_df <- safe_df; fit_env$.w <- w_vec
    f <- .build_safe_formula(dep_s, tlist, id_o2s, intercept = intercept, env = fit_env)
    if (is.null(w_vec)) stats::glm(f, data = safe_df, family = stats::binomial())
    else stats::glm(f, data = safe_df, family = stats::binomial(), weights = .w)
  }

  models <- if (method == "enter" || length(safe_blocks) == 0L) {
    lapply(safe_blocks, function(bl) { jaspNg::jasp_check_cancelled(); list(terms = bl, fit = fit_one(bl)) })
  } else {
    nuis_terms <- if (length(safe_blocks) >= 2L) safe_blocks[[1L]] else list()
    .step_glm_models(
      dep_orig = dep_s, cand_terms = safe_blocks[[length(safe_blocks)]], nuis_terms = nuis_terms,
      o2s = id_o2s, safe_df = safe_df, w_vec = w_vec, intercept = intercept, method = method
    )
  }

  out <- vector("list", length(models))
  for (i in seq_along(models)) {
    jaspNg::jasp_check_cancelled()
    m <- models[[i]]$fit; sm <- summary(m)
    y01 <- as.integer(m$y); p_hat <- as.numeric(stats::fitted(m)); n_obs <- length(y01)
    X <- stats::model.matrix(m); vc <- stats::vcov(m)
    u <- (y01 - p_hat) * (if (is.null(w_vec)) 1 else w_vec)
    se_rob <- sqrt(pmax(diag(vc %*% crossprod(X * u) %*% vc), 0))
    r2_tju <- if (any(y01 == 1L) && any(y01 == 0L)) abs(mean(p_hat[y01 == 1L]) - mean(p_hat[y01 == 0L])) else NA_real_

    out[[i]] <- list(
      terms = models[[i]]$terms,
      fit = jaspNg::jasp_strip_model_env(m),
      coef_mat = sm$coefficients,
      vcov = vc, se_robust = se_rob, xlevels = m$xlevels,
      assign = attr(X, "assign"), term_labels = attr(stats::terms(m), "term.labels"),
      y01 = y01, fitted = p_hat, linear_pred = as.numeric(m$linear.predictors),
      residuals_raw = as.numeric(stats::residuals(m, type = "response")),
      residuals_dev = as.numeric(stats::residuals(m, type = "deviance")),
      residuals_pear = as.numeric(stats::residuals(m, type = "pearson")),
      rstandard_dev = tryCatch(as.numeric(stats::rstandard(m, type = "deviance")), error = function(e) rep(NA_real_, n_obs)),
      rstandard_pear = tryCatch(as.numeric(stats::rstandard(m, type = "pearson")), error = function(e) rep(NA_real_, n_obs)),
      rstudent = tryCatch(as.numeric(stats::rstudent(m)), error = function(e) rep(NA_real_, n_obs)),
      cooks = tryCatch(as.numeric(stats::cooks.distance(m)), error = function(e) rep(NA_real_, n_obs)),
      hat = tryCatch(as.numeric(stats::hatvalues(m)), error = function(e) rep(NA_real_, n_obs)),
      covratio = tryCatch(as.numeric(stats::covratio(m)), error = function(e) rep(NA_real_, n_obs)),
      dffits = tryCatch(as.numeric(stats::dffits(m)), error = function(e) rep(NA_real_, n_obs)),
      deviance = m$deviance, null_deviance = m$null.deviance, loglik = as.numeric(stats::logLik(m)),
      AIC = stats::AIC(m), BIC = stats::BIC(m),
      df_resid = as.integer(m$df.residual), df_null = as.integer(m$df.null),
      tju = r2_tju, vifs = .vif_default(m, adjust_multi_df = FALSE),
      metrics = .classification_metrics(y01, p_hat)
    )
  }
  out
}

.logit_boot_block_step <- jaspNg::jasp_step(cache = "always") %jasp% function(
    safe_df, formula_str, w_s, R_boot) {
  f <- stats::as.formula(formula_str, env = new.env(parent = asNamespace("stats")))
  bfn <- .make_fn(function(d, idx) {
    jaspNg::jasp_check_cancelled()
    dd <- d[idx, , drop = FALSE]
    stats::coef(if (is.null(w_c)) stats::glm(form, data = dd, family = stats::binomial())
                else stats::glm(form, data = dd, family = stats::binomial(), weights = dd[[w_c]]))
  }, form = f, w_c = w_s)
  jaspNg::jasp_with_seed(1L, tryCatch(boot::boot(safe_df, bfn, R = as.integer(R_boot)), error = function(e) NULL))
}

RegressionLogistic <- jaspNg::jasp_analysis(
  name = "RegressionLogistic",
  options = RegressionLogisticOptions,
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

  ext <- .extract_df(data, used_vars, complete = TRUE, na_cols = used_vars)
  df <- ext$df; rids <- ext$row_ids
  if (nrow(df) < 3L) jaspNg::jasp_validation_error("Not enough complete observations for logistic regression.")

  df[[dep]] <- droplevels(jaspNg::jasp_to_factor(df[[dep]], ordered = FALSE))
  if (nlevels(df[[dep]]) != 2L) {
    jaspNg::jasp_validation_error(
      "Dependent variable must have exactly 2 levels for binary logistic regression.",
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
  safe_blocks <- lapply(blocks, function(bl) lapply(bl, function(t) unname(amap$o2s[t])))

  fitted_models <- .logit_fit_step(
    safe_df = amap$safe_df, dep_s = dep_s, w_s = w_s,
    safe_blocks = safe_blocks, intercept = isTRUE(opts$intercept_term), method = opts$method
  )
  for (i in seq_along(fitted_models)) {
    fitted_models[[i]]$safe_terms <- fitted_models[[i]]$terms
    fitted_models[[i]]$terms <- lapply(fitted_models[[i]]$safe_terms, function(t) unname(amap$s2o[t]))
  }

  n_mod <- length(fitted_models)
  mod_lbls <- vapply(seq_len(n_mod), .lm_model_label, character(1L),
                     first_is_empty = (length(fitted_models[[1L]]$terms) == 0L))
  dep_disp <- .col_disp(data, dep)
  dep_lvls <- levels(df[[dep]])

  # 1. Model Summary Table
  base_mod <- fitted_models[[1L]]
  is_int_only <- function(m_rec) length(m_rec$term_labels) == 0L
  mc_fadden <- function(m_cur, m_ref) if (is_int_only(m_cur)) 0.0 else if (!is.finite(m_ref$deviance) || m_ref$deviance <= 0) NA_real_ else max(0.0, 1.0 - m_cur$deviance / m_ref$deviance)
  cox_snell <- function(m_cur, m_ref) if (is_int_only(m_cur)) NA_real_ else max(0.0, -expm1(2.0 * (-0.5 * m_ref$deviance - m_cur$loglik) / length(m_cur$y01)))
  nagelkerke <- function(m_cur, m_ref) {
    if (is_int_only(m_cur)) return(NA_real_)
    l0 <- -0.5 * m_ref$deviance; n_o <- length(m_cur$y01)
    den <- -expm1(2.0 * l0 / n_o)
    if (!is.finite(den) || den <= 0) NA_real_ else max(0.0, -expm1(2.0 * (l0 - m_cur$loglik) / n_o) / den)
  }

  sum_rows <- lapply(seq_len(n_mod), function(i) {
    mi <- fitted_models[[i]]
    if (i == 1L) {
      chi_v <- NA_real_; df_d <- NA_integer_; p_v <- NA_real_
      fad_v <- mc_fadden(mi, mi); nag_v <- nagelkerke(mi, mi); cas_v <- cox_snell(mi, mi)
    } else {
      prev <- fitted_models[[i - 1L]]
      chi_v <- abs(prev$deviance - mi$deviance)
      df_d <- as.integer(abs(prev$df_resid - mi$df_resid))
      p_v <- if (df_d > 0L && is.finite(chi_v)) stats::pchisq(chi_v, df = df_d, lower.tail = FALSE) else NA_real_
      sgn <- if (opts$method == "backward") -1.0 else 1.0
      ref_a <- if (opts$method == "backward") base_mod else mi
      ref_b <- if (opts$method == "backward") mi else base_mod
      fad_v <- sgn * mc_fadden(ref_a, ref_b); nag_v <- sgn * nagelkerke(ref_a, ref_b); cas_v <- sgn * cox_snell(ref_a, ref_b)
    }
    list(mod = mod_lbls[i], dev = mi$deviance, aic = mi$AIC, bic = mi$BIC, dof = mi$df_resid,
         chi = chi_v, ddf = df_d, pvl = p_v, fad = fad_v, nag = nag_v, tju = mi$tju, cas = cas_v)
  })
  report$table("modelSummary", paste0("Model Summary - ", dep_disp), columns = list(
    jaspNg::jasp_col("mod", "Model", type = "string"),
    jaspNg::jasp_col("dev", "Deviance", type = "number"),
    jaspNg::jasp_col("aic", "AIC", type = "number"),
    jaspNg::jasp_col("bic", "BIC", type = "number"),
    jaspNg::jasp_col("dof", "df", type = "int"),
    jaspNg::jasp_col("chi", "\u03a7\u00b2", type = "number"),
    jaspNg::jasp_col("ddf", "df", type = "int"),
    jaspNg::jasp_col("pvl", "p", type = "pvalue"),
    jaspNg::jasp_col("fad", "McFadden R\u00b2", type = "number"),
    jaspNg::jasp_col("nag", "Nagelkerke R\u00b2", type = "number"),
    jaspNg::jasp_col("tju", "Tjur R\u00b2", type = "number"),
    jaspNg::jasp_col("cas", "Cox & Snell R\u00b2", type = "number")
  ), rows = sum_rows)

  # 2. Coefficients Table
  if (isTRUE(opts$coefficient_estimate)) {
    boot_res <- if (isTRUE(opts$coefficient_bootstrap)) {
      id_o2s <- stats::setNames(names(amap$safe_df), names(amap$safe_df))
      lapply(fitted_models, function(mi) {
        jaspNg::jasp_check_cancelled()
        f_str <- paste(deparse(.build_safe_formula(
          dep_s, mi$safe_terms, id_o2s, intercept = isTRUE(opts$intercept_term), env = baseenv()
        )), collapse = " ")
        b_obj <- .logit_boot_block_step(amap$safe_df, f_str, w_s, as.integer(opts$coefficient_bootstrap_samples))
        .boot_coef_ci_summary(b_obj, opts$coefficient_ci_level)
      })
    } else NULL

    ci_over <- paste0(if (isTRUE(opts$coefficient_ci_as_odds_ratio)) "Odds Ratio " else "", round(opts$coefficient_ci_level * 100), "% CI")
    est_cols <- list(
      jaspNg::jasp_col("model", "Model", type = "string"),
      jaspNg::jasp_col("param", "", type = "string"),
      jaspNg::jasp_col("est", "Estimate", type = "number"),
      jaspNg::jasp_col("se", if (isTRUE(opts$robust_se)) "Robust SE" else "Standard Error", type = "number")
    )
    if (isTRUE(opts$coefficient_standardized)) est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("std", "Standardized", type = "number")
    if (isTRUE(opts$odds_ratio)) est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("or", "Odds Ratio", type = "number")
    est_cols <- c(est_cols, list(
      jaspNg::jasp_col("zval", "z", type = "number"),
      jaspNg::jasp_col("waldsta", "Wald Statistic", type = "number", overtitle = "Wald Test"),
      jaspNg::jasp_col("walddf", "df", type = "int", overtitle = "Wald Test"),
      jaspNg::jasp_col("pval", "p", type = "pvalue", overtitle = "Wald Test")
    ))
    if (isTRUE(opts$vovk_sellke)) est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("vsmpr", "VS-MPR", type = "number")
    if (isTRUE(opts$coefficient_ci)) {
      est_cols <- c(est_cols, list(
        jaspNg::jasp_col("cilo", "Lower bound", type = "number", overtitle = ci_over),
        jaspNg::jasp_col("ciup", "Upper bound", type = "number", overtitle = ci_over)
      ))
    }

    z_crit <- stats::qnorm((1 + opts$coefficient_ci_level) / 2)
    est_rows <- list()
    for (i in seq_len(n_mod)) {
      mi <- fitted_models[[i]]; cm <- mi$coef_mat; rnames <- rownames(cm)
      disp_lbls <- .format_coef_labels(rnames, amap$s2d, amap$safe_df, mi$xlevels, style = "paren",
                                       s2o = amap$s2o, data = amap$data)
      b_i <- if (!is.null(boot_res)) boot_res[[i]] else NULL

      for (k in seq_len(nrow(cm))) {
        est <- cm[k, 1L]
        se <- if (!is.null(b_i)) b_i$se[k] else if (isTRUE(opts$robust_se)) mi$se_robust[k] else cm[k, 2L]
        zv <- if (is.finite(se) && se > 0) est / se else cm[k, 3L]
        pv <- if (isTRUE(opts$robust_se)) 2 * stats::pnorm(-abs(zv)) else cm[k, 4L]
        lo <- if (!is.null(b_i)) b_i$lo[k] else est - z_crit * se
        hi <- if (!is.null(b_i)) b_i$hi[k] else est + z_crit * se
        if (isTRUE(opts$coefficient_ci_as_odds_ratio)) { lo <- exp(lo); hi <- exp(hi) }
        std_b <- NA_real_
        if (rnames[k] != "(Intercept)" && is.finite(est)) {
          sd_mult <- 1.0
          for (pt in strsplit(rnames[k], ":", fixed = TRUE)[[1L]]) {
            if (pt %in% names(amap$safe_df) && is.numeric(amap$safe_df[[pt]])) sd_mult <- sd_mult * stats::sd(amap$safe_df[[pt]])
          }
          std_b <- est * sd_mult
        }
        row <- list(model = mod_lbls[i], param = disp_lbls[k], est = est, se = se,
                    zval = zv, waldsta = zv^2, walddf = 1L, pval = pv)
        if (isTRUE(opts$coefficient_standardized)) row$std <- std_b
        if (isTRUE(opts$odds_ratio)) row$or <- exp(est)
        if (isTRUE(opts$vovk_sellke)) row$vsmpr <- jaspStatsNg::js_vovk_sellke_mpr(pv)
        if (isTRUE(opts$coefficient_ci)) { row$cilo <- lo; row$ciup <- hi }
        est_rows[[length(est_rows) + 1L]] <- row
      }
    }
    est_fns <- paste0(dep_disp, " level '", dep_lvls[2L], "' coded as class 1.")
    if (isTRUE(opts$coefficient_standardized)) {
      est_fns <- c(est_fns, "Standardized estimates represent estimates where the continuous predictors are standardized (X-standardization).")
    }
    report$table("estimatesTable", "Coefficients", columns = est_cols, rows = est_rows, footnotes = est_fns)
  }

  final <- fitted_models[[n_mod]]

  # 3. Factor Descriptives
  if (isTRUE(opts$descriptives) && length(facs) > 0L) {
    fd_rows <- list()
    for (fc in facs) {
      tab <- table(df[[fc]]); fdisp <- .col_disp(data, fc)
      for (lv in names(tab)) {
        fd_rows[[length(fd_rows) + 1L]] <- list(Factor = fdisp, Level = jaspNg::jasp_format_level(lv), N = as.integer(tab[[lv]]))
      }
    }
    report$table("factorDescriptives", "Factor Descriptives", columns = list(
      jaspNg::jasp_col("Factor", "Factor", type = "string"),
      jaspNg::jasp_col("Level", "Level", type = "string"),
      jaspNg::jasp_col("N", "N", type = "int")
    ), rows = fd_rows)
  }

  # 4. Multicollinearity Diagnostics
  if (isTRUE(opts$multicollinearity) && !is.null(final$vifs)) {
    v_vals <- unname(as.numeric(final$vifs))
    mc_df <- data.frame(
      var = .format_coef_labels(names(final$vifs), amap$s2d, amap$safe_df, final$xlevels, style = "paren",
                                s2o = amap$s2o, data = amap$data),
      tolerance = 1 / v_vals, VIF = v_vals, stringsAsFactors = FALSE
    )
    report$table("multicolliTable", "Multicollinearity Diagnostics", columns = list(
      jaspNg::jasp_col("var", "", type = "string"),
      jaspNg::jasp_col("tolerance", "Tolerance", type = "number"),
      jaspNg::jasp_col("VIF", "VIF", type = "number")
    ), rows = mc_df)
  }

  # 5. Confusion Matrix & Performance Metrics
  met <- final$metrics
  if (isTRUE(opts$confusion_matrix)) {
    cm_mat <- met$confusion
    cm_df <- data.frame(
      obs = c(dep_lvls[1L], dep_lvls[2L], "Overall % Correct"),
      pred0 = c(as.integer(cm_mat[1L, 1L]), as.integer(cm_mat[2L, 1L]), NA_integer_),
      pred1 = c(as.integer(cm_mat[1L, 2L]), as.integer(cm_mat[2L, 2L]), NA_integer_),
      perCorrect = c(
        100 * cm_mat[1L, 1L] / max(sum(cm_mat[1L, ]), 1),
        100 * cm_mat[2L, 2L] / max(sum(cm_mat[2L, ]), 1),
        100 * (cm_mat[1L, 1L] + cm_mat[2L, 2L]) / max(sum(cm_mat), 1)
      ),
      stringsAsFactors = FALSE
    )
    report$table("confusionMatrix", "Confusion Matrix", columns = list(
      jaspNg::jasp_col("obs", "Observed", type = "string"),
      jaspNg::jasp_col("pred0", dep_lvls[1L], type = "int", overtitle = "Predicted"),
      jaspNg::jasp_col("pred1", dep_lvls[2L], type = "int", overtitle = "Predicted"),
      jaspNg::jasp_col("perCorrect", "% Correct", type = "number")
    ), rows = cm_df)
  }

  pm_specs <- list(
    list(isTRUE(opts$accuracy), "Accuracy", met$accuracy),
    list(isTRUE(opts$auc), "AUC", met$auc),
    list(isTRUE(opts$sensitivity), "Sensitivity", met$sensitivity),
    list(isTRUE(opts$specificity), "Specificity", met$specificity),
    list(isTRUE(opts$precision), "Precision", met$precision),
    list(isTRUE(opts$f_measure), "F-measure", met$f_measure),
    list(isTRUE(opts$brier_score), "Brier score", met$brier),
    list(isTRUE(opts$h_measure), "H-measure", met$h_measure)
  )
  pm_active <- Filter(function(x) isTRUE(x[[1L]]), pm_specs)
  if (length(pm_active) > 0L) {
    pm_df <- data.frame(
      met = vapply(pm_active, `[[`, character(1L), 2L),
      val = vapply(pm_active, `[[`, numeric(1L), 3L),
      stringsAsFactors = FALSE
    )
    report$table("performanceMetrics", "Performance Metrics", columns = list(
      jaspNg::jasp_col("met", "Metric", type = "string"),
      jaspNg::jasp_col("val", "Value", type = "number")
    ), rows = pm_df)
  }

  # 6. Casewise Diagnostics
  if (isTRUE(opts$residual_casewise_diagnostic)) {
    r_use <- if (opts$residual_type == "pearson") final$rstandard_pear else final$rstandard_dev
    r_work <- tryCatch(as.numeric(stats::residuals(final$fit, type = "working")), error = function(e) rep(NA_real_, length(final$y01)))
    .emit_casewise_table(
      report = report, fit_obj = final$fit, rids = rids, std_res = r_use,
      observed = dep_lvls[final$y01 + 1L], observed_is_str = TRUE, dep_disp = dep_disp,
      predicted = final$fitted, residual = r_work, cooks = final$cooks,
      dffits = final$dffits, covratio = final$covratio, hat = final$hat,
      dfbetas = NULL, xlevels = final$xlevels, amap = amap, opts = opts, key_style = "reg"
    )
  }

  # 7. Plots (Vega-Lite v6) — include covariates, factors, and interactions
  res_vec <- if (opts$residual_type == "pearson") final$rstandard_pear else final$rstandard_dev
  res_lbl <- if (opts$residual_type == "pearson") "Std. Pearson Residuals" else "Std. Deviance Residuals"
  final_tvars <- unique(unlist(final$terms, recursive = TRUE, use.names = FALSE))
  main_preds <- intersect(unique(c(covs, facs)), final_tvars)

  if (isTRUE(opts$conditional_estimate_plot)) {
    z_ci <- stats::qnorm((1 + opts$conditional_estimate_plot_ci) / 2)
    linkinv <- final$fit$family$linkinv
    ci_lbl <- sprintf("%g%% CI", round(opts$conditional_estimate_plot_ci * 100))
    y_prob_lbl <- paste0("P(", dep_disp, " = ", dep_lvls[2L], ")")
    for (j in seq_along(main_preds)) {
      pv <- main_preds[j]; cs <- amap$o2s[[pv]]; pv_disp <- .col_disp(data, pv)
      if (pv %in% facs) {
        lvls_p <- jaspNg::jasp_factor_levels(amap$safe_df[[cs]], observed_only = TRUE)
        if (length(lvls_p) == 0L) next
        pr <- stats::predict(final$fit, newdata = .make_pred_grid(amap$safe_df, cs, lvls_p), type = "link", se.fit = TRUE)
        p <- jaspGraphsNg::jg_descriptives_interval(
          groups = lvls_p, estimates = linkinv(as.numeric(pr$fit)),
          ci_lower = linkinv(as.numeric(pr$fit - z_ci * pr$se.fit)),
          ci_upper = linkinv(as.numeric(pr$fit + z_ci * pr$se.fit)),
          group_label = pv_disp, value_label = y_prob_lbl, interval_label = ci_lbl,
          connect_groups = TRUE, width = 460L, height = 320L
        )
        report$plot(paste0("conditionalEstimatePlot_", j), paste0("Conditional Estimate: ", pv_disp), p, width = 460L, height = 320L)
      } else {
        gx <- seq(min(amap$safe_df[[cs]]), max(amap$safe_df[[cs]]), length.out = 60L)
        pr <- stats::predict(final$fit, newdata = .make_pred_grid(amap$safe_df, cs, gx), type = "link", se.fit = TRUE)
        pred_df <- data.frame(x = gx, fit = linkinv(pr$fit), lo = linkinv(pr$fit - z_ci * pr$se.fit), hi = linkinv(pr$fit + z_ci * pr$se.fit))
        p <- .plot_pred_curve(
          pred_df = pred_df, x_obs = amap$safe_df[[cs]], y_obs = final$y01, row_ids = rids,
          x_label = pv_disp, y_label = y_prob_lbl,
          show_points = isTRUE(opts$conditional_estimate_plot_points), show_ci = TRUE,
          y_domain = c(0.0, 1.0), width = 460L, height = 320L
        )
        report$plot(paste0("conditionalEstimatePlot_", j), paste0("Conditional Estimate: ", pv_disp), p, width = 460L, height = 320L)
      }
    }
  }

  if (isTRUE(opts$residual_vs_fitted_plot)) {
    p <- .plot_diag_scatter(final$fitted, res_vec, row_ids = rids, x_label = "Predicted Probability", y_label = res_lbl)
    if (!is.null(p)) report$plot("residualVsFittedPlot", "Residuals vs. Predicted", p, width = 460L, height = 320L)
  }
  if (isTRUE(opts$residual_vs_predictor_plot)) {
    for (j in seq_along(main_preds)) {
      pv <- main_preds[j]; cs <- amap$o2s[[pv]]; pv_disp <- .col_disp(data, pv)
      p <- if (pv %in% facs) {
        .plot_factor_residuals(amap$safe_df[[cs]], res_vec, row_ids = rids, x_label = pv_disp, y_label = res_lbl)
      } else {
        .plot_diag_scatter(amap$safe_df[[cs]], res_vec, row_ids = rids, x_label = pv_disp, y_label = res_lbl)
      }
      if (!is.null(p)) report$plot(paste0("residualVsPredictorPlot_", j), paste0("Residuals vs. ", pv_disp), p, width = 460L, height = 320L)
    }
  }
  if (isTRUE(opts$squared_pearson_residual_vs_fitted_plot)) {
    p <- .plot_diag_scatter(final$fitted, final$residuals_pear^2, row_ids = rids,
                            x_label = "Predicted Probability", y_label = "Squared Pearson Residuals", add_hline = FALSE)
    if (!is.null(p)) report$plot("squaredPearsonPlot", "Squared Pearson Residuals vs. Predicted", p, width = 460L, height = 320L)
  }
  if (isTRUE(opts$independent_vs_predicted_plot)) {
    use_logit <- isTRUE(opts$independent_vs_predicted_plot_use_logit)
    y_val <- if (use_logit) final$linear_pred else final$fitted
    y_lbl <- if (use_logit) "Logit Predicted Probability" else "Predicted Probability"
    reg_t <- if (use_logit) "linear" else "smooth"
    terms_ivp <- Filter(function(t) {
      length(t) == 1L || (isTRUE(opts$independent_vs_predicted_plot_include_interactions) && length(t) == 2L && !identical(t[1L], t[2L]))
    }, final$terms)
    ivp_idx <- 0L
    for (term in terms_ivp) {
      if (length(term) == 1L) {
        pv <- term[1L]
        if (!(pv %in% names(amap$o2s))) next
        cs <- amap$o2s[[pv]]; pv_disp <- .col_disp(data, pv)
        ivp_idx <- ivp_idx + 1L
        p <- if (pv %in% facs) {
          .plot_factor_residuals(amap$safe_df[[cs]], y_val, row_ids = rids, x_label = pv_disp, y_label = y_lbl, width = 460L, height = 320L)
        } else {
          jaspGraphsNg::jg_scatter(amap$safe_df[[cs]], y_val, row_ids = rids, x_label = pv_disp, y_label = y_lbl,
                                   regression = TRUE, regression_type = reg_t, regression_ci = TRUE, width = 460L, height = 340L)
        }
        if (!is.null(p)) report$plot(paste0("indepVsPredPlot_", ivp_idx), paste0(pv_disp, " vs. Predicted"), p, width = 460L, height = if (pv %in% facs) 320L else 340L)
      } else {
        v_a <- term[1L]; v_b <- term[2L]; fac_in <- term[term %in% facs]
        pairs_ab <- if (length(fac_in) == 1L && identical(fac_in[1L], v_a)) list(c(v_b, v_a))
        else if (length(fac_in) == 1L) list(c(v_a, v_b)) else list(c(v_a, v_b), c(v_b, v_a))
        for (pr_v in pairs_ab) {
          x_v <- pr_v[1L]; g_v <- pr_v[2L]
          if (!(x_v %in% names(amap$o2s)) || !(g_v %in% names(amap$o2s))) next
          xs <- amap$o2s[[x_v]]; gs <- amap$o2s[[g_v]]
          x_disp <- .col_disp(data, x_v); g_disp <- .col_disp(data, g_v)
          ivp_idx <- ivp_idx + 1L
          if (g_v %in% facs) {
            grp_vec <- as.character(amap$safe_df[[gs]])
            grp_ord <- jaspNg::jasp_factor_levels(amap$safe_df[[gs]], observed_only = TRUE)
            g_lbl <- g_disp
          } else {
            g_raw <- as.numeric(amap$safe_df[[gs]])
            if (length(unique(g_raw)) > 5L) {
              b_g <- jaspGraphsNg::jg_bin_continuous(g_raw, n_bins = 4L)
              grp_vec <- b_g$values; grp_ord <- b_g$labels; g_lbl <- paste0(g_disp, "_binned")
            } else {
              grp_vec <- as.character(g_raw); grp_ord <- as.character(sort(unique(g_raw))); g_lbl <- g_disp
            }
          }
          if (x_v %in% facs) {
            sub_df <- data.frame(
              xv = jaspNg::jasp_to_factor(amap$safe_df[[xs]], ordered = FALSE),
              grp = factor(grp_vec, levels = grp_ord), y = y_val
            )
            sm <- .summary_se(sub_df, "y", c("xv", "grp"))
            if (nrow(sm) > 0L) {
              sm$estimate <- sm$mean; sm$lo <- sm$mean - sm$ci; sm$hi <- sm$mean + sm$ci
              p <- .plot_multi_interval(sm, x_col = "xv", grp_col = "grp", x_label = x_disp, y_label = y_lbl,
                                        grp_label = g_lbl, width = 460L, height = 320L)
              if (!is.null(p)) report$plot(paste0("indepVsPredPlot_", ivp_idx), paste0(x_disp, " * ", g_disp, " vs. Predicted"), p, width = 460L, height = 320L)
            }
          } else {
            p <- jaspGraphsNg::jg_scatter(
              x = as.numeric(amap$safe_df[[xs]]), y = y_val, row_ids = rids,
              groups = grp_vec, group_order = grp_ord, x_label = x_disp, y_label = y_lbl, group_label = g_lbl,
              regression = TRUE, regression_type = reg_t, regression_ci = FALSE, width = 460L, height = 340L
            )
            report$plot(paste0("indepVsPredPlot_", ivp_idx), paste0(x_disp, " * ", g_disp, " vs. Predicted"), p, width = 460L, height = 340L)
          }
        }
      }
    }
  }

  # ROC & PR plots
  if (isTRUE(opts$roc_plot) || isTRUE(opts$precision_recall_plot)) {
    cuts <- sort(unique(c(0, final$fitted, 1)), decreasing = TRUE)
    tpr <- vapply(cuts, function(c) mean(final$fitted[final$y01 == 1L] >= c), numeric(1L))
    fpr <- vapply(cuts, function(c) mean(final$fitted[final$y01 == 0L] >= c), numeric(1L))
    prec <- vapply(cuts, function(c) { sel <- final$fitted >= c; if (any(sel)) mean(final$y01[sel] == 1L) else 1 }, numeric(1L))
    if (isTRUE(opts$roc_plot)) {
      p_roc <- .plot_roc_or_pr(fpr, tpr, cuts, x_label = "False Positive Rate (1 - Specificity)",
                               y_label = "True Positive Rate (Sensitivity)", add_diag = TRUE,
                               show_labels = isTRUE(opts$roc_plot_cutoff_label), cutoff_step = opts$roc_plot_cutoff_step)
      report$plot("rocPlot", "ROC Curve", p_roc, width = 420L, height = 340L)
    }
    if (isTRUE(opts$precision_recall_plot)) {
      p_pr <- .plot_roc_or_pr(tpr, prec, cuts, x_label = "Recall (Sensitivity)", y_label = "Precision (PPV)",
                              add_diag = FALSE, show_labels = isTRUE(opts$precision_recall_plot_cutoff_label),
                              cutoff_step = opts$precision_recall_plot_cutoff_step)
      report$plot("prPlot", "Precision-Recall Curve", p_pr, width = 420L, height = 340L)
    }
  }

  # 8. Export Residuals & Predictions
  res_save <- switch(opts$residuals_saved_to_data_type, raw = final$residuals_raw, standard = final$rstandard_dev, student = final$rstudent)
  .save_scale_col(report, data, opts$residuals_saved_to_data, opts$residuals_saved_to_data_column,
                  "residualsSaved", res_save, rids, paste0("Logistic regression residuals (", opts$residuals_saved_to_data_type, ")"))
  .save_scale_col(report, data, opts$predictions_saved_to_data, opts$predictions_saved_to_data_column,
                  "predictionsSaved", final$fitted, rids, "Logistic regression predicted probability")

  report
}
