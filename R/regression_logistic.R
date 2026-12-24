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
  coefficient_ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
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
  conditional_estimate_plot_ci = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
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
    fit_env$safe_df <- safe_df
    fit_env$.w <- w_vec
    f <- .build_safe_formula(dep_s, tlist, id_o2s, intercept = intercept, env = fit_env)
    if (is.null(w_vec)) {
      stats::glm(f, data = safe_df, family = stats::binomial())
    } else {
      stats::glm(f, data = safe_df, family = stats::binomial(), weights = .w)
    }
  }

  if (method == "enter" || length(safe_blocks) == 0L) {
    models <- lapply(safe_blocks, function(bl) {
      jaspNg::jasp_check_cancelled()
      list(terms = bl, fit = fit_one(bl))
    })
  } else {
    nuis_terms <- if (length(safe_blocks) >= 2L) safe_blocks[[1L]] else list()
    cand_terms <- safe_blocks[[length(safe_blocks)]]
    models <- .step_glm_models(
      dep_orig = dep_s,
      cand_terms = cand_terms,
      nuis_terms = nuis_terms,
      o2s = id_o2s,
      safe_df = safe_df,
      w_vec = w_vec,
      intercept = intercept,
      method = method
    )
  }

  out <- vector("list", length(models))
  for (i in seq_along(models)) {
    jaspNg::jasp_check_cancelled()
    m <- models[[i]]$fit
    sm <- summary(m)
    y01 <- as.integer(m$y)
    p_hat <- as.numeric(stats::fitted(m))
    n_obs <- length(y01)
    X <- stats::model.matrix(m)
    vc <- stats::vcov(m)
    # HC0 robust sandwich SE (pure matrix algebra)
    u <- (y01 - p_hat) * (if (is.null(w_vec)) 1 else w_vec)
    meat <- crossprod(X * u)
    vc_rob <- vc %*% meat %*% vc
    se_rob <- sqrt(pmax(diag(vc_rob), 0))

    d0 <- m$null.deviance
    d1 <- m$deviance
    ll_m <- as.numeric(stats::logLik(m))
    r2_tju <- if (any(y01 == 1L) && any(y01 == 0L)) {
      abs(mean(p_hat[y01 == 1L]) - mean(p_hat[y01 == 0L]))
    } else NA_real_

    out[[i]] <- list(
      terms = models[[i]]$terms,
      fit = jaspNg::jasp_strip_model_env(m),
      coef_mat = sm$coefficients,
      vcov = vc,
      se_robust = se_rob,
      xlevels = m$xlevels,
      assign = attr(X, "assign"),
      term_labels = attr(stats::terms(m), "term.labels"),
      y01 = y01,
      fitted = p_hat,
      linear_pred = as.numeric(m$linear.predictors),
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
      deviance = d1,
      null_deviance = d0,
      loglik = ll_m,
      AIC = stats::AIC(m),
      BIC = stats::BIC(m),
      df_resid = as.integer(m$df.residual),
      df_null = as.integer(m$df.null),
      tju = r2_tju,
      vifs = .vif_default(m, adjust_multi_df = FALSE),
      metrics = .classification_metrics(y01, p_hat)
    )
  }
  out
}

.logit_boot_block_step <- jaspNg::jasp_step(cache = "always") %jasp% function(
    safe_df, formula_str, w_s, R_boot) {
  f_env <- new.env(parent = asNamespace("stats"))
  f <- stats::as.formula(formula_str, env = f_env)
  bfn <- .make_fn(function(d, idx) {
    jaspNg::jasp_check_cancelled()
    dd <- d[idx, , drop = FALSE]
    fit_b <- if (is.null(w_c)) {
      stats::glm(form, data = dd, family = stats::binomial())
    } else {
      stats::glm(form, data = dd, family = stats::binomial(), weights = dd[[w_c]])
    }
    stats::coef(fit_b)
  }, form = f, w_c = w_s)
  jaspNg::jasp_with_seed(1L, tryCatch(boot::boot(safe_df, bfn, R = as.integer(R_boot)), error = function(e) NULL))
}

.logit_boot_ci_summary <- function(b, ci_level) {
  if (is.null(b)) return(NULL)
  p <- length(b$t0)
  b_se <- apply(b$t, 2L, stats::sd, na.rm = TRUE)
  lo <- rep(NA_real_, p); hi <- rep(NA_real_, p)
  for (k in seq_len(p)) {
    ci_k <- tryCatch(boot::boot.ci(b, index = k, conf = ci_level, type = c("bca", "perc")), error = function(e) NULL)
    if (!is.null(ci_k$bca)) { lo[k] <- ci_k$bca[4L]; hi[k] <- ci_k$bca[5L] }
    else if (!is.null(ci_k$percent)) { lo[k] <- ci_k$percent[4L]; hi[k] <- ci_k$percent[5L] }
  }
  list(se = b_se, lo = lo, hi = hi)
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
    quadratic_terms = isTRUE(opts$quadratic_terms),
    nested = isTRUE(opts$nested)
  )
  term_vars <- unique(unlist(blocks, recursive = TRUE, use.names = FALSE))
  used_vars <- unique(c(dep, covs, facs, w_col, term_vars))
  used_vars <- used_vars[nzchar(used_vars)]

  ext <- .extract_df(data, used_vars, complete = TRUE, na_cols = used_vars)
  df <- ext$df
  rids <- ext$row_ids
  if (nrow(df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations for logistic regression.")
  }

  # Validate binary dependent variable
  df[[dep]] <- factor(df[[dep]])
  if (nlevels(df[[dep]]) != 2L) {
    jaspNg::jasp_validation_error(
      "Dependent variable must have exactly 2 levels for binary logistic regression.",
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
  safe_blocks <- lapply(blocks, function(bl) lapply(bl, function(t) unname(amap$o2s[t])))

  fitted_models <- .logit_fit_step(
    safe_df = amap$safe_df,
    dep_s = dep_s,
    w_s = w_s,
    safe_blocks = safe_blocks,
    intercept = isTRUE(opts$intercept_term),
    method = opts$method
  )
  for (i in seq_along(fitted_models)) {
    fitted_models[[i]]$safe_terms <- fitted_models[[i]]$terms
    fitted_models[[i]]$terms <- lapply(fitted_models[[i]]$safe_terms, function(t) unname(amap$s2o[t]))
  }

  n_mod <- length(fitted_models)
  first_empty <- (length(fitted_models[[1L]]$terms) == 0L)
  mod_lbls <- vapply(seq_len(n_mod), .lm_model_label, character(1L), first_is_empty = first_empty)
  dep_disp <- .col_disp(data, dep)
  dep_lvls <- levels(df[[dep]])

  # 1. Model Summary Table (pseudo-R2 vs baseline M0, |delta deviance| & |delta df| for backward, M0..Mk)
  sum_cols <- list(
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
  )
  base_mod <- fitted_models[[1L]]
  is_int_only <- function(m_rec) length(m_rec$term_labels) == 0L
  mc_fadden <- function(m_cur, m_ref) {
    if (is_int_only(m_cur)) return(0.0)
    if (!is.finite(m_ref$deviance) || m_ref$deviance <= 0) return(NA_real_)
    max(0.0, 1.0 - m_cur$deviance / m_ref$deviance)
  }
  cox_snell <- function(m_cur, m_ref) {
    if (is_int_only(m_cur)) return(NA_real_)
    l0 <- -0.5 * m_ref$deviance
    n_o <- length(m_cur$y01)
    max(0.0, -expm1(2.0 * (l0 - m_cur$loglik) / n_o))
  }
  nagelkerke <- function(m_cur, m_ref) {
    if (is_int_only(m_cur)) return(NA_real_)
    l0 <- -0.5 * m_ref$deviance
    n_o <- length(m_cur$y01)
    cs <- -expm1(2.0 * (l0 - m_cur$loglik) / n_o)
    den <- -expm1(2.0 * l0 / n_o)
    if (!is.finite(den) || den <= 0) return(NA_real_)
    max(0.0, cs / den)
  }

  sum_rows <- list()
  for (i in seq_len(n_mod)) {
    mi <- fitted_models[[i]]
    if (i == 1L) {
      chi_v <- NA_real_; df_d <- NA_integer_; p_v <- NA_real_
      fad_v <- mc_fadden(mi, mi)
      nag_v <- nagelkerke(mi, mi)
      cas_v <- cox_snell(mi, mi)
    } else {
      prev <- fitted_models[[i - 1L]]
      chi_v <- abs(prev$deviance - mi$deviance)
      df_d <- as.integer(abs(prev$df_resid - mi$df_resid))
      p_v <- if (df_d > 0L && is.finite(chi_v)) stats::pchisq(chi_v, df = df_d, lower.tail = FALSE) else NA_real_
      if (opts$method == "backward") {
        fad_v <- -1.0 * mc_fadden(base_mod, mi)
        nag_v <- -1.0 * nagelkerke(base_mod, mi)
        cas_v <- -1.0 * cox_snell(base_mod, mi)
      } else {
        fad_v <- mc_fadden(mi, base_mod)
        nag_v <- nagelkerke(mi, base_mod)
        cas_v <- cox_snell(mi, base_mod)
      }
    }
    sum_rows[[i]] <- list(
      mod = mod_lbls[i], dev = mi$deviance, aic = mi$AIC, bic = mi$BIC, dof = mi$df_resid,
      chi = chi_v, ddf = df_d, pvl = p_v,
      fad = fad_v,
      nag = nag_v,
      tju = mi$tju,
      cas = cas_v
    )
  }
  report$table("modelSummary", paste0("Model Summary - ", dep_disp), columns = sum_cols, rows = sum_rows)

  # 2. Coefficients Table
  if (isTRUE(opts$coefficient_estimate)) {
    boot_res <- if (isTRUE(opts$coefficient_bootstrap)) {
      id_o2s <- stats::setNames(names(amap$safe_df), names(amap$safe_df))
      lapply(fitted_models, function(mi) {
        jaspNg::jasp_check_cancelled()
        f_str <- paste(deparse(.build_safe_formula(
          dep_s, mi$safe_terms, id_o2s, intercept = isTRUE(opts$intercept_term), env = baseenv()
        )), collapse = " ")
        b_obj <- .logit_boot_block_step(
          safe_df = amap$safe_df,
          formula_str = f_str,
          w_s = w_s,
          R_boot = as.integer(opts$coefficient_bootstrap_samples)
        )
        .logit_boot_ci_summary(b_obj, opts$coefficient_ci_level)
      })
    } else NULL

    ci_pct <- round(opts$coefficient_ci_level * 100)
    ci_over <- paste0(if (isTRUE(opts$coefficient_ci_as_odds_ratio)) "Odds Ratio " else "", ci_pct, "% CI")
    est_cols <- list(
      jaspNg::jasp_col("model", "Model", type = "string"),
      jaspNg::jasp_col("param", "", type = "string"),
      jaspNg::jasp_col("est", "Estimate", type = "number"),
      jaspNg::jasp_col("se", if (isTRUE(opts$robust_se)) "Robust SE" else "Standard Error", type = "number")
    )
    if (isTRUE(opts$coefficient_standardized)) {
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("std", "Standardized", type = "number")
    }
    if (isTRUE(opts$odds_ratio)) {
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("or", "Odds Ratio", type = "number")
    }
    est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("zval", "z", type = "number")
    est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("waldsta", "Wald Statistic", type = "number", overtitle = "Wald Test")
    est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("walddf", "df", type = "int", overtitle = "Wald Test")
    est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("pval", "p", type = "pvalue", overtitle = "Wald Test")
    if (isTRUE(opts$vovk_sellke)) {
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("vsmpr", "VS-MPR", type = "number")
    }
    if (isTRUE(opts$coefficient_ci)) {
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("cilo", "Lower bound", type = "number", overtitle = ci_over)
      est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("ciup", "Upper bound", type = "number", overtitle = ci_over)
    }

    z_crit <- stats::qnorm((1 + opts$coefficient_ci_level) / 2)
    est_rows <- list()
    for (i in seq_len(n_mod)) {
      mi <- fitted_models[[i]]
      cm <- mi$coef_mat
      rnames <- rownames(cm)
      disp_lbls <- .format_coef_labels(rnames, amap$s2d, amap$safe_df, mi$xlevels, style = "paren")
      b_i <- if (!is.null(boot_res)) boot_res[[i]] else NULL

      for (k in seq_len(nrow(cm))) {
        est <- cm[k, 1L]
        se <- if (!is.null(b_i)) b_i$se[k] else if (isTRUE(opts$robust_se)) mi$se_robust[k] else cm[k, 2L]
        zv <- if (is.finite(se) && se > 0) est / se else cm[k, 3L]
        pv <- if (isTRUE(opts$robust_se)) 2 * stats::pnorm(-abs(zv)) else cm[k, 4L]

        lo <- if (!is.null(b_i)) b_i$lo[k] else est - z_crit * se
        hi <- if (!is.null(b_i)) b_i$hi[k] else est + z_crit * se
        if (isTRUE(opts$coefficient_ci_as_odds_ratio)) {
          lo <- exp(lo); hi <- exp(hi)
        }
        std_b <- NA_real_
        if (rnames[k] != "(Intercept)" && is.finite(est)) {
          # Pure X-standardization (matching Classic .stdEst(..., type = "X")):
          # continuous predictors scaled by SD; unscaled factor dummies keep est.
          parts <- strsplit(rnames[k], ":", fixed = TRUE)[[1L]]
          sd_mult <- 1.0
          for (pt in parts) {
            if (pt %in% names(amap$safe_df) && is.numeric(amap$safe_df[[pt]])) {
              sd_mult <- sd_mult * stats::sd(amap$safe_df[[pt]])
            }
          }
          std_b <- est * sd_mult
        }

        row <- list(
          model = mod_lbls[i], param = disp_lbls[k], est = est, se = se,
          zval = zv, waldsta = zv^2, walddf = 1L, pval = pv
        )
        if (isTRUE(opts$coefficient_standardized)) row$std <- std_b
        if (isTRUE(opts$odds_ratio)) row$or <- exp(est)
        if (isTRUE(opts$vovk_sellke)) row$vsmpr <- .vovk_sellke_mpr(pv)
        if (isTRUE(opts$coefficient_ci)) { row$cilo <- lo; row$ciup <- hi }
        est_rows[[length(est_rows) + 1L]] <- row
      }
    }
    est_fns <- list(jaspNg::jasp_footnote("lvl", paste0(dep_disp, " level '", dep_lvls[2L], "' coded as class 1.")))
    if (isTRUE(opts$coefficient_standardized)) {
      est_fns[[length(est_fns) + 1L]] <- jaspNg::jasp_footnote(
        "std",
        "Standardized estimates represent estimates where the continuous predictors are standardized (X-standardization)."
      )
    }
    report$table("estimatesTable", "Coefficients", columns = est_cols, rows = est_rows, footnotes = est_fns)
  }

  final <- fitted_models[[n_mod]]

  # 3. Factor Descriptives
  if (isTRUE(opts$descriptives) && length(facs) > 0L) {
    fd_rows <- list()
    for (fc in facs) {
      tab <- table(df[[fc]])
      fdisp <- .col_disp(data, fc)
      for (lv in names(tab)) {
        fd_rows[[length(fd_rows) + 1L]] <- list(Factor = fdisp, Level = lv, N = as.integer(tab[[lv]]))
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
    v_names <- .format_coef_labels(names(final$vifs), amap$s2d, amap$safe_df, final$xlevels, style = "paren")
    mc_rows <- lapply(seq_along(final$vifs), function(k) {
      v <- unname(final$vifs[k])
      list(var = v_names[k], tolerance = 1 / v, VIF = v)
    })
    report$table("multicolliTable", "Multicollinearity Diagnostics", columns = list(
      jaspNg::jasp_col("var", "", type = "string"),
      jaspNg::jasp_col("tolerance", "Tolerance", type = "number"),
      jaspNg::jasp_col("VIF", "VIF", type = "number")
    ), rows = mc_rows)
  }

  # 5. Confusion Matrix & Performance Metrics
  met <- final$metrics
  if (isTRUE(opts$confusion_matrix)) {
    cm_mat <- met$confusion
    pct0 <- 100 * cm_mat[1L, 1L] / max(sum(cm_mat[1L, ]), 1)
    pct1 <- 100 * cm_mat[2L, 2L] / max(sum(cm_mat[2L, ]), 1)
    ovr <- 100 * (cm_mat[1L, 1L] + cm_mat[2L, 2L]) / max(sum(cm_mat), 1)
    report$table("confusionMatrix", "Confusion Matrix", columns = list(
      jaspNg::jasp_col("obs", "Observed", type = "string"),
      jaspNg::jasp_col("pred0", dep_lvls[1L], type = "int", overtitle = "Predicted"),
      jaspNg::jasp_col("pred1", dep_lvls[2L], type = "int", overtitle = "Predicted"),
      jaspNg::jasp_col("perCorrect", "% Correct", type = "number")
    ), rows = list(
      list(obs = dep_lvls[1L], pred0 = as.integer(cm_mat[1L, 1L]), pred1 = as.integer(cm_mat[1L, 2L]), perCorrect = pct0),
      list(obs = dep_lvls[2L], pred0 = as.integer(cm_mat[2L, 1L]), pred1 = as.integer(cm_mat[2L, 2L]), perCorrect = pct1),
      list(obs = "Overall % Correct", pred0 = NA_integer_, pred1 = NA_integer_, perCorrect = ovr)
    ))
  }

  pm_rows <- list()
  if (isTRUE(opts$accuracy)) pm_rows[[length(pm_rows) + 1L]] <- list(met = "Accuracy", val = met$accuracy)
  if (isTRUE(opts$auc)) pm_rows[[length(pm_rows) + 1L]] <- list(met = "AUC", val = met$auc)
  if (isTRUE(opts$sensitivity)) pm_rows[[length(pm_rows) + 1L]] <- list(met = "Sensitivity", val = met$sensitivity)
  if (isTRUE(opts$specificity)) pm_rows[[length(pm_rows) + 1L]] <- list(met = "Specificity", val = met$specificity)
  if (isTRUE(opts$precision)) pm_rows[[length(pm_rows) + 1L]] <- list(met = "Precision", val = met$precision)
  if (isTRUE(opts$f_measure)) pm_rows[[length(pm_rows) + 1L]] <- list(met = "F-measure", val = met$f_measure)
  if (isTRUE(opts$brier_score)) pm_rows[[length(pm_rows) + 1L]] <- list(met = "Brier score", val = met$brier)
  if (isTRUE(opts$h_measure)) pm_rows[[length(pm_rows) + 1L]] <- list(met = "H-measure", val = met$h_measure)
  if (length(pm_rows) > 0L) {
    report$table("performanceMetrics", "Performance Metrics", columns = list(
      jaspNg::jasp_col("met", "Metric", type = "string"),
      jaspNg::jasp_col("val", "Value", type = "number")
    ), rows = pm_rows)
  }

  # 6. Casewise Diagnostics
  if (isTRUE(opts$residual_casewise_diagnostic)) {
    r_use <- if (opts$residual_type == "pearson") final$rstandard_pear else final$rstandard_dev
    r_work <- tryCatch(as.numeric(stats::residuals(final$fit, type = "working")), error = function(e) rep(NA_real_, length(final$y01)))
    n_obs <- length(final$y01)
    mahal <- if (isTRUE(opts$mahalanobis)) {
      tryCatch({
        X_m <- stats::model.matrix(final$fit)
        if ("(Intercept)" %in% colnames(X_m)) X_m <- X_m[, setdiff(colnames(X_m), "(Intercept)"), drop = FALSE]
        if (ncol(X_m) >= 1L) stats::mahalanobis(X_m, colMeans(X_m), stats::cov(X_m)) else rep(NA_real_, n_obs)
      }, error = function(e) rep(NA_real_, n_obs))
    } else rep(NA_real_, n_obs)
    dfb_mat <- if (isTRUE(opts$dfbetas)) {
      tryCatch(stats::dfbetas(final$fit), error = function(e) NULL)
    } else NULL
    dfb_lbls <- if (!is.null(dfb_mat) && ncol(dfb_mat) > 0L) {
      .format_coef_labels(colnames(dfb_mat), amap$s2d, amap$safe_df, final$xlevels, style = "paren")
    } else character(0)

    idx_keep <- switch(
      opts$residual_casewise_diagnostic_type,
      outliersOutside = which(abs(r_use) > opts$residual_casewise_diagnostic_z_threshold),
      cooksDistance = which(final$cooks > opts$residual_casewise_diagnostic_cooks_distance_threshold),
      allCases = seq_len(n_obs)
    )
    cw_cols <- list(
      jaspNg::jasp_col("case", "Case Number", type = "int"),
      jaspNg::jasp_col("std_res", "Std. Residual", type = "number"),
      jaspNg::jasp_col("observed", dep_disp, type = "string"),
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
        std_res = r_use[idx],
        observed = dep_lvls[final$y01[idx] + 1L],
        predicted = final$fitted[idx],
        residual = r_work[idx],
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

  # 7. Plots (Vega-Lite v6) — include covariates, factors, and interactions
  res_vec <- if (opts$residual_type == "pearson") final$rstandard_pear else final$rstandard_dev
  res_lbl <- if (opts$residual_type == "pearson") "Std. Pearson Residuals" else "Std. Deviance Residuals"
  final_tvars <- unique(unlist(final$terms, recursive = TRUE, use.names = FALSE))
  main_preds <- intersect(unique(c(covs, facs)), final_tvars)

  if (isTRUE(opts$conditional_estimate_plot)) {
    z_ci <- stats::qnorm((1 + opts$conditional_estimate_plot_ci) / 2)
    linkinv <- final$fit$family$linkinv
    ci_lbl <- sprintf("%g%% CI", round(opts$conditional_estimate_plot_ci * 100))
    for (j in seq_along(main_preds)) {
      pv <- main_preds[j]
      cs <- amap$o2s[[pv]]
      pv_disp <- .col_disp(data, pv)
      if (pv %in% facs) {
        lvls_p <- jaspNg::jasp_factor_levels(amap$safe_df[[cs]], observed_only = TRUE)
        if (length(lvls_p) == 0L) next
        nd <- amap$safe_df[rep(1L, length(lvls_p)), , drop = FALSE]
        for (col_s in names(nd)) {
          if (is.numeric(amap$safe_df[[col_s]])) nd[[col_s]] <- mean(amap$safe_df[[col_s]], na.rm = TRUE)
          else if (is.factor(amap$safe_df[[col_s]])) nd[[col_s]] <- factor(levels(amap$safe_df[[col_s]])[1L], levels = levels(amap$safe_df[[col_s]]))
        }
        nd[[cs]] <- factor(lvls_p, levels = levels(amap$safe_df[[cs]]))
        pr <- stats::predict(final$fit, newdata = nd, type = "link", se.fit = TRUE)
        p <- jaspGraphsNg::jg_descriptives_interval(
          groups = lvls_p,
          estimates = linkinv(as.numeric(pr$fit)),
          ci_lower = linkinv(as.numeric(pr$fit - z_ci * pr$se.fit)),
          ci_upper = linkinv(as.numeric(pr$fit + z_ci * pr$se.fit)),
          group_label = pv_disp,
          value_label = paste0("P(", dep_disp, " = ", dep_lvls[2L], ")"),
          interval_label = ci_lbl,
          connect_groups = TRUE,
          width = 460L, height = 320L
        )
        report$plot(paste0("conditionalEstimatePlot_", j), paste0("Conditional Estimate: ", pv_disp), p, width = 460L, height = 320L)
      } else {
        gx <- seq(min(amap$safe_df[[cs]]), max(amap$safe_df[[cs]]), length.out = 60L)
        nd <- amap$safe_df[rep(1L, 60L), , drop = FALSE]
        for (col_s in names(nd)) {
          if (is.numeric(amap$safe_df[[col_s]])) nd[[col_s]] <- mean(amap$safe_df[[col_s]], na.rm = TRUE)
          else if (is.factor(amap$safe_df[[col_s]])) nd[[col_s]] <- factor(levels(amap$safe_df[[col_s]])[1L], levels = levels(amap$safe_df[[col_s]]))
        }
        nd[[cs]] <- gx
        pr <- stats::predict(final$fit, newdata = nd, type = "link", se.fit = TRUE)
        pred_df <- data.frame(
          x = gx,
          fit = linkinv(pr$fit),
          lo = linkinv(pr$fit - z_ci * pr$se.fit),
          hi = linkinv(pr$fit + z_ci * pr$se.fit)
        )
        p <- .plot_logistic_prob(
          x = amap$safe_df[[cs]], y01 = final$y01, pred_df = pred_df, row_ids = rids,
          x_label = pv_disp, y_label = paste0("P(", dep_disp, " = ", dep_lvls[2L], ")"),
          show_points = isTRUE(opts$conditional_estimate_plot_points), show_ci = TRUE
        )
        report$plot(paste0("conditionalEstimatePlot_", j), paste0("Conditional Estimate: ", pv_disp), p, width = 460L, height = 320L)
      }
    }
  }

  if (isTRUE(opts$residual_vs_fitted_plot)) {
    p <- .plot_diag_scatter(final$fitted, res_vec, row_ids = rids,
                            x_label = "Predicted Probability", y_label = res_lbl)
    if (!is.null(p)) report$plot("residualVsFittedPlot", "Residuals vs. Predicted", p, width = 460L, height = 320L)
  }
  if (isTRUE(opts$residual_vs_predictor_plot)) {
    for (j in seq_along(main_preds)) {
      pv <- main_preds[j]
      cs <- amap$o2s[[pv]]
      pv_disp <- .col_disp(data, pv)
      p <- if (pv %in% facs) {
        .plot_factor_residuals(amap$safe_df[[cs]], res_vec, row_ids = rids,
                               x_label = pv_disp, y_label = res_lbl)
      } else {
        .plot_diag_scatter(amap$safe_df[[cs]], res_vec, row_ids = rids,
                           x_label = pv_disp, y_label = res_lbl)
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
        cs <- amap$o2s[[pv]]
        pv_disp <- .col_disp(data, pv)
        ivp_idx <- ivp_idx + 1L
        if (pv %in% facs) {
          p <- .plot_factor_residuals(amap$safe_df[[cs]], y_val, row_ids = rids,
                                      x_label = pv_disp, y_label = y_lbl, add_hline = FALSE,
                                      width = 460L, height = 320L)
          if (!is.null(p)) report$plot(paste0("indepVsPredPlot_", ivp_idx), paste0(pv_disp, " vs. Predicted"), p, width = 460L, height = 320L)
        } else {
          p <- jaspGraphsNg::jg_scatter(amap$safe_df[[cs]], y_val, row_ids = rids,
                                        x_label = pv_disp, y_label = y_lbl,
                                        regression = TRUE, regression_type = reg_t, regression_ci = TRUE,
                                        width = 460L, height = 340L)
          if (!is.null(p)) report$plot(paste0("indepVsPredPlot_", ivp_idx), paste0(pv_disp, " vs. Predicted"), p, width = 460L, height = 340L)
        }
      } else {
        v_a <- term[1L]; v_b <- term[2L]
        fac_in <- term[term %in% facs]
        pairs_ab <- if (length(fac_in) == 1L && identical(fac_in[1L], v_a)) {
          list(c(v_b, v_a))
        } else if (length(fac_in) == 1L) {
          list(c(v_a, v_b))
        } else {
          list(c(v_a, v_b), c(v_b, v_a))
        }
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
              qs <- unique(stats::quantile(g_raw, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE))
              grp_fac <- if (length(qs) >= 2L) cut(g_raw, breaks = qs, include.lowest = TRUE) else factor(as.character(g_raw))
              grp_vec <- as.character(grp_fac)
              grp_ord <- levels(grp_fac)
              g_lbl <- paste0(g_disp, "_binned")
            } else {
              grp_vec <- as.character(g_raw)
              grp_ord <- as.character(sort(unique(g_raw)))
              g_lbl <- g_disp
            }
          }
          if (x_v %in% facs) {
            sub_df <- data.frame(
              xv = factor(as.character(amap$safe_df[[xs]]), levels = jaspNg::jasp_factor_levels(amap$safe_df[[xs]], observed_only = TRUE)),
              grp = factor(grp_vec, levels = grp_ord),
              y = y_val
            )
            sm <- .summary_se(sub_df, "y", c("xv", "grp"))
            if (nrow(sm) > 0L) {
              sm$estimate <- sm$mean; sm$lo <- sm$mean - sm$ci; sm$hi <- sm$mean + sm$ci
              p <- .plot_multi_interval(sm, x_col = "xv", grp_col = "grp",
                                        x_label = x_disp, y_label = y_lbl, grp_label = g_lbl,
                                        width = 460L, height = 320L)
              if (!is.null(p)) report$plot(paste0("indepVsPredPlot_", ivp_idx), paste0(x_disp, " * ", g_disp, " vs. Predicted"), p, width = 460L, height = 320L)
            }
          } else {
            p <- jaspGraphsNg::jg_scatter(
              x = as.numeric(amap$safe_df[[xs]]),
              y = y_val,
              row_ids = rids,
              groups = grp_vec,
              group_order = grp_ord,
              x_label = x_disp,
              y_label = y_lbl,
              group_label = g_lbl,
              regression = TRUE,
              regression_type = reg_t,
              regression_ci = FALSE,
              width = 460L, height = 340L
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
    prec <- vapply(cuts, function(c) {
      sel <- final$fitted >= c
      if (any(sel)) mean(final$y01[sel] == 1L) else 1
    }, numeric(1L))
    if (isTRUE(opts$roc_plot)) {
      p_roc <- .plot_roc_or_pr(fpr, tpr, cuts, x_label = "False Positive Rate (1 - Specificity)",
                               y_label = "True Positive Rate (Sensitivity)", add_diag = TRUE,
                               show_labels = isTRUE(opts$roc_plot_cutoff_label),
                               cutoff_step = opts$roc_plot_cutoff_step,
                               width = 420L, height = 340L)
      report$plot("rocPlot", "ROC Curve", p_roc, width = 420L, height = 340L)
    }
    if (isTRUE(opts$precision_recall_plot)) {
      p_pr <- .plot_roc_or_pr(tpr, prec, cuts, x_label = "Recall (Sensitivity)",
                              y_label = "Precision (PPV)", add_diag = FALSE,
                              show_labels = isTRUE(opts$precision_recall_plot_cutoff_label),
                              cutoff_step = opts$precision_recall_plot_cutoff_step,
                              width = 420L, height = 340L)
      report$plot("prPlot", "Precision-Recall Curve", p_pr, width = 420L, height = 340L)
    }
  }

  # 8. Export Residuals & Predictions
  if (isTRUE(opts$residuals_saved_to_data) && nzchar(trimws(opts$residuals_saved_to_data_column))) {
    res_save <- switch(
      opts$residuals_saved_to_data_type,
      raw = final$residuals_raw,
      standard = final$rstandard_dev,
      student = final$rstudent
    )
    report$output_column(
      key = "residualsSaved",
      name = trimws(opts$residuals_saved_to_data_column),
      values = as.numeric(res_save),
      target = data,
      column_type = "scale",
      row_ids = rids,
      description = paste0("Logistic regression residuals (", opts$residuals_saved_to_data_type, ")")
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
      description = "Logistic regression predicted probability"
    )
  }

  report
}
