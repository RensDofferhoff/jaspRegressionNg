# Native Vega-Lite v6 plots for jaspRegressionNg (zero hardcoded fonts/colors)

# Interactive scatter plot delegating to canonical jg_scatter with optional PI bands.
.plot_scatter_with_pi <- function(x, y, row_ids = NULL, x_label = "X", y_label = "Y",
                                  regression_type = "linear", show_ci = FALSE,
                                  ci_level = 0.95, show_pi = FALSE, pi_level = 0.95,
                                  marginal = FALSE, width = 460L, height = 340L) {
  xv <- as.numeric(x); yv <- as.numeric(y)
  ok <- is.finite(xv) & is.finite(yv)
  if (!any(ok)) return(NULL)
  xc <- xv[ok]; yc <- yv[ok]
  rc <- if (!is.null(row_ids) && length(row_ids) >= length(ok)) as.integer(row_ids[ok]) else seq_len(length(xc)) - 1L
  use_reg <- !identical(regression_type, "none")
  reg_kind <- if (identical(regression_type, "smooth")) "smooth" else "linear"

  base <- jaspGraphsNg::jg_scatter(
    x = xc, y = yc, row_ids = rc,
    x_label = x_label, y_label = y_label,
    regression = use_reg, regression_type = reg_kind,
    regression_ci = isTRUE(show_ci), ci_level = ci_level,
    marginal = isTRUE(marginal) && !isTRUE(show_pi),
    width = as.integer(width), height = as.integer(height)
  )
  if (!isTRUE(show_pi) || !identical(reg_kind, "linear") || length(xc) < 3L || diff(range(xc)) <= 0) {
    return(base)
  }
  fit <- stats::lm(y ~ x, data = data.frame(x = xc, y = yc))
  gx <- seq(min(xc), max(xc), length.out = 60L)
  pr <- tryCatch(
    stats::predict(fit, newdata = data.frame(x = gx), interval = "prediction", level = pi_level),
    error = function(e) NULL
  )
  if (is.null(pr)) return(base)

  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)
  sc_x <- jaspGraphsNg::vl_scale(zero = FALSE)
  sc_y <- jaspGraphsNg::vl_scale(zero = FALSE)
  pi_layers <- lapply(c("lwr", "upr"), function(col_nm) {
    jaspGraphsNg::vl_chart(data.frame(x = gx, y = as.numeric(pr[, col_nm]))) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.4, opacity = 0.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
        y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y)
      )
  })
  base_layers <- if (!is.null(base$layer)) base$layer else list(base)
  jaspGraphsNg::vl_layer(c(base_layers, pi_layers)) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Residual or diagnostic scatter plot delegating to canonical jg_residuals_plot().
.plot_diag_scatter <- function(x, y, row_ids = NULL, x_label = "Fitted Values",
                               y_label = "Residuals", add_hline = TRUE,
                               add_smooth = TRUE, width = 460L, height = 320L) {
  x <- as.numeric(x); y <- as.numeric(y)
  ok <- is.finite(x) & is.finite(y)
  if (!any(ok)) return(NULL)
  rids <- if (!is.null(row_ids) && length(row_ids) >= length(ok)) as.integer(row_ids[ok]) else seq_len(sum(ok)) - 1L
  jaspGraphsNg::jg_residuals_plot(
    fitted = x[ok],
    residuals = y[ok],
    row_ids = rids,
    x_label = x_label,
    y_label = y_label,
    add_smooth = isTRUE(add_smooth),
    zero_line = isTRUE(add_hline),
    selectable = TRUE,
    width = as.integer(width),
    height = as.integer(height)
  )
}

# Fitted prediction curve with optional CI band, selectable observed points, and dashed PI lines.
# Canonical z-order: [area (CI), circle (selectable points), line (fit), *(optional PI lines)].
.plot_pred_curve <- function(pred_df, x_obs = NULL, y_obs = NULL, row_ids = NULL,
                             x_label = "Predictor", y_label = "Predicted",
                             show_points = TRUE, show_ci = TRUE, y_domain = NULL,
                             pi_lo = NULL, pi_hi = NULL, width = 460L, height = 320L) {
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)
  sc_x <- jaspGraphsNg::vl_scale(zero = FALSE)
  sc_y <- if (!is.null(y_domain)) jaspGraphsNg::vl_scale(domain = y_domain) else jaspGraphsNg::vl_scale(zero = FALSE)
  layers <- list()

  if (isTRUE(show_ci) && all(c("lo", "hi") %in% names(pred_df)) && any(is.finite(pred_df$lo))) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
        y = jaspGraphsNg::vl_q("lo", axis = ax_y, scale = sc_y),
        y2 = jaspGraphsNg::vl_field("hi")
      )
  }

  if (isTRUE(show_points) && !is.null(x_obs) && !is.null(y_obs)) {
    ok <- is.finite(x_obs) & is.finite(y_obs)
    if (any(ok)) {
      rids <- if (!is.null(row_ids)) as.integer(row_ids[ok]) else seq_len(sum(ok)) - 1L
      pts <- data.frame(x = as.numeric(x_obs[ok]), y = as.numeric(y_obs[ok]), `_row_id` = rids, check.names = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts) |>
        jaspGraphsNg::vl_mark_circle(stroke = "#0f172a", strokeWidth = 0.6, clip = TRUE) |>
        jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
          y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y),
          opacity = jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.25),
          size = jaspGraphsNg::vl_cond("jasp_select", 65, 36),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("_row_id", title = "Row", type = "quantitative"),
            jaspGraphsNg::vl_tooltip("x", title = x_label, type = "quantitative"),
            jaspGraphsNg::vl_tooltip("y", title = y_label, type = "quantitative")
          )
        )
    }
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_q("fit", axis = ax_y, scale = sc_y),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x", title = x_label, type = "quantitative"),
        jaspGraphsNg::vl_tooltip("fit", title = y_label, type = "quantitative")
      )
    )

  for (pi_v in list(pi_lo, pi_hi)) {
    if (!is.null(pi_v)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = pred_df$x, y = as.numeric(pi_v))) |>
        jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.4, opacity = 0.75, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
          y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y)
        )
    }
  }

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ROC or Precision-Recall performance curve delegating to canonical jg_roc_curve
# with optional cutoff annotations.
.plot_roc_or_pr <- function(x_vals, y_vals, cutoffs, x_label, y_label,
                            add_diag = FALSE, show_labels = FALSE, cutoff_step = 0.2,
                            width = 420L, height = 340L) {
  xv <- as.numeric(x_vals); yv <- as.numeric(y_vals); cv <- as.numeric(cutoffs)
  base <- jaspGraphsNg::jg_roc_curve(
    fpr = xv, tpr = yv, x_label = x_label, y_label = y_label,
    diagonal = isTRUE(add_diag), width = as.integer(width), height = as.integer(height)
  )
  if (!isTRUE(show_labels) || length(cv) == 0L) return(base)

  step <- max(as.numeric(cutoff_step), 0.01)
  targets <- seq(step, 1.0 - step * 0.49, by = step)
  if (length(targets) == 0L) return(base)
  sel_idx <- unique(vapply(targets, function(t) which.min(abs(cv - t)), integer(1L)))
  pts <- data.frame(x = xv[sel_idx], y = yv[sel_idx], lbl = sprintf("%.2f", cv[sel_idx]), stringsAsFactors = FALSE)
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)
  sc <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))

  pt_layer <- jaspGraphsNg::vl_chart(pts) |>
    jaspGraphsNg::vl_mark_circle(size = 45, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc),
                            y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc))
  txt_layer <- jaspGraphsNg::vl_chart(pts) |>
    jaspGraphsNg::vl_mark_text(dx = 10, dy = -8, fontSize = 10, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc),
                            y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc),
                            text = jaspGraphsNg::vl_text("lbl"))

  base_layers <- if (!is.null(base$layer)) base$layer else list(base)
  jaspGraphsNg::vl_layer(c(base_layers, list(pt_layer, txt_layer))) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Multi-group / multi-line descriptive or EMM interval plot delegating to canonical builders.
.plot_multi_interval <- function(df_sum, x_col, y_col = "estimate", lo_col = "lo", hi_col = "hi",
                                 grp_col = NULL, x_label, y_label, grp_label = NULL,
                                 interval_label = "95% CI", connect = TRUE,
                                 width = 460L, height = 320L) {
  if (nrow(df_sum) == 0L) return(NULL)
  if (is.null(grp_col) || !nzchar(grp_col) || !(grp_col %in% names(df_sum))) {
    ord <- if (is.factor(df_sum[[x_col]])) order(df_sum[[x_col]]) else seq_len(nrow(df_sum))
    return(jaspGraphsNg::jg_descriptives_interval(
      groups = as.character(df_sum[[x_col]][ord]),
      estimates = as.numeric(df_sum[[y_col]][ord]),
      ci_lower = as.numeric(df_sum[[lo_col]][ord]),
      ci_upper = as.numeric(df_sum[[hi_col]][ord]),
      group_label = x_label, value_label = y_label, interval_label = interval_label,
      connect_groups = connect, width = as.integer(width), height = as.integer(height)
    ))
  }
  xv <- as.character(df_sum[[x_col]]); gv <- as.character(df_sum[[grp_col]])
  x_ord <- if (is.factor(df_sum[[x_col]])) levels(df_sum[[x_col]])[levels(df_sum[[x_col]]) %in% xv] else unique(xv)
  g_ord <- if (is.factor(df_sum[[grp_col]])) levels(df_sum[[grp_col]])[levels(df_sum[[grp_col]]) %in% gv] else unique(gv)
  jaspGraphsNg::jg_multi_series_interval(
    x = xv, estimates = as.numeric(df_sum[[y_col]]), series = gv,
    ci_lower = as.numeric(df_sum[[lo_col]]), ci_upper = as.numeric(df_sum[[hi_col]]),
    x_order = x_ord, series_order = g_ord,
    x_label = x_label, value_label = y_label, series_label = grp_label %||% grp_col,
    interval_label = interval_label, connect = isTRUE(connect), ribbon = FALSE,
    width = as.integer(width), height = as.integer(height)
  )
}

# Bayesian Log Posterior Odds heatmap delegating to canonical jg_heatmap.
.plot_bayesian_log_odds <- function(which_mat, term_labels, post_probs,
                                    max_models = 20L, width = 480L, height = 340L) {
  ord <- order(post_probs, decreasing = TRUE)
  k <- min(length(ord), as.integer(max_models))
  if (k < 1L || length(term_labels) < 1L) return(NULL)
  ord <- ord[seq_len(k)]
  p_top <- as.numeric(post_probs[ord])
  log_odds <- pmax(log(pmax(p_top, 1e-300) / max(p_top[1L], 1e-300)), -20.0)
  mat <- matrix(NA_real_, nrow = length(term_labels), ncol = k)
  for (m_idx in seq_len(k)) {
    inc <- which(which_mat[ord[m_idx], seq_along(term_labels)] > 0)
    if (length(inc) > 0L) mat[inc, m_idx] <- log_odds[m_idx]
  }
  jaspGraphsNg::jg_heatmap(
    row_labels = term_labels, col_labels = paste0("M", seq_len(k)), values = mat,
    value_label = "Log(P(M)/P(best))", x_label = "Top Models (Ranked)", y_label = "Predictor",
    annotate = FALSE, color_scheme = "blues", domain_mid = NULL,
    width = as.integer(width), height = as.integer(height)
  )
}

# Marginal posterior density delegating to canonical jg_marginal_posterior.
.plot_bayesian_marginal_posterior <- function(mean_val, sd_val, p_incl, term_label,
                                              cond_means = NULL, cond_sds = NULL, model_probs = NULL,
                                              ci_lower = NULL, ci_upper = NULL, ci_level = 0.95,
                                              width = 460L, height = 300L) {
  if (!is.null(cond_means) && !is.null(cond_sds) && !is.null(model_probs)) {
    nonzero <- is.finite(cond_means) & is.finite(cond_sds) & cond_sds > 1e-10 & model_probs > 0
    if (any(nonzero)) {
      mu_k <- as.numeric(cond_means[nonzero]); sd_k <- as.numeric(cond_sds[nonzero])
      w_k <- as.numeric(model_probs[nonzero])
      grid_x <- seq(min(mu_k - 3.5 * sd_k), max(mu_k + 3.5 * sd_k), length.out = 200L)
      dens <- vapply(grid_x, function(gx) sum(w_k * stats::dnorm(gx, mu_k, sd_k)), numeric(1L))
    } else {
      sd_use <- max(as.numeric(sd_val), 1e-4)
      grid_x <- seq(mean_val - 3.5 * sd_use, mean_val + 3.5 * sd_use, length.out = 200L)
      dens <- rep(0.0, 200L)
    }
  } else {
    sd_use <- max(as.numeric(sd_val), 1e-4)
    grid_x <- seq(mean_val - 3.5 * sd_use, mean_val + 3.5 * sd_use, length.out = 200L)
    dens <- p_incl * stats::dnorm(grid_x, mean_val, sd_use)
  }

  jaspGraphsNg::jg_marginal_posterior(
    x = grid_x, density = dens, point_estimate = as.numeric(mean_val), point_label = "Mean",
    ci_lower = ci_lower, ci_upper = ci_upper, ci_level = ci_level,
    zero_line = TRUE, reference_value = 0.0, parameter_label = term_label,
    y_label = "Posterior Density", width = as.integer(width), height = as.integer(height)
  )
}

# Cumulative model probabilities over BAS Model Search Order (padded y-domain avoids dot clipping).
.plot_bayesian_model_probs <- function(post_probs, width = 460L, height = 300L) {
  pp <- as.numeric(post_probs)
  n_m <- length(pp)
  if (n_m == 0L) return(NULL)
  df_m <- data.frame(
    order = seq_len(n_m),
    cum_p = cumsum(pp),
    stringsAsFactors = FALSE
  )
  x_sc <- if (n_m <= 1L) {
    jaspGraphsNg::vl_scale(domain = c(0.5, 1.5), zero = FALSE, nice = FALSE)
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE, nice = FALSE, padding = 12)
  }
  x_enc <- jaspGraphsNg::vl_q(
    "order",
    title = "Model Search Order",
    axis = jaspGraphsNg::vl_axis(tickMinStep = 1L),
    scale = x_sc
  )
  y_enc <- jaspGraphsNg::vl_q(
    "cum_p",
    title = "Cumulative Probability",
    axis = jaspGraphsNg::vl_axis(values = c(0.0, 0.25, 0.5, 0.75, 1.0), format = ".2f"),
    scale = jaspGraphsNg::vl_scale(domain = c(-0.05, 1.05), nice = FALSE)
  )
  line_layer <- jaspGraphsNg::vl_chart(df_m) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, interpolate = "monotone", clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("order"))
  pt_layer <- jaspGraphsNg::vl_chart(df_m) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 55, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc,
      y = y_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("order:Q", format = "d", title = "Model Search Order"),
        jaspGraphsNg::vl_tooltip("cum_p:Q", format = ".4f", title = "Cumulative Probability")
      )
    )
  jaspGraphsNg::vl_layer(line_layer, pt_layer) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Residual or partial-residual plot for a categorical/factor predictor
# (preserves factor level ordering via jasp_factor_levels).
.plot_factor_residuals <- function(fac_vec, y, row_ids = NULL, x_label = "Factor",
                                   y_label = "Residuals", width = 460L, height = 320L) {
  y_num <- as.numeric(y)
  ok <- !is.na(fac_vec) & is.finite(y_num)
  if (!any(ok)) return(NULL)
  lvls <- jaspNg::jasp_factor_levels(fac_vec, observed_only = TRUE)
  if (length(lvls) == 0L) return(NULL)
  rids <- if (!is.null(row_ids) && length(row_ids) >= length(ok)) as.integer(row_ids[ok]) else seq_len(sum(ok)) - 1L
  jaspGraphsNg::jg_boxplot(
    groups = as.character(fac_vec[ok]), values = y_num[ok], row_ids = rids,
    group_order = lvls, group_label = x_label, value_label = y_label,
    show_box = TRUE, show_violin = FALSE, show_jitter = TRUE, selectable = TRUE,
    width = as.integer(width), height = as.integer(height)
  )
}
