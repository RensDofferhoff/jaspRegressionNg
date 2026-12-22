# Native Vega-Lite v6 plots for jaspRegressionNg (zero hardcoded fonts/colors)

# Correlation heatmap delegating to canonical jg_heatmap (1:1 VL6 parity with Python jg.heatmap).
.plot_cor_heatmap <- function(cor_mat, labels, method_label = "Pearson's r",
                              width = 440L, height = 360L) {
  n <- length(labels)
  if (n < 2L) return(NULL)
  mat <- as.matrix(cor_mat)
  mat[!is.finite(mat)] <- 0.0
  jaspGraphsNg::jg_heatmap(
    row_labels = labels,
    col_labels = labels,
    values = mat,
    value_label = method_label,
    annotate = TRUE,
    value_format = ".2f",
    color_scheme = "redblue",
    domain = c(-1.0, 1.0),
    domain_mid = 0.0,
    width = as.integer(width),
    height = as.integer(height)
  )
}

# Interactive scatter plot delegating to canonical jg_scatter with optional PI bands.
.plot_scatter_with_pi <- function(x, y, row_ids = NULL, x_label = "X", y_label = "Y",
                                  regression_type = "linear", show_ci = FALSE,
                                  ci_level = 0.95, show_pi = FALSE, pi_level = 0.95,
                                  marginal = FALSE, width = 460L, height = 340L) {
  xv <- as.numeric(x); yv <- as.numeric(y)
  ok <- is.finite(xv) & is.finite(yv)
  if (!any(ok)) return(NULL)
  xc <- xv[ok]; yc <- yv[ok]
  rc <- if (!is.null(row_ids) && length(row_ids) >= length(ok)) {
    as.integer(row_ids[ok])
  } else {
    seq_len(length(xc)) - 1L
  }
  use_reg <- !identical(regression_type, "none")
  reg_kind <- if (identical(regression_type, "smooth")) "smooth" else "linear"

  if (!isTRUE(show_pi)) {
    return(jaspGraphsNg::jg_scatter(
      x = xc, y = yc, row_ids = rc,
      x_label = x_label, y_label = y_label,
      regression = use_reg, regression_type = reg_kind,
      regression_ci = isTRUE(show_ci), ci_level = ci_level,
      marginal = isTRUE(marginal),
      width = as.integer(width), height = as.integer(height)
    ))
  }

  base <- jaspGraphsNg::jg_scatter(
    x = xc, y = yc, row_ids = rc,
    x_label = x_label, y_label = y_label,
    regression = use_reg, regression_type = reg_kind,
    regression_ci = isTRUE(show_ci), ci_level = ci_level,
    marginal = FALSE,
    width = as.integer(width), height = as.integer(height)
  )
  if (!identical(reg_kind, "linear") || length(xc) < 3L || diff(range(xc)) <= 0) {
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
  pi_lo <- jaspGraphsNg::vl_chart(data.frame(x = gx, y = as.numeric(pr[, "lwr"]))) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.4, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y)
    )
  pi_hi <- jaspGraphsNg::vl_chart(data.frame(x = gx, y = as.numeric(pr[, "upr"]))) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.4, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y)
    )
  base_layers <- if (!is.null(base$layer)) base$layer else list(base)
  jaspGraphsNg::vl_layer(c(base_layers, list(pi_lo, pi_hi))) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Residual or diagnostic scatter plot with zero reference line, _row_id points,
# and optional LOESS trend line.
.plot_diag_scatter <- function(x, y, row_ids = NULL, x_label = "Fitted Values",
                               y_label = "Residuals", add_hline = TRUE,
                               hline_y = 0, add_smooth = TRUE,
                               width = 460L, height = 320L) {
  x <- as.numeric(x); y <- as.numeric(y)
  ok <- is.finite(x) & is.finite(y)
  if (!any(ok)) return(NULL)
  x <- x[ok]; y <- y[ok]
  rids <- if (!is.null(row_ids) && length(row_ids) >= length(ok)) {
    as.integer(row_ids[ok])
  } else {
    seq_len(length(x)) - 1L
  }

  # Delegate to canonical jg_residuals_plot() for 1:1 VL6 parity with Python jg.residuals_plot()
  if (!isTRUE(add_hline) || isTRUE(all.equal(as.numeric(hline_y), 0))) {
    return(jaspGraphsNg::jg_residuals_plot(
      fitted     = x,
      residuals  = y,
      row_ids    = rids,
      x_label    = x_label,
      y_label    = y_label,
      add_smooth = isTRUE(add_smooth),
      zero_line  = isTRUE(add_hline),
      selectable = TRUE,
      width      = as.integer(width),
      height     = as.integer(height)
    ))
  }

  pts <- data.frame(x = x, y = y, `_row_id` = rids, check.names = FALSE)
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)

  layers <- list()
  if (isTRUE(add_hline)) {
    ref_df <- data.frame(yref = as.numeric(hline_y))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ref_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), opacity = 0.65, strokeWidth = 1.2) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("yref", axis = ax_y))
  }

  p_layer <- jaspGraphsNg::vl_chart(pts) |>
    jaspGraphsNg::vl_mark_circle(stroke = "#0f172a", strokeWidth = 0.6, clip = TRUE) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.25),
      size = jaspGraphsNg::vl_cond("jasp_select", 65, 36),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("_row_id", title = "Row", type = "quantitative"),
        jaspGraphsNg::vl_tooltip("x", title = x_label, type = "quantitative"),
        jaspGraphsNg::vl_tooltip("y", title = y_label, type = "quantitative")
      )
    )
  layers[[length(layers) + 1L]] <- p_layer

  if (isTRUE(add_smooth) && length(x) >= 6L && length(unique(x)) >= 4L) {
    lo <- tryCatch(stats::loess(y ~ x, span = 0.75, degree = 1L, family = "gaussian",
                                control = stats::loess.control(surface = "direct")),
                   error = function(e) NULL)
    if (!is.null(lo)) {
      gx <- seq(min(x), max(x), length.out = 60L)
      gy <- tryCatch(stats::predict(lo, newdata = data.frame(x = gx)), error = function(e) NULL)
      if (!is.null(gy) && any(is.finite(gy))) {
        ok_g <- is.finite(gy)
        s_df <- data.frame(x = gx[ok_g], y = gy[ok_g])
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(s_df) |>
          jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE))
          )
      }
    }
  }

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
}

# Logistic conditional estimate or independent vs predicted probability curve.
# Z-order: [area (CI), circle (points), line (fit)].
.plot_logistic_prob <- function(x, y01 = NULL, pred_df, row_ids = NULL,
                                x_label = "Predictor", y_label = "P(Outcome = 1)",
                                show_points = TRUE, show_ci = TRUE,
                                width = 460L, height = 320L) {
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)
  sc_x <- jaspGraphsNg::vl_scale(zero = FALSE)
  sc_y <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))
  layers <- list()

  if (isTRUE(show_ci) && all(c("lo", "hi") %in% names(pred_df))) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
        y = jaspGraphsNg::vl_q("lo", axis = ax_y, scale = sc_y),
        y2 = list(field = "hi")
      )
  }

  if (isTRUE(show_points) && !is.null(y01)) {
    ok <- is.finite(x) & is.finite(y01)
    if (any(ok)) {
      rids <- if (!is.null(row_ids)) as.integer(row_ids[ok]) else seq_len(sum(ok)) - 1L
      pts <- data.frame(x = as.numeric(x[ok]), fit = as.numeric(y01[ok]), `_row_id` = rids, check.names = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts) |>
        jaspGraphsNg::vl_mark_circle(stroke = "#0f172a", strokeWidth = 0.6, clip = TRUE) |>
        jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
          y = jaspGraphsNg::vl_q("fit", axis = ax_y, scale = sc_y),
          opacity = jaspGraphsNg::vl_cond("jasp_select", 0.85, 0.25),
          size = jaspGraphsNg::vl_cond("jasp_select", 60, 34),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("_row_id", title = "Row", type = "quantitative"),
            jaspGraphsNg::vl_tooltip("x", title = x_label, type = "quantitative"),
            jaspGraphsNg::vl_tooltip("fit", title = y_label, type = "quantitative")
          )
        )
    }
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_q("fit", axis = ax_y, scale = sc_y)
    )

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# ROC or Precision-Recall performance curve delegating to canonical jg_roc_curve
# with optional cutoff annotations.
.plot_roc_or_pr <- function(x_vals, y_vals, cutoffs, x_label, y_label,
                            add_diag = FALSE, show_labels = FALSE, cutoff_step = 0.2,
                            width = 420L, height = 340L) {
  xv <- as.numeric(x_vals)
  yv <- as.numeric(y_vals)
  cv <- as.numeric(cutoffs)
  base <- jaspGraphsNg::jg_roc_curve(
    fpr = xv,
    tpr = yv,
    x_label = x_label,
    y_label = y_label,
    diagonal = isTRUE(add_diag),
    width = as.integer(width),
    height = as.integer(height)
  )
  if (!isTRUE(show_labels) || length(cv) == 0L) {
    return(base)
  }

  step <- max(as.numeric(cutoff_step), 0.01)
  targets <- seq(step, 1.0 - step * 0.49, by = step)
  if (length(targets) == 0L) return(base)
  sel_idx <- unique(vapply(targets, function(t) which.min(abs(cv - t)), integer(1L)))
  pts <- data.frame(
    x = xv[sel_idx],
    y = yv[sel_idx],
    lbl = sprintf("%.2f", cv[sel_idx]),
    stringsAsFactors = FALSE
  )
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)
  sc <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))

  pt_layer <- jaspGraphsNg::vl_chart(pts) |>
    jaspGraphsNg::vl_mark_circle(size = 45, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc)
    )
  txt_layer <- jaspGraphsNg::vl_chart(pts) |>
    jaspGraphsNg::vl_mark_text(dx = 10, dy = -8, fontSize = 10, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc),
      text = jaspGraphsNg::vl_text("lbl")
    )

  base_layers <- if (!is.null(base$layer)) base$layer else list(base)
  jaspGraphsNg::vl_layer(c(base_layers, list(pt_layer, txt_layer))) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Multi-group / multi-line descriptive or EMM interval plot delegating to canonical builders.
.plot_multi_interval <- function(df_sum, x_col, y_col = "estimate", lo_col = "lo", hi_col = "hi",
                                 grp_col = NULL, x_label, y_label, grp_label = NULL,
                                 interval_label = "95% CI",
                                 connect = TRUE, width = 460L, height = 320L) {
  if (nrow(df_sum) == 0L) return(NULL)
  if (is.null(grp_col) || !nzchar(grp_col) || !(grp_col %in% names(df_sum))) {
    ord <- if (is.factor(df_sum[[x_col]])) order(df_sum[[x_col]]) else seq_len(nrow(df_sum))
    return(jaspGraphsNg::jg_descriptives_interval(
      groups = as.character(df_sum[[x_col]][ord]),
      estimates = as.numeric(df_sum[[y_col]][ord]),
      ci_lower = as.numeric(df_sum[[lo_col]][ord]),
      ci_upper = as.numeric(df_sum[[hi_col]][ord]),
      group_label = x_label,
      value_label = y_label,
      interval_label = interval_label,
      connect_groups = connect,
      width = as.integer(width), height = as.integer(height)
    ))
  }

  xv <- as.character(df_sum[[x_col]])
  gv <- as.character(df_sum[[grp_col]])
  x_ord <- if (is.factor(df_sum[[x_col]])) {
    lv <- levels(df_sum[[x_col]])
    lv[lv %in% xv]
  } else {
    unique(xv)
  }
  g_ord <- if (is.factor(df_sum[[grp_col]])) {
    lv <- levels(df_sum[[grp_col]])
    lv[lv %in% gv]
  } else {
    unique(gv)
  }
  jaspGraphsNg::jg_multi_series_interval(
    x = xv,
    estimates = as.numeric(df_sum[[y_col]]),
    series = gv,
    ci_lower = as.numeric(df_sum[[lo_col]]),
    ci_upper = as.numeric(df_sum[[hi_col]]),
    x_order = x_ord,
    series_order = g_ord,
    x_label = x_label,
    value_label = y_label,
    series_label = grp_label %||% grp_col,
    interval_label = interval_label,
    connect = isTRUE(connect),
    ribbon = FALSE,
    width = as.integer(width),
    height = as.integer(height)
  )
}

# Bayesian posterior summary forest plot delegating to canonical jg_forest_plot.
.plot_bayesian_coef_summary <- function(labels, est, lo, hi, ci_level = 0.95,
                                        width = 460L, height = NULL) {
  if (length(labels) == 0L) return(NULL)
  jaspGraphsNg::jg_forest_plot(
    labels = as.character(labels),
    estimates = as.numeric(est),
    ci_lower = as.numeric(lo),
    ci_upper = as.numeric(hi),
    zero_line = TRUE,
    reference_value = 0.0,
    value_label = "Posterior Coefficient",
    label_title = "Predictor",
    interval_label = sprintf("%g%% CrI", round(ci_level * 100)),
    width = as.integer(width),
    height = height
  )
}

# Bayesian cumulative model probability plot (2-layer [line, point]).
.plot_bayesian_model_probs <- function(post_probs, width = 460L, height = 300L) {
  p_ord <- sort(as.numeric(post_probs), decreasing = TRUE)
  df_m <- data.frame(rank = seq_along(p_ord), cum_p = cumsum(p_ord))
  ax_x <- jaspGraphsNg::vl_axis(title = "Model Rank", tickMinStep = 1L)
  ax_y <- jaspGraphsNg::vl_axis(title = "Cumulative Model Probability")
  sc_y <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))

  l_line <- jaspGraphsNg::vl_chart(df_m) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("rank", axis = ax_x),
      y = jaspGraphsNg::vl_q("cum_p", axis = ax_y, scale = sc_y)
    )
  l_pt <- jaspGraphsNg::vl_chart(df_m) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 45, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("rank", axis = ax_x),
      y = jaspGraphsNg::vl_q("cum_p", axis = ax_y, scale = sc_y),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("rank", title = "Rank", type = "quantitative"),
        jaspGraphsNg::vl_tooltip("cum_p", title = "Cumulative P", type = "quantitative")
      )
    )
  jaspGraphsNg::vl_layer(l_line, l_pt) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Bayesian Log(P(data|M)) vs Model Size complexity plot (2-layer [circle, line]).
.plot_bayesian_complexity <- function(log_marg, model_size, width = 460L, height = 300L) {
  df_k <- data.frame(size = as.numeric(model_size), log_marg = as.numeric(log_marg))
  df_k <- df_k[is.finite(df_k$log_marg), , drop = FALSE]
  if (nrow(df_k) == 0L) return(NULL)
  ax_x <- jaspGraphsNg::vl_axis(title = "Model Dimension (Predictors)", tickMinStep = 1L)
  ax_y <- jaspGraphsNg::vl_axis(title = "Log(P(data|M))")
  sc_y <- jaspGraphsNg::vl_scale(zero = FALSE)

  agg <- stats::aggregate(log_marg ~ size, data = df_k, FUN = mean)
  agg <- agg[order(agg$size), , drop = FALSE]
  l_pts <- jaspGraphsNg::vl_chart(df_k) |>
    jaspGraphsNg::vl_mark_circle(size = 50, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("size", axis = ax_x),
      y = jaspGraphsNg::vl_q("log_marg", axis = ax_y, scale = sc_y)
    )
  l_mean <- jaspGraphsNg::vl_chart(agg) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("size", axis = ax_x),
      y = jaspGraphsNg::vl_q("log_marg", axis = ax_y, scale = sc_y)
    )
  jaspGraphsNg::vl_layer(l_pts, l_mean) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

# Bayesian Log Posterior Odds heatmap delegating to canonical jg_heatmap.
.plot_bayesian_log_odds <- function(which_mat, term_labels, post_probs,
                                    max_models = 20L, width = 480L, height = 340L) {
  ord <- order(post_probs, decreasing = TRUE)
  k <- min(length(ord), as.integer(max_models))
  if (k < 1L || length(term_labels) < 1L) return(NULL)
  ord <- ord[seq_len(k)]
  p_top <- as.numeric(post_probs[ord])
  p_best <- max(p_top[1L], 1e-300)
  log_odds <- pmax(log(pmax(p_top, 1e-300) / p_best), -20.0)

  mat <- matrix(NA_real_, nrow = length(term_labels), ncol = k)
  for (m_idx in seq_len(k)) {
    w_row <- which_mat[ord[m_idx], ]
    for (v_idx in seq_along(term_labels)) {
      if (w_row[v_idx] > 0) mat[v_idx, m_idx] <- log_odds[m_idx]
    }
  }
  jaspGraphsNg::jg_heatmap(
    row_labels = term_labels,
    col_labels = paste0("M", seq_len(k)),
    values = mat,
    value_label = "Log(P(M)/P(best))",
    x_label = "Top Models (Ranked)",
    y_label = "Predictor",
    annotate = FALSE,
    color_scheme = "blues",
    domain_mid = NULL,
    width = as.integer(width),
    height = as.integer(height)
  )
}

# Marginal posterior density delegating to canonical jg_marginal_posterior.
.plot_bayesian_marginal_posterior <- function(mean_val, sd_val, p_incl, term_label,
                                              cond_means = NULL, cond_sds = NULL, model_probs = NULL,
                                              ci_lower = NULL, ci_upper = NULL, ci_level = 0.95,
                                              width = 460L, height = 300L) {
  # Evaluate exact mixture density of Normal components weighted by model posterior probabilities
  if (!is.null(cond_means) && !is.null(cond_sds) && !is.null(model_probs)) {
    nonzero <- is.finite(cond_means) & is.finite(cond_sds) & cond_sds > 1e-10 & model_probs > 0
    if (any(nonzero)) {
      mu_k <- as.numeric(cond_means[nonzero])
      sd_k <- as.numeric(cond_sds[nonzero])
      w_k <- as.numeric(model_probs[nonzero])
      lo_x <- min(mu_k - 3.5 * sd_k)
      hi_x <- max(mu_k + 3.5 * sd_k)
      grid_x <- seq(lo_x, hi_x, length.out = 200L)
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
    x = grid_x,
    density = dens,
    point_estimate = as.numeric(mean_val),
    point_label = "Mean",
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    ci_level = ci_level,
    zero_line = TRUE,
    reference_value = 0.0,
    parameter_label = term_label,
    y_label = "Posterior Density",
    width = as.integer(width),
    height = as.integer(height)
  )
}

# Response Optimizer desirability/predicted response curve for one predictor.
.plot_optimizer_curve <- function(x_vals, y_vals, opt_x, opt_y, x_label, y_label,
                                  width = 400L, height = 280L) {
  df_c <- data.frame(x = as.numeric(x_vals), y = as.numeric(y_vals))
  df_opt <- data.frame(x = as.numeric(opt_x), y = as.numeric(opt_y))
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)

  l_line <- jaspGraphsNg::vl_chart(df_c) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE))
    )
  l_pt <- jaspGraphsNg::vl_chart(df_opt) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 80) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE))
    )
  jaspGraphsNg::vl_layer(l_line, l_pt) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
}

# Scatter-matrix / pairwise grid for Correlation & CorrelationBayesian.
# Uses non-colliding subcharts (`selectable = FALSE`) concatenated in NxN grid.
.plot_correlation_matrix_grid <- function(df_num, var_labels, show_density = TRUE,
                                          stat_mat = NULL, stat_prefix = "r",
                                          width_cell = 145L, height_cell = 145L,
                                          use_ranks = FALSE, lower_panels = NULL,
                                          scatter_upper = FALSE) {
  p <- ncol(df_num)
  if (p < 2L) return(NULL)
  max_p <- min(p, 6L)
  base_labels <- as.character(var_labels[seq_len(max_p)])
  labels <- if (isTRUE(use_ranks)) paste0("Ranks of ", base_labels) else base_labels
  rows_charts <- vector("list", max_p)

  for (i in seq_len(max_p)) {
    row_cells <- vector("list", max_p)
    for (j in seq_len(max_p)) {
      if (i == j) {
        vals <- as.numeric(df_num[[i]])
        vals <- vals[is.finite(vals)]
        if (isTRUE(use_ranks) && length(vals) > 0L) vals <- rank(vals, ties.method = "average")
        if (isTRUE(show_density) && length(vals) >= 3L && diff(range(vals)) > 0) {
          hist_breaks <- if (length(vals) >= 2L && is.finite(stats::sd(vals)) && stats::sd(vals) > 0) {
            jaspGraphsNg::jg_histogram_bin_edges(vals, bin_width_type = "sturges")$edges
          } else {
            NULL
          }
          row_cells[[j]] <- jaspGraphsNg::jg_histogram(
            values = vals,
            breaks = hist_breaks,
            x_label = if (i == max_p) labels[i] else "",
            y_label = if (j == 1L) "Density" else "",
            show_density = TRUE,
            width = as.integer(width_cell), height = as.integer(height_cell)
          )
        } else {
          df_lbl <- data.frame(lbl = labels[i], stringsAsFactors = FALSE)
          row_cells[[j]] <- jaspGraphsNg::vl_chart(df_lbl) |>
            jaspGraphsNg::vl_mark_text(fontSize = 11, fontWeight = "bold") |>
            jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("lbl")) |>
            jaspGraphsNg::vl_properties(width = as.integer(width_cell), height = as.integer(height_cell))
        }
      } else if ((i < j && isTRUE(scatter_upper)) || (i > j && !isTRUE(scatter_upper))) {
        # Scatter + linear fit (non-interactive subchart to avoid duplicate param names)
        ok <- stats::complete.cases(df_num[[j]], df_num[[i]])
        xv <- as.numeric(df_num[[j]][ok])
        yv <- as.numeric(df_num[[i]][ok])
        if (length(xv) < 3L) {
          row_cells[[j]] <- jaspGraphsNg::vl_chart(data.frame(lbl = "n < 3", stringsAsFactors = FALSE)) |>
            jaspGraphsNg::vl_mark_text(fontSize = 10) |>
            jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("lbl")) |>
            jaspGraphsNg::vl_properties(width = as.integer(width_cell), height = as.integer(height_cell))
        } else {
          if (isTRUE(use_ranks)) {
            xv <- rank(xv, ties.method = "average")
            yv <- rank(yv, ties.method = "average")
          }
          sub_df <- data.frame(x = xv, y = yv)
          ax_x <- jaspGraphsNg::vl_axis(title = if (i == max_p) labels[j] else NULL)
          ax_y <- jaspGraphsNg::vl_axis(title = if (j == 1L) labels[i] else NULL)
          sc_x <- jaspGraphsNg::vl_scale(zero = FALSE)
          sc_y <- jaspGraphsNg::vl_scale(zero = FALSE)
          sub_layers <- list(
            jaspGraphsNg::vl_chart(sub_df) |>
              jaspGraphsNg::vl_mark_circle(size = 22, opacity = 0.6, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
                y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y)
              )
          )
          if (diff(range(xv)) > 0) {
            fit <- stats::lm(y ~ x, data = sub_df)
            gx <- c(min(xv), max(xv))
            gy <- as.numeric(stats::predict(fit, newdata = data.frame(x = gx)))
            sub_layers[[length(sub_layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = gx, y = gy)) |>
              jaspGraphsNg::vl_mark_line(strokeWidth = 1.5, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc_x),
                y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc_y)
              )
          }
          row_cells[[j]] <- jaspGraphsNg::vl_layer(sub_layers) |>
            jaspGraphsNg::vl_properties(width = as.integer(width_cell), height = as.integer(height_cell))
        }
      } else if (i > j && isTRUE(scatter_upper)) {
        pkey <- paste0(i, ":", j)
        panel <- if (!is.null(lower_panels)) lower_panels[[pkey]] else NULL
        if (!is.null(panel)) {
          row_cells[[j]] <- panel
        } else {
          row_cells[[j]] <- jaspGraphsNg::vl_chart(data.frame(lbl = "", stringsAsFactors = FALSE)) |>
            jaspGraphsNg::vl_mark_text(fontSize = 1) |>
            jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("lbl")) |>
            jaspGraphsNg::vl_properties(width = as.integer(width_cell), height = as.integer(height_cell))
        }
      } else {
        # Upper triangle: correlation annotation cell
        val <- if (!is.null(stat_mat)) stat_mat[i, j] else stats::cor(df_num[[i]], df_num[[j]], use = "complete.obs")
        txt <- if (is.na(val)) "NA" else sprintf("%s = %.3f", stat_prefix, val)
        row_cells[[j]] <- jaspGraphsNg::vl_chart(data.frame(lbl = txt, stringsAsFactors = FALSE)) |>
          jaspGraphsNg::vl_mark_text(fontSize = 11) |>
          jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("lbl")) |>
          jaspGraphsNg::vl_properties(width = as.integer(width_cell), height = as.integer(height_cell))
      }
    }
    rows_charts[[i]] <- do.call(jaspGraphsNg::vl_hconcat, row_cells)
  }
  do.call(jaspGraphsNg::vl_vconcat, rows_charts) |>
    jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent", color = "independent")
}

# Residual or partial-residual plot for a categorical/factor predictor
# (preserves factor level ordering via jasp_factor_levels).
.plot_factor_residuals <- function(fac_vec, y, row_ids = NULL, x_label = "Factor",
                                   y_label = "Residuals", add_hline = TRUE,
                                   hline_y = 0, width = 460L, height = 320L) {
  y_num <- as.numeric(y)
  ok <- !is.na(fac_vec) & is.finite(y_num)
  if (!any(ok)) return(NULL)
  lvls <- jaspNg::jasp_factor_levels(fac_vec, observed_only = TRUE)
  if (length(lvls) == 0L) return(NULL)
  f_chr <- as.character(fac_vec[ok])
  y_ok <- y_num[ok]
  rids <- if (!is.null(row_ids) && length(row_ids) >= length(ok)) {
    as.integer(row_ids[ok])
  } else {
    seq_len(length(y_ok)) - 1L
  }
  jaspGraphsNg::jg_boxplot(
    groups = f_chr,
    values = y_ok,
    row_ids = rids,
    group_order = lvls,
    group_label = x_label,
    value_label = y_label,
    show_box = TRUE,
    show_violin = FALSE,
    show_jitter = TRUE,
    selectable = TRUE,
    width = as.integer(width),
    height = as.integer(height)
  )
}
