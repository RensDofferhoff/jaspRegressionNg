# Native Vega-Lite v6 plots for jaspRegressionNg (zero hardcoded fonts/colors)

# Correlation heatmap (rect + numeric label layers with shared axis titles).
.plot_cor_heatmap <- function(cor_mat, labels, method_label = "Pearson's r",
                              width = 460L, height = 400L) {
  n <- length(labels)
  if (n < 2L) return(NULL)
  rows_list <- list()
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      v <- cor_mat[i, j]
      rows_list[[length(rows_list) + 1L]] <- list(
        var_x = labels[j],
        var_y = labels[i],
        r = if (is.na(v)) NULL else round(as.numeric(v), 6L),
        r_txt = if (is.na(v)) "" else sprintf("%.2f", as.numeric(v))
      )
    }
  }
  df_hm <- do.call(rbind, lapply(rows_list, as.data.frame, stringsAsFactors = FALSE))
  df_hm$var_x <- factor(df_hm$var_x, levels = labels)
  df_hm$var_y <- factor(df_hm$var_y, levels = rev(labels))

  ax_x <- jaspGraphsNg::vl_axis(title = NULL, labelAngle = -35)
  ax_y <- jaspGraphsNg::vl_axis(title = NULL)
  sc_x <- jaspGraphsNg::vl_scale(domain = as.list(labels))
  sc_y <- jaspGraphsNg::vl_scale(domain = as.list(rev(labels)))

  l_rect <- jaspGraphsNg::vl_chart(df_hm) |>
    jaspGraphsNg::vl_mark_rect() |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_n("var_x", axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_n("var_y", axis = ax_y, scale = sc_y),
      color = jaspGraphsNg::vl_q(
        "r",
        scale = jaspGraphsNg::vl_scale(scheme = "redblue", domain = c(-1, 1)),
        legend = jaspGraphsNg::vl_legend(title = method_label)
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("var_y", title = "Row", type = "nominal"),
        jaspGraphsNg::vl_tooltip("var_x", title = "Column", type = "nominal"),
        jaspGraphsNg::vl_tooltip("r", title = method_label, type = "quantitative")
      )
    )

  l_text <- jaspGraphsNg::vl_chart(df_hm) |>
    jaspGraphsNg::vl_mark_text(fontSize = 11) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_n("var_x", axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_n("var_y", axis = ax_y, scale = sc_y),
      text = jaspGraphsNg::vl_text("r_txt")
    )

  jaspGraphsNg::vl_layer(l_rect, l_text) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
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

  pts <- data.frame(x = x, y = y, `_row_id` = rids, check.names = FALSE)
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)

  layers <- list()
  if (isTRUE(add_hline)) {
    ref_df <- data.frame(yref = as.numeric(hline_y))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ref_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.6) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("yref", axis = ax_y))
  }

  p_layer <- jaspGraphsNg::vl_chart(pts) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 38, opacity = 0.75) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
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
          jaspGraphsNg::vl_mark_line(strokeWidth = 2) |>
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
.plot_logistic_prob <- function(x, y01 = NULL, pred_df, row_ids = NULL,
                                x_label = "Predictor", y_label = "P(Outcome = 1)",
                                show_points = TRUE, show_ci = TRUE,
                                width = 460L, height = 320L) {
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)
  layers <- list()

  if (isTRUE(show_ci) && all(c("lo", "hi") %in% names(pred_df))) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.25) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("lo", axis = ax_y),
        y2 = list(field = "hi")
      )
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.2) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y = jaspGraphsNg::vl_q("fit", axis = ax_y)
    )

  if (isTRUE(show_points) && !is.null(y01)) {
    ok <- is.finite(x) & is.finite(y01)
    if (any(ok)) {
      rids <- if (!is.null(row_ids)) as.integer(row_ids[ok]) else seq_len(sum(ok)) - 1L
      pts <- data.frame(x = as.numeric(x[ok]), y = as.numeric(y01[ok]), `_row_id` = rids, check.names = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 32, opacity = 0.55) |>
        jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points()) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y = jaspGraphsNg::vl_q("y", axis = ax_y),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("_row_id", title = "Row", type = "quantitative"),
            jaspGraphsNg::vl_tooltip("x", title = x_label, type = "quantitative"),
            jaspGraphsNg::vl_tooltip("y", title = y_label, type = "quantitative")
          )
        )
    }
  }

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
}

# ROC or Precision-Recall performance curve with optional cutoff annotations.
.plot_roc_or_pr <- function(x_vals, y_vals, cutoffs, x_label, y_label,
                            add_diag = FALSE, show_labels = FALSE, cutoff_step = 0.2,
                            width = 440L, height = 340L) {
  df_curve <- data.frame(x = as.numeric(x_vals), y = as.numeric(y_vals), cutoff = as.numeric(cutoffs))
  df_curve <- df_curve[order(df_curve$x, df_curve$y), , drop = FALSE]
  df_curve$cutoff_lbl <- sprintf("%.2f", df_curve$cutoff)
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)
  sc <- jaspGraphsNg::vl_scale(domain = c(0, 1))

  layers <- list()
  if (isTRUE(add_diag)) {
    diag_df <- data.frame(x = c(0, 1), y = c(0, 1))
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(diag_df) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), opacity = 0.5) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc),
        y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc)
      )
  }

  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_curve) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.2) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc),
      y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc),
      order = jaspGraphsNg::vl_q("cutoff", sort = "descending")
    )

  if (isTRUE(show_labels)) {
    targets <- seq(cutoff_step, 1 - cutoff_step / 2, by = cutoff_step)
    sel_idx <- unique(vapply(targets, function(t) which.min(abs(df_curve$cutoff - t)), integer(1L)))
    pts <- df_curve[sel_idx, , drop = FALSE]
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 45) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc),
        y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc)
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts) |>
      jaspGraphsNg::vl_mark_text(dx = 10, dy = -8, fontSize = 10) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = sc),
        y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = sc),
        text = jaspGraphsNg::vl_text("cutoff_lbl")
      )
  }

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
}

# Multi-group / multi-line descriptive or EMM interval plot (shared legend & scale).
.plot_multi_interval <- function(df_sum, x_col, y_col = "estimate", lo_col = "lo", hi_col = "hi",
                                 grp_col = NULL, x_label, y_label, grp_label = NULL,
                                 connect = TRUE, width = 460L, height = 320L) {
  if (nrow(df_sum) == 0L) return(NULL)
  if (is.null(grp_col) || !nzchar(grp_col) || !(grp_col %in% names(df_sum))) {
    return(jaspGraphsNg::jg_descriptives_interval(
      groups = as.character(df_sum[[x_col]]),
      estimates = as.numeric(df_sum[[y_col]]),
      ci_lower = as.numeric(df_sum[[lo_col]]),
      ci_upper = as.numeric(df_sum[[hi_col]]),
      group_label = x_label,
      value_label = y_label,
      connect_groups = connect,
      width = width, height = height
    ))
  }

  df_p <- data.frame(
    xv = as.character(df_sum[[x_col]]),
    est = as.numeric(df_sum[[y_col]]),
    lo = as.numeric(df_sum[[lo_col]]),
    hi = as.numeric(df_sum[[hi_col]]),
    grp = as.character(df_sum[[grp_col]]),
    stringsAsFactors = FALSE
  )
  x_ord <- if (is.factor(df_sum[[x_col]])) {
    lv <- levels(df_sum[[x_col]])
    lv[lv %in% df_p$xv]
  } else {
    unique(df_p$xv)
  }
  g_ord <- if (is.factor(df_sum[[grp_col]])) {
    lv <- levels(df_sum[[grp_col]])
    lv[lv %in% df_p$grp]
  } else {
    unique(df_p$grp)
  }
  ax_x <- jaspGraphsNg::vl_axis(title = x_label)
  ax_y <- jaspGraphsNg::vl_axis(title = y_label)
  sc_x <- jaspGraphsNg::vl_scale(domain = as.list(x_ord))
  sc_g <- jaspGraphsNg::vl_scale(domain = as.list(g_ord))
  leg <- jaspGraphsNg::vl_legend(title = grp_label %||% grp_col)

  l_err <- jaspGraphsNg::vl_chart(df_p) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_n("xv", axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_q("lo", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y2 = list(field = "hi"),
      color = jaspGraphsNg::vl_n("grp", legend = leg, scale = sc_g)
    )
  l_pt <- jaspGraphsNg::vl_chart(df_p) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 65) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_n("xv", axis = ax_x, scale = sc_x),
      y = jaspGraphsNg::vl_q("est", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      color = jaspGraphsNg::vl_n("grp", legend = leg, scale = sc_g)
    )

  layers <- list(l_err)
  if (isTRUE(connect)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_p) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_n("xv", axis = ax_x, scale = sc_x),
        y = jaspGraphsNg::vl_q("est", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        color = jaspGraphsNg::vl_n("grp", legend = leg, scale = sc_g)
      )
  }
  layers[[length(layers) + 1L]] <- l_pt

  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = width, height = height)
}

# Bayesian posterior summary forest / errorbar plot of coefficients.
.plot_bayesian_coef_summary <- function(labels, est, lo, hi, ci_level = 0.95,
                                        width = 480L, height = 320L) {
  if (length(labels) == 0L) return(NULL)
  df_c <- data.frame(
    term = as.character(labels),
    est = as.numeric(est),
    lo = as.numeric(lo),
    hi = as.numeric(hi),
    stringsAsFactors = FALSE
  )
  ax_x <- jaspGraphsNg::vl_axis(title = sprintf("Posterior Mean (%g%% CI)", round(ci_level * 100)))
  ax_y <- jaspGraphsNg::vl_axis(title = "Predictor")
  sc_y <- jaspGraphsNg::vl_scale(domain = as.list(as.character(labels)))

  l_zero <- jaspGraphsNg::vl_chart(data.frame(x0 = 0)) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.6) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x0", axis = ax_x))

  l_ci <- jaspGraphsNg::vl_chart(df_c) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2) |>
    jaspGraphsNg::vl_encode(
      y = jaspGraphsNg::vl_n("term", axis = ax_y, scale = sc_y),
      x = jaspGraphsNg::vl_q("lo", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      x2 = list(field = "hi")
    )

  l_pt <- jaspGraphsNg::vl_chart(df_c) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 70) |>
    jaspGraphsNg::vl_encode(
      y = jaspGraphsNg::vl_n("term", axis = ax_y, scale = sc_y),
      x = jaspGraphsNg::vl_q("est", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("term", title = "Coefficient", type = "nominal"),
        jaspGraphsNg::vl_tooltip("est", title = "Mean", type = "quantitative"),
        jaspGraphsNg::vl_tooltip("lo", title = "Lower CrI", type = "quantitative"),
        jaspGraphsNg::vl_tooltip("hi", title = "Upper CrI", type = "quantitative")
      )
    )

  jaspGraphsNg::vl_layer(l_zero, l_ci, l_pt) |>
    jaspGraphsNg::vl_properties(width = width, height = max(240L, min(520L, 40L * length(labels) + 80L)))
}

# Bayesian cumulative model probability plot.
.plot_bayesian_model_probs <- function(post_probs, width = 460L, height = 300L) {
  p_ord <- sort(as.numeric(post_probs), decreasing = TRUE)
  df_m <- data.frame(model_rank = seq_along(p_ord), cum_prob = cumsum(p_ord))
  jaspGraphsNg::vl_chart(df_m) |>
    jaspGraphsNg::vl_mark_line(point = TRUE, strokeWidth = 2) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("model_rank", axis = jaspGraphsNg::vl_axis(title = "Model Rank")),
      y = jaspGraphsNg::vl_q("cum_prob", axis = jaspGraphsNg::vl_axis(title = "Cumulative Model Probability"),
                             scale = jaspGraphsNg::vl_scale(domain = c(0, 1)))
    ) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
}

# Bayesian Log(P(data|M)) vs Model Size complexity plot.
.plot_bayesian_complexity <- function(log_marg, model_size, width = 460L, height = 300L) {
  df_k <- data.frame(size = as.numeric(model_size), log_marg = as.numeric(log_marg))
  df_k <- df_k[is.finite(df_k$log_marg), , drop = FALSE]
  if (nrow(df_k) == 0L) return(NULL)
  ax_x <- jaspGraphsNg::vl_axis(title = "Model Size (Predictors)")
  ax_y <- jaspGraphsNg::vl_axis(title = "Log Marginal Likelihood")

  agg <- stats::aggregate(log_marg ~ size, data = df_k, FUN = mean)
  l_pts <- jaspGraphsNg::vl_chart(df_k) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 45, opacity = 0.65) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("size", axis = ax_x),
      y = jaspGraphsNg::vl_q("log_marg", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE))
    )
  l_mean <- jaspGraphsNg::vl_chart(agg) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("size", axis = ax_x),
      y = jaspGraphsNg::vl_q("log_marg", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE))
    )
  jaspGraphsNg::vl_layer(l_pts, l_mean) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
}

# Bayesian Log Posterior Odds heatmap across top models.
.plot_bayesian_log_odds <- function(which_mat, term_labels, post_probs,
                                    max_models = 20L, width = 480L, height = 340L) {
  ord <- order(post_probs, decreasing = TRUE)
  k <- min(length(ord), as.integer(max_models))
  ord <- ord[seq_len(k)]
  p_top <- post_probs[ord]
  log_odds <- log(pmax(p_top, 1e-12) / max(pmax(p_top[1L], 1e-12), 1e-12))

  rows <- list()
  for (m_idx in seq_len(k)) {
    w_row <- which_mat[ord[m_idx], ]
    for (v_idx in seq_along(term_labels)) {
      rows[[length(rows) + 1L]] <- list(
        model = paste0("M", m_idx),
        term = term_labels[v_idx],
        val = if (w_row[v_idx] > 0) log_odds[m_idx] else NA_real_,
        status = if (w_row[v_idx] > 0) "Included" else "Excluded"
      )
    }
  }
  df_h <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  df_h_in <- df_h[!is.na(df_h$val), , drop = FALSE]
  df_h_out <- df_h[is.na(df_h$val), , drop = FALSE]

  ax_x <- jaspGraphsNg::vl_axis(title = "Top Models (Ranked)")
  ax_y <- jaspGraphsNg::vl_axis(title = "Predictor")
  sc_x <- jaspGraphsNg::vl_scale(domain = as.list(paste0("M", seq_len(k))))
  sc_y <- jaspGraphsNg::vl_scale(domain = as.list(rev(term_labels)))

  layers <- list()
  if (nrow(df_h_out) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_h_out) |>
      jaspGraphsNg::vl_mark_rect(opacity = 0.08) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_n("model", axis = ax_x, scale = sc_x),
        y = jaspGraphsNg::vl_n("term", axis = ax_y, scale = sc_y)
      )
  }
  if (nrow(df_h_in) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_h_in) |>
      jaspGraphsNg::vl_mark_rect() |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_n("model", axis = ax_x, scale = sc_x),
        y = jaspGraphsNg::vl_n("term", axis = ax_y, scale = sc_y),
        color = jaspGraphsNg::vl_q(
          "val",
          scale = jaspGraphsNg::vl_scale(scheme = "blues", reverse = TRUE),
          legend = jaspGraphsNg::vl_legend(title = "Log Odds vs Best")
        )
      )
  }
  do.call(jaspGraphsNg::vl_layer, layers) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
}

# Marginal posterior spike-and-slab curve for a single Bayesian regression coefficient.
.plot_bayesian_marginal_posterior <- function(mean_val, sd_val, p_incl, term_label,
                                              cond_means = NULL, cond_sds = NULL, model_probs = NULL,
                                              width = 420L, height = 280L) {
  # Evaluate mixture density of Normal components weighted by model posterior probabilities
  if (!is.null(cond_means) && !is.null(cond_sds) && !is.null(model_probs)) {
    nonzero <- cond_sds > 1e-10 & model_probs > 0
    if (any(nonzero)) {
      mu_k <- cond_means[nonzero]
      sd_k <- cond_sds[nonzero]
      w_k <- model_probs[nonzero]
      lo_x <- min(mu_k - 3.5 * sd_k)
      hi_x <- max(mu_k + 3.5 * sd_k)
      grid_x <- seq(lo_x, hi_x, length.out = 200L)
      dens <- vapply(grid_x, function(gx) sum(w_k * stats::dnorm(gx, mu_k, sd_k)), numeric(1L))
    } else {
      grid_x <- seq(mean_val - 1, mean_val + 1, length.out = 100L)
      dens <- rep(0, 100L)
    }
  } else {
    sd_use <- max(sd_val, 1e-4)
    grid_x <- seq(mean_val - 3.5 * sd_use, mean_val + 3.5 * sd_use, length.out = 200L)
    dens <- p_incl * stats::dnorm(grid_x, mean_val, sd_use)
  }

  max_d <- max(dens, 1e-6)
  p_excl <- max(0, min(1, 1 - p_incl))
  spike_h <- p_excl * max_d * 1.1
  ax_x <- jaspGraphsNg::vl_axis(title = paste0("Coefficient: ", term_label))
  ax_y <- jaspGraphsNg::vl_axis(title = "Posterior Density")

  df_dens <- data.frame(x = grid_x, y = dens)
  df_spike <- data.frame(x = 0, y0 = 0, y1 = spike_h)

  l_area <- jaspGraphsNg::vl_chart(df_dens) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.25) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", axis = ax_x), y = jaspGraphsNg::vl_q("y", axis = ax_y))
  l_line <- jaspGraphsNg::vl_chart(df_dens) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2) |>
    jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", axis = ax_x), y = jaspGraphsNg::vl_q("y", axis = ax_y))
  l_spike <- jaspGraphsNg::vl_chart(df_spike) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.5) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", axis = ax_x),
      y = jaspGraphsNg::vl_q("y0", axis = ax_y),
      y2 = list(field = "y1")
    )

  jaspGraphsNg::vl_layer(l_area, l_line, l_spike) |>
    jaspGraphsNg::vl_properties(width = width, height = height)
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
                                          width_cell = 150L, height_cell = 140L) {
  p <- ncol(df_num)
  if (p < 2L) return(NULL)
  max_p <- min(p, 6L)
  rows_charts <- vector("list", max_p)

  for (i in seq_len(max_p)) {
    row_cells <- vector("list", max_p)
    for (j in seq_len(max_p)) {
      if (i == j) {
        if (isTRUE(show_density)) {
          row_cells[[j]] <- jaspGraphsNg::jg_histogram(
            values = df_num[[i]],
            x_label = var_labels[i],
            show_density = TRUE,
            width = width_cell, height = height_cell
          )
        } else {
          df_lbl <- data.frame(lbl = var_labels[i], x = 0, y = 0)
          row_cells[[j]] <- jaspGraphsNg::vl_chart(df_lbl) |>
            jaspGraphsNg::vl_mark_text(fontSize = 12, fontWeight = "bold") |>
            jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("lbl")) |>
            jaspGraphsNg::vl_properties(width = width_cell, height = height_cell)
        }
      } else if (i > j) {
        # Lower triangle: scatter + linear fit (non-interactive subchart to avoid duplicate param names)
        ok <- stats::complete.cases(df_num[[j]], df_num[[i]])
        sub_df <- data.frame(x = df_num[[j]][ok], y = df_num[[i]][ok])
        ax_x <- jaspGraphsNg::vl_axis(title = if (i == max_p) var_labels[j] else NULL)
        ax_y <- jaspGraphsNg::vl_axis(title = if (j == 1L) var_labels[i] else NULL)
        l_pts <- jaspGraphsNg::vl_chart(sub_df) |>
          jaspGraphsNg::vl_mark_point(filled = TRUE, size = 20, opacity = 0.6) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE))
          )
        if (nrow(sub_df) >= 3L) {
          fit <- stats::lm(y ~ x, data = sub_df)
          gx <- seq(min(sub_df$x), max(sub_df$x), length.out = 25L)
          gy <- stats::predict(fit, newdata = data.frame(x = gx))
          l_ln <- jaspGraphsNg::vl_chart(data.frame(x = gx, y = gy)) |>
            jaspGraphsNg::vl_mark_line(strokeWidth = 1.5) |>
            jaspGraphsNg::vl_encode(
              x = jaspGraphsNg::vl_q("x", axis = ax_x, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
              y = jaspGraphsNg::vl_q("y", axis = ax_y, scale = jaspGraphsNg::vl_scale(zero = FALSE))
            )
          row_cells[[j]] <- jaspGraphsNg::vl_layer(l_pts, l_ln) |>
            jaspGraphsNg::vl_properties(width = width_cell, height = height_cell)
        } else {
          row_cells[[j]] <- l_pts |> jaspGraphsNg::vl_properties(width = width_cell, height = height_cell)
        }
      } else {
        # Upper triangle: correlation / BF annotation cell
        val <- if (!is.null(stat_mat)) stat_mat[i, j] else stats::cor(df_num[[i]], df_num[[j]], use = "complete.obs")
        txt <- if (is.na(val)) "NA" else sprintf("%s = %.3f", stat_prefix, val)
        row_cells[[j]] <- jaspGraphsNg::vl_chart(data.frame(lbl = txt)) |>
          jaspGraphsNg::vl_mark_text(fontSize = 11) |>
          jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("lbl")) |>
          jaspGraphsNg::vl_properties(width = width_cell, height = height_cell)
      }
    }
    rows_charts[[i]] <- do.call(jaspGraphsNg::vl_hconcat, row_cells)
  }
  do.call(jaspGraphsNg::vl_vconcat, rows_charts)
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
