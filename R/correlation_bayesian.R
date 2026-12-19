# Bayesian Correlation (Pearson & Kendall Bayes factors, Credible Intervals, Robustness/Sequential Plots)

CorrelationBayesianOptions <- jaspNg::jasp_options(
  variables = jaspNg::opt_vars(default = character(0)),
  pearson = jaspNg::opt_bool(default = TRUE),
  spearman = jaspNg::opt_bool(default = FALSE),
  kendall = jaspNg::opt_bool(default = FALSE),
  pairwise_display = jaspNg::opt_bool(default = TRUE),
  bayes_factor_report = jaspNg::opt_bool(default = TRUE),
  support_correlation_flagged = jaspNg::opt_bool(default = FALSE),
  sample_size = jaspNg::opt_bool(default = FALSE),
  posterior_median = jaspNg::opt_bool(default = FALSE),
  ci = jaspNg::opt_bool(default = FALSE),
  ci_level = jaspNg::opt_number(default = 0.95, min = 0.0, max = 1.0),
  linearity_test = jaspNg::opt_bool(default = FALSE),
  alternative = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  matrix_plot = jaspNg::opt_bool(default = FALSE),
  matrix_plot_density = jaspNg::opt_bool(default = FALSE),
  matrix_plot_posterior = jaspNg::opt_bool(default = FALSE),
  prior_width = jaspNg::opt_number(default = 1.0, min = 0.003, max = 2.0),
  variable_pairs = jaspNg::opt_list(default = list()),
  pairs_method = jaspNg::opt_enum(c("pearson", "spearman", "kendall"), default = "pearson"),
  scatter_plot = jaspNg::opt_bool(default = FALSE),
  scatter_plot_additional_info = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_additional_estimation_info = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_additional_testing_info = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_additional_info = jaspNg::opt_bool(default = FALSE),
  bf_sequential_plot = jaspNg::opt_bool(default = FALSE),
  bf_sequential_plot_additional_info = jaspNg::opt_bool(default = FALSE),
  na_action = jaspNg::opt_enum(c("pairwise", "listwise"), default = "pairwise"),
  bayes_factor_type = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  set_seed = jaspNg::opt_bool(default = FALSE),
  seed = jaspNg::opt_int(default = 1L)
)

.format_bf_value <- function(bf10, bf_type) {
  if (is.na(bf10) || !is.finite(bf10)) return(bf10)
  switch(bf_type, BF10 = bf10, BF01 = 1 / bf10, LogBF10 = log(bf10), bf10)
}

.bf_col_label <- function(bf_type) {
  switch(bf_type, BF10 = "BF\u2081\u2080", BF01 = "BF\u2080\u2081", LogBF10 = "Log(BF\u2081\u2080)", "BF\u2081\u2080")
}

# Gauss hypergeometric 2F1(a, b; c; z) for positive a, b, c > 0 and 0 <= z < 1 (all positive terms).
.hypergeom_2f1_pos <- function(a, b, c, z) {
  out <- rep(1.0, length(z))
  pos <- is.finite(z) & z > 0.0
  if (!any(pos)) return(out)
  zp <- z[pos]
  s <- rep(1.0, length(zp))
  term <- rep(1.0, length(zp))
  for (k in seq_len(1000L)) {
    term <- term * (a + k - 1.0) * (b + k - 1.0) / (k * (c + k - 1.0)) * zp
    s <- s + term
    if (all(term <= 1e-16 * s)) break
  }
  out[pos] <- s
  out
}

# Exact numerical posterior median & equal-tailed credible intervals for the Ly / Jeffreys
# stretched-Beta Pearson correlation posterior across two-sided, less, and greater hypotheses.
# Replaces bstats's inaccurate Beta-moment approximation when observed r opposes alternative.
.pearson_exact_cri <- function(r, n, kappa, ci_level = 0.95) {
  r <- as.numeric(r); n <- as.numeric(n); kappa <- as.numeric(kappa)
  if (!is.finite(r) || !is.finite(n) || n < 3 || !is.finite(kappa) || kappa <= 0) {
    return(NULL)
  }
  if (abs(r) >= 1.0 - 1e-12) {
    sgn <- if (r >= 0) 1.0 else -1.0
    side <- list(lowerCi = sgn, posteriorMedian = sgn, upperCi = sgn)
    return(list(two.sided = side, less = side, greater = side))
  }

  a <- 1.0 / kappa
  log_f0 <- log(.hypergeom_2f1_pos(0.5, 0.5, n - 0.5, 0.5))
  log_prior_const <- (1.0 - 2.0 * a) * log(2.0) - lbeta(a, a)

  log_post_u <- function(u) {
    rho <- tanh(u)
    log_1m_rho2 <- -2.0 * (abs(u) + log1p(exp(-2.0 * abs(u))) - log(2.0))
    one_m_rhor <- pmax(1.0 - rho * r, 1e-300)
    z <- pmin(pmax(0.5 * (1.0 + rho * r), 0.0), 1.0 - 1e-15)
    fz <- .hypergeom_2f1_pos(0.5, 0.5, n - 0.5, z)
    0.5 * (n - 1.0) * log_1m_rho2 + (1.5 - n) * log(one_m_rhor) + log(fz) - log_f0 +
      log_prior_const + (a - 1.0) * log_1m_rho2 + log_1m_rho2
  }

  u_hat <- atanh(max(min(r, 1.0 - 1e-12), -1.0 + 1e-12))
  u_se <- 1.0 / sqrt(max(n - 2.0, 1.0))

  solve_side <- function(u_lo, u_hi) {
    # Adaptive support grid concentrating resolution around 0, u_hat, and full domain
    pts <- sort(unique(c(
      seq(u_lo, u_hi, length.out = 161L),
      if (u_lo <= 0 && u_hi >= 0) {
        c(0, outer(c(-1, 1), c(1e-5, 1e-4, 5e-4, 2e-3, 1e-2, 5e-2, 0.2, 0.5, 1.0, 2.0), "*"))
      } else numeric(0),
      if (u_hat >= u_lo && u_hat <= u_hi) {
        u_hat + seq(-6, 6, length.out = 49L) * u_se
      } else numeric(0)
    )))
    pts <- pts[pts >= u_lo & pts <= u_hi]
    lvals <- log_post_u(pts)
    fin <- is.finite(lvals)
    if (!any(fin)) return(list(lowerCi = NA_real_, posteriorMedian = NA_real_, upperCi = NA_real_))
    lmax <- max(lvals[fin])
    act <- which(fin & lvals >= lmax - 45.0)
    a_eff <- pts[max(1L, min(act) - 1L)]
    b_eff <- pts[min(length(pts), max(act) + 1L)]
    if (b_eff <= a_eff) return(list(lowerCi = tanh(a_eff), posteriorMedian = tanh(a_eff), upperCi = tanh(a_eff)))

    fn <- function(u) exp(pmax(log_post_u(u) - lmax, -740.0))
    tot_obj <- tryCatch(
      stats::integrate(fn, a_eff, b_eff, rel.tol = 1e-11, abs.tol = 1e-14, subdivisions = 200L),
      error = function(e) NULL
    )
    if (is.null(tot_obj) || !is.finite(tot_obj$value) || tot_obj$value <= 0) {
      return(list(lowerCi = NA_real_, posteriorMedian = NA_real_, upperCi = NA_real_))
    }
    tot <- tot_obj$value

    cdf_u <- function(ux) {
      if (ux <= a_eff) return(0.0)
      if (ux >= b_eff) return(1.0)
      stats::integrate(fn, a_eff, ux, rel.tol = 1e-10, abs.tol = 1e-13, subdivisions = 200L)$value / tot
    }
    alpha <- 0.5 * (1.0 - ci_level)
    find_q <- function(tq) {
      tryCatch(
        stats::uniroot(function(u) cdf_u(u) - tq, interval = c(a_eff, b_eff), tol = 1e-9)$root,
        error = function(e) NA_real_
      )
    }
    list(
      lowerCi = tanh(find_q(alpha)),
      posteriorMedian = tanh(find_q(0.5)),
      upperCi = tanh(find_q(1.0 - alpha))
    )
  }

  u_min <- max(-18.0, min(u_hat - 14.0 * u_se, -6.0))
  u_max <- min(18.0, max(u_hat + 14.0 * u_se, 6.0))
  list(
    two.sided = solve_side(u_min, u_max),
    less = solve_side(u_min, 0.0),
    greater = solve_side(0.0, u_max)
  )
}

# Cached Bayesian Linearity Test step (Quadratic vs. Linear BAS comparison via poly(x, 2)).
.bcor_linearity_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    df_mat, var_names, na_action, seed_val) {
  p <- length(var_names)
  if (na_action == "listwise") {
    df_mat <- df_mat[stats::complete.cases(df_mat), , drop = FALSE]
  }
  out <- list()
  if (p < 2L) return(out)
  for (i in seq_len(p - 1L)) {
    for (j in (i + 1L):p) {
      jaspNg::jasp_check_cancelled()
      key <- paste0(i, ":", j)
      ok <- stats::complete.cases(df_mat[[i]], df_mat[[j]])
      xv <- as.numeric(df_mat[[i]][ok])
      yv <- as.numeric(df_mat[[j]][ok])
      log_bf <- NA_real_
      if (length(xv) >= 5L && stats::sd(xv) > 0 && stats::sd(yv) > 0 && length(unique(xv)) >= 3L) {
        sub_df <- data.frame(y = yv, x = xv)
        fit_env <- new.env(parent = asNamespace("stats"))
        fit_env$sub_df <- sub_df
        f_lin <- stats::as.formula("y ~ poly(x, 2)", env = fit_env)
        bas_fit <- jaspNg::jasp_with_seed(
          seed_val,
          tryCatch(
            BAS::bas.lm(
              formula = f_lin,
              data = sub_df,
              prior = "JZS",
              alpha = 0.354^2,
              modelprior = BAS::beta.binomial(1, 1),
              renormalize = TRUE
            ),
            error = function(e) NULL
          )
        )
        if (!is.null(bas_fit)) {
          idx_lin <- which(vapply(bas_fit$which, function(w) identical(as.integer(w), c(0L, 1L)), logical(1L)))
          idx_quad <- which(vapply(bas_fit$which, function(w) identical(as.integer(w), c(0L, 1L, 2L)), logical(1L)))
          if (length(idx_lin) == 1L && length(idx_quad) == 1L) {
            log_bf <- as.numeric(bas_fit$logmarg[idx_quad] - bas_fit$logmarg[idx_lin])
          }
        }
      }
      out[[key]] <- list(i = i, j = j, log_bf_ql = log_bf)
    }
  }
  out
}

# Cached core bcor.test step (independent of alternative, ci_level, and bf_type).
.bcor_core_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    df_mat, var_names, methods, prior_width, na_action, seed_val) {
  p <- length(var_names)
  if (na_action == "listwise") {
    df_mat <- df_mat[stats::complete.cases(df_mat), , drop = FALSE]
  }
  kappa <- as.numeric(prior_width)
  pairs <- list()
  if (p >= 2L) {
    for (i in seq_len(p - 1L)) {
      for (j in (i + 1L):p) {
        key <- paste0(i, ":", j)
        ok <- stats::complete.cases(df_mat[[i]], df_mat[[j]])
        xv <- as.numeric(df_mat[[i]][ok])
        yv <- as.numeric(df_mat[[j]][ok])
        pairs[[key]] <- list(x = xv, y = yv, n = length(xv), methods = list())
        for (m in methods) {
          jaspNg::jasp_check_cancelled()
          if (length(xv) < 3L || stats::sd(xv) == 0 || stats::sd(yv) == 0) {
            pairs[[key]]$methods[[m]] <- NULL
            next
          }
          bf_obj <- if (m == "spearman") {
            # Latent normal rank approximation avoids unimplemented bstats Spearman warning
            rx <- stats::qnorm((rank(xv) - 0.5) / length(xv))
            ry <- stats::qnorm((rank(yv) - 0.5) / length(yv))
            obj <- tryCatch(bstats::bcor.test(rx, ry, method = "pearson", kappa = kappa, ciValue = 0.95),
                            error = function(e) NULL)
            if (!is.null(obj)) {
              obj$pearson_r_used <- obj$two.sided$stat
              r_sp <- stats::cor(xv, yv, method = "spearman")
              for (s in c("two.sided", "less", "greater")) obj[[s]]$stat <- r_sp
              obj$method <- "spearman"
            }
            obj
          } else {
            obj <- jaspNg::jasp_with_seed(seed_val, tryCatch(
              bstats::bcor.test(xv, yv, method = m, kappa = kappa, ciValue = 0.95),
              error = function(e) NULL
            ))
            if (!is.null(obj) && m == "pearson") {
              obj$pearson_r_used <- obj$two.sided$stat
            }
            obj
          }
          pairs[[key]]$methods[[m]] <- bf_obj
        }
      }
    }
  }
  pairs
}

# Cached credible interval recomputation when ci_level changes (and exact Pearson CrI always).
.bcor_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    core_pairs, methods, ci_level, prior_width) {
  out <- list()
  for (key in names(core_pairs)) {
    rec <- core_pairs[[key]]
    out[[key]] <- list()
    for (m in methods) {
      jaspNg::jasp_check_cancelled()
      bf_obj <- rec$methods[[m]]
      if (is.null(bf_obj)) { out[[key]][[m]] <- NULL; next }
      if (m %in% c("pearson", "spearman")) {
        r_use <- if (!is.null(bf_obj$pearson_r_used)) bf_obj$pearson_r_used else bf_obj$two.sided$stat
        ci_obj <- tryCatch(
          .pearson_exact_cri(r = r_use, n = bf_obj$two.sided$n, kappa = as.numeric(prior_width), ci_level = ci_level),
          error = function(e) NULL
        )
        if (!is.null(ci_obj)) {
          for (s in c("two.sided", "less", "greater")) {
            if (is.finite(ci_obj[[s]]$lowerCi)) bf_obj[[s]]$lowerCi <- ci_obj[[s]]$lowerCi
            if (is.finite(ci_obj[[s]]$upperCi)) bf_obj[[s]]$upperCi <- ci_obj[[s]]$upperCi
            if (is.finite(ci_obj[[s]]$posteriorMedian)) bf_obj[[s]]$posteriorMedian <- ci_obj[[s]]$posteriorMedian
          }
        } else if (abs(ci_level - 0.95) >= 1e-8 && is.finite(bf_obj$betaA) && is.finite(bf_obj$betaB)) {
          ci_fb <- tryCatch(bstats::computePearsonCredibleInterval(bf_obj$betaA, bf_obj$betaB, ciValue = ci_level),
                            error = function(e) NULL)
          if (!is.null(ci_fb)) {
            for (s in c("two.sided", "less", "greater")) {
              bf_obj[[s]]$lowerCi <- ci_fb[[s]]$lowerCi
              bf_obj[[s]]$upperCi <- ci_fb[[s]]$upperCi
              bf_obj[[s]]$posteriorMedian <- ci_fb[[s]]$posteriorMedian
            }
          }
        }
        out[[key]][[m]] <- bf_obj
      } else if (m == "kendall") {
        if (abs(ci_level - 0.95) < 1e-8) {
          out[[key]][[m]] <- bf_obj
        } else {
          ci_obj <- tryCatch(bstats::computeKendallCredibleInterval(
            n = bf_obj$two.sided$n,
            tauObs = bf_obj$two.sided$stat,
            kappa = as.numeric(prior_width),
            var = 1,
            ciValue = ci_level,
            h0 = if (!is.null(bf_obj$h0)) bf_obj$h0 else 0
          ), error = function(e) NULL)
          if (!is.null(ci_obj)) {
            for (s in c("two.sided", "less", "greater")) {
              if (!is.na(ci_obj[[s]]$lowerCi)) bf_obj[[s]]$lowerCi <- ci_obj[[s]]$lowerCi
              if (!is.na(ci_obj[[s]]$upperCi)) bf_obj[[s]]$upperCi <- ci_obj[[s]]$upperCi
              if (!is.na(ci_obj[[s]]$posteriorMedian)) bf_obj[[s]]$posteriorMedian <- ci_obj[[s]]$posteriorMedian
            }
          }
          out[[key]][[m]] <- bf_obj
        }
      } else {
        out[[key]][[m]] <- bf_obj
      }
    }
  }
  out
}

# Cached posterior/robustness/sequential line computations for variable pairs.
.bcor_lines_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    x, y, bf_obj, alt_r, need_post, need_rob, need_seq) {
  post_l <- if (need_post && !is.null(bf_obj)) {
    tryCatch(bstats::computeCorPosteriorLine(bf_obj, alternative = alt_r), error = function(e) NULL)
  } else NULL
  rob_l <- if (need_rob && !is.null(bf_obj)) {
    tryCatch(bstats::computeCorRobustnessLine(bf_obj), error = function(e) NULL)
  } else NULL
  seq_l <- if (need_seq && !is.null(bf_obj)) {
    tryCatch(bstats::computeCorSequentialLine(x, y, bf_obj), error = function(e) NULL)
  } else NULL
  list(post = post_l, rob = rob_l, seq = seq_l)
}

CorrelationBayesian <- jaspNg::jasp_analysis(
  name = "CorrelationBayesian",
  options = CorrelationBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  vars <- unique(opts$variables[nzchar(opts$variables)])
  report <- jaspNg::jasp_report()
  if (length(vars) < 2L) return(report)

  methods <- character(0)
  if (isTRUE(opts$pearson)) methods <- c(methods, "pearson")
  if (isTRUE(opts$spearman)) methods <- c(methods, "spearman")
  if (isTRUE(opts$kendall)) methods <- c(methods, "kendall")
  if (length(methods) == 0L) {
    report$callout("noMethod", "Please select at least one correlation method.", level = "info")
    return(report)
  }

  ext <- .extract_df(data, vars, complete = FALSE)
  amap <- .make_alias_map(ext$df, vars, data)
  v_safe <- unname(amap$o2s[vars])
  df_mat <- amap$safe_df[, v_safe, drop = FALSE]
  disp_vars <- unname(amap$o2d[vars])
  p <- length(vars)

  seed_val <- if (isTRUE(opts$set_seed)) opts$seed else 1L
  prior_w <- suppressWarnings(as.numeric(opts$prior_width))
  if (is.na(prior_w) || prior_w < 0.003) prior_w <- 1.0

  core <- .bcor_core_step(
    df_mat = df_mat,
    var_names = v_safe,
    methods = methods,
    prior_width = prior_w,
    na_action = opts$na_action,
    seed_val = seed_val
  )

  need_ci <- isTRUE(opts$ci) || isTRUE(opts$posterior_median) || isTRUE(opts$prior_posterior_plot)
  ci_res <- if (need_ci) {
    .bcor_ci_step(core_pairs = core, methods = methods, ci_level = opts$ci_level, prior_width = prior_w)
  } else {
    lapply(core, `[[`, "methods")
  }

  alt_r <- switch(opts$alternative, twoSided = "two.sided", greater = "greater", less = "less")
  alt_hyp <- switch(opts$alternative, twoSided = "two-sided", greater = "greater", less = "less")
  bf_lbl <- .bf_col_label(opts$bayes_factor_type)
  ci_pct <- round(opts$ci_level * 100)

  method_lbls <- c(pearson = "Pearson", spearman = "Spearman", kendall = "Kendall")
  stat_lbls <- c(pearson = "Pearson's r", spearman = "Spearman's rho", kendall = "Kendall's tau B")

  # Main Table
  if (isTRUE(opts$pairwise_display)) {
    cols <- list(
      jaspNg::jasp_col("variable1", "Variable", type = "string"),
      jaspNg::jasp_col("separator", "", type = "string"),
      jaspNg::jasp_col("variable2", "Variable", type = "string")
    )
    if (isTRUE(opts$sample_size)) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("n", "n", type = "int")
    for (m in methods) {
      over_m <- if (length(methods) > 1L) method_lbls[[m]] else NULL
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_stat"), stat_lbls[[m]], type = "number", overtitle = over_m)
      if (isTRUE(opts$bayes_factor_report)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_bf"), bf_lbl, type = "number", overtitle = over_m)
      }
      if (isTRUE(opts$posterior_median)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_med"), "Posterior Median", type = "number", overtitle = over_m)
      }
      if (isTRUE(opts$ci)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_lower"), sprintf("Lower %g%% CI", ci_pct), type = "number", overtitle = over_m)
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_upper"), sprintf("Upper %g%% CI", ci_pct), type = "number", overtitle = over_m)
      }
    }

    rows <- list()
    for (i in seq_len(p - 1L)) {
      for (j in (i + 1L):p) {
        key <- paste0(i, ":", j)
        rec <- ci_res[[key]]
        row <- list(variable1 = disp_vars[i], separator = "-", variable2 = disp_vars[j])
        if (isTRUE(opts$sample_size)) row$n <- core[[key]]$n
        for (m in methods) {
          sided <- if (!is.null(rec[[m]])) rec[[m]][[alt_r]] else NULL
          row[[paste0(m, "_stat")]] <- if (!is.null(sided)) sided$stat else NA_real_
          if (isTRUE(opts$bayes_factor_report)) {
            row[[paste0(m, "_bf")]] <- if (!is.null(sided)) .format_bf_value(sided$bf, opts$bayes_factor_type) else NA_real_
          }
          if (isTRUE(opts$posterior_median)) {
            row[[paste0(m, "_med")]] <- if (!is.null(sided)) sided$posteriorMedian else NA_real_
          }
          if (isTRUE(opts$ci)) {
            row[[paste0(m, "_lower")]] <- if (!is.null(sided)) sided$lowerCi else NA_real_
            row[[paste0(m, "_upper")]] <- if (!is.null(sided)) sided$upperCi else NA_real_
          }
        }
        rows[[length(rows) + 1L]] <- row
      }
    }
    report$table("corBayesTable", "Bayesian Correlation Pairs", columns = cols, rows = rows)
  } else {
    # Matrix display matching Classic stacked subrows (safe column keys v1..vp)
    cols <- c(
      list(
        jaspNg::jasp_col("variable", "Variable", type = "string"),
        jaspNg::jasp_col("itemColumn", "", type = "string")
      ),
      lapply(seq_len(p), function(j) jaspNg::jasp_col(paste0("v", j), disp_vars[j], type = "number"))
    )

    rows <- list()
    for (i in seq_len(p)) {
      sub_items <- character(0)
      if (isTRUE(opts$sample_size)) sub_items <- c(sub_items, "n")
      for (m in methods) {
        sub_items <- c(sub_items, stat_lbls[[m]])
        if (isTRUE(opts$bayes_factor_report)) sub_items <- c(sub_items, paste0(method_lbls[[m]], " ", bf_lbl))
        if (isTRUE(opts$posterior_median)) sub_items <- c(sub_items, paste0(method_lbls[[m]], " Posterior median"))
        if (isTRUE(opts$ci)) {
          sub_items <- c(sub_items, paste0(method_lbls[[m]], " Upper ", ci_pct, "% CI"),
                         paste0(method_lbls[[m]], " Lower ", ci_pct, "% CI"))
        }
      }
      for (s_idx in seq_along(sub_items)) {
        item_lbl <- sub_items[s_idx]
        row <- list(
          variable = if (s_idx == 1L) paste0(i, ". ", disp_vars[i]) else "",
          itemColumn = item_lbl
        )
        for (j in seq_len(p)) {
          ck <- paste0("v", j)
          if (j <= i) {
            row[[ck]] <- NA_real_
            next
          }
          key <- paste0(i, ":", j)
          if (item_lbl == "n") {
            row[[ck]] <- as.numeric(core[[key]]$n)
          } else {
            val_out <- NA_real_
            for (m in methods) {
              sided <- if (!is.null(ci_res[[key]][[m]])) ci_res[[key]][[m]][[alt_r]] else NULL
              if (is.null(sided)) next
              if (item_lbl == stat_lbls[[m]]) {
                val_out <- sided$stat; break
              } else if (item_lbl == paste0(method_lbls[[m]], " ", bf_lbl)) {
                val_out <- .format_bf_value(sided$bf, opts$bayes_factor_type); break
              } else if (item_lbl == paste0(method_lbls[[m]], " Posterior median")) {
                val_out <- sided$posteriorMedian; break
              } else if (item_lbl == paste0(method_lbls[[m]], " Upper ", ci_pct, "% CI")) {
                val_out <- sided$upperCi; break
              } else if (item_lbl == paste0(method_lbls[[m]], " Lower ", ci_pct, "% CI")) {
                val_out <- sided$lowerCi; break
              }
            }
            row[[ck]] <- val_out
          }
        }
        rows[[length(rows) + 1L]] <- row
      }
    }
    report$table("corBayesTable", "Bayesian Correlation Table", columns = cols, rows = rows)
  }

  # Optional Bayesian Linearity Test (Quadratic vs. Linear BAS comparison)
  if (isTRUE(opts$linearity_test)) {
    lin_res <- .bcor_linearity_step(
      df_mat = df_mat,
      var_names = v_safe,
      na_action = opts$na_action,
      seed_val = seed_val
    )
    lin_rows <- unname(lapply(lin_res, function(rec) {
      lbf <- rec$log_bf_ql
      val <- if (is.finite(lbf)) {
        switch(opts$bayes_factor_type, BF10 = exp(lbf), BF01 = exp(-lbf), LogBF10 = lbf, exp(lbf))
      } else {
        NA_real_
      }
      list(
        pair = paste0(disp_vars[rec$j], " - ", disp_vars[rec$i]),
        bf_quad = val
      )
    }))
    if (length(lin_rows) > 0L) {
      lin_fn_txt <- if (opts$bayes_factor_type == "BF01") {
        "Evidence shown in favor of a linear model (l) against a quadratic model (q)."
      } else {
        "Evidence shown in favor of a quadratic model (q) against a linear model (l)."
      }
      report$table(
        "linearityTable",
        "Linearity Test",
        columns = list(
          jaspNg::jasp_col("pair", "Pair", type = "string"),
          jaspNg::jasp_col("bf_quad", paste0("Quadratic vs. Linear (", bf_lbl, ")"), type = "number")
        ),
        rows = lin_rows,
        footnotes = list(jaspNg::jasp_footnote("lin", lin_fn_txt))
      )
    }
  }

  # Matrix Plot (upper scatter, diagonal histogram/label, lower posterior curves)
  if (isTRUE(opts$matrix_plot)) {
    m_first <- methods[1L]
    use_ranks_m <- !isTRUE(opts$pearson)
    lower_panels <- list()
    if (isTRUE(opts$matrix_plot_posterior)) {
      max_pm <- min(p, 6L)
      for (i in seq.int(2L, max_pm)) {
        for (j in seq_len(i - 1L)) {
          key_m <- paste0(j, ":", i)
          bf_m <- ci_res[[key_m]][[m_first]]
          rec_m <- core[[key_m]]
          if (!is.null(bf_m) && !is.null(rec_m) && rec_m$n >= 3L) {
            lines_m <- .bcor_lines_step(
              x = rec_m$x, y = rec_m$y, bf_obj = bf_m, alt_r = alt_r,
              need_post = TRUE, need_rob = FALSE, need_seq = FALSE
            )
            pl_m <- lines_m$post
            sided_m <- bf_m[[alt_r]]
            if (!is.null(pl_m) && !is.null(pl_m$xDomain) && length(pl_m$xDomain) >= 2L) {
              keep_m <- if (identical(alt_r, "greater")) {
                pl_m$xDomain >= 0
              } else if (identical(alt_r, "less")) {
                pl_m$xDomain <= 0
              } else {
                rep(TRUE, length(pl_m$xDomain))
              }
              med_m <- if (!is.null(sided_m) && is.finite(sided_m$posteriorMedian)) sided_m$posteriorMedian else pl_m$posteriorMedian
              lo_m <- if (!is.null(sided_m) && is.finite(sided_m$lowerCi)) sided_m$lowerCi else pl_m$lowerCi
              hi_m <- if (!is.null(sided_m) && is.finite(sided_m$upperCi)) sided_m$upperCi else pl_m$upperCi
              lower_panels[[paste0(i, ":", j)]] <- jaspGraphsNg::jg_prior_and_posterior(
                x = pl_m$xDomain[keep_m],
                prior_density = pl_m$priorLine[keep_m],
                posterior_density = pl_m$posteriorLine[keep_m],
                bf10 = pl_m$bf,
                median = med_m,
                ci_lower = lo_m,
                ci_upper = hi_m,
                ci_level = opts$ci_level,
                prior_at_zero = pl_m$priorAtH0,
                posterior_at_zero = pl_m$posteriorAtH0,
                parameter_label = stat_lbls[[m_first]],
                hypothesis = alt_hyp,
                bf_type = opts$bayes_factor_type,
                show_pizza = FALSE,
                show_savage_dickey = FALSE,
                show_cri = FALSE,
                width = 145L,
                height = 145L
              )
            }
          }
        }
      }
    }
    grid_mp <- .plot_correlation_matrix_grid(
      df_num = df_mat,
      var_labels = disp_vars,
      show_density = isTRUE(opts$matrix_plot_density),
      width_cell = 145L,
      height_cell = 145L,
      use_ranks = use_ranks_m,
      lower_panels = lower_panels,
      scatter_upper = TRUE
    )
    if (!is.null(grid_mp)) report$plot("matrixPlot", "Correlation Matrix Plot", grid_mp, width = 480L, height = 440L)
  }

  # Pair-level Plots (Prior/Posterior, Robustness, Sequential, Scatter)
  any_pair_plot <- any(isTRUE(opts$scatter_plot), isTRUE(opts$prior_posterior_plot),
                       isTRUE(opts$bf_robustness_plot), isTRUE(opts$bf_sequential_plot))
  if (any_pair_plot) {
    pair_items <- opts$variable_pairs
    if (length(pair_items) == 0L && p == 2L) {
      pair_items <- list(list(vars[1L], vars[2L]))
    }
    use_ranks_pair <- !isTRUE(opts$pearson)
    for (pk in seq_along(pair_items)) {
      pr <- unlist(pair_items[[pk]], recursive = TRUE, use.names = FALSE)
      if (length(pr) < 2L) next
      i_idx <- match(pr[1L], vars); j_idx <- match(pr[2L], vars)
      if (is.na(i_idx) || is.na(j_idx) || i_idx == j_idx) next
      a <- min(i_idx, j_idx); b <- max(i_idx, j_idx)
      key <- paste0(a, ":", b)
      pm <- opts$pairs_method
      # Reuse computed bcor object if pairsMethod was selected, else run dedicated cached step
      bf_obj <- ci_res[[key]][[pm]]
      if (is.null(bf_obj)) {
        tmp <- .bcor_core_step(df_mat[, c(a, b), drop = FALSE], v_safe[c(a, b)], pm, prior_w, opts$na_action, seed_val)
        bf_obj <- if (isTRUE(opts$ci)) {
          .bcor_ci_step(tmp, pm, opts$ci_level, prior_w)[["1:2"]][[pm]]
        } else tmp[["1:2"]][[pm]]
      }
      x_p <- core[[key]]$x; y_p <- core[[key]]$y
      pair_lbl <- paste0(.col_disp(data, pr[1L]), " - ", .col_disp(data, pr[2L]))

      if (isTRUE(opts$scatter_plot)) {
        ok <- stats::complete.cases(df_mat[[a]], df_mat[[b]])
        xp <- as.numeric(df_mat[[a]][ok])
        yp <- as.numeric(df_mat[[b]][ok])
        xlbl <- disp_vars[a]
        ylbl <- disp_vars[b]
        if (isTRUE(use_ranks_pair) && length(xp) > 0L) {
          xp <- rank(xp, ties.method = "average")
          yp <- rank(yp, ties.method = "average")
          xlbl <- paste0("Ranks of ", xlbl)
          ylbl <- paste0("Ranks of ", ylbl)
        }
        sp <- jaspGraphsNg::jg_scatter(
          x = xp, y = yp, row_ids = ext$row_ids[ok],
          x_label = xlbl, y_label = ylbl,
          regression = TRUE, regression_type = "linear", regression_ci = !isTRUE(use_ranks_pair),
          width = 460L, height = 340L
        )
        report$plot(paste0("scatterPair_", pk), paste0("Scatterplot: ", pair_lbl), sp, width = 460L, height = 340L)
      }

      if (!is.null(bf_obj) && (isTRUE(opts$prior_posterior_plot) || isTRUE(opts$bf_robustness_plot) || isTRUE(opts$bf_sequential_plot))) {
        lines <- .bcor_lines_step(
          x = x_p, y = y_p, bf_obj = bf_obj, alt_r = alt_r,
          need_post = isTRUE(opts$prior_posterior_plot),
          need_rob = isTRUE(opts$bf_robustness_plot),
          need_seq = isTRUE(opts$bf_sequential_plot)
        )
        sided <- bf_obj[[alt_r]]

        if (isTRUE(opts$prior_posterior_plot) && !is.null(lines$post)) {
          pl <- lines$post
          keep <- if (identical(alt_r, "greater")) {
            pl$xDomain >= 0
          } else if (identical(alt_r, "less")) {
            pl$xDomain <= 0
          } else {
            rep(TRUE, length(pl$xDomain))
          }
          med_use <- if (!is.null(sided) && is.finite(sided$posteriorMedian)) sided$posteriorMedian else pl$posteriorMedian
          lo_use <- if (!is.null(sided) && is.finite(sided$lowerCi)) sided$lowerCi else pl$lowerCi
          hi_use <- if (!is.null(sided) && is.finite(sided$upperCi)) sided$upperCi else pl$upperCi
          pp_plt <- jaspGraphsNg::jg_prior_and_posterior(
            x = pl$xDomain[keep],
            prior_density = pl$priorLine[keep],
            posterior_density = pl$posteriorLine[keep],
            bf10 = pl$bf,
            median = med_use,
            ci_lower = lo_use,
            ci_upper = hi_use,
            ci_level = opts$ci_level,
            prior_at_zero = pl$priorAtH0,
            posterior_at_zero = pl$posteriorAtH0,
            parameter_label = stat_lbls[[pm]],
            hypothesis = alt_hyp,
            bf_type = opts$bayes_factor_type,
            show_pizza = isTRUE(opts$prior_posterior_plot_additional_testing_info),
            show_savage_dickey = isTRUE(opts$prior_posterior_plot_additional_testing_info),
            show_cri = isTRUE(opts$prior_posterior_plot_additional_estimation_info),
            width = 480L, height = 300L
          )
          report$plot(paste0("priorPost_", pk), paste0("Prior and Posterior: ", pair_lbl), pp_plt, width = 480L, height = 300L)
        }

        if (isTRUE(opts$bf_robustness_plot) && !is.null(lines$rob)) {
          rl <- lines$rob
          rob_plt <- jaspGraphsNg::jg_bf_robustness(
            rscale = rl$kappaDomain,
            bf10 = rl[[alt_r]]$robustnessLine,
            user_rscale = prior_w,
            user_bf10 = sided$bf,
            hypothesis = alt_hyp,
            bf_type = opts$bayes_factor_type,
            show_max_bf = isTRUE(opts$bf_robustness_plot_additional_info),
            show_pizza = isTRUE(opts$bf_robustness_plot_additional_info),
            width = 480L, height = 320L
          )
          report$plot(paste0("bfRob_", pk), paste0("BF Robustness: ", pair_lbl), rob_plt, width = 480L, height = 320L)
        }

        if (isTRUE(opts$bf_sequential_plot) && !is.null(lines$seq)) {
          sl <- lines$seq
          seq_plt <- jaspGraphsNg::jg_bf_sequential(
            n = sl$nDomain,
            bf10 = sl[[alt_r]]$sequentialLine,
            hypothesis = alt_hyp,
            bf_type = opts$bayes_factor_type,
            show_pizza = isTRUE(opts$bf_sequential_plot_additional_info),
            width = 480L, height = 320L
          )
          report$plot(paste0("bfSeq_", pk), paste0("Sequential Analysis: ", pair_lbl), seq_plt, width = 480L, height = 320L)
        }
      }
    }
  }

  report
}
