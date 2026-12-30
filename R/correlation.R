# Correlation analysis (Pearson, Spearman, Kendall, Partial, Assumptions, Plots)

CorrelationOptions <- jaspNg::jasp_options(
  variables = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  partial_out_variables = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  pearson = jaspNg::opt_bool(default = TRUE),
  spearman = jaspNg::opt_bool(default = FALSE),
  kendalls_tau_b = jaspNg::opt_bool(default = FALSE),
  pairwise_display = jaspNg::opt_bool(default = TRUE),
  significance_report = jaspNg::opt_bool(default = TRUE),
  significance_flagged = jaspNg::opt_bool(default = FALSE),
  ci = jaspNg::opt_bool(default = FALSE),
  ci_level = jaspNg::opt_ci(default = 0.95),
  ci_bootstrap = jaspNg::opt_bool(default = FALSE),
  ci_bootstrap_samples = jaspNg::opt_int(default = 1000L, min = 100L),
  vovk_sellke = jaspNg::opt_bool(default = FALSE),
  effect_size = jaspNg::opt_bool(default = FALSE),
  sample_size = jaspNg::opt_bool(default = FALSE),
  covariance = jaspNg::opt_bool(default = FALSE),
  alternative = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  scatter_plot = jaspNg::opt_bool(default = FALSE),
  scatter_plot_density = jaspNg::opt_bool(default = FALSE),
  scatter_plot_statistic = jaspNg::opt_bool(default = FALSE),
  scatter_plot_ci = jaspNg::opt_bool(default = FALSE),
  scatter_plot_ci_level = jaspNg::opt_ci(default = 0.95),
  scatter_plot_prediction_interval = jaspNg::opt_bool(default = FALSE),
  scatter_plot_prediction_interval_level = jaspNg::opt_ci(default = 0.95),
  heatmap_plot = jaspNg::opt_bool(default = FALSE),
  assumption_check_multivariate_shapiro = jaspNg::opt_bool(default = FALSE),
  assumption_check_multivariate_royston = jaspNg::opt_bool(default = FALSE),
  assumption_check_multivariate_mardia = jaspNg::opt_bool(default = FALSE),
  assumption_check_multivariate_energy = jaspNg::opt_bool(default = FALSE),
  assumption_check_pairwise_shapiro = jaspNg::opt_bool(default = FALSE),
  assumption_check_pairwise_royston = jaspNg::opt_bool(default = FALSE),
  assumption_check_pairwise_mardia = jaspNg::opt_bool(default = FALSE),
  assumption_check_pairwise_energy = jaspNg::opt_bool(default = FALSE),
  means_and_sd = jaspNg::opt_bool(default = FALSE),
  cross_products = jaspNg::opt_bool(default = FALSE),
  na_action = jaspNg::opt_enum(c("pairwise", "listwise"), default = "pairwise")
)

# Compute one pair (i, j) correlation record for a single method (alternative-independent, no raw x/y stored).
.cor_core_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(xv, yv, Zv, method) {
  n <- length(xv)
  r_val <- NA_real_; cov_val <- NA_real_; fish_z <- NA_real_
  p_map <- list(twoSided = NA_real_, greater = NA_real_, less = NA_real_)
  if (n >= 3L && stats::sd(xv) > 0 && stats::sd(yv) > 0) {
    if (is.null(Zv)) {
      ct_two <- tryCatch(stats::cor.test(xv, yv, alternative = "two.sided", method = method), error = function(e) NULL)
      if (!is.null(ct_two)) {
        r_val <- unname(as.numeric(ct_two$estimate))
        p_map$twoSided <- unname(as.numeric(ct_two$p.value))
        ct_gt <- tryCatch(stats::cor.test(xv, yv, alternative = "greater", method = method), error = function(e) NULL)
        ct_lt <- tryCatch(stats::cor.test(xv, yv, alternative = "less", method = method), error = function(e) NULL)
        if (!is.null(ct_gt)) p_map$greater <- unname(as.numeric(ct_gt$p.value))
        if (!is.null(ct_lt)) p_map$less <- unname(as.numeric(ct_lt$p.value))
      }
      if (identical(method, "pearson")) {
        cov_val <- stats::cov(xv, yv)
        fish_z <- if (is.finite(r_val) && abs(r_val) < 1) atanh(r_val) else NA_real_
      }
    } else {
      # Condition on Z via ppcor::pcor.test (handles 1 or multiple conditioning columns)
      pc <- tryCatch(ppcor::pcor.test(xv, yv, Zv, method = method), error = function(e) NULL)
      if (!is.null(pc)) {
        r_val <- as.numeric(pc$estimate)
        p_map$twoSided <- as.numeric(pc$p.value)
        df_p <- n - 2L - ncol(Zv)
        t_stat <- as.numeric(pc$statistic)
        if (is.finite(t_stat)) {
          if (identical(method, "kendall")) {
            p_map$greater <- stats::pnorm(t_stat, lower.tail = FALSE)
            p_map$less <- stats::pnorm(t_stat, lower.tail = TRUE)
          } else if (df_p > 0L) {
            p_map$greater <- stats::pt(t_stat, df = df_p, lower.tail = FALSE)
            p_map$less <- stats::pt(t_stat, df = df_p, lower.tail = TRUE)
          }
        }
        if (identical(method, "pearson")) {
          # Report marginal covariance matching Classic & Python NG
          cov_val <- stats::cov(xv, yv)
          fish_z <- if (is.finite(r_val) && abs(r_val) < 1) atanh(r_val) else NA_real_
        }
      }
    }
  }
  list(n = as.integer(n), r = r_val, p = p_map, cov = cov_val, effect_size = fish_z)
}

# Always-cached seeded bootstrap draws for a single (pair, method), decoupled from ci_level & alternative.
.cor_boot_step <- jaspNg::jasp_step(cache = "always") %jasp% function(xv, yv, method, boot_samples) {
  if (length(xv) < 4L) return(NULL)
  bfn <- .make_fn(function(d, idx) {
    jaspNg::jasp_check_cancelled()
    stats::cor(d[idx, 1L], d[idx, 2L], method = meth)
  }, meth = method)
  dat_b <- cbind(xv, yv)
  jaspNg::jasp_with_seed(1L, tryCatch(boot::boot(dat_b, bfn, R = as.integer(boot_samples)), error = function(e) NULL))
}

.cor_boot_ci <- function(b_res, ci_level) {
  if (is.null(b_res)) return(c(lower = NA_real_, upper = NA_real_))
  ci_b <- tryCatch(suppressWarnings(boot::boot.ci(b_res, conf = ci_level, type = c("bca", "perc"))), error = function(e) NULL)
  if (!is.null(ci_b$bca)) {
    c(lower = ci_b$bca[4L], upper = ci_b$bca[5L])
  } else if (!is.null(ci_b$percent)) {
    c(lower = ci_b$percent[4L], upper = ci_b$percent[5L])
  } else {
    c(lower = NA_real_, upper = NA_real_)
  }
}

.cor_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    r, n, x, y, method, ci_level, alternative) {
  jaspStatsNg::js_correlation_ci(
    r = r, n = n, x = x, y = y,
    method = method, ci_level = ci_level, alternative = alternative
  )
}

# Székely-Rizzo Energy test for multivariate normality (cached & RNG-isolated).
.energy_normality_test <- jaspNg::jasp_step(cache = "always") %jasp% function(mat, B = 150L) {
  mat <- as.matrix(mat)
  mat <- mat[stats::complete.cases(mat), , drop = FALSE]
  ok_fin <- apply(mat, 1L, function(r) all(is.finite(r)))
  mat <- mat[ok_fin, , drop = FALSE]
  n <- nrow(mat); d <- ncol(mat)
  if (n < 5L || d < 1L) return(list(statistic = NA_real_, p.value = NA_real_))
  sds <- apply(mat, 2L, stats::sd)
  if (any(!is.finite(sds)) || any(sds <= 0)) return(list(statistic = NA_real_, p.value = NA_real_))
  # Rescale extreme or mixed-scale columns before whitening (Energy test is affine-invariant)
  if (max(sds) > 1e3 || min(sds) < 1e-3) {
    mat <- sweep(sweep(mat, 2L, colMeans(mat), "-"), 2L, sds, "/")
  }
  S <- stats::cov(mat)
  eig <- eigen(S, symmetric = TRUE)
  if (any(!is.finite(eig$values)) || any(eig$values <= 1e-10)) return(list(statistic = NA_real_, p.value = NA_real_))
  inv_sqrt <- eig$vectors %*% diag(1 / sqrt(eig$values), nrow = d) %*% t(eig$vectors)
  z <- sweep(mat, 2L, colMeans(mat), "-") %*% inv_sqrt
  stat_fn <- function(Z) {
    dm <- as.matrix(stats::dist(Z))
    t1 <- mean(dm)
    rz <- matrix(stats::rnorm(nrow(Z) * ncol(Z)), nrow = nrow(Z))
    t2 <- mean(as.matrix(stats::dist(rbind(Z, rz)))[seq_len(nrow(Z)), nrow(Z) + seq_len(nrow(Z))])
    n * (2 * t2 - t1)
  }
  jaspNg::jasp_with_seed(1L, {
    obs <- stat_fn(z)
    reps <- vapply(seq_len(B), function(b) {
      jaspNg::jasp_check_cancelled()
      stat_fn(matrix(stats::rnorm(n * d), nrow = n, ncol = d))
    }, numeric(1L))
    list(statistic = obs, p.value = (1 + sum(reps >= obs)) / (B + 1))
  })
}

Correlation <- jaspNg::jasp_analysis(
  name = "Correlation",
  options = CorrelationOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  vars <- unique(opts$variables[nzchar(opts$variables)])
  p_vars <- setdiff(unique(opts$partial_out_variables[nzchar(opts$partial_out_variables)]), vars)
  all_cols <- c(vars, p_vars)

  report <- jaspNg::jasp_report()

  if (length(vars) < 2L) {
    return(report)
  }

  ext <- .extract_df(data, all_cols, complete = FALSE)
  df_all <- ext$df
  rids_all <- ext$row_ids
  amap <- .make_alias_map(df_all, all_cols, data)

  methods <- character(0)
  if (isTRUE(opts$pearson)) methods <- c(methods, "pearson")
  if (isTRUE(opts$spearman)) methods <- c(methods, "spearman")
  if (isTRUE(opts$kendalls_tau_b)) methods <- c(methods, "kendall")
  if (length(methods) == 0L) {
    report$callout("noMethod", "Please select at least one correlation coefficient (Pearson, Spearman, or Kendall).", level = "info")
    return(report)
  }

  v_safe <- unname(amap$o2s[vars])
  p_safe <- if (length(p_vars) > 0L) unname(amap$o2s[p_vars]) else character(0)
  df_mat <- amap$safe_df[, v_safe, drop = FALSE]
  Z_mat <- if (length(p_safe) > 0L) amap$safe_df[, p_safe, drop = FALSE] else NULL

  p <- length(vars)
  has_partial <- length(p_vars) > 0L
  df_work <- df_mat
  Z_work <- Z_mat
  if (identical(opts$na_action, "listwise")) {
    all_ok <- if (is.null(Z_work)) {
      stats::complete.cases(df_work)
    } else {
      stats::complete.cases(df_work, Z_work)
    }
    df_work <- df_work[all_ok, , drop = FALSE]
    if (!is.null(Z_work)) Z_work <- Z_work[all_ok, , drop = FALSE]
  }

  core <- list()
  ci_res <- if (isTRUE(opts$ci)) list() else NULL
  for (i in seq_len(p - 1L)) {
    for (j in (i + 1L):p) {
      jaspNg::jasp_check_cancelled()
      key <- paste0(i, ":", j)
      if (is.null(Z_work)) {
        ok <- stats::complete.cases(df_work[[i]], df_work[[j]])
        xv <- as.numeric(df_work[[i]][ok]); yv <- as.numeric(df_work[[j]][ok])
        Zv <- NULL
      } else {
        ok <- stats::complete.cases(df_work[[i]], df_work[[j]], Z_work)
        xv <- as.numeric(df_work[[i]][ok]); yv <- as.numeric(df_work[[j]][ok])
        Zv <- Z_work[ok, , drop = FALSE]
      }
      rec_methods <- list()
      ci_methods <- list()
      n_ij <- length(xv)
      for (m in methods) {
        jaspNg::jasp_check_cancelled()
        cm <- .cor_core_step(xv = xv, yv = yv, Zv = Zv, method = m)
        p_sel <- cm$p[[opts$alternative]]
        rec_methods[[m]] <- list(
          r = cm$r,
          p = p_sel,
          vsmpr = .vovk_sellke_mpr(p_sel),
          cov = cm$cov,
          effect_size = cm$effect_size
        )
        if (isTRUE(opts$ci)) {
          if (isTRUE(opts$ci_bootstrap) && n_ij >= 4L) {
            b_res <- .cor_boot_step(xv = xv, yv = yv, method = m, boot_samples = as.integer(opts$ci_bootstrap_samples))
            ci_methods[[m]] <- .cor_boot_ci(b_res, opts$ci_level)
          } else if (!has_partial) {
            ci_methods[[m]] <- .cor_ci_step(
              r = cm$r,
              n = cm$n,
              x = if (identical(m, "kendall")) xv else NULL,
              y = if (identical(m, "kendall")) yv else NULL,
              method = m,
              ci_level = opts$ci_level,
              alternative = opts$alternative
            )
          } else {
            ci_methods[[m]] <- c(lower = NA_real_, upper = NA_real_)
          }
        }
      }
      core[[key]] <- list(n = as.integer(n_ij), methods = rec_methods)
      if (isTRUE(opts$ci)) ci_res[[key]] <- ci_methods
    }
  }

  method_lbls <- c(pearson = "Pearson", spearman = "Spearman", kendall = "Kendall")
  r_sym <- c(pearson = "r", spearman = "rho", kendall = "tau B")
  r_title <- c(pearson = "Pearson's r", spearman = "Spearman's rho", kendall = "Kendall's tau B")
  disp_vars <- unname(amap$o2d[vars])
  ci_pct <- round(opts$ci_level * 100)
  tbl_title <- if (has_partial) {
    paste0("Partial Correlations (conditioning on ", paste(.col_disp(data, p_vars), collapse = ", "), ")")
  } else {
    if (length(methods) == 1L) paste0(method_lbls[[methods]], "'s Correlations") else "Correlation Table"
  }

  # Main correlation table
  if (isTRUE(opts$pairwise_display)) {
    cols <- list(
      jaspNg::jasp_col("variable1", "Variable", type = "string"),
      jaspNg::jasp_col("separator", "", type = "string"),
      jaspNg::jasp_col("variable2", "Variable", type = "string")
    )
    if (isTRUE(opts$sample_size)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("sample.size", "n", type = "int")
    }
    for (m in methods) {
      over_m <- if (length(methods) > 1L) method_lbls[[m]] else NULL
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_estimate"), r_title[[m]], type = "number", overtitle = over_m)
      if (isTRUE(opts$significance_report)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_p.value"), "p", type = "pvalue", overtitle = over_m)
      }
      if (isTRUE(opts$vovk_sellke)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_vsmpr"), "VS-MPR", type = "number", overtitle = over_m)
      }
      if (isTRUE(opts$ci)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_lower.ci"), sprintf("Lower %g%% CI", ci_pct), type = "number", overtitle = over_m)
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_upper.ci"), sprintf("Upper %g%% CI", ci_pct), type = "number", overtitle = over_m)
      }
      if (isTRUE(opts$effect_size) && m == "pearson") {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_effectSize"), "Fisher's z", type = "number", overtitle = over_m)
      }
      if (isTRUE(opts$covariance) && m == "pearson") {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_cov"), "Covariance", type = "number", overtitle = over_m)
      }
    }

    rows <- list()
    for (i in seq_len(p - 1L)) {
      for (j in (i + 1L):p) {
        key <- paste0(i, ":", j)
        rec <- core[[key]]
        row <- list(variable1 = disp_vars[i], separator = "-", variable2 = disp_vars[j])
        if (isTRUE(opts$sample_size)) row$sample.size <- rec$n
        for (m in methods) {
          mr <- rec$methods[[m]]
          row[[paste0(m, "_estimate")]] <- mr$r
          if (isTRUE(opts$significance_report)) row[[paste0(m, "_p.value")]] <- mr$p
          if (isTRUE(opts$vovk_sellke)) row[[paste0(m, "_vsmpr")]] <- mr$vsmpr
          if (isTRUE(opts$ci)) {
            row[[paste0(m, "_lower.ci")]] <- ci_res[[key]][[m]][["lower"]]
            row[[paste0(m, "_upper.ci")]] <- ci_res[[key]][[m]][["upper"]]
          }
          if (isTRUE(opts$effect_size) && m == "pearson") row[[paste0(m, "_effectSize")]] <- mr$effect_size
          if (isTRUE(opts$covariance) && m == "pearson") row[[paste0(m, "_cov")]] <- mr$cov
        }
        rows[[length(rows) + 1L]] <- row
      }
    }
    report$table("mainTable", tbl_title, columns = cols, rows = rows)
  } else {
    # Matrix display: columns grouped by variable with stat subrows/columns
    cols <- list(jaspNg::jasp_col("var1", "Variable", type = "string"))
    for (j in seq_len(p)) {
      vj_key <- paste0("v", j)
      over_j <- disp_vars[j]
      if (isTRUE(opts$sample_size)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj_key, "_sample.size"), "n", type = "int", overtitle = over_j)
      }
      for (m in methods) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj_key, "_", m, "_estimate"), r_title[[m]], type = "number", overtitle = over_j)
        if (isTRUE(opts$significance_report)) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj_key, "_", m, "_p.value"), "p", type = "pvalue", overtitle = over_j)
        }
        if (isTRUE(opts$vovk_sellke)) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj_key, "_", m, "_vsmpr"), "VS-MPR", type = "number", overtitle = over_j)
        }
        if (isTRUE(opts$ci)) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj_key, "_", m, "_lower.ci"), "Lower CI", type = "number", overtitle = over_j)
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj_key, "_", m, "_upper.ci"), "Upper CI", type = "number", overtitle = over_j)
        }
        if (isTRUE(opts$effect_size) && m == "pearson") {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj_key, "_", m, "_effectSize"), "Fisher's z", type = "number", overtitle = over_j)
        }
        if (isTRUE(opts$covariance) && m == "pearson") {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj_key, "_", m, "_cov"), "Covariance", type = "number", overtitle = over_j)
        }
      }
    }

    rows <- list()
    for (i in seq_len(p)) {
      row <- list(var1 = disp_vars[i])
      for (j in seq_len(p)) {
        vj_key <- paste0("v", j)
        if (j <= i) {
          if (isTRUE(opts$sample_size)) row[[paste0(vj_key, "_sample.size")]] <- NA_integer_
          for (m in methods) {
            row[[paste0(vj_key, "_", m, "_estimate")]] <- NA_real_
            if (isTRUE(opts$significance_report)) row[[paste0(vj_key, "_", m, "_p.value")]] <- NA_real_
            if (isTRUE(opts$vovk_sellke)) row[[paste0(vj_key, "_", m, "_vsmpr")]] <- NA_real_
            if (isTRUE(opts$ci)) {
              row[[paste0(vj_key, "_", m, "_lower.ci")]] <- NA_real_
              row[[paste0(vj_key, "_", m, "_upper.ci")]] <- NA_real_
            }
            if (isTRUE(opts$effect_size) && m == "pearson") row[[paste0(vj_key, "_", m, "_effectSize")]] <- NA_real_
            if (isTRUE(opts$covariance) && m == "pearson") row[[paste0(vj_key, "_", m, "_cov")]] <- NA_real_
          }
        } else {
          key <- paste0(i, ":", j)
          rec <- core[[key]]
          if (isTRUE(opts$sample_size)) row[[paste0(vj_key, "_sample.size")]] <- rec$n
          for (m in methods) {
            mr <- rec$methods[[m]]
            row[[paste0(vj_key, "_", m, "_estimate")]] <- mr$r
            if (isTRUE(opts$significance_report)) row[[paste0(vj_key, "_", m, "_p.value")]] <- mr$p
            if (isTRUE(opts$vovk_sellke)) row[[paste0(vj_key, "_", m, "_vsmpr")]] <- mr$vsmpr
            if (isTRUE(opts$ci)) {
              row[[paste0(vj_key, "_", m, "_lower.ci")]] <- ci_res[[key]][[m]][["lower"]]
              row[[paste0(vj_key, "_", m, "_upper.ci")]] <- ci_res[[key]][[m]][["upper"]]
            }
            if (isTRUE(opts$effect_size) && m == "pearson") row[[paste0(vj_key, "_", m, "_effectSize")]] <- mr$effect_size
            if (isTRUE(opts$covariance) && m == "pearson") row[[paste0(vj_key, "_", m, "_cov")]] <- mr$cov
          }
        }
      }
      rows[[length(rows) + 1L]] <- row
    }
    fns <- if (isTRUE(opts$significance_flagged)) {
      "Significance levels (* p < .05, ** p < .01, *** p < .001) apply where p < alpha."
    } else NULL
    report$table("mainTable", tbl_title, columns = cols, rows = rows, footnotes = fns)
  }

  # Optional Descriptives (Means and SDs)
  if (isTRUE(opts$means_and_sd)) {
    d_rows <- .numeric_descriptives(df_all, all_cols, data)
    report$table("descriptivesTable", "Descriptives", columns = list(
      jaspNg::jasp_col("var", "Variable", type = "string"),
      jaspNg::jasp_col("N", "N", type = "int"),
      jaspNg::jasp_col("mean", "Mean", type = "number"),
      jaspNg::jasp_col("SD", "SD", type = "number"),
      jaspNg::jasp_col("SE", "SE", type = "number")
    ), rows = d_rows)
  }

  # Optional Cross-product deviations and covariances
  if (isTRUE(opts$cross_products)) {
    cp_cols <- list(
      jaspNg::jasp_col("variable1", "Variable 1", type = "string"),
      jaspNg::jasp_col("variable2", "Variable 2", type = "string"),
      jaspNg::jasp_col("n", "n", type = "int"),
      jaspNg::jasp_col("ss_cp", "Cross-products", type = "number"),
      jaspNg::jasp_col("cov", "Covariance", type = "number")
    )
    cp_rows <- list()
    for (i in seq_len(p)) {
      for (j in i:p) {
        ok <- stats::complete.cases(df_mat[[i]], df_mat[[j]])
        xv <- df_mat[[i]][ok]; yv <- df_mat[[j]][ok]
        n_ij <- length(xv)
        cp_val <- if (n_ij > 0L) sum((xv - mean(xv)) * (yv - mean(yv))) else NA_real_
        cv_val <- if (n_ij > 1L) cp_val / (n_ij - 1) else NA_real_
        cp_rows[[length(cp_rows) + 1L]] <- list(
          variable1 = disp_vars[i], variable2 = disp_vars[j],
          n = as.integer(n_ij), ss_cp = cp_val, cov = cv_val
        )
      }
    }
    report$table("crossProductsTable", "Cross-Product Deviations and Covariances", columns = cp_cols, rows = cp_rows)
  }

  # Multivariate normality assumptions
  if (any(isTRUE(opts$assumption_check_multivariate_shapiro),
          isTRUE(opts$assumption_check_multivariate_royston),
          isTRUE(opts$assumption_check_multivariate_mardia),
          isTRUE(opts$assumption_check_multivariate_energy))) {
    mv_mat <- as.matrix(df_mat[stats::complete.cases(df_mat), , drop = FALSE])
    mv_rows <- list()
    if (isTRUE(opts$assumption_check_multivariate_shapiro)) {
      st <- jaspStatsNg::js_multivariate_shapiro(mv_mat)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Shapiro-Wilk", statistic = st$statistic, p = st$p.value)
    }
    if (isTRUE(opts$assumption_check_multivariate_royston)) {
      rt <- jaspStatsNg::js_royston_test(mv_mat)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Royston", statistic = rt$statistic, p = rt$p.value)
    }
    if (isTRUE(opts$assumption_check_multivariate_mardia)) {
      mt <- jaspStatsNg::js_mardia_test(mv_mat, ddof = 0L)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Mardia Skewness", statistic = mt$skew_stat, p = mt$skew_p)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Mardia Kurtosis", statistic = mt$kurt_stat, p = mt$kurt_p)
    }
    if (isTRUE(opts$assumption_check_multivariate_energy)) {
      et <- .energy_normality_test(mv_mat)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Energy", statistic = et$statistic, p = et$p.value)
    }
    report$table("multivariateAssumptionsTable", "Multivariate Normality Tests", columns = list(
      jaspNg::jasp_col("test", "Test", type = "string"),
      jaspNg::jasp_col("statistic", "Statistic", type = "number"),
      jaspNg::jasp_col("p", "p", type = "pvalue")
    ), rows = mv_rows)
  }

  # Pairwise normality assumptions
  if (any(isTRUE(opts$assumption_check_pairwise_shapiro),
          isTRUE(opts$assumption_check_pairwise_royston),
          isTRUE(opts$assumption_check_pairwise_mardia),
          isTRUE(opts$assumption_check_pairwise_energy))) {
    pw_rows <- list()
    for (i in seq_len(p - 1L)) {
      for (j in (i + 1L):p) {
        pm <- cbind(df_mat[[i]], df_mat[[j]])
        pm <- pm[stats::complete.cases(pm), , drop = FALSE]
        pair_lbl <- paste0(disp_vars[i], " - ", disp_vars[j])
        if (isTRUE(opts$assumption_check_pairwise_shapiro)) {
          st <- jaspStatsNg::js_multivariate_shapiro(pm)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Shapiro-Wilk", statistic = st$statistic, p = st$p.value)
        }
        if (isTRUE(opts$assumption_check_pairwise_royston)) {
          rt <- jaspStatsNg::js_royston_test(pm)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Royston", statistic = rt$statistic, p = rt$p.value)
        }
        if (isTRUE(opts$assumption_check_pairwise_mardia)) {
          mt <- jaspStatsNg::js_mardia_test(pm, ddof = 0L)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Mardia Skewness", statistic = mt$skew_stat, p = mt$skew_p)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Mardia Kurtosis", statistic = mt$kurt_stat, p = mt$kurt_p)
        }
        if (isTRUE(opts$assumption_check_pairwise_energy)) {
          et <- .energy_normality_test(pm)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Energy", statistic = et$statistic, p = et$p.value)
        }
      }
    }
    report$table("pairwiseAssumptionsTable", "Pairwise Normality Tests", columns = list(
      jaspNg::jasp_col("pair", "Variable Pair", type = "string"),
      jaspNg::jasp_col("test", "Test", type = "string"),
      jaspNg::jasp_col("statistic", "Statistic", type = "number"),
      jaspNg::jasp_col("p", "p", type = "pvalue")
    ), rows = pw_rows)
  }

  # Plots: Pairwise scatter plots (when p == 2 or pairwise_display = TRUE) or matrix grid
  if (isTRUE(opts$scatter_plot)) {
    if (p == 2L || isTRUE(opts$pairwise_display)) {
      listwise_ok <- if (opts$na_action == "listwise") {
        if (has_partial) stats::complete.cases(df_mat, Z_mat) else stats::complete.cases(df_mat)
      } else NULL
      for (i in seq_len(p - 1L)) {
        for (j in (i + 1L):p) {
          ok <- if (!is.null(listwise_ok)) {
            listwise_ok
          } else if (has_partial) {
            stats::complete.cases(df_mat[[i]], df_mat[[j]], Z_mat)
          } else {
            stats::complete.cases(df_mat[[i]], df_mat[[j]])
          }
          if (sum(ok) < 2L) next
          xv <- as.numeric(df_mat[[i]][ok])
          yv <- as.numeric(df_mat[[j]][ok])
          if (has_partial) {
            X_z <- cbind(1, as.matrix(Z_mat[ok, , drop = FALSE]))
            xv <- as.numeric(stats::lm.fit(X_z, xv)$residuals)
            yv <- as.numeric(stats::lm.fit(X_z, yv)$residuals)
            xlbl <- paste0(disp_vars[i], " (Residuals)")
            ylbl <- paste0(disp_vars[j], " (Residuals)")
          } else {
            xlbl <- disp_vars[i]
            ylbl <- disp_vars[j]
          }
          sp <- .plot_scatter_with_pi(
            x = xv,
            y = yv,
            row_ids = rids_all[ok],
            x_label = xlbl,
            y_label = ylbl,
            regression_type = "linear",
            show_ci = isTRUE(opts$scatter_plot_ci),
            ci_level = opts$scatter_plot_ci_level,
            show_pi = isTRUE(opts$scatter_plot_prediction_interval),
            pi_level = opts$scatter_plot_prediction_interval_level,
            marginal = isTRUE(opts$scatter_plot_density),
            width = 460L, height = 340L
          )
          pid <- if (p == 2L) "scatterPlot" else paste0("scatterPlot_", i, "_", j)
          if (!is.null(sp)) report$plot(pid, paste0(disp_vars[i], " vs ", disp_vars[j]), sp, width = 460L, height = 340L)
        }
      }
    } else {
      m_first <- methods[1L]
      smat <- diag(1, p)
      for (i in seq_len(p - 1L)) {
        for (j in (i + 1L):p) {
          r_ij <- core[[paste0(i, ":", j)]]$methods[[m_first]]$r
          smat[i, j] <- r_ij; smat[j, i] <- r_ij
        }
      }
      grid_df <- df_mat
      grid_lbls <- disp_vars
      if (has_partial) {
        ok_all <- stats::complete.cases(df_mat, Z_mat)
        if (sum(ok_all) >= 3L) {
          X_z <- cbind(1, as.matrix(Z_mat[ok_all, , drop = FALSE]))
          grid_df <- as.data.frame(lapply(df_mat[ok_all, , drop = FALSE], function(col) {
            as.numeric(stats::lm.fit(X_z, as.numeric(col))$residuals)
          }))
          grid_lbls <- paste0(disp_vars, " (Residuals)")
        }
      }
      grid_sp <- jaspGraphsNg::jg_correlation_matrix_grid(
        columns      = grid_df,
        var_labels   = grid_lbls,
        show_density = isTRUE(opts$scatter_plot_density),
        stat_mat     = smat,
        stat_prefix  = r_sym[[m_first]],
        cell_size    = 145L
      )
      if (!is.null(grid_sp)) {
        report$plot("scatterPlot", "Correlation Matrix Plot", grid_sp, width = 480L, height = 440L)
      }
    }
  }

  # Heatmap plot(s) for each selected correlation method
  if (isTRUE(opts$heatmap_plot)) {
    for (m in methods) {
      cmat <- diag(1, p)
      for (i in seq_len(p - 1L)) {
        for (j in (i + 1L):p) {
          r_ij <- core[[paste0(i, ":", j)]]$methods[[m]]$r
          cmat[i, j] <- r_ij; cmat[j, i] <- r_ij
        }
      }
      hm <- .plot_cor_heatmap(cmat, disp_vars, method_label = r_title[[m]], width = 440L, height = 360L)
      if (!is.null(hm)) {
        report$plot(paste0("heatmap_", m), paste0("Heatmap: ", r_title[[m]]), hm, width = 440L, height = 360L)
      }
    }
  }

  report
}
