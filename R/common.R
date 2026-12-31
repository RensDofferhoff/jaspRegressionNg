# Shared utilities for jaspRegressionNg (D11 _end token safe, zero legacy deps)

# Normalize optional variable selection from QML ("" or character(0) -> NULL).
.safe_var <- jaspNg::jasp_cell_str

# Decode a character vector of column keys into human-readable display names.
.col_disp <- function(data, cols) {
  if (length(cols) == 0L) return(character(0))
  vapply(as.character(cols), function(c) {
    if (!nzchar(c)) return("")
    d <- tryCatch(data$display_name(c), error = function(e) NULL)
    if (is.null(d) || !nzchar(d)) jaspNg::jasp_decode(c) else d
  }, character(1L), USE.NAMES = FALSE)
}

# Create a clean-closure function whose parent environment is empty/base-only.
.make_fn <- function(fn, ...) {
  env <- list2env(list(...), parent = asNamespace("stats"))
  env$.GlobalEnv <- .GlobalEnv
  environment(fn) <- env
  fn
}

# Normalize factor columns to unordered treatment-contrast factors while preserving level order.
.normalize_factors <- function(df, facs) {
  for (fc in facs) {
    f <- droplevels(jaspNg::jasp_to_factor(df[[fc]], ordered = FALSE))
    if (nlevels(f) >= 2L) stats::contrasts(f) <- stats::contr.treatment(levels(f))
    df[[fc]] <- f
  }
  df
}

# Emit an optional saved scale output column via jaspNg::jasp_emit_output_column().
.save_scale_col <- function(report, data, enabled, col_name, key, values, row_ids, description) {
  nm <- jaspNg::jasp_cell_str(col_name)
  if (!isTRUE(enabled) || is.null(nm)) return(invisible(NULL))
  jaspNg::jasp_emit_output_column(
    report = report,
    target = data,
    key = key,
    name = nm,
    values = as.numeric(values),
    row_ids = row_ids,
    column_type = "scale",
    description = description
  )
}

# Extract data frame with base 0-based row IDs preserved for output_column saving.
# Returns list(df = complete-case data frame without __row_id, row_ids = integer,
#              full_df = raw data frame, full_row_ids = integer).
.extract_df <- function(data, cols, complete = TRUE, na_cols = cols) {
  cols <- unique(as.character(cols[nzchar(cols)]))
  if (length(cols) == 0L) {
    return(list(
      df = data.frame(),
      row_ids = integer(0),
      full_df = data.frame(),
      full_row_ids = integer(0)
    ))
  }
  raw <- data$select(cols)$to_data_frame(include_row_id = TRUE)
  rids <- raw[["__row_id"]]
  if (is.null(rids)) rids <- seq_len(nrow(raw)) - 1L
  raw[["__row_id"]] <- NULL

  if (!complete) {
    return(list(df = raw, row_ids = as.integer(rids), full_df = raw, full_row_ids = as.integer(rids)))
  }

  chk_cols <- intersect(unique(as.character(na_cols)), names(raw))
  if (length(chk_cols) == 0L) {
    ok <- rep(TRUE, nrow(raw))
  } else {
    ok <- stats::complete.cases(raw[, chk_cols, drop = FALSE])
    for (cn in chk_cols) {
      v <- raw[[cn]]
      if (is.numeric(v)) ok <- ok & is.finite(v)
    }
  }
  list(
    df = raw[ok, , drop = FALSE],
    row_ids = as.integer(rids[ok]),
    full_df = raw,
    full_row_ids = as.integer(rids)
  )
}

# Build short ASCII column aliases (v1, v2, ...) so external stats packages
# (BAS, VGAM, logistf, emmeans) never see D11 _end tokens or Unicode symbols.
.make_alias_map <- function(df, cols, data) {
  cols <- unique(intersect(as.character(cols), names(df)))
  am <- jaspNg::jasp_alias_map(cols, prefix = "v")
  disp <- .col_disp(data, am$cols)
  list(
    safe_df = jaspNg::jasp_rename_to_safe(df[, am$cols, drop = FALSE], am),
    o2s = am$to_safe,
    s2o = am$to_orig,
    s2d = stats::setNames(disp, unname(am$to_safe)),
    o2d = stats::setNames(disp, am$cols),
    data = data
  )
}

# Translate a single model term (vector of original variable names) into safe alias syntax.
.term_to_safe <- function(term_vars, o2s) {
  term_vars <- as.character(term_vars)
  if (length(term_vars) == 2L && identical(term_vars[1L], term_vars[2L])) {
    return(paste0("I(", o2s[[term_vars[1L]]], "^2)"))
  }
  paste(unname(o2s[term_vars]), collapse = ":")
}

# Build a regression formula on safe aliases (delegating standard formulas to
# jaspNg::jasp_safe_formula while supporting quadratic I(v^2) and offset(v) terms).
.build_safe_formula <- function(dep_orig, terms_list, o2s, intercept = TRUE,
                                offset_orig = NULL, env = baseenv()) {
  has_quad <- length(terms_list) > 0L && any(vapply(
    terms_list,
    function(tv) length(tv) == 2L && identical(as.character(tv[1L]), as.character(tv[2L])),
    logical(1L)
  ))
  has_off <- !is.null(offset_orig) && nzchar(offset_orig) && (offset_orig %in% names(o2s))
  if (!has_quad && !has_off) {
    return(jaspNg::jasp_safe_formula(
      lhs = dep_orig, rhs_terms = terms_list, alias_map = o2s,
      intercept = intercept, env = env
    ))
  }
  lhs <- o2s[[dep_orig]]
  rhs_parts <- character(0)
  if (!isTRUE(intercept)) rhs_parts <- "0"
  if (length(terms_list) > 0L) {
    rhs_parts <- c(rhs_parts, vapply(terms_list, .term_to_safe, character(1L), o2s = o2s))
  } else if (isTRUE(intercept)) {
    rhs_parts <- "1"
  }
  if (has_off) rhs_parts <- c(rhs_parts, paste0("offset(", o2s[[offset_orig]], ")"))
  if (length(rhs_parts) == 0L) rhs_parts <- "1"
  stats::as.formula(paste(lhs, "~", paste(rhs_parts, collapse = " + ")), env = env)
}

# Normalize a single QML term element into a character vector of column names.
.extract_term_components <- function(x) {
  x <- jaspNg::jasp_unwrap_qml(x)
  if (is.list(x) && "components" %in% names(x)) x <- jaspNg::jasp_unwrap_qml(x$components)
  x <- jaspNg::jasp_unwrap_qml_recursive(x)
  if (is.list(x)) x <- unlist(x, recursive = TRUE, use.names = FALSE)
  x <- as.character(x)
  x[!is.na(x) & nzchar(x)]
}

# Parse RegressionLinear / RegressionLogistic hierarchical modelTerms into blocks.
.parse_reg_blocks <- function(model_terms_opt, covariates = character(0),
                              factors = character(0), quadratic_terms = FALSE,
                              nested = TRUE) {
  all_vars <- unique(c(as.character(covariates), as.character(factors)))
  all_vars <- all_vars[nzchar(all_vars)]
  model_terms_opt <- jaspNg::jasp_unwrap_qml(model_terms_opt)

  blocks <- list()
  if (is.list(model_terms_opt) && length(model_terms_opt) > 0L) {
    first_blk <- jaspNg::jasp_unwrap_qml(model_terms_opt[[1L]])
    first_comps <- if (is.list(first_blk) && ("components" %in% names(first_blk))) {
      jaspNg::jasp_unwrap_qml(first_blk$components)
    } else NULL
    is_block_list <- is.list(first_blk) && ("components" %in% names(first_blk)) &&
      (length(first_comps) == 0L || is.list(first_comps[[1L]]) || ("name" %in% names(first_blk)))
    if (is_block_list) {
      for (blk in model_terms_opt) {
        raw_terms <- jaspNg::jasp_unwrap_qml(jaspNg::jasp_unwrap_qml(blk)$components)
        parsed <- lapply(raw_terms, .extract_term_components)
        blocks[[length(blocks) + 1L]] <- parsed[lengths(parsed) > 0L]
      }
    } else {
      parsed <- lapply(model_terms_opt, .extract_term_components)
      blocks[[1L]] <- parsed[lengths(parsed) > 0L]
    }
  } else {
    blocks[[1L]] <- lapply(all_vars, identity)
  }

  if (isTRUE(quadratic_terms) && length(covariates) > 0L) {
    quads <- lapply(as.character(covariates[nzchar(covariates)]), function(v) c(v, v))
    last_i <- length(blocks)
    existing <- vapply(blocks[[last_i]], paste, character(1L), collapse = ":")
    for (q in quads) {
      if (!(paste(q, collapse = ":") %in% existing)) {
        blocks[[last_i]][[length(blocks[[last_i]]) + 1L]] <- q
      }
    }
  }

  if (isTRUE(nested) && length(blocks) > 1L) {
    cum_terms <- list()
    seen <- character(0)
    out <- vector("list", length(blocks))
    for (i in seq_along(blocks)) {
      for (t in blocks[[i]]) {
        key <- paste(t, collapse = "\x1f")
        if (!(key %in% seen)) {
          seen <- c(seen, key)
          cum_terms[[length(cum_terms) + 1L]] <- t
        }
      }
      out[[i]] <- cum_terms
    }
    return(out)
  }
  blocks
}

# Parse GLM / Bayesian Regression flat modelTerms list into (terms, is_nuisance).
.parse_flat_terms <- function(model_terms_opt, covariates = character(0),
                              factors = character(0)) {
  all_vars <- unique(c(as.character(covariates), as.character(factors)))
  all_vars <- all_vars[nzchar(all_vars)]
  parsed <- jaspNg::jasp_parse_model_terms(
    model_terms_opt,
    default_factors = character(0),
    default_covs = all_vars,
    include_interactions = FALSE,
    include_nuisance = TRUE
  )
  list(
    terms = lapply(parsed, `[[`, "components"),
    nuisance = vapply(parsed, function(x) isTRUE(x$is_nuisance), logical(1L))
  )
}

# Format fitted model coefficient names back to clean decoded display labels.
# Delegates standard/interaction/factor-level decoding to jaspNg::jasp_decode_model_term()
# while preserving quadratic x² labels, VGAM `:k` response suffixes, R-coerced numeric
# factor xlevels, and Classic GLM `style = "raw"` ("facGenderm") formatting.
.format_coef_labels <- function(coef_names, s2d, safe_df, xlevels = NULL,
                                style = c("paren", "raw"), s2o = NULL, data = NULL) {
  style <- match.arg(style)
  factor_cols <- names(safe_df)[vapply(safe_df, is.factor, logical(1L))]
  if (is.null(xlevels)) {
    xlevels <- stats::setNames(lapply(factor_cols, function(f) levels(safe_df[[f]])), factor_cols)
  }
  safe_keys <- names(s2d)[order(nchar(names(s2d)), decreasing = TRUE)]
  alias_map <- if (!is.null(s2o)) s2o else stats::setNames(names(s2d), names(s2d))
  disp_src <- if (!is.null(data) && !is.null(s2o)) data else s2d

  fmt_fallback_part <- function(part) {
    for (sk in safe_keys) {
      if (identical(part, sk)) return(s2d[[sk]])
      if (startsWith(part, sk)) {
        rest <- substr(part, nchar(sk) + 1L, nchar(part))
        if (!is.null(xlevels[[sk]]) && nzchar(rest)) {
          return(if (style == "paren") paste0(s2d[[sk]], " (", rest, ")") else paste0(s2d[[sk]], rest))
        }
      }
    }
    part
  }

  fmt_part <- function(part) {
    if (identical(part, "(Intercept)") || identical(part, "Intercept")) return(part)
    reg_q <- regmatches(part, regexec("^I\\((v[0-9]+)\\^2\\)$", part))[[1L]]
    if (length(reg_q) == 3L) return(paste0(s2d[[reg_q[2L]]], "\u00b2"))
    if (style == "paren") {
      dec <- jaspNg::jasp_decode_model_term(part, alias_map = alias_map, data = disp_src, sep = " * ")
      if (!identical(dec, part)) return(dec)
    }
    fmt_fallback_part(part)
  }

  vapply(coef_names, function(nm) {
    if (identical(nm, "(Intercept)") || identical(nm, "Intercept") || grepl("^\\(Intercept\\):", nm)) {
      return(nm)
    }
    vgam_suffix <- ""
    if (grepl(":[0-9]+$", nm) && !grepl("^I\\(", nm)) {
      cand_tail <- sub("^.*(:[0-9]+)$", "\\1", nm)
      cand_head <- substr(nm, 1L, nchar(nm) - nchar(cand_tail))
      parts_head <- strsplit(cand_head, ":", fixed = TRUE)[[1L]]
      if (all(vapply(parts_head, function(p) any(startsWith(p, names(s2d))) || p == "(Intercept)", logical(1L)))) {
        vgam_suffix <- cand_tail
        nm <- cand_head
      }
    }
    parts <- strsplit(nm, ":", fixed = TRUE)[[1L]]
    paste0(paste(vapply(parts, fmt_part, character(1L)), collapse = " * "), vgam_suffix)
  }, character(1L), USE.NAMES = FALSE)
}

# Format linear model equation string safely with decoded display names.
.format_equation <- function(dep_disp, coef_vec, s2d, safe_df, xlevels = NULL,
                             s2o = NULL, data = NULL) {
  lbls <- .format_coef_labels(names(coef_vec), s2d, safe_df, xlevels, style = "paren", s2o = s2o, data = data)
  parts <- character(0)
  for (i in seq_along(coef_vec)) {
    val <- coef_vec[[i]]
    if (is.na(val)) next
    nm <- lbls[i]
    val_str <- formatC(abs(val), digits = 3L, format = "f")
    if (nm == "(Intercept)") {
      parts <- c(parts, if (val < 0) paste0("-", val_str) else val_str)
    } else {
      sgn <- if (length(parts) == 0L) {
        if (val < 0) "-" else ""
      } else if (val < 0) " - " else " + "
      parts <- c(parts, paste0(sgn, val_str, " * ", nm))
    }
  }
  paste0(dep_disp, " = ", paste(parts, collapse = ""))
}

# Build a prediction grid varying one predictor while holding numeric predictors at mean
# and factor predictors at their reference level.
.make_pred_grid <- function(safe_df, vary_col, vary_vals) {
  nd <- safe_df[rep(1L, length(vary_vals)), , drop = FALSE]
  for (col_s in names(nd)) {
    if (is.numeric(safe_df[[col_s]])) {
      nd[[col_s]] <- mean(safe_df[[col_s]], na.rm = TRUE)
    } else if (is.factor(safe_df[[col_s]])) {
      nd[[col_s]] <- factor(levels(safe_df[[col_s]])[1L], levels = levels(safe_df[[col_s]]))
    }
  }
  nd[[vary_col]] <- if (is.factor(safe_df[[vary_col]])) {
    factor(vary_vals, levels = levels(safe_df[[vary_col]]))
  } else {
    vary_vals
  }
  nd
}

# Extract BCa (or percentile fallback) bootstrap CI bounds under sandbox guards.
.boot_ci_bounds <- function(b_obj, ci_level, index = 1L) {
  if (is.null(b_obj)) return(c(lower = NA_real_, upper = NA_real_))
  ci_b <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      boot::boot.ci(b_obj, index = index, conf = ci_level, type = c("bca", "perc")),
      single_core = FALSE, null_device = FALSE, suppress_warnings = TRUE
    ),
    error = function(e) NULL
  )
  if (!is.null(ci_b$bca)) return(c(lower = ci_b$bca[4L], upper = ci_b$bca[5L]))
  if (!is.null(ci_b$percent)) return(c(lower = ci_b$percent[4L], upper = ci_b$percent[5L]))
  c(lower = NA_real_, upper = NA_real_)
}

# Summarize bootstrapped coefficient SE and BCa/percentile CIs across all model coefficients.
.boot_coef_ci_summary <- function(b_obj, ci_level) {
  if (is.null(b_obj)) return(NULL)
  p <- length(b_obj$t0)
  b_se <- apply(b_obj$t, 2L, stats::sd, na.rm = TRUE)
  lo <- rep(NA_real_, p); hi <- rep(NA_real_, p)
  for (k in seq_len(p)) {
    bnds <- .boot_ci_bounds(b_obj, ci_level, index = k)
    lo[k] <- bnds[["lower"]]; hi[k] <- bnds[["upper"]]
  }
  list(se = b_se, lo = lo, hi = hi)
}

# Emit Casewise Diagnostics table shared by Linear, Logistic, and Generalized Linear Models.
.emit_casewise_table <- function(report, fit_obj, rids, std_res, observed, observed_is_str,
                                 dep_disp, predicted, residual, cooks, dffits, covratio, hat,
                                 dfbetas = NULL, xlevels = NULL, amap, opts,
                                 key_style = c("reg", "glm")) {
  key_style <- match.arg(key_style)
  n_obs <- length(predicted)
  mahal <- if (isTRUE(opts$mahalanobis)) {
    tryCatch({
      X_m <- stats::model.matrix(fit_obj)
      if ("(Intercept)" %in% colnames(X_m)) X_m <- X_m[, setdiff(colnames(X_m), "(Intercept)"), drop = FALSE]
      if (ncol(X_m) >= 1L) stats::mahalanobis(X_m, colMeans(X_m), stats::cov(X_m)) else rep(NA_real_, n_obs)
    }, error = function(e) rep(NA_real_, n_obs))
  } else rep(NA_real_, n_obs)

  dfb_mat <- if (isTRUE(opts$dfbetas)) {
    if (!is.null(dfbetas)) dfbetas else tryCatch(stats::dfbetas(fit_obj), error = function(e) NULL)
  } else NULL
  dfb_lbls <- if (!is.null(dfb_mat) && ncol(dfb_mat) > 0L) {
    .format_coef_labels(colnames(dfb_mat), amap$s2d, amap$safe_df, xlevels,
                        style = "paren", s2o = amap$s2o, data = amap$data)
  } else character(0)

  idx_keep <- switch(
    opts$residual_casewise_diagnostic_type,
    outliersOutside = which(abs(std_res) > opts$residual_casewise_diagnostic_z_threshold),
    cooksDistance = which(cooks > opts$residual_casewise_diagnostic_cooks_distance_threshold),
    allCases = seq_len(n_obs)
  )

  kmap <- if (key_style == "glm") {
    list(case = "caseN", std = "stdResidual", obs = "dependent", pred = "predicted",
         res = "residual", cooks = "cooksDistance", dffits = "dffits",
         cov = "covarianceRatio", lev = "leverage", mahal = "mahalanobis", dfb = "dfbeta_")
  } else {
    list(case = "case", std = "std_res", obs = "observed", pred = "predicted",
         res = "residual", cooks = "cooks", dffits = "dffits",
         cov = "covratio", lev = "leverage", mahal = "mahal", dfb = "dfb_")
  }

  cw_cols <- list(
    jaspNg::jasp_col(kmap$case, "Case Number", type = "int"),
    jaspNg::jasp_col(kmap$std, "Std. Residual", type = "number"),
    jaspNg::jasp_col(kmap$obs, dep_disp, type = if (isTRUE(observed_is_str)) "string" else "number"),
    jaspNg::jasp_col(kmap$pred, "Predicted Value", type = "number"),
    jaspNg::jasp_col(kmap$res, "Residual", type = "number"),
    jaspNg::jasp_col(kmap$cooks, "Cook's Distance", type = "number")
  )
  if (isTRUE(opts$dffits)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col(kmap$dffits, "DFFITS", type = "number")
  if (isTRUE(opts$covariance_ratio)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col(kmap$cov, "Covariance Ratio", type = "number")
  if (isTRUE(opts$leverage)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col(kmap$lev, "Leverage", type = "number")
  if (isTRUE(opts$mahalanobis)) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col(kmap$mahal, "Mahalanobis", type = "number")
  for (ki in seq_along(dfb_lbls)) {
    cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col(
      paste0(kmap$dfb, ki), sprintf("DFBETA (%s)", dfb_lbls[ki]), type = "number"
    )
  }

  df_cw <- data.frame(
    a = as.integer(rids[idx_keep] + 1L),
    b = as.numeric(std_res[idx_keep]),
    c = if (isTRUE(observed_is_str)) as.character(observed[idx_keep]) else as.numeric(observed[idx_keep]),
    d = as.numeric(predicted[idx_keep]),
    e = as.numeric(residual[idx_keep]),
    f = as.numeric(cooks[idx_keep]),
    stringsAsFactors = FALSE
  )
  names(df_cw) <- c(kmap$case, kmap$std, kmap$obs, kmap$pred, kmap$res, kmap$cooks)
  if (isTRUE(opts$dffits)) df_cw[[kmap$dffits]] <- as.numeric(dffits[idx_keep])
  if (isTRUE(opts$covariance_ratio)) df_cw[[kmap$cov]] <- as.numeric(covratio[idx_keep])
  if (isTRUE(opts$leverage)) df_cw[[kmap$lev]] <- as.numeric(hat[idx_keep])
  if (isTRUE(opts$mahalanobis)) df_cw[[kmap$mahal]] <- as.numeric(mahal[idx_keep])
  for (ki in seq_along(dfb_lbls)) {
    df_cw[[paste0(kmap$dfb, ki)]] <- as.numeric(dfb_mat[idx_keep, ki])
  }
  report$table("casewiseTable", "Casewise Diagnostics", columns = cw_cols, rows = df_cw)
}

# Vovk-Sellke maximum p-ratio (delegates directly to jaspStatsNg).
.vovk_sellke_mpr <- jaspStatsNg::js_vovk_sellke_mpr

# VIF / GVIF port matching car::vif / Classic .vif.default without legacy plotting deps.
# adjust_multi_df = TRUE: returns (GVIF^(1/(2*Df)))^2 (Fox & Monette VIF-equivalent scale for Linear Regression).
# adjust_multi_df = FALSE: returns raw GVIF (matching Classic RegressionLogistic / GLM Multicollinearity Diagnostics).
.vif_default <- function(mod, adjust_multi_df = TRUE) {
  X <- tryCatch(stats::model.matrix(mod), error = function(e) NULL)
  V <- tryCatch(stats::vcov(mod), error = function(e) NULL)
  if (is.null(X) || is.null(V) || any(is.na(stats::coef(mod)))) return(NULL)
  assign <- attr(X, "assign")
  term_labels <- attr(stats::terms(mod), "term.labels")
  if (length(term_labels) < 2L) return(NULL)
  if (identical(names(stats::coef(mod))[1L], "(Intercept)")) {
    V <- V[-1L, -1L, drop = FALSE]
    assign <- assign[-1L]
  }
  if (nrow(V) == 0L) return(NULL)
  R <- jaspStatsNg::js_cov2cor(V)
  detR <- det(R)
  if (!is.finite(detR) || detR <= 0) return(NULL)
  n_terms <- length(term_labels)
  vifs <- stats::setNames(numeric(n_terms), term_labels)
  for (i in seq_len(n_terms)) {
    subs <- which(assign == i)
    if (length(subs) == 0L) {
      vifs[i] <- NA_real_
      next
    }
    gvif <- det(R[subs, subs, drop = FALSE]) * det(R[-subs, -subs, drop = FALSE]) / detR
    df_i <- length(subs)
    if (isTRUE(adjust_multi_df) && df_i > 1L) gvif <- (gvif^(1 / (2 * df_i)))^2
    vifs[i] <- gvif
  }
  vifs
}

# Collinearity diagnostics (Belsley-Kuh-Welsch eigenvalues, condition index, variance proportions).
.collinearity_diagnostics <- function(mod) {
  X <- tryCatch(stats::model.matrix(mod), error = function(e) NULL)
  if (is.null(X) || ncol(X) < 1L) return(NULL)
  norms <- sqrt(colSums(X^2))
  if (any(norms == 0)) return(NULL)
  Z <- sweep(X, 2L, norms, "/")
  e <- eigen(crossprod(Z), symmetric = TRUE)
  eig <- pmax(e$values, 0)
  cond <- if (eig[1L] > 0) sqrt(eig[1L] / pmax(eig, .Machine$double.eps)) else rep(NA_real_, length(eig))
  phi <- sweep(e$vectors^2, 2L, pmax(eig, .Machine$double.eps), "/")
  var_prop <- t(sweep(phi, 1L, rowSums(phi), "/"))
  colnames(var_prop) <- colnames(X)
  list(eigenvalue = eig, cond_index = cond, var_proportions = var_prop)
}

# Durbin-Watson statistic, lag-1 autocorrelation, and normal/exact two-sided p-value.
.durbin_watson <- function(mod) {
  r <- stats::residuals(mod)
  n <- length(r)
  ss <- sum(r^2)
  if (n < 3L || ss <= 0) return(list(ac = NA_real_, dw = NA_real_, p = NA_real_))
  dw <- sum(diff(r)^2) / ss
  ac <- sum(r[-1L] * r[-n]) / ss
  p_val <- tryCatch(
    lmtest::dwtest(mod, alternative = "two.sided", iterations = 100L)$p.value,
    error = function(e) NA_real_
  )
  list(ac = ac, dw = dw, p = p_val)
}

# Compute summary statistics (N, mean, SD, SE) for a set of numeric variables as a data.frame.
.numeric_descriptives <- function(df_orig, cols, data) {
  cols <- unique(as.character(cols[nzchar(cols)]))
  cols <- cols[vapply(cols, function(c) is.numeric(df_orig[[c]]) || is.integer(df_orig[[c]]), logical(1L))]
  if (length(cols) == 0L) {
    return(data.frame(var = character(0), N = integer(0), mean = numeric(0), SD = numeric(0), SE = numeric(0), stringsAsFactors = FALSE))
  }
  ms_list <- lapply(cols, function(c) jaspStatsNg::js_safe_mean_and_std(df_orig[[c]]))
  ns <- vapply(ms_list, function(m) as.integer(m$n), integer(1L))
  sds <- vapply(ms_list, `[[`, numeric(1L), "sd")
  data.frame(
    var = .col_disp(data, cols),
    N = ns,
    mean = vapply(ms_list, `[[`, numeric(1L), "mean"),
    SD = sds,
    SE = ifelse(ns > 1L, sds / sqrt(ns), NA_real_),
    stringsAsFactors = FALSE
  )
}

# Summary SE table helper for grouped error-bar descriptive plots.
.summary_se <- function(df, measurevar, groupvars, conf_interval = 0.95) {
  keep <- df[, c(measurevar, groupvars), drop = FALSE]
  keep <- keep[stats::complete.cases(keep), , drop = FALSE]
  if (nrow(keep) == 0L) return(data.frame())
  grp_list <- stats::setNames(lapply(groupvars, function(g) keep[[g]]), groupvars)
  out <- stats::aggregate(keep[[measurevar]], by = grp_list, FUN = mean)
  val_col <- ncol(out)
  names(out)[val_col] <- "mean"
  out$N <- as.numeric(stats::aggregate(keep[[measurevar]], by = grp_list, FUN = length)[[val_col]])
  out$sd <- as.numeric(stats::aggregate(keep[[measurevar]], by = grp_list, FUN = stats::sd)[[val_col]])
  out$se <- out$sd / sqrt(out$N)
  out$ci <- out$se * stats::qt(conf_interval / 2 + 0.5, pmax(out$N - 1, 1))
  out
}

# Binary classification confusion & ROC/PR performance metrics + exact Hand (2009) H-measure
# matching Classic regressionlogistic.R & hmeasure.R (Beta(2, 1 + pi0 / pi1) analytic integration).
.hmeasure_single <- function(y01, s) {
  y01 <- as.integer(y01); s <- as.numeric(s)
  n <- length(y01)
  n1 <- sum(y01 == 1L); n0 <- n - n1
  if (n0 == 0L || n1 == 0L) return(NA_real_)
  pi1 <- n1 / n; pi0 <- n0 / n
  shape1 <- 2.0; shape2 <- 1.0 + (pi0 / pi1)

  score_dists <- function(y_arr, s_arr) {
    uniq <- sort(unique(s_arr))
    inv <- match(s_arr, uniq)
    s1 <- as.numeric(tabulate(inv[y_arr == 1L], nbins = length(uniq))) / n1
    s0 <- as.numeric(tabulate(inv[y_arr == 0L], nbins = length(uniq))) / n0
    s1 <- c(0.0, s1, max(0.0, 1.0 - sum(s1)))
    s0 <- c(0.0, s0, max(0.0, 1.0 - sum(s0)))
    list(F0 = cumsum(s0), F1 = cumsum(s1), s0 = s0, s1 = s1)
  }

  sd_res <- score_dists(y01, s)
  if ((1.0 - sum(sd_res$s0 * (sd_res$F1 - 0.5 * sd_res$s1))) < 0.5) {
    sd_res <- score_dists(y01, 1.0 - s)
  }

  ch <- grDevices::chull(1.0 - sd_res$F0, pmax(1.0 - sd_res$F1, 1.0 - sd_res$F0))
  G0 <- 1.0 - sd_res$F0[ch]; G1 <- 1.0 - sd_res$F1[ch]
  hc <- length(G0)
  if (hc < 2L) return(0.0)

  b00 <- beta(shape1, shape2)
  b10 <- beta(1.0 + shape1, shape2)
  b01 <- beta(shape1, 1.0 + shape2)

  cost <- numeric(hc + 1L)
  cost[hc + 1L] <- 1.0
  for (i in 2:hc) {
    num <- pi1 * (G1[i] - G1[i - 1L])
    den <- pi0 * (G0[i] - G0[i - 1L]) + num
    cost[i] <- if (den != 0.0) num / den else 0.0
  }
  c_clip <- pmin(pmax(cost, 0.0), 1.0)
  b0 <- stats::pbeta(c_clip, 1.0 + shape1, shape2) * b10 / b00
  b1 <- stats::pbeta(c_clip, shape1, 1.0 + shape2) * b01 / b00
  LH <- sum(pi0 * (1.0 - G0) * diff(b0) + pi1 * G1 * diff(b1))
  B0 <- stats::pbeta(pi1, 1.0 + shape1, shape2) * b10 / b00
  B1 <- (stats::pbeta(1.0, shape1, 1.0 + shape2) - stats::pbeta(pi1, shape1, 1.0 + shape2)) * b01 / b00
  denom <- pi0 * B0 + pi1 * B1
  if (!is.finite(denom) || denom <= 0.0) return(NA_real_)
  1.0 - LH / denom
}

.classification_metrics <- function(y01, probs, cutoff = 0.5) {
  y01 <- as.integer(y01); probs <- as.numeric(probs)
  ok <- !is.na(y01) & !is.na(probs)
  y01 <- y01[ok]; probs <- probs[ok]
  pred <- as.integer(probs >= cutoff)
  tp <- sum(y01 == 1L & pred == 1L); tn <- sum(y01 == 0L & pred == 0L)
  fp <- sum(y01 == 0L & pred == 1L); fn <- sum(y01 == 1L & pred == 0L)
  sens <- if ((tp + fn) > 0L) tp / (tp + fn) else NA_real_
  spec <- if ((tn + fp) > 0L) tn / (tn + fp) else NA_real_
  prec <- if ((tp + fp) > 0L) tp / (tp + fp) else NA_real_
  f1 <- if (!is.na(prec) && !is.na(sens) && (prec + sens) > 0) 2 * prec * sens / (prec + sens) else NA_real_
  n1 <- sum(y01 == 1L); n0 <- sum(y01 == 0L)
  auc <- if (n1 > 0L && n0 > 0L) (sum(rank(probs)[y01 == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0) else NA_real_
  list(
    confusion = matrix(c(tn, fp, fn, tp), nrow = 2L, byrow = TRUE),
    accuracy = (tp + tn) / length(y01), auc = auc, sensitivity = sens, specificity = spec,
    precision = prec, f_measure = f1, brier = mean((probs - y01)^2),
    h_measure = .hmeasure_single(y01, probs)
  )
}

# Exact matched-model inclusion Bayes factor delegating to log-space jaspBayesNg::jb_matched_inclusion_bfs.
.matched_inclusion_bfs <- function(post_probs, prior_probs, which_mat, term_names = NULL,
                                   col_groups = NULL, log_post_probs = NULL, log_prior_probs = NULL) {
  lp <- if (!is.null(log_post_probs)) as.numeric(log_post_probs) else log(pmax(as.numeric(post_probs), 0.0))
  lpr <- if (!is.null(log_prior_probs)) as.numeric(log_prior_probs) else log(pmax(as.numeric(prior_probs), 0.0))
  jaspBayesNg::jb_matched_inclusion_bfs(
    which_mat = which_mat, log_post_probs = lp, log_prior_probs = lpr,
    col_groups = col_groups, normalize_matched = TRUE
  )
}

# Self-contained forward / backward / stepwise linear regression engine.
.step_lm_models <- function(dep_s, cand_terms, nuis_terms, o2s, safe_df, w_vec = NULL,
                            intercept = TRUE, method = c("backward", "forward", "stepwise"),
                            crit_type = c("pValue", "fValue"),
                            p_entry = 0.05, p_rem = 0.10, f_entry = 3.84, f_rem = 2.71) {
  method <- match.arg(method)
  crit_type <- match.arg(crit_type)
  fit_terms <- function(tlist) {
    fit_env <- new.env(parent = asNamespace("stats"))
    fit_env$safe_df <- safe_df; fit_env$.w <- w_vec
    f <- .build_safe_formula(dep_s, tlist, o2s, intercept = intercept, env = fit_env)
    if (is.null(w_vec)) stats::lm(f, data = safe_df) else stats::lm(f, data = safe_df, weights = .w)
  }

  t_key <- function(t) paste(t, collapse = "\x1f")
  pool_terms <- cand_terms[!(vapply(cand_terms, t_key, character(1L)) %in% vapply(nuis_terms, t_key, character(1L)))]

  find_best_drop <- function(cur_fit, act_idx) {
    d1 <- stats::drop1(cur_fit, test = "F")
    best_drop <- NULL
    worst_val <- if (crit_type == "pValue") -Inf else Inf
    for (idx in act_idx) {
      s_term <- .term_to_safe(pool_terms[[idx]], o2s)
      if (!(s_term %in% rownames(d1))) next
      fval <- d1[s_term, "F value"]; pval <- d1[s_term, "Pr(>F)"]
      if (is.na(pval)) return(idx)
      if (crit_type == "pValue" && pval > p_rem && pval > worst_val) {
        worst_val <- pval; best_drop <- idx
      } else if (crit_type == "fValue" && fval < f_rem && fval < worst_val) {
        worst_val <- fval; best_drop <- idx
      }
    }
    best_drop
  }

  models <- list()
  if (method == "backward") {
    active <- rep(TRUE, length(pool_terms))
    models[[1L]] <- list(terms = c(nuis_terms, pool_terms), fit = fit_terms(c(nuis_terms, pool_terms)))
    repeat {
      jaspNg::jasp_check_cancelled()
      act_idx <- which(active)
      if (length(act_idx) == 0L) break
      best_drop <- find_best_drop(models[[length(models)]]$fit, act_idx)
      if (is.null(best_drop)) break
      active[best_drop] <- FALSE
      next_terms <- c(nuis_terms, pool_terms[active])
      models[[length(models) + 1L]] <- list(terms = next_terms, fit = fit_terms(next_terms))
    }
  } else {
    active <- rep(FALSE, length(pool_terms))
    models[[1L]] <- list(terms = nuis_terms, fit = fit_terms(nuis_terms))
    repeat {
      jaspNg::jasp_check_cancelled()
      inact_idx <- which(!active)
      if (length(inact_idx) == 0L) break
      cur_fit <- models[[length(models)]]$fit
      scope_f <- .build_safe_formula(dep_s, c(nuis_terms, pool_terms), o2s,
                                     intercept = intercept, env = environment(stats::formula(cur_fit)))
      a1 <- stats::add1(cur_fit, scope = scope_f, test = "F")
      best_add <- NULL
      best_val <- if (crit_type == "pValue") Inf else -Inf
      for (idx in inact_idx) {
        s_term <- .term_to_safe(pool_terms[[idx]], o2s)
        if (!(s_term %in% rownames(a1))) next
        fval <- a1[s_term, "F value"]; pval <- a1[s_term, "Pr(>F)"]
        if (is.na(pval)) next
        if (crit_type == "pValue" && pval < p_entry && pval < best_val) {
          best_val <- pval; best_add <- idx
        } else if (crit_type == "fValue" && fval > f_entry && fval > best_val) {
          best_val <- fval; best_add <- idx
        }
      }
      if (is.null(best_add)) break
      active[best_add] <- TRUE
      next_terms <- c(nuis_terms, pool_terms[active])
      cur_fit <- fit_terms(next_terms)
      models[[length(models) + 1L]] <- list(terms = next_terms, fit = cur_fit)

      if (method == "stepwise") {
        repeat {
          jaspNg::jasp_check_cancelled()
          act_idx <- which(active)
          if (length(act_idx) <= 1L) break
          best_drop <- find_best_drop(cur_fit, act_idx)
          if (is.null(best_drop)) break
          active[best_drop] <- FALSE
          next_terms <- c(nuis_terms, pool_terms[active])
          cur_fit <- fit_terms(next_terms)
          models[[length(models) + 1L]] <- list(terms = next_terms, fit = cur_fit)
        }
      }
    }
  }
  models
}

# Self-contained AIC stepping for GLM (logistic regression) matching MASS::stepAIC cleanly.
.step_glm_models <- function(dep_orig, cand_terms, nuis_terms, o2s, safe_df, w_vec = NULL,
                             intercept = TRUE, method = c("backward", "forward", "stepwise")) {
  method <- match.arg(method)
  fit_terms <- function(tlist) {
    fit_env <- new.env(parent = asNamespace("stats"))
    fit_env$safe_df <- safe_df; fit_env$.w <- w_vec
    f <- .build_safe_formula(dep_orig, tlist, o2s, intercept = intercept, env = fit_env)
    if (is.null(w_vec)) stats::glm(f, data = safe_df, family = stats::binomial())
    else stats::glm(f, data = safe_df, family = stats::binomial(), weights = .w)
  }
  t_key <- function(t) paste(t, collapse = "\x1f")
  pool_terms <- cand_terms[!(vapply(cand_terms, t_key, character(1L)) %in% vapply(nuis_terms, t_key, character(1L)))]

  models <- list()
  if (method == "backward") {
    active <- rep(TRUE, length(pool_terms))
    models[[1L]] <- list(terms = c(nuis_terms, pool_terms), fit = fit_terms(c(nuis_terms, pool_terms)))
    repeat {
      jaspNg::jasp_check_cancelled()
      act_idx <- which(active)
      if (length(act_idx) == 0L) break
      best_drop <- NULL; best_aic <- stats::AIC(models[[length(models)]]$fit)
      for (idx in act_idx) {
        cand_act <- active; cand_act[idx] <- FALSE
        ca <- stats::AIC(fit_terms(c(nuis_terms, pool_terms[cand_act])))
        if (is.finite(ca) && ca < best_aic - 1e-8) { best_aic <- ca; best_drop <- idx }
      }
      if (is.null(best_drop)) break
      active[best_drop] <- FALSE
      nt <- c(nuis_terms, pool_terms[active])
      models[[length(models) + 1L]] <- list(terms = nt, fit = fit_terms(nt))
    }
  } else {
    active <- rep(FALSE, length(pool_terms))
    models[[1L]] <- list(terms = nuis_terms, fit = fit_terms(nuis_terms))
    repeat {
      jaspNg::jasp_check_cancelled()
      best_action <- NULL; best_idx <- NULL; best_aic <- stats::AIC(models[[length(models)]]$fit)
      for (idx in which(!active)) {
        cand_act <- active; cand_act[idx] <- TRUE
        ca <- stats::AIC(fit_terms(c(nuis_terms, pool_terms[cand_act])))
        if (is.finite(ca) && ca < best_aic - 1e-8) { best_aic <- ca; best_action <- "add"; best_idx <- idx }
      }
      if (method == "stepwise") {
        for (idx in which(active)) {
          cand_act <- active; cand_act[idx] <- FALSE
          ca <- stats::AIC(fit_terms(c(nuis_terms, pool_terms[cand_act])))
          if (is.finite(ca) && ca < best_aic - 1e-8) { best_aic <- ca; best_action <- "drop"; best_idx <- idx }
        }
      }
      if (is.null(best_action)) break
      active[best_idx] <- (best_action == "add")
      nt <- c(nuis_terms, pool_terms[active])
      models[[length(models) + 1L]] <- list(terms = nt, fit = fit_terms(nt))
    }
  }
  models
}
