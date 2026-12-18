# Shared utilities for jaspRegressionNg (D11 _end token safe, zero legacy deps)

# Wrap a column or symbol name in backticks for safe formula construction.
.bt <- function(x) {
  x <- as.character(x)
  ifelse(nzchar(x), paste0("`", gsub("`", "``", x, fixed = TRUE), "`"), x)
}

# Normalize optional variable selection from QML ("" or character(0) -> NULL).
.safe_var <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NULL)
  x <- as.character(x[1L])
  if (is.na(x) || !nzchar(trimws(x))) return(NULL)
  x
}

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

# Extract data frame with base 0-based row IDs preserved for output_column saving.
# Returns list(df = complete-case data frame without __row_id, row_ids = integer,
#              full_df = raw data frame, full_row_ids = integer, col_names = cols).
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
  sub <- data$select(cols)
  raw <- sub$to_data_frame(include_row_id = TRUE)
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
  safe <- paste0("v", seq_along(cols))
  o2s <- stats::setNames(safe, cols)
  s2o <- stats::setNames(cols, safe)
  disp <- .col_disp(data, cols)
  s2d <- stats::setNames(disp, safe)
  o2d <- stats::setNames(disp, cols)
  safe_df <- df[, cols, drop = FALSE]
  names(safe_df) <- safe
  list(safe_df = safe_df, o2s = o2s, s2o = s2o, s2d = s2d, o2d = o2d)
}

# Translate a single model term (vector of original variable names) into safe alias syntax.
.term_to_safe <- function(term_vars, o2s) {
  term_vars <- as.character(term_vars)
  # Support quadratic terms encoded as I(var^2) or two identical var names
  if (length(term_vars) == 2L && identical(term_vars[1L], term_vars[2L])) {
    s <- o2s[[term_vars[1L]]]
    return(paste0("I(", s, "^2)"))
  }
  paste(unname(o2s[term_vars]), collapse = ":")
}

# Format a term (vector of safe aliases or display names) for display output.
.term_disp <- function(term_vars, o2d, sep = " * ") {
  term_vars <- as.character(term_vars)
  if (length(term_vars) == 2L && identical(term_vars[1L], term_vars[2L])) {
    return(paste0(o2d[[term_vars[1L]]], "\u00b2"))
  }
  paste(unname(o2d[term_vars]), collapse = sep)
}

# Build a regression formula on safe aliases.
.build_safe_formula <- function(dep_orig, terms_list, o2s, intercept = TRUE,
                                offset_orig = NULL, env = baseenv()) {
  lhs <- o2s[[dep_orig]]
  rhs_parts <- character(0)
  if (!isTRUE(intercept)) rhs_parts <- "0"
  if (length(terms_list) > 0L) {
    term_strs <- vapply(terms_list, .term_to_safe, character(1L), o2s = o2s)
    rhs_parts <- c(rhs_parts, term_strs)
  } else if (isTRUE(intercept)) {
    rhs_parts <- "1"
  }
  if (!is.null(offset_orig) && nzchar(offset_orig) && offset_orig %in% names(o2s)) {
    rhs_parts <- c(rhs_parts, paste0("offset(", o2s[[offset_orig]], ")"))
  }
  if (length(rhs_parts) == 0L) rhs_parts <- "1"
  f_str <- paste(lhs, "~", paste(rhs_parts, collapse = " + "))
  stats::as.formula(f_str, env = env)
}

# Unwrap QML AssignedVariables / TypedValue wrapper objects: list(value=..., types=...).
.unwrap_qml_val <- function(x) {
  while (is.list(x) && !is.null(names(x)) && ("value" %in% names(x)) &&
         any(c("types", "optionKey") %in% names(x))) {
    x <- x[["value"]]
  }
  x
}

# Normalize a single QML term element (can be list(components=..., isNuisance=...),
# QML list(value=..., types=...), character vector, or single string) into a character
# vector of column names.
.extract_term_components <- function(x) {
  x <- .unwrap_qml_val(x)
  if (is.list(x) && "components" %in% names(x)) {
    x <- .unwrap_qml_val(x$components)
  }
  if (is.list(x)) {
    parts <- unlist(lapply(x, function(el) {
      u <- .unwrap_qml_val(el)
      if (is.list(u)) unlist(lapply(u, .unwrap_qml_val), recursive = TRUE, use.names = FALSE)
      else u
    }), use.names = FALSE)
    x <- parts
  }
  x <- as.character(x)
  x[!is.na(x) & nzchar(x)]
}

# Parse RegressionLinear / RegressionLogistic hierarchical modelTerms into blocks.
# Supports both Classic JASP block structure:
#   list(list(components=list("a","b")), list(components=list("c")))
# and live QML wrapped components (`list(value=..., types=...)`), flat term lists, or empty default.
.parse_reg_blocks <- function(model_terms_opt, covariates = character(0),
                              factors = character(0), quadratic_terms = FALSE,
                              nested = TRUE) {
  all_vars <- c(as.character(covariates), as.character(factors))
  all_vars <- unique(all_vars[nzchar(all_vars)])
  model_terms_opt <- .unwrap_qml_val(model_terms_opt)

  blocks <- list()
  if (is.list(model_terms_opt) && length(model_terms_opt) > 0L) {
    first_blk <- .unwrap_qml_val(model_terms_opt[[1L]])
    first_comps <- if (is.list(first_blk) && ("components" %in% names(first_blk))) {
      .unwrap_qml_val(first_blk$components)
    } else {
      NULL
    }
    # Distinguish block list vs flat term list
    is_block_list <- is.list(first_blk) &&
      ("components" %in% names(first_blk)) &&
      (length(first_comps) == 0L ||
       is.list(first_comps[[1L]]) ||
       ("name" %in% names(first_blk)))
    if (is_block_list) {
      for (blk in model_terms_opt) {
        blk <- .unwrap_qml_val(blk)
        raw_terms <- .unwrap_qml_val(blk$components)
        parsed <- list()
        if (length(raw_terms) > 0L) {
          for (t in raw_terms) {
            comp <- .extract_term_components(t)
            if (length(comp) > 0L) parsed[[length(parsed) + 1L]] <- comp
          }
        }
        blocks[[length(blocks) + 1L]] <- parsed
      }
    } else {
      parsed <- lapply(model_terms_opt, .extract_term_components)
      parsed <- parsed[lengths(parsed) > 0L]
      blocks[[1L]] <- parsed
    }
  } else {
    parsed <- lapply(all_vars, function(v) v)
    blocks[[1L]] <- parsed
  }

  # Remove completely empty trailing/duplicate blocks if only 1 default? Wait:
  # Classic keeps Model 0 (null/empty block) explicitly when passed in QML.
  # Append quadratic terms for numeric covariates if requested.
  if (isTRUE(quadratic_terms) && length(covariates) > 0L) {
    quads <- lapply(as.character(covariates[nzchar(covariates)]), function(v) c(v, v))
    last_i <- length(blocks)
    existing <- vapply(blocks[[last_i]], paste, character(1L), collapse = ":")
    for (q in quads) {
      qs <- paste(q, collapse = ":")
      if (!(qs %in% existing)) {
        blocks[[last_i]][[length(blocks[[last_i]]) + 1L]] <- q
      }
    }
  }

  # If nested = TRUE, cumulative blocks inherit prior blocks' terms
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
  if (!is.list(model_terms_opt) || length(model_terms_opt) == 0L) {
    return(list(
      terms = lapply(all_vars, function(v) v),
      nuisance = rep(FALSE, length(all_vars))
    ))
  }
  terms <- list()
  nuis <- logical(0)
  for (el in model_terms_opt) {
    comp <- .extract_term_components(el)
    if (length(comp) > 0L) {
      terms[[length(terms) + 1L]] <- comp
      nuis <- c(nuis, is.list(el) && isTRUE(el$isNuisance))
    }
  }
  list(terms = terms, nuisance = nuis)
}

# Format fitted model coefficient names back to clean decoded display labels
# without raw `v1` aliases or ambiguous numeric-factor concatenation unless requested.
# style = "paren": "facGender (m)"  (Linear/Logistic/Bayesian Regression)
# style = "raw":   "facGenderm"     (GLM Estimates table matching Classic)
.format_coef_labels <- function(coef_names, s2d, safe_df, xlevels = NULL,
                                style = c("paren", "raw")) {
  style <- match.arg(style)
  factor_cols <- names(safe_df)[vapply(safe_df, is.factor, logical(1L))]
  if (is.null(xlevels)) {
    xlevels <- stats::setNames(lapply(factor_cols, function(f) levels(safe_df[[f]])), factor_cols)
  }

  fmt_part <- function(part) {
    if (identical(part, "(Intercept)") || identical(part, "Intercept")) {
      return(part)
    }
    # Handle quadratic I(v1^2)
    m_quad <- regexec("^I\\((v[0-9]+)\\^2\\)$", part)
    reg_q <- regmatches(part, m_quad)[[1L]]
    if (length(reg_q) == 3L) {
      return(paste0(s2d[[reg_q[2L]]], "\u00b2"))
    }
    # Match safe variable prefix + optional factor level
    # Check longest safe keys first to avoid v1 matching v10
    safe_keys <- names(s2d)[order(nchar(names(s2d)), decreasing = TRUE)]
    for (sk in safe_keys) {
      if (identical(part, sk)) {
        return(s2d[[sk]])
      }
      if (startsWith(part, sk)) {
        rest <- substr(part, nchar(sk) + 1L, nchar(part))
        # Check if rest matches a known level of factor sk (or polynomial/contrast suffix)
        lvls <- xlevels[[sk]]
        if (!is.null(lvls) && (rest %in% lvls || nzchar(rest))) {
          if (style == "paren") {
            return(paste0(s2d[[sk]], " (", rest, ")"))
          } else {
            return(paste0(s2d[[sk]], rest))
          }
        }
      }
    }
    part
  }

  vapply(coef_names, function(nm) {
    if (identical(nm, "(Intercept)") || identical(nm, "Intercept")) return(nm)
    # Handle VGAM multivariate/ordinal intercept names like (Intercept):1
    if (grepl("^\\(Intercept\\):", nm)) {
      return(nm)
    }
    # Handle VGAM predictor suffix ":1", ":2" ONLY when trailing after known colon or at end
    vgam_suffix <- ""
    if (grepl(":[0-9]+$", nm) && !grepl("^I\\(", nm)) {
      # Distinguish VGAM response category suffix from interaction if not matching a variable
      cand_tail <- sub("^.*(:[0-9]+)$", "\\1", nm)
      cand_head <- substr(nm, 1L, nchar(nm) - nchar(cand_tail))
      parts_head <- strsplit(cand_head, ":", fixed = TRUE)[[1L]]
      if (all(vapply(parts_head, function(p) any(startsWith(p, names(s2d))) || p == "(Intercept)", logical(1L)))) {
        vgam_suffix <- cand_tail
        nm <- cand_head
      }
    }
    parts <- strsplit(nm, ":", fixed = TRUE)[[1L]]
    out <- paste(vapply(parts, fmt_part, character(1L)), collapse = " * ")
    paste0(out, vgam_suffix)
  }, character(1L), USE.NAMES = FALSE)
}

# Format linear model equation string safely with decoded display names.
.format_equation <- function(dep_disp, coef_vec, s2d, safe_df, xlevels = NULL) {
  lbls <- .format_coef_labels(names(coef_vec), s2d, safe_df, xlevels, style = "paren")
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
      } else {
        if (val < 0) " - " else " + "
      }
      parts <- c(parts, paste0(sgn, val_str, " * ", nm))
    }
  }
  paste0(dep_disp, " = ", paste(parts, collapse = ""))
}

# Vovk-Sellke maximum p-ratio (MPR = 1/(-e*p*log(p)) for p < 1/e, else 1).
.vovk_sellke_mpr <- function(p) {
  out <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  if (!any(ok)) return(out)
  p_ok <- p[ok]
  e_inv <- exp(-1)
  res <- rep(1, length(p_ok))
  small <- p_ok > 0 & p_ok < e_inv
  res[small] <- -1 / (exp(1) * p_ok[small] * log(p_ok[small]))
  res[p_ok <= 0] <- Inf
  out[ok] <- res
  out
}

# Pure-R vectorized Kendall concordance sum vector matching Classic src/concordances.cpp.
# Returns numeric vector C where C[i] = sum_{j != i} sign((x_i - x_j) * (y_i - y_j)).
.concordance_vector <- function(x, y) {
  n <- length(x)
  if (n < 2L) return(rep(0, n))
  x <- as.numeric(x)
  y <- as.numeric(y)
  out <- numeric(n)
  block <- 256L
  starts <- seq.int(1L, n, by = block)
  for (s in starts) {
    jaspNg::jasp_check_cancelled()
    e <- min(s + block - 1L, n)
    idx <- s:e
    dx <- outer(x[idx], x, "-")
    dy <- outer(y[idx], y, "-")
    out[idx] <- rowSums(sign(dx) * sign(dy))
  }
  out
}

# Correlation CI helper matching Classic jaspRegression (Pearson Fisher z, Spearman Fieller,
# Kendall concordance SE).
.correlation_ci <- function(r, n, x = NULL, y = NULL, method = c("pearson", "spearman", "kendall"),
                            ci_level = 0.95, alternative = c("twoSided", "greater", "less")) {
  method <- match.arg(method)
  alternative <- match.arg(alternative)
  if (is.na(r) || is.na(n) || n < 4L) return(c(lower = NA_real_, upper = NA_real_))
  alpha <- 1 - ci_level
  z_crit <- if (alternative == "twoSided") {
    stats::qnorm(alpha / 2, lower.tail = FALSE)
  } else {
    stats::qnorm(alpha, lower.tail = FALSE)
  }
  if (method == "pearson") {
    if (abs(r) >= 1) {
      lo <- if (r > 0) 1 else -1
      up <- lo
    } else {
      z <- atanh(r)
      se <- 1 / sqrt(n - 3)
      lo <- tanh(z - z_crit * se)
      up <- tanh(z + z_crit * se)
    }
  } else if (method == "spearman") {
    if (abs(r) >= 1) {
      lo <- if (r > 0) 1 else -1
      up <- lo
    } else {
      z <- atanh(r)
      se <- 1 / sqrt(n - 3)
      lo <- tanh(z - z_crit * se)
      up <- tanh(z + z_crit * se)
    }
  } else {
    conc <- .concordance_vector(x, y)
    sigma_sq <- (2 * (n - 2) * stats::var(conc) / (n * (n - 1)) + 1 - r^2) * 2 / (n * (n - 1))
    if (!is.finite(sigma_sq) || sigma_sq < 0) return(c(lower = NA_real_, upper = NA_real_))
    se <- sqrt(sigma_sq)
    lo <- max(-1, r - z_crit * se)
    up <- min(1, r + z_crit * se)
  }
  if (alternative == "greater") up <- 1
  if (alternative == "less") lo <- -1
  c(lower = lo, upper = up)
}

# Multivariate normality Shapiro-Wilk test using mvShapiroTest::mvShapiro.Test.
.multivariate_shapiro <- function(mat) {
  mat <- as.matrix(mat)
  mat <- mat[stats::complete.cases(mat), , drop = FALSE]
  if (nrow(mat) < 12L || nrow(mat) > 5000L || ncol(mat) < 2L) {
    return(list(statistic = NA_real_, p.value = NA_real_))
  }
  res <- tryCatch(mvShapiroTest::mvShapiro.Test(mat), error = function(e) NULL)
  if (is.null(res)) return(list(statistic = NA_real_, p.value = NA_real_))
  list(statistic = unname(as.numeric(res$statistic)), p.value = unname(as.numeric(res$p.value)))
}

# Royston multivariate normality test (Royston 1995, pure R stats).
.royston_test <- function(mat) {
  mat <- as.matrix(mat)
  mat <- mat[stats::complete.cases(mat), , drop = FALSE]
  n <- nrow(mat); p <- ncol(mat)
  if (n < 4L || n > 2000L || p < 2L) return(list(statistic = NA_real_, p.value = NA_real_))
  z <- vapply(seq_len(p), function(j) {
    w <- stats::shapiro.test(mat[, j])$statistic
    if (n <= 11L) {
      g <- -2.273 + 0.459 * n
      mu <- 0.5440 - 0.39978 * n + 0.025054 * n^2 - 0.0006714 * n^3
      sd_w <- exp(1.3822 - 0.77857 * n + 0.062767 * n^2 - 0.0020322 * n^3)
      y <- -log(g - log(1 - w))
    } else {
      ln <- log(n)
      mu <- -1.5861 - 0.31082 * ln - 0.083751 * ln^2 + 0.0038915 * ln^3
      sd_w <- exp(-0.4803 - 0.082676 * ln + 0.0030302 * ln^2)
      y <- log(1 - w)
    }
    (y - mu) / sd_w
  }, numeric(1L))
  r_val <- (stats::qnorm(stats::pnorm(-z) / 2))^2
  u <- 0.715
  v <- 0.21364 + 0.015124 * (log(n))^2 - 0.0018034 * (log(n))^3
  R <- stats::cor(mat)
  nc <- (R^5) * (1 - (u / v) * (1 - R)^u)
  t_off <- (sum(nc) - p) / (p^2 - p)
  e_val <- p / (1 + (p - 1) * t_off)
  H <- e_val * sum(r_val) / p
  pval <- stats::pchisq(H, df = e_val, lower.tail = FALSE)
  list(statistic = H, p.value = pval)
}

# Mardia's multivariate skewness & kurtosis test (pure R).
.mardia_test <- function(mat) {
  mat <- as.matrix(mat)
  mat <- mat[stats::complete.cases(mat), , drop = FALSE]
  n <- nrow(mat); p <- ncol(mat)
  if (n < 5L || p < 2L) {
    return(list(skew = NA_real_, skew_p = NA_real_, kurt = NA_real_, kurt_p = NA_real_))
  }
  S <- stats::cov(mat) * (n - 1) / n
  S_inv <- tryCatch(solve(S), error = function(e) MASS::ginv(S))
  xc <- sweep(mat, 2L, colMeans(mat), "-")
  D <- xc %*% S_inv %*% t(xc)
  b1p <- sum(D^3) / (n^2)
  b2p <- sum(diag(D)^2) / n
  df_s <- p * (p + 1) * (p + 2) / 6
  chi_s <- if (n < 20L) {
    k <- ((p + 1) * (n + 1) * (n + 3)) / (n * ((n + 1) * (p + 1) - 6))
    n * k * b1p / 6
  } else {
    n * b1p / 6
  }
  p_s <- stats::pchisq(chi_s, df = df_s, lower.tail = FALSE)
  z_k <- (b2p - p * (p + 2)) / sqrt(8 * p * (p + 2) / n)
  p_k <- 2 * stats::pnorm(abs(z_k), lower.tail = FALSE)
  list(skew = b1p, skew_stat = chi_s, skew_p = p_s, kurt = b2p, kurt_stat = z_k, kurt_p = p_k)
}

# VIF / GVIF port matching car::vif / Classic .vif.default without pulling ggplot2.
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
  R <- stats::cov2cor(V)
  detR <- det(R)
  if (!is.finite(detR) || detR <= 0) return(NULL)
  n_terms <- length(term_labels)
  vifs <- numeric(n_terms)
  names(vifs) <- term_labels
  for (i in seq_len(n_terms)) {
    subs <- which(assign == i)
    if (length(subs) == 0L) {
      vifs[i] <- NA_real_
      next
    }
    R_sub <- R[subs, subs, drop = FALSE]
    R_other <- R[-subs, -subs, drop = FALSE]
    gvif <- det(R_sub) * det(R_other) / detR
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

# Compute summary statistics (N, mean, SD, SE) for a set of numeric variables.
.numeric_descriptives <- function(df_orig, cols, data) {
  cols <- unique(as.character(cols[nzchar(cols)]))
  rows <- list()
  for (c in cols) {
    v <- df_orig[[c]]
    if (is.numeric(v) || is.integer(v)) {
      v <- v[!is.na(v)]
      n <- length(v)
      m <- if (n > 0L) mean(v) else NA_real_
      s <- if (n > 1L) stats::sd(v) else NA_real_
      se <- if (n > 1L) s / sqrt(n) else NA_real_
      rows[[length(rows) + 1L]] <- list(
        var = .col_disp(data, c),
        N = as.integer(n),
        mean = m,
        SD = s,
        SE = se
      )
    }
  }
  rows
}

# Summary SE table helper for grouped error-bar descriptive plots.
.summary_se <- function(df, measurevar, groupvars, conf_interval = 0.95) {
  keep <- df[, c(measurevar, groupvars), drop = FALSE]
  keep <- keep[stats::complete.cases(keep), , drop = FALSE]
  if (nrow(keep) == 0L) return(data.frame())
  grp_list <- lapply(groupvars, function(g) keep[[g]])
  names(grp_list) <- groupvars
  agg_n <- stats::aggregate(keep[[measurevar]], by = grp_list, FUN = length)
  agg_m <- stats::aggregate(keep[[measurevar]], by = grp_list, FUN = mean)
  agg_sd <- stats::aggregate(keep[[measurevar]], by = grp_list, FUN = stats::sd)
  out <- agg_m
  names(out)[ncol(out)] <- "mean"
  out$N <- as.numeric(agg_n[[ncol(agg_n)]])
  out$sd <- as.numeric(agg_sd[[ncol(agg_sd)]])
  out$se <- out$sd / sqrt(out$N)
  mult <- stats::qt(conf_interval / 2 + 0.5, pmax(out$N - 1, 1))
  out$ci <- out$se * mult
  out
}

# Binary classification confusion & ROC/PR performance metrics + exact Hand (2009) H-measure
# matching Classic regressionlogistic.R & hmeasure.R (Beta(2, 1 + pi0 / pi1) analytic integration).
.hmeasure_single <- function(y01, s) {
  y01 <- as.integer(y01)
  s <- as.numeric(s)
  n <- length(y01)
  n1 <- sum(y01 == 1L); n0 <- n - n1
  if (n0 == 0L || n1 == 0L) return(NA_real_)
  pi1 <- n1 / n; pi0 <- n0 / n
  shape1 <- 2.0
  shape2 <- 1.0 + (pi0 / pi1)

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
  auc_val <- 1.0 - sum(sd_res$s0 * (sd_res$F1 - 0.5 * sd_res$s1))
  if (auc_val < 0.5) {
    s <- 1.0 - s
    sd_res <- score_dists(y01, s)
  }

  ch <- grDevices::chull(1.0 - sd_res$F0, pmax(1.0 - sd_res$F1, 1.0 - sd_res$F0))
  G0 <- 1.0 - sd_res$F0[ch]
  G1 <- 1.0 - sd_res$F1[ch]
  hc <- length(G0)
  if (hc < 2L) return(0.0)

  b00 <- beta(shape1, shape2)
  b10 <- beta(1.0 + shape1, shape2)
  b01 <- beta(shape1, 1.0 + shape2)

  cost <- numeric(hc + 1L)
  cost[1L] <- 0.0
  cost[hc + 1L] <- 1.0
  if (hc >= 2L) {
    for (i in 2:hc) {
      num <- pi1 * (G1[i] - G1[i - 1L])
      den <- pi0 * (G0[i] - G0[i - 1L]) + num
      cost[i] <- if (den != 0.0) num / den else 0.0
    }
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
  y01 <- as.integer(y01)
  probs <- as.numeric(probs)
  ok <- !is.na(y01) & !is.na(probs)
  y01 <- y01[ok]; probs <- probs[ok]
  pred <- as.integer(probs >= cutoff)
  tp <- sum(y01 == 1L & pred == 1L)
  tn <- sum(y01 == 0L & pred == 0L)
  fp <- sum(y01 == 0L & pred == 1L)
  fn <- sum(y01 == 1L & pred == 0L)
  acc <- (tp + tn) / length(y01)
  sens <- if ((tp + fn) > 0L) tp / (tp + fn) else NA_real_
  spec <- if ((tn + fp) > 0L) tn / (tn + fp) else NA_real_
  prec <- if ((tp + fp) > 0L) tp / (tp + fp) else NA_real_
  f1 <- if (!is.na(prec) && !is.na(sens) && (prec + sens) > 0) {
    2 * prec * sens / (prec + sens)
  } else {
    NA_real_
  }
  brier <- mean((probs - y01)^2)
  # Mann-Whitney U AUC matching ROCR / Classic logistic
  n1 <- sum(y01 == 1L); n0 <- sum(y01 == 0L)
  auc <- if (n1 > 0L && n0 > 0L) {
    r <- rank(probs)
    (sum(r[y01 == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  } else {
    NA_real_
  }
  hmeas <- .hmeasure_single(y01, probs)
  list(
    confusion = matrix(c(tn, fp, fn, tp), nrow = 2L, byrow = TRUE),
    accuracy = acc, auc = auc, sensitivity = sens, specificity = spec,
    precision = prec, f_measure = f1, brier = brier, h_measure = hmeas
  )
}

# Exact matched-model inclusion Bayes factor matching Classic BANOVAcomputMatchedInclusion.
# which_mat: integer/logical matrix (n_models x p) indicating variable presence.
# col_groups: optional integer vector of length p grouping multi-level factor dummies together.
.matched_inclusion_bfs <- function(post_probs, prior_probs, which_mat, term_names, col_groups = NULL) {
  p <- ncol(which_mat)
  if (is.null(col_groups) || length(col_groups) != p) {
    col_groups <- seq_len(p)
  }
  out_prior <- numeric(p)
  out_post <- numeric(p)
  out_bf <- numeric(p)
  for (j in seq_len(p)) {
    col_j <- which_mat[, j] > 0
    if (all(col_j)) {
      out_prior[j] <- 1; out_post[j] <- 1; out_bf[j] <- 1
      next
    }
    # Models matched on all other covariates/terms outside j's group
    same_grp <- which(col_groups == col_groups[j])
    other_cols <- which_mat[, -same_grp, drop = FALSE]
    sig <- if (ncol(other_cols) > 0L) {
      apply(other_cols, 1L, paste, collapse = ",")
    } else {
      rep("", nrow(which_mat))
    }
    has_j <- col_j
    no_j <- !col_j
    # Match rows with same signature of other covariates where one has j and one does not
    sigs_both <- intersect(sig[has_j], sig[no_j])
    idx_in <- which(has_j & (sig %in% sigs_both))
    idx_out <- which(no_j & (sig %in% sigs_both))
    if (length(idx_in) == 0L || length(idx_out) == 0L) {
      pr_in <- sum(prior_probs[has_j]); po_in <- sum(post_probs[has_j])
      pr_out <- sum(prior_probs[no_j]); po_out <- sum(post_probs[no_j])
    } else {
      pr_in <- sum(prior_probs[idx_in]); po_in <- sum(post_probs[idx_in])
      pr_out <- sum(prior_probs[idx_out]); po_out <- sum(post_probs[idx_out])
    }
    pr_tot <- pr_in + pr_out
    po_tot <- po_in + po_out
    out_prior[j] <- if (pr_tot > 0) pr_in / pr_tot else NA_real_
    out_post[j] <- if (po_tot > 0) po_in / po_tot else NA_real_
    out_bf[j] <- if (pr_in > 0 && pr_out > 0 && po_out > 0) {
      (po_in / po_out) / (pr_in / pr_out)
    } else if (pr_in > 0 && pr_out > 0 && po_in > 0 && po_out == 0) {
      Inf
    } else {
      NA_real_
    }
  }
  list(p_incl_prior = out_prior, p_excl_prior = 1 - out_prior,
       p_incl = out_post, p_excl = 1 - out_post, bf_incl = out_bf)
}

# Self-contained forward / backward / stepwise linear regression engine
# (no parent.frame(2) hacks).
.step_lm_models <- function(dep_s, cand_terms, nuis_terms, o2s, safe_df, w_vec = NULL,
                            intercept = TRUE, method = c("backward", "forward", "stepwise"),
                            crit_type = c("pValue", "fValue"),
                            p_entry = 0.05, p_rem = 0.10, f_entry = 3.84, f_rem = 2.71) {
  method <- match.arg(method)
  crit_type <- match.arg(crit_type)
  fit_terms <- function(tlist) {
    .w <- w_vec
    fit_env <- new.env(parent = asNamespace("stats"))
    fit_env$safe_df <- safe_df
    fit_env$.w <- .w
    f <- .build_safe_formula(dep_s, tlist, o2s, intercept = intercept, env = fit_env)
    if (is.null(.w)) {
      stats::lm(f, data = safe_df)
    } else {
      stats::lm(f, data = safe_df, weights = .w)
    }
  }

  # Encode term keys for deduping
  t_key <- function(t) paste(t, collapse = "\x1f")
  cand_keys <- vapply(cand_terms, t_key, character(1L))
  nuis_keys <- vapply(nuis_terms, t_key, character(1L))
  pool_terms <- cand_terms[!(cand_keys %in% nuis_keys)]

  models <- list()
  if (method == "backward") {
    active <- rep(TRUE, length(pool_terms))
    models[[1L]] <- list(terms = c(nuis_terms, pool_terms), fit = fit_terms(c(nuis_terms, pool_terms)))
    repeat {
      jaspNg::jasp_check_cancelled()
      act_idx <- which(active)
      if (length(act_idx) == 0L) break
      cur_fit <- models[[length(models)]]$fit
      # Drop1 F-test for each active term
      d1 <- stats::drop1(cur_fit, test = "F")
      best_drop <- NULL
      worst_val <- if (crit_type == "pValue") -Inf else Inf
      for (idx in act_idx) {
        s_term <- .term_to_safe(pool_terms[[idx]], o2s)
        if (!(s_term %in% rownames(d1))) next
        fval <- d1[s_term, "F value"]
        pval <- d1[s_term, "Pr(>F)"]
        if (is.na(pval)) {
          # Aliased term: remove first
          best_drop <- idx; break
        }
        if (crit_type == "pValue" && pval > p_rem && pval > worst_val) {
          worst_val <- pval; best_drop <- idx
        } else if (crit_type == "fValue" && fval < f_rem && fval < worst_val) {
          worst_val <- fval; best_drop <- idx
        }
      }
      if (is.null(best_drop)) break
      active[best_drop] <- FALSE
      next_terms <- c(nuis_terms, pool_terms[active])
      models[[length(models) + 1L]] <- list(terms = next_terms, fit = fit_terms(next_terms))
    }
  } else {
    # Forward / Stepwise
    active <- rep(FALSE, length(pool_terms))
    # Null model (nuisance only) if any nuisance or initial baseline
    base_fit <- fit_terms(nuis_terms)
    models[[1L]] <- list(terms = nuis_terms, fit = base_fit)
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
        fval <- a1[s_term, "F value"]
        pval <- a1[s_term, "Pr(>F)"]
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
          d1 <- stats::drop1(cur_fit, test = "F")
          best_drop <- NULL
          worst_val <- if (crit_type == "pValue") -Inf else Inf
          for (idx in act_idx) {
            s_term <- .term_to_safe(pool_terms[[idx]], o2s)
            if (!(s_term %in% rownames(d1))) next
            fval <- d1[s_term, "F value"]
            pval <- d1[s_term, "Pr(>F)"]
            if (is.na(pval)) { best_drop <- idx; break }
            if (crit_type == "pValue" && pval > p_rem && pval > worst_val) {
              worst_val <- pval; best_drop <- idx
            } else if (crit_type == "fValue" && fval < f_rem && fval < worst_val) {
              worst_val <- fval; best_drop <- idx
            }
          }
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
    .w <- w_vec
    fit_env <- new.env(parent = asNamespace("stats"))
    fit_env$safe_df <- safe_df
    fit_env$.w <- .w
    f <- .build_safe_formula(dep_orig, tlist, o2s, intercept = intercept, env = fit_env)
    if (is.null(.w)) {
      stats::glm(f, data = safe_df, family = stats::binomial())
    } else {
      stats::glm(f, data = safe_df, family = stats::binomial(), weights = .w)
    }
  }
  t_key <- function(t) paste(t, collapse = "\x1f")
  nuis_keys <- vapply(nuis_terms, t_key, character(1L))
  cand_keys <- vapply(cand_terms, t_key, character(1L))
  pool_terms <- cand_terms[!(cand_keys %in% nuis_keys)]

  models <- list()
  if (method == "backward") {
    active <- rep(TRUE, length(pool_terms))
    models[[1L]] <- list(terms = c(nuis_terms, pool_terms), fit = fit_terms(c(nuis_terms, pool_terms)))
    repeat {
      jaspNg::jasp_check_cancelled()
      act_idx <- which(active)
      if (length(act_idx) == 0L) break
      cur_fit <- models[[length(models)]]$fit
      cur_aic <- stats::AIC(cur_fit)
      best_drop <- NULL; best_aic <- cur_aic
      for (idx in act_idx) {
        cand_act <- active; cand_act[idx] <- FALSE
        cand_fit <- fit_terms(c(nuis_terms, pool_terms[cand_act]))
        ca <- stats::AIC(cand_fit)
        if (is.finite(ca) && ca < best_aic - 1e-8) {
          best_aic <- ca; best_drop <- idx
        }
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
      cur_fit <- models[[length(models)]]$fit
      cur_aic <- stats::AIC(cur_fit)
      best_action <- NULL; best_idx <- NULL; best_aic <- cur_aic
      for (idx in which(!active)) {
        cand_act <- active; cand_act[idx] <- TRUE
        ca <- stats::AIC(fit_terms(c(nuis_terms, pool_terms[cand_act])))
        if (is.finite(ca) && ca < best_aic - 1e-8) {
          best_aic <- ca; best_action <- "add"; best_idx <- idx
        }
      }
      if (method == "stepwise") {
        for (idx in which(active)) {
          cand_act <- active; cand_act[idx] <- FALSE
          ca <- stats::AIC(fit_terms(c(nuis_terms, pool_terms[cand_act])))
          if (is.finite(ca) && ca < best_aic - 1e-8) {
            best_aic <- ca; best_action <- "drop"; best_idx <- idx
          }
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
