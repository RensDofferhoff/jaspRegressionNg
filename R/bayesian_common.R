# Shared Bayesian Regression helpers for RegressionLinearBayesian and RegressionLogisticBayesian

.normalize_bas_mp <- function(m_prior, opts) {
  switch(
    m_prior,
    betaBinomial = list(
      beta_binomial_param_a = opts$beta_binomial_param_a,
      beta_binomial_param_b = opts$beta_binomial_param_b
    ),
    bernoulli = list(bernoulli_param = opts$bernoulli_param),
    wilson = list(wilson_param_lambda = opts$wilson_param_lambda),
    castillo = list(castillo_param_u = opts$castillo_param_u),
    NULL
  )
}

.bas_model_prior <- function(model_prior, n_preds, opts) {
  n_p <- max(as.integer(n_preds), 1L)
  switch(
    model_prior,
    betaBinomial = BAS::beta.binomial(as.numeric(opts$beta_binomial_param_a), as.numeric(opts$beta_binomial_param_b)),
    uniform = BAS::uniform(),
    bernoulli = BAS::Bernoulli(as.numeric(opts$bernoulli_param)),
    wilson = BAS::beta.binomial(1.0, as.numeric(n_p * opts$wilson_param_lambda)),
    castillo = BAS::beta.binomial(1.0, as.numeric(n_p ^ opts$castillo_param_u)),
    BAS::beta.binomial(1.0, 1.0)
  )
}

.bas_glm_beta_prior <- function(prior_coef, n_obs, g_alpha = 3.0, cch_a = 0.5, cch_b = 2.0, cch_s = 0.0) {
  switch(
    prior_coef,
    aic = BAS::aic.prior(),
    bic = BAS::bic.prior(n_obs),
    ebLocal = BAS::EB.local(),
    gPrior = BAS::g.prior(as.numeric(g_alpha)),
    cch = BAS::CCH(alpha = as.numeric(cch_a), beta = as.numeric(cch_b), s = as.numeric(cch_s)),
    betaPrime = BAS::beta.prime(n_obs),
    instrinsic = BAS::intrinsic(n_obs),
    robust = BAS::robust(n_obs),
    BAS::CCH(alpha = 0.5, beta = 2.0, s = 0.0)
  )
}

.bas_prepare_formulas <- function(dep, parsed, amap) {
  f_full_str <- paste(deparse(.build_safe_formula(dep, parsed$terms, amap$o2s, intercept = TRUE, env = baseenv())), collapse = " ")
  nuis_terms <- parsed$terms[parsed$nuisance]
  nuis_safe <- if (length(nuis_terms) > 0L) {
    vapply(nuis_terms, .term_to_safe, character(1L), o2s = amap$o2s)
  } else character(0)
  list(
    f_full_str = f_full_str,
    nuis_safe = nuis_safe,
    f_inc_str = if (length(nuis_safe) > 0L) paste("~", paste(nuis_safe, collapse = " + ")) else "~ 1",
    n_preds = sum(!parsed$nuisance)
  )
}

# Build n_models x n_vars binary matrix from BAS$which list without internal ::: calls.
.bas_which_matrix <- function(bas_obj) {
  n_m <- length(bas_obj$which)
  p <- length(bas_obj$namesx)
  mat <- matrix(0L, nrow = n_m, ncol = p)
  for (i in seq_len(n_m)) {
    idx <- bas_obj$which[[i]] + 1L
    mat[i, idx[idx >= 1L & idx <= p]] <- 1L
  }
  colnames(mat) <- bas_obj$namesx
  mat
}

# Compute grouped term-level model prior weights over valid models via jaspBayesNg.
.bas_term_model_priors <- function(which_mat, assign_v, nuis_term_idx, m_prior, opts_mp) {
  n_m <- nrow(which_mat)
  free_groups <- setdiff(sort(unique(assign_v[assign_v > 0L])), nuis_term_idx)
  n_p <- length(free_groups)
  if (n_m == 0L) return(numeric(0))
  if (n_p == 0L) return(rep(1.0 / n_m, n_m))
  rep_cols <- vapply(free_groups, function(g) which(assign_v == g)[1L], integer(1L))
  k_vec <- rowSums(which_mat[, rep_cols, drop = FALSE] > 0L)
  mp <- if (is.list(opts_mp)) opts_mp else list()
  jaspBayesNg::jb_compute_model_prior_weights(
    n_terms_per_model = k_vec,
    p_tested = n_p,
    model_prior = m_prior,
    alpha = as.numeric(mp$beta_binomial_param_a %||% 1.0),
    beta = as.numeric(mp$beta_binomial_param_b %||% 1.0),
    lambda = as.numeric(mp$wilson_param_lambda %||% 1.0),
    u = as.numeric(mp$castillo_param_u %||% 1.0),
    p_bernoulli = as.numeric(mp$bernoulli_param %||% 0.5)
  )
}

# Exact analytical marginal prior inclusion vector for incomplete/MCMC BAS searches (no grouping).
.bas_exact_prior_incl <- function(nuis_cols, m_prior, opts_mp) {
  p_free <- sum(!nuis_cols)
  if (p_free < 1L) return(NULL)
  mp <- if (is.list(opts_mp)) opts_mp else list()
  p_marg <- jaspBayesNg::jb_exact_marginal_prior_incl(
    p_tested = p_free,
    model_prior = m_prior,
    alpha = as.numeric(mp$beta_binomial_param_a %||% 1.0),
    beta = as.numeric(mp$beta_binomial_param_b %||% 1.0),
    lambda = as.numeric(mp$wilson_param_lambda %||% 1.0),
    u = as.numeric(mp$castillo_param_u %||% 1.0),
    p_bernoulli = as.numeric(mp$bernoulli_param %||% 0.5)
  )
  if (!is.finite(p_marg)) return(NULL)
  out <- rep(p_marg, length(nuis_cols))
  out[nuis_cols] <- 1.0
  out
}

# Filter BAS object to respect multi-level factor grouping & strong marginal interaction heredity,
# recomputing term-level prior probabilities and log-space posterior probabilities & BF_M.
.bas_filter_heredity_and_groups <- function(bas_obj, f_full, safe_df, nuis_safe, m_prior, opts_mp) {
  which_mat <- .bas_which_matrix(bas_obj)
  X <- stats::model.matrix(f_full, data = safe_df)
  assign_v <- as.integer(attr(X, "assign"))
  term_labels <- attr(stats::terms(f_full), "term.labels")

  if (length(assign_v) != ncol(which_mat)) {
    assign_v <- c(0L, seq_len(ncol(which_mat) - 1L))
    term_labels <- bas_obj$namesx[-1L]
  }

  n_terms <- length(term_labels)
  grp_cols <- lapply(seq_len(n_terms), function(g) which(assign_v == g))
  term_parts <- lapply(term_labels, function(tl) strsplit(tl, ":", fixed = TRUE)[[1L]])
  parent_groups <- lapply(seq_len(n_terms), function(g) {
    pts <- term_parts[[g]]
    if (length(pts) <= 1L) return(integer(0))
    which(vapply(seq_len(n_terms), function(h) {
      h != g && length(term_parts[[h]]) < length(pts) && all(term_parts[[h]] %in% pts)
    }, logical(1L)))
  })

  has_grouping <- any(lengths(grp_cols) > 1L) || any(lengths(parent_groups) > 0L)
  if (has_grouping && nrow(which_mat) > 1L) {
    keep <- apply(which_mat, 1L, function(row) {
      for (g in seq_len(n_terms)) {
        cols <- grp_cols[[g]]
        if (length(cols) > 1L && any(row[cols] != row[cols[1L]])) return(FALSE)
      }
      for (g in seq_len(n_terms)) {
        pa <- parent_groups[[g]]
        if (length(pa) > 0L && length(grp_cols[[g]]) > 0L && row[grp_cols[[g]][1L]] > 0L) {
          for (h in pa) {
            if (length(grp_cols[[h]]) > 0L && row[grp_cols[[h]][1L]] == 0L) return(FALSE)
          }
        }
      }
      TRUE
    })
    if (any(keep) && !all(keep)) {
      n_before <- length(keep)
      for (fld in c("which", "logmarg", "shrinkage", "mle", "mle.se", "mse", "size", "R2", "df",
                    "intercept", "Q", "deviance", "sampleprobs", "freq", "ols", "ols.se")) {
        if (!is.null(bas_obj[[fld]]) && length(bas_obj[[fld]]) == n_before) {
          bas_obj[[fld]] <- bas_obj[[fld]][keep]
        }
      }
      bas_obj$n.models <- sum(keep)
      which_mat <- which_mat[keep, , drop = FALSE]
    }
  }

  nuis_term_idx <- which(term_labels %in% nuis_safe)
  nuis_cols <- c(TRUE, assign_v[-1L] %in% nuis_term_idx)
  p_free <- sum(!nuis_cols)

  exact_prior_incl <- NULL
  if (has_grouping) {
    pr_p <- .bas_term_model_priors(which_mat, assign_v, nuis_term_idx, m_prior, opts_mp)
  } else {
    raw_pr <- as.numeric(bas_obj$priorprobs)
    raw_pr_valid <- length(raw_pr) == nrow(which_mat) && all(is.finite(raw_pr)) && sum(raw_pr) > 0
    is_incomplete <- p_free >= 1L && (
      p_free >= 53L ||
      nrow(which_mat) < (2 ^ p_free) ||
      (raw_pr_valid && sum(raw_pr) < 1.0 - 1e-6 && sum(nuis_cols) <= 1L)
    )
    if (is_incomplete) exact_prior_incl <- .bas_exact_prior_incl(nuis_cols, m_prior, opts_mp)
    if (!raw_pr_valid) {
      pr_p <- .bas_term_model_priors(which_mat, assign_v, nuis_term_idx, m_prior, opts_mp)
    } else if (sum(raw_pr) > 1 + 1e-6 || any(raw_pr > 1) || abs(sum(raw_pr) - 1) > 1e-9) {
      pr_p <- raw_pr / sum(raw_pr)
    } else {
      pr_p <- raw_pr
    }
  }

  lm_vec <- as.numeric(bas_obj$logmarg)
  if (length(lm_vec) == nrow(which_mat) && all(is.finite(lm_vec))) {
    mp_res <- jaspBayesNg::jb_compute_model_posteriors(lm_vec, pr_p)
    pr_p <- mp_res$prior_probs
    po_p <- mp_res$post_probs
    log_pr_p <- mp_res$log_prior_probs
    log_po_p <- mp_res$log_post_probs
    log_bf_m <- if (nrow(which_mat) <= 1L) rep(0.0, nrow(which_mat)) else mp_res$log_bf_m
  } else {
    pr_p[!is.finite(pr_p) | pr_p < 0] <- 0.0
    pr_p <- if (sum(pr_p) > 0) pr_p / sum(pr_p) else rep(1.0 / nrow(which_mat), nrow(which_mat))
    po_src <- if (!is.null(bas_obj$postprobs.RN) && length(bas_obj$postprobs.RN) == nrow(which_mat) &&
                  all(is.finite(bas_obj$postprobs.RN)) && sum(bas_obj$postprobs.RN) > 0) {
      as.numeric(bas_obj$postprobs.RN)
    } else {
      as.numeric(bas_obj$postprobs)
    }
    po_src[!is.finite(po_src) | po_src < 0] <- 0.0
    po_p <- if (sum(po_src) > 0) po_src / sum(po_src) else pr_p
    log_pr_p <- log(pmax(pr_p, 0.0))
    log_po_p <- log(pmax(po_p, 0.0))
    log_bf_m <- if (nrow(which_mat) <= 1L) {
      rep(0.0, nrow(which_mat))
    } else {
      log_ev <- ifelse(is.finite(log_po_p) & is.finite(log_pr_p), log_po_p - log_pr_p, -Inf)
      jaspBayesNg::jb_compute_model_posteriors(log_ev, pr_p)$log_bf_m
    }
  }

  probne0 <- vapply(seq_len(ncol(which_mat)), function(j) {
    inc <- which_mat[, j] > 0L
    if (!any(inc)) 0.0 else min(max(jaspBayesNg::jb_safe_exp(jaspBayesNg::jb_logsumexp(log_po_p[inc])), 0.0), 1.0)
  }, numeric(1L))
  probne0[1L] <- 1.0

  bas_obj$priorprobs <- pr_p
  bas_obj$postprobs <- po_p
  bas_obj$postprobs.RN <- po_p
  bas_obj$probne0 <- probne0

  list(
    bas_obj = bas_obj,
    which_mat = which_mat,
    prior_probs = pr_p,
    post_probs = po_p,
    log_prior_probs = log_pr_p,
    log_post_probs = log_po_p,
    log_bf_m = log_bf_m,
    exact_prior_incl = exact_prior_incl,
    nuis_flags = nuis_cols,
    col_groups = assign_v + 1L
  )
}

# Execute BAS::bas.lm / BAS::bas.glm under sandbox guards, filter heredity/groups, and strip env.
.bas_run_and_filter <- function(fit_fn, bas_args, f_full, safe_df, nuis_safe, m_prior,
                                opts_mp, meth_str, seed_val, refit_spec, extra = list()) {
  run_fit <- function() {
    jaspNg::jasp_with_sandbox_guards(do.call(fit_fn, bas_args), single_core = TRUE, null_device = TRUE)
  }
  bas_obj <- if (!is.null(seed_val)) {
    jaspNg::jasp_with_seed(as.integer(seed_val), run_fit())
  } else if (identical(meth_str, "BAS")) {
    jaspNg::jasp_with_seed(1L, run_fit())
  } else {
    run_fit()
  }
  filt <- .bas_filter_heredity_and_groups(
    bas_obj = bas_obj, f_full = f_full, safe_df = safe_df,
    nuis_safe = nuis_safe, m_prior = m_prior, opts_mp = opts_mp
  )
  filt$bas_obj <- jaspNg::jasp_strip_model_env(filt$bas_obj)
  c(filt, list(refit_spec = refit_spec), extra)
}

# Refit a single exact model mask (used only if MPM was not visited in MCMC/truncated BAS).
.bas_refit_single_model <- function(mpm_mask, refit_spec) {
  fit_env <- new.env(parent = asNamespace("stats"))
  fit_env$safe_df <- refit_spec$safe_df
  fit_env$.w <- refit_spec$w_vec
  f_full <- stats::as.formula(refit_spec$formula_str, env = fit_env)
  f_inc <- stats::as.formula(refit_spec$inc_str, env = fit_env)
  mp <- .bas_model_prior(refit_spec$m_prior, refit_spec$n_preds, refit_spec$opts_mp)

  common_args <- list(
    formula = f_full, data = refit_spec$safe_df, modelprior = mp,
    method = "BAS", n.models = 1L, bestmodel = as.integer(mpm_mask),
    update = NULL, renormalize = TRUE, include.always = f_inc
  )
  if (!is.null(refit_spec$w_vec)) common_args$weights <- refit_spec$w_vec

  jaspNg::jasp_with_sandbox_guards({
    if (isTRUE(refit_spec$is_logistic)) {
      beta_prior <- .bas_glm_beta_prior(
        refit_spec$prior_coef, nrow(refit_spec$safe_df),
        refit_spec$g_alpha, refit_spec$cch_a, refit_spec$cch_b, refit_spec$cch_s
      )
      do.call(BAS::bas.glm, c(common_args, list(family = stats::binomial(), betaprior = beta_prior)))
    } else {
      do.call(BAS::bas.lm, c(common_args, list(prior = refit_spec$prior_str, alpha = refit_spec$alpha_val)))
    }
  }, single_core = TRUE, null_device = TRUE)
}

# Posterior summary + credible interval computation (toggles ci_level, summary_type, effects_type without re-running BAS).
# Avoids BAS:::coef.bas(..., estimator = "MPM") which crashes on bas.glm / dynamic formulas in BAS 2.1.0.
.bas_summary_impl <- function(
    bas_obj, which_mat, summary_type, ci_level, n_sim = NULL, seed_val = NULL, refit_spec = NULL) {
  coef_bma <- stats::coef(bas_obj, estimator = "BMA")
  topm <- order(-as.numeric(bas_obj$postprobs))

  extract_single_row <- function(m_idx) {
    pos <- match(m_idx, topm)
    if (is.na(pos)) pos <- 1L
    means <- as.numeric(coef_bma$conditionalmeans[pos, ])
    sds <- as.numeric(coef_bma$conditionalsd[pos, ])
    df_m <- if (!is.null(coef_bma$df) && length(coef_bma$df) >= pos) {
      as.numeric(coef_bma$df[pos])
    } else {
      as.numeric(bas_obj$n - bas_obj$size[m_idx])
    }
    crit <- if (is.finite(df_m) && df_m > 0) stats::qt((1 + ci_level) / 2, df_m) else stats::qnorm((1 + ci_level) / 2)
    list(means = means, sds = sds, ci_mat = unname(cbind(means - crit * sds, means + crit * sds, means)), coef_bma = coef_bma)
  }

  if (summary_type == "complex") return(extract_single_row(which.max(bas_obj$size)))
  if (summary_type == "best") return(extract_single_row(which.max(as.numeric(bas_obj$postprobs))))
  if (summary_type == "median") {
    probne0 <- as.numeric(bas_obj$probne0)
    if (length(probne0) != ncol(which_mat) || any(!is.finite(probne0))) {
      po <- as.numeric(bas_obj$postprobs)
      po[!is.finite(po)] <- 0.0
      if (sum(po) > 0) po <- po / sum(po)
      probne0 <- as.numeric(crossprod(which_mat, po))
    }
    mpm_mask <- as.integer(is.finite(probne0) & probne0 > 0.5)
    mpm_mask[1L] <- 1L
    m_idx <- which(apply(which_mat, 1L, function(r) all(as.integer(r) == mpm_mask)))[1L]
    if (!is.na(m_idx)) return(extract_single_row(m_idx))
    if (!is.null(refit_spec) && sum(mpm_mask) > 1L) {
      mpm_fit <- tryCatch(.bas_refit_single_model(mpm_mask, refit_spec), error = function(e) NULL)
      if (!is.null(mpm_fit)) {
        cm_mpm <- stats::coef(mpm_fit, estimator = "BMA")
        means <- as.numeric(cm_mpm$postmean); sds <- as.numeric(cm_mpm$postsd)
        df_m <- if (!is.null(cm_mpm$df) && length(cm_mpm$df) >= 1L) as.numeric(cm_mpm$df[1L]) else as.numeric(mpm_fit$n - sum(mpm_mask))
        crit <- if (is.finite(df_m) && df_m > 0) stats::qt((1 + ci_level) / 2, df_m) else stats::qnorm((1 + ci_level) / 2)
        return(list(means = means, sds = sds, ci_mat = unname(cbind(means - crit * sds, means + crit * sds, means)), coef_bma = coef_bma))
      }
    }
    return(extract_single_row(which.max(as.numeric(bas_obj$postprobs))))
  }

  run_ci <- function() {
    tryCatch(
      jaspNg::jasp_with_sandbox_guards(
        stats::confint(coef_bma, parm = seq_len(coef_bma$n.vars), level = ci_level, nsim = n_sim),
        single_core = FALSE, null_device = FALSE, quiet = TRUE, suppress_warnings = TRUE
      ),
      error = function(e) {
        z <- stats::qnorm((1 + ci_level) / 2)
        cbind(coef_bma$postmean - z * coef_bma$postsd, coef_bma$postmean + z * coef_bma$postsd, coef_bma$postmean)
      }
    )
  }
  ci_mat <- jaspNg::jasp_with_optional_seed(!is.null(seed_val), seed_val, run_ci())
  list(means = as.numeric(coef_bma$postmean), sds = as.numeric(coef_bma$postsd),
       ci_mat = unname(as.matrix(ci_mat)), coef_bma = coef_bma)
}

.bas_summary_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    bas_obj, which_mat, summary_type, ci_level, refit_spec = NULL) {
  .bas_summary_impl(bas_obj, which_mat, summary_type, ci_level, n_sim = NULL, seed_val = NULL, refit_spec = refit_spec)
}

.bas_summary_bma_step <- jaspNg::jasp_step(cache = "always") %jasp% function(
    bas_obj, which_mat, ci_level, n_sim, seed_val) {
  .bas_summary_impl(bas_obj, which_mat, "averaged", ci_level, n_sim = n_sim, seed_val = seed_val, refit_spec = NULL)
}

.bas_predict_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(bas_obj, is_logistic) {
  pr <- if (is_logistic) {
    stats::predict(bas_obj, estimator = "BMA", type = "response", se.fit = TRUE)
  } else {
    stats::predict(bas_obj, estimator = "BMA", se.fit = TRUE)
  }
  fits <- as.numeric(pr$fit)
  res_sds <- if (!is.null(pr$se.bma.pred) && length(pr$se.bma.pred) == length(fits)) {
    as.numeric(pr$se.bma.pred)
  } else if (!is.null(pr$se.bma.fit) && length(pr$se.bma.fit) == length(fits)) {
    as.numeric(pr$se.bma.fit)
  } else {
    rep(NA_real_, length(fits))
  }
  list(fitted = fits, res_sds = res_sds)
}

# Dunn & Smyth (1996) randomized quantile residuals for binary Bernoulli outcomes.
# Uses a portable Park-Miller-Stockmeyer MINSTD LCG (a = 48271, m = 2^31 - 1, exact in
# IEEE-754 53-bit double arithmetic) so seeded runs match Python NG bit-for-bit.
.bernoulli_quantile_residuals <- function(y_obs, p_hat, seed) {
  y <- as.numeric(y_obs)
  p <- pmin(pmax(as.numeric(p_hat), 1e-12), 1.0 - 1e-12)
  n <- length(y)
  if (n == 0L) return(numeric(0))

  m <- 2147483647
  a <- 48271
  s <- (abs(as.numeric(seed)) %% (m - 1)) + 1
  for (i in 1:5) s <- (a * s) %% m
  v <- numeric(n)
  for (i in seq_len(n)) {
    s <- (a * s) %% m
    v[i] <- s / m
  }

  lo <- ifelse(y > 0.5, 1.0 - p, 0.0)
  hi <- ifelse(y > 0.5, 1.0, 1.0 - p)
  u <- pmin(pmax(lo + (hi - lo) * v, 1e-15), 1.0 - 1e-15)
  out <- stats::qnorm(u)
  ifelse(is.finite(y) & is.finite(p), out, NA_real_)
}

# Shared table & plot emission pipeline for Bayesian Linear and Logistic Regression.
.bas_emit_report <- function(report, bas_res, opts, data, amap, dep, rids,
                             y_obs, covs, facs = character(0), is_logistic = FALSE,
                             raw_df = NULL) {
  bas_obj <- bas_res$bas_obj
  which_mat <- bas_res$which_mat
  prior_probs <- bas_res$prior_probs
  post_probs <- bas_res$post_probs
  log_prior_probs <- if (!is.null(bas_res$log_prior_probs)) as.numeric(bas_res$log_prior_probs) else log(pmax(prior_probs, 0.0))
  log_post_probs <- if (!is.null(bas_res$log_post_probs)) as.numeric(bas_res$log_post_probs) else log(pmax(post_probs, 0.0))
  coef_names <- bas_obj$namesx
  disp_names <- .format_coef_labels(coef_names, amap$s2d, amap$safe_df, style = "paren",
                                    s2o = amap$s2o, data = amap$data)
  dep_disp <- .col_disp(data, dep)
  nuis_flags <- bas_res$nuis_flags
  n_models <- length(post_probs)
  has_nuis <- length(nuis_flags) > 1L && any(nuis_flags[-1L])

  model_labels <- vapply(seq_len(n_models), function(m) {
    inc <- which(which_mat[m, ] > 0L)
    inc_nonint <- inc[inc > 1L]
    inc_non_nuis <- if (length(nuis_flags) == length(coef_names)) inc_nonint[!nuis_flags[inc_nonint]] else inc_nonint
    if (length(inc_non_nuis) == 0L) {
      if (has_nuis) "Null model (incl. nuisance)" else "Null model"
    } else {
      paste(disp_names[inc_non_nuis], collapse = " + ")
    }
  }, character(1L))

  ord <- order(log_post_probs, decreasing = TRUE)
  if (opts$bayes_factor_order == "nullModelTop") {
    null_idx <- which.min(bas_obj$size)
    ord <- c(null_idx, setdiff(ord, null_idx))
    ref_idx <- null_idx
  } else {
    ref_idx <- ord[1L]
  }

  log_marg <- as.numeric(bas_obj$logmarg)
  has_lm <- length(log_marg) == n_models && all(is.finite(log_marg))
  log_ev <- if (has_lm) {
    log_marg
  } else {
    ifelse(is.finite(log_post_probs) & is.finite(log_prior_probs), log_post_probs - log_prior_probs, -Inf)
  }
  log_bf_ref <- log_ev - log_ev[ref_idx]
  bf_m <- if (n_models <= 1L) {
    rep(1.0, n_models)
  } else if (!is.null(bas_res$log_bf_m) && length(bas_res$log_bf_m) == n_models) {
    jaspBayesNg::jb_safe_exp(bas_res$log_bf_m)
  } else {
    jaspBayesNg::jb_compute_model_posteriors(log_ev, prior_probs)$bf_m
  }

  shown_idx <- if (opts$models_shown == "limited") {
    ord[seq_len(min(length(ord), max(as.integer(opts$num_models_shown), 1L)))]
  } else ord

  bf_lbl <- jaspBayesNg::jb_bf_header(opts$bayes_factor_type)
  bf_incl_lbl <- jaspBayesNg::jb_bf_incl_header(opts$bayes_factor_type)

  # 1. Model Comparison Table
  r2_vals <- if (!is.null(bas_obj$R2) && length(bas_obj$R2) >= max(shown_idx)) {
    as.numeric(bas_obj$R2[shown_idx])
  } else {
    vapply(shown_idx, function(m) if (!is.null(bas_obj$R2) && length(bas_obj$R2) >= m) as.numeric(bas_obj$R2[m]) else NA_real_, numeric(1L))
  }
  mc_df <- data.frame(
    Models = model_labels[shown_idx],
    priorProbModel = prior_probs[shown_idx],
    postProbModel = post_probs[shown_idx],
    BFM = bf_m[shown_idx],
    BF = jaspBayesNg::jb_recode_bf(NA_real_, opts$bayes_factor_type, log_bf10 = log_bf_ref[shown_idx]),
    R2 = r2_vals,
    stringsAsFactors = FALSE
  )
  report$table("modelComparisonTable", paste0("Model Comparison - ", dep_disp), columns = list(
    jaspNg::jasp_col("Models", "Models", type = "string"),
    jaspNg::jasp_col("priorProbModel", "P(M)", type = "number"),
    jaspNg::jasp_col("postProbModel", "P(M|data)", type = "number"),
    jaspNg::jasp_col("BFM", "BF\u2098", type = "number"),
    jaspNg::jasp_col("BF", bf_lbl, type = "number"),
    jaspNg::jasp_col("R2", "R\u00b2", type = "number")
  ), rows = mc_df)

  # 2. Posterior Summaries of Coefficients Table (gated on consumers)
  need_sum <- isTRUE(opts$posterior_summary_table) ||
    isTRUE(opts$posterior_summary_plot) ||
    (isTRUE(opts$marginal_posterior_plot) && length(coef_names) > 1L)
  sum_res <- if (need_sum) {
    if (identical(opts$summary_type, "averaged")) {
      if (isTRUE(opts$set_seed)) {
        .bas_summary_bma_step(
          bas_obj = bas_obj, which_mat = which_mat,
          ci_level = opts$posterior_summary_plot_ci_level,
          n_sim = as.integer(opts$numerical_accuracy), seed_val = as.integer(opts$seed)
        )
      } else {
        .bas_summary_impl(
          bas_obj = bas_obj, which_mat = which_mat, summary_type = "averaged",
          ci_level = opts$posterior_summary_plot_ci_level,
          n_sim = as.integer(opts$numerical_accuracy), seed_val = NULL, refit_spec = NULL
        )
      }
    } else {
      .bas_summary_step(
        bas_obj = bas_obj, which_mat = which_mat, summary_type = opts$summary_type,
        ci_level = opts$posterior_summary_plot_ci_level,
        refit_spec = if (identical(opts$summary_type, "median")) bas_res$refit_spec else NULL
      )
    }
  } else NULL

  inc_res <- if (need_sum || isTRUE(opts$inclusion_probabilities_plot)) {
    if (opts$effects_type == "matchedModels") {
      .matched_inclusion_bfs(
        post_probs = post_probs, prior_probs = prior_probs, which_mat = which_mat,
        term_names = coef_names, col_groups = bas_res$col_groups,
        log_post_probs = log_post_probs, log_prior_probs = log_prior_probs
      )
    } else {
      res_all <- jaspBayesNg::jb_inclusion_bfs(
        which_mat = which_mat, log_post_probs = log_post_probs,
        log_prior_probs = log_prior_probs, forced_mask = bas_res$nuis_flags,
        exact_prior_incl = bas_res$exact_prior_incl
      )
      if (!is.null(bas_res$exact_prior_incl) && length(bas_res$exact_prior_incl) == ncol(which_mat)) {
        for (j in seq_len(ncol(which_mat))) {
          if (length(nuis_flags) >= j && isTRUE(nuis_flags[j])) next
          pr_j <- as.numeric(bas_res$exact_prior_incl[j])
          if (!is.finite(pr_j) || pr_j <= 0.0 || pr_j >= 1.0) next
          col_j <- which_mat[, j] > 0L
          if (all(col_j) || !any(col_j)) {
            res_all$p_incl_prior[j] <- pr_j
            res_all$p_excl_prior[j] <- 1.0 - pr_j
            res_all$p_incl[j] <- if (all(col_j)) 1.0 else 0.0
            res_all$p_excl[j] <- if (all(col_j)) 0.0 else 1.0
            res_all$log_bf_incl[j] <- if (all(col_j)) Inf else -Inf
            res_all$bf_incl[j] <- if (all(col_j)) Inf else 0.0
          }
        }
      }
      res_all
    }
  } else NULL

  ci_over <- sprintf("%g%% Credible Interval", round(opts$posterior_summary_plot_ci_level * 100))
  if (isTRUE(opts$posterior_summary_table)) {
    ps_df <- data.frame(
      coefficient = disp_names,
      pInclprior = inc_res$p_incl_prior,
      pExclprior = inc_res$p_excl_prior,
      pIncl = inc_res$p_incl,
      pExcl = inc_res$p_excl,
      BFincl = jaspBayesNg::jb_recode_bf(inc_res$bf_incl, opts$bayes_factor_type, log_bf10 = inc_res$log_bf_incl),
      mean = sum_res$means,
      sd = sum_res$sds,
      lowerCri = sum_res$ci_mat[, 1L],
      upperCri = sum_res$ci_mat[, 2L],
      stringsAsFactors = FALSE
    )
    report$table("postSumTable", "Posterior Summaries of Coefficients", columns = list(
      jaspNg::jasp_col("coefficient", "Coefficient", type = "string"),
      jaspNg::jasp_col("pInclprior", "P(incl)", type = "number"),
      jaspNg::jasp_col("pExclprior", "P(excl)", type = "number"),
      jaspNg::jasp_col("pIncl", "P(incl|data)", type = "number"),
      jaspNg::jasp_col("pExcl", "P(excl|data)", type = "number"),
      jaspNg::jasp_col("BFincl", bf_incl_lbl, type = "number"),
      jaspNg::jasp_col("mean", "Mean", type = "number"),
      jaspNg::jasp_col("sd", "SD", type = "number"),
      jaspNg::jasp_col("lowerCri", "Lower", type = "number", overtitle = ci_over),
      jaspNg::jasp_col("upperCri", "Upper", type = "number", overtitle = ci_over)
    ), rows = ps_df)
  }

  # 3. Descriptives Tables
  if (isTRUE(opts$descriptives) && !is.null(raw_df)) {
    num_vars <- unique((if (is_logistic) covs else c(dep, covs))[nzchar(if (is_logistic) covs else c(dep, covs))])
    if (length(num_vars) > 0L) {
      ms_list <- lapply(num_vars, function(vc) jaspStatsNg::js_safe_mean_and_std(raw_df[[vc]]))
      d_df <- data.frame(
        v = .col_disp(data, num_vars),
        N = vapply(ms_list, function(m) as.integer(m$n), integer(1L)),
        mean = vapply(ms_list, `[[`, numeric(1L), "mean"),
        sd = vapply(ms_list, `[[`, numeric(1L), "sd"),
        stringsAsFactors = FALSE
      )
      report$table("descriptivesTable", if (is_logistic) "Covariate Descriptives" else "Descriptives", columns = list(
        jaspNg::jasp_col("v", "Variable", type = "string"),
        jaspNg::jasp_col("N", "N", type = "int"),
        jaspNg::jasp_col("mean", "Mean", type = "number"),
        jaspNg::jasp_col("sd", "SD", type = "number")
      ), rows = d_df)
    }
    if (is_logistic) {
      fac_all <- unique(c(dep, facs))
      fac_all <- fac_all[nzchar(fac_all)]
      fd_rows <- list()
      for (fc in fac_all) {
        tab <- table(raw_df[[fc]])
        fdisp <- .col_disp(data, fc)
        for (k in seq_along(tab)) {
          fd_rows[[length(fd_rows) + 1L]] <- list(
            Factor = if (k == 1L) fdisp else "",
            Level = jaspNg::jasp_format_level(names(tab)[k]),
            N = as.integer(tab[[k]])
          )
        }
      }
      report$table("factorDescriptivesTable", "DV/Factor Descriptives", columns = list(
        jaspNg::jasp_col("Factor", "DV/Factor", type = "string"),
        jaspNg::jasp_col("Level", "Level", type = "string"),
        jaspNg::jasp_col("N", "N", type = "int")
      ), rows = fd_rows)
    }
  }

  # 4. Model Averaged Predictions & Residuals (cached/reused across plots & ExportBayesian)
  need_res <- any(
    isTRUE(opts$residuals_vs_fitted_plot), isTRUE(opts$qq_plot),
    isTRUE(opts$residuals_saved_to_data), isTRUE(opts$residual_sds_saved_to_data)
  )
  pred_info <- if (need_res) {
    pr <- .bas_predict_step(bas_obj = bas_obj, is_logistic = is_logistic)
    list(fitted = pr$fitted, residuals = as.numeric(y_obs - pr$fitted), res_sds = pr$res_sds)
  } else NULL

  # 5. Vega-Lite v6 Plots
  if (isTRUE(opts$posterior_summary_plot)) {
    idx <- seq_along(coef_names)
    if (isTRUE(opts$posterior_summary_plot_without_intercept) && length(idx) > 1L) idx <- idx[-1L]
    if (length(idx) > 0L) {
      p <- jaspGraphsNg::jg_forest_plot(
        labels = as.character(disp_names[idx]),
        estimates = as.numeric(sum_res$means[idx]),
        ci_lower = as.numeric(sum_res$ci_mat[idx, 1L]),
        ci_upper = as.numeric(sum_res$ci_mat[idx, 2L]),
        zero_line = TRUE, reference_value = 0.0,
        value_label = "Posterior Coefficient", label_title = "Predictor",
        interval_label = sprintf("%g%% CrI", round(opts$posterior_summary_plot_ci_level * 100)),
        width = 460L
      )
      report$plot("posteriorSummaryPlot", "Posterior Coefficients with Credible Intervals", p)
    }
  }

  if (isTRUE(opts$inclusion_probabilities_plot) && length(coef_names) > 1L) {
    idx <- 2:length(coef_names)
    p <- jaspGraphsNg::jg_bar_plot(
      groups = disp_names[idx], estimates = inc_res$p_incl[idx],
      group_label = "Predictor", value_label = "Marginal Inclusion Probability", fix_zero = TRUE
    )
    report$plot("inclusionProbabilitiesPlot", "Marginal Inclusion Probabilities", p)
  }

  if (isTRUE(opts$marginal_posterior_plot) && length(coef_names) > 1L) {
    cbma <- sum_res$coef_bma
    for (k in 2:length(coef_names)) {
      p <- .plot_bayesian_marginal_posterior(
        mean_val = sum_res$means[k], sd_val = sum_res$sds[k], p_incl = inc_res$p_incl[k],
        term_label = disp_names[k], cond_means = cbma$conditionalmeans[, k],
        cond_sds = cbma$conditionalsd[, k], model_probs = cbma$postprobs,
        ci_lower = sum_res$ci_mat[k, 1L], ci_upper = sum_res$ci_mat[k, 2L],
        ci_level = opts$posterior_summary_plot_ci_level, width = 460L, height = 300L
      )
      report$plot(paste0("marginalPosterior_", k - 1L), paste0("Marginal Posterior: ", disp_names[k]), p, width = 460L, height = 300L)
    }
  }

  if (isTRUE(opts$log_posterior_odds_plot) && length(coef_names) > 1L) {
    p <- .plot_bayesian_log_odds(which_mat[, -1L, drop = FALSE], disp_names[-1L], post_probs)
    if (!is.null(p)) report$plot("logPosteriorOddsPlot", "Log Posterior Odds", p)
  }

  if (isTRUE(opts$model_complexity_plot)) {
    df_k <- data.frame(size = as.numeric(bas_obj$size - 1L), log_marg = as.numeric(bas_obj$logmarg))
    df_k <- df_k[is.finite(df_k$log_marg), , drop = FALSE]
    if (nrow(df_k) > 0L) {
      agg <- stats::aggregate(log_marg ~ size, data = df_k, FUN = mean)
      agg <- agg[order(agg$size), , drop = FALSE]
      p <- jaspGraphsNg::jg_curve_with_bands(
        df = agg, x = "size", y = "log_marg", points_df = df_k,
        x_label = "Model Dimension (Predictors)", y_label = "Log(P(data|M))",
        width = 460L, height = 300L
      )
      report$plot("modelComplexityPlot", "Model Complexity: Log(P(data|M)) vs. Size", p)
    }
  }

  if (isTRUE(opts$model_probabilities_plot) && length(post_probs) > 0L) {
    p <- .plot_bayesian_model_probs(post_probs, width = 460L, height = 300L)
    if (!is.null(p)) report$plot("modelProbabilitiesPlot", "Cumulative Model Probabilities", p)
  }

  if (isTRUE(opts$residuals_vs_fitted_plot) && !is.null(pred_info)) {
    p <- .plot_diag_scatter(pred_info$fitted, pred_info$residuals, row_ids = rids,
                            x_label = "Predicted Value", y_label = "Residuals")
    if (!is.null(p)) report$plot("residualsVsFittedPlot", "Residuals vs. Fitted (Model Averaged)", p)
  }

  if (isTRUE(opts$qq_plot) && !is.null(pred_info)) {
    if (isTRUE(is_logistic)) {
      qq_seed <- if (isTRUE(opts$set_seed)) as.integer(opts$seed) else sample.int(2147483646L, 1L)
      qq_vals <- .bernoulli_quantile_residuals(y_obs, pred_info$fitted, qq_seed)
      qq_y_label <- "Quantile Residuals"
      qq_std <- FALSE
    } else {
      qq_vals <- pred_info$residuals
      qq_y_label <- "Standardized Residuals"
      qq_std <- TRUE
    }
    if (sum(is.finite(qq_vals)) >= 2L) {
      p <- jaspGraphsNg::jg_qq_plot(qq_vals, row_ids = rids,
                                    y_label = qq_y_label, standardize = qq_std)
      report$plot("qqPlot", "Q-Q Plot of Model Averaged Residuals", p)
    }
  }

  # 6. ExportBayesian Outputs
  if (!is.null(pred_info)) {
    .save_scale_col(report, data, opts$residuals_saved_to_data, opts$residuals_saved_to_data_column,
                    "residualsSaved", pred_info$residuals, rids, "Bayesian model-averaged residuals")
    .save_scale_col(report, data, opts$residual_sds_saved_to_data, opts$residual_sds_saved_to_data_column,
                    "residualSdsSaved", pred_info$res_sds, rids, "Bayesian predictive residual SDs")
  }

  report
}
