# Shared Bayesian Regression helpers for RegressionLinearBayesian and RegressionLogisticBayesian

.strip_bas_env <- function(bas_obj) {
  bas_obj <- jaspNg::jasp_strip_model_env(bas_obj)
  if (is.list(bas_obj)) {
    if (!is.null(bas_obj$include.always) && inherits(bas_obj$include.always, "formula")) {
      environment(bas_obj$include.always) <- baseenv()
    }
  }
  bas_obj
}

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

# Build n_models x n_vars binary matrix from BAS$which list without internal ::: calls.
.bas_which_matrix <- function(bas_obj) {
  n_m <- length(bas_obj$which)
  p <- length(bas_obj$namesx)
  mat <- matrix(0L, nrow = n_m, ncol = p)
  for (i in seq_len(n_m)) {
    idx <- bas_obj$which[[i]] + 1L
    idx <- idx[idx >= 1L & idx <= p]
    mat[i, idx] <- 1L
  }
  colnames(mat) <- bas_obj$namesx
  mat
}

# Compute grouped term-level model prior weights over valid models (matching Classic & jaspbayes-rs).
.bas_term_model_priors <- function(which_mat, assign_v, nuis_term_idx, m_prior, opts_mp) {
  n_m <- nrow(which_mat)
  all_groups <- sort(unique(assign_v[assign_v > 0L]))
  free_groups <- setdiff(all_groups, nuis_term_idx)
  n_p <- length(free_groups)
  if (n_m == 0L) return(numeric(0))
  if (n_p == 0L) return(rep(1.0 / n_m, n_m))

  rep_cols <- vapply(free_groups, function(g) which(assign_v == g)[1L], integer(1L))
  k_vec <- rowSums(which_mat[, rep_cols, drop = FALSE] > 0L)

  w <- switch(
    m_prior,
    uniform = rep(1.0, n_m),
    betaBinomial = {
      a <- as.numeric(opts_mp$beta_binomial_param_a)
      b <- as.numeric(opts_mp$beta_binomial_param_b)
      exp(lbeta(a + k_vec, b + n_p - k_vec) - lbeta(a, b))
    },
    wilson = {
      a <- 1.0
      b <- max(n_p, 1L) * as.numeric(opts_mp$wilson_param_lambda)
      exp(lbeta(a + k_vec, b + n_p - k_vec) - lbeta(a, b))
    },
    castillo = {
      a <- 1.0
      b <- max(n_p, 1L) ^ as.numeric(opts_mp$castillo_param_u)
      exp(lbeta(a + k_vec, b + n_p - k_vec) - lbeta(a, b))
    },
    bernoulli = {
      pi0 <- as.numeric(opts_mp$bernoulli_param)
      (pi0 ^ k_vec) * ((1.0 - pi0) ^ (n_p - k_vec))
    },
    exp(lbeta(1.0 + k_vec, 1.0 + n_p - k_vec) - lbeta(1.0, 1.0))
  )
  w[!is.finite(w) | w < 0] <- 0.0
  s_w <- sum(w)
  if (s_w > 0) w / s_w else rep(1.0 / n_m, n_m)
}

# Exact analytical marginal prior inclusion vector for incomplete/MCMC BAS searches (no grouping).
.bas_exact_prior_incl <- function(nuis_cols, m_prior, opts_mp) {
  p_free <- sum(!nuis_cols)
  if (p_free < 1L) return(NULL)
  mp <- if (is.list(opts_mp)) opts_mp else list()
  p_marg <- jaspBayesNg::jb_exact_marginal_prior_incl(
    p_tested = p_free,
    model_prior = m_prior,
    alpha = if (!is.null(mp$beta_binomial_param_a)) as.numeric(mp$beta_binomial_param_a) else 1.0,
    beta = if (!is.null(mp$beta_binomial_param_b)) as.numeric(mp$beta_binomial_param_b) else 1.0,
    lambda = if (!is.null(mp$wilson_param_lambda)) as.numeric(mp$wilson_param_lambda) else 1.0,
    u = if (!is.null(mp$castillo_param_u)) as.numeric(mp$castillo_param_u) else 1.0,
    p_bernoulli = if (!is.null(mp$bernoulli_param)) as.numeric(mp$bernoulli_param) else 0.5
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

  # Fall back gracefully if column count ever differs
  if (length(assign_v) != ncol(which_mat)) {
    assign_v <- c(0L, seq_len(ncol(which_mat) - 1L))
    term_labels <- bas_obj$namesx[-1L]
  }

  # Identify term groups (multi-column factors / factor interactions) and parent terms for interactions
  n_terms <- length(term_labels)
  grp_cols <- lapply(seq_len(n_terms), function(g) which(assign_v == g))
  term_parts <- lapply(term_labels, function(tl) strsplit(tl, ":", fixed = TRUE)[[1L]])
  parent_groups <- lapply(seq_len(n_terms), function(g) {
    pts <- term_parts[[g]]
    if (length(pts) <= 1L) return(integer(0))
    pa <- integer(0)
    for (h in seq_len(n_terms)) {
      if (h != g && length(term_parts[[h]]) < length(pts) && all(term_parts[[h]] %in% pts)) {
        pa <- c(pa, h)
      }
    }
    pa
  })

  has_grouping <- any(lengths(grp_cols) > 1L) || any(lengths(parent_groups) > 0L)
  if (has_grouping && nrow(which_mat) > 1L) {
    keep <- apply(which_mat, 1L, function(row) {
      # 1. All sibling columns of every multi-column term must be included/excluded together
      for (g in seq_len(n_terms)) {
        cols <- grp_cols[[g]]
        if (length(cols) > 1L) {
          v <- row[cols]
          if (any(v != v[1L])) return(FALSE)
        }
      }
      # 2. Strong marginal heredity: any included interaction must include all its parent terms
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
      bas_obj$which <- bas_obj$which[keep]
      bas_obj$logmarg <- bas_obj$logmarg[keep]
      bas_obj$shrinkage <- bas_obj$shrinkage[keep]
      bas_obj$mle <- bas_obj$mle[keep]
      bas_obj$mle.se <- bas_obj$mle.se[keep]
      bas_obj$mse <- bas_obj$mse[keep]
      bas_obj$size <- bas_obj$size[keep]
      bas_obj$R2 <- bas_obj$R2[keep]
      bas_obj$df <- bas_obj$df[keep]
      for (fld in c("intercept", "Q", "deviance", "sampleprobs", "freq", "ols", "ols.se")) {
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

  # Compute term-level prior probabilities and detect incomplete (MCMC / truncated) BAS searches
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
    if (is_incomplete) {
      exact_prior_incl <- .bas_exact_prior_incl(nuis_cols, m_prior, opts_mp)
    }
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
    if (sum(pr_p) > 0) pr_p <- pr_p / sum(pr_p) else pr_p <- rep(1.0 / nrow(which_mat), nrow(which_mat))
    if (!is.null(bas_obj$postprobs.RN) && length(bas_obj$postprobs.RN) == nrow(which_mat) &&
        all(is.finite(bas_obj$postprobs.RN)) && sum(bas_obj$postprobs.RN) > 0) {
      po_p <- as.numeric(bas_obj$postprobs.RN)
      po_p <- po_p / sum(po_p)
    } else {
      po_p <- as.numeric(bas_obj$postprobs)
      po_p[!is.finite(po_p) | po_p < 0] <- 0.0
      if (sum(po_p) > 0) po_p <- po_p / sum(po_p) else po_p <- pr_p
    }
    log_pr_p <- log(pmax(pr_p, 0.0))
    log_po_p <- log(pmax(po_p, 0.0))
    if (nrow(which_mat) <= 1L) {
      log_bf_m <- rep(0.0, nrow(which_mat))
    } else {
      log_ev <- ifelse(is.finite(log_po_p) & is.finite(log_pr_p), log_po_p - log_pr_p, -Inf)
      log_bf_m <- jaspBayesNg::jb_compute_model_posteriors(log_ev, pr_p)$log_bf_m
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

  # Column grouping vector for matched-model inclusion BFs (assign_v + 1 so intercept is group 1)
  col_groups <- assign_v + 1L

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
    col_groups = col_groups
  )
}

# Refit a single exact model mask (used only if MPM was not visited in MCMC/truncated BAS).
.bas_refit_single_model <- function(mpm_mask, refit_spec) {
  fit_env <- new.env(parent = asNamespace("stats"))
  fit_env$safe_df <- refit_spec$safe_df
  fit_env$.w <- refit_spec$w_vec
  f_full <- stats::as.formula(refit_spec$formula_str, env = fit_env)
  f_inc <- stats::as.formula(refit_spec$inc_str, env = fit_env)
  mp <- .bas_model_prior(refit_spec$m_prior, refit_spec$n_preds, refit_spec$opts_mp)

  if (isTRUE(refit_spec$is_logistic)) {
    n_obs <- nrow(refit_spec$safe_df)
    beta_prior <- switch(
      refit_spec$prior_coef,
      aic = BAS::aic.prior(),
      bic = BAS::bic.prior(n_obs),
      ebLocal = BAS::EB.local(),
      gPrior = BAS::g.prior(as.numeric(refit_spec$g_alpha)),
      cch = BAS::CCH(alpha = as.numeric(refit_spec$cch_a), beta = as.numeric(refit_spec$cch_b), s = as.numeric(refit_spec$cch_s)),
      betaPrime = BAS::beta.prime(n_obs),
      instrinsic = BAS::intrinsic(n_obs),
      robust = BAS::robust(n_obs),
      BAS::CCH(alpha = 0.5, beta = 2.0, s = 0.0)
    )
    args_g <- list(
      formula = f_full,
      data = refit_spec$safe_df,
      family = stats::binomial(),
      betaprior = beta_prior,
      modelprior = mp,
      method = "BAS",
      n.models = 1L,
      bestmodel = as.integer(mpm_mask),
      update = NULL,
      renormalize = TRUE,
      include.always = f_inc
    )
    if (!is.null(refit_spec$w_vec)) args_g$weights <- refit_spec$w_vec
    do.call(BAS::bas.glm, args_g)
  } else {
    args_l <- list(
      formula = f_full,
      data = refit_spec$safe_df,
      prior = refit_spec$prior_str,
      alpha = refit_spec$alpha_val,
      modelprior = mp,
      method = "BAS",
      n.models = 1L,
      bestmodel = as.integer(mpm_mask),
      update = NULL,
      renormalize = TRUE,
      include.always = f_inc
    )
    if (!is.null(refit_spec$w_vec)) args_l$weights <- refit_spec$w_vec
    do.call(BAS::bas.lm, args_l)
  }
}

# Posterior summary + credible interval computation (toggles ci_level, summary_type, effects_type without re-running BAS).
# Avoids BAS:::coef.bas(..., estimator = "MPM") which crashes on bas.glm / dynamic formulas in BAS 2.1.0.
.bas_summary_impl <- function(
    bas_obj, which_mat, summary_type, ci_level, n_sim = NULL, seed_val = NULL, refit_spec = NULL) {
  coef_bma <- stats::coef(bas_obj, estimator = "BMA")
  # BAS:::coef.bas sorts conditionalmeans/conditionalsd/df by order(-bas_obj$postprobs)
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
    ci_mat <- unname(cbind(means - crit * sds, means + crit * sds, means))
    list(means = means, sds = sds, ci_mat = ci_mat, coef_bma = coef_bma)
  }

  if (summary_type == "complex") {
    m_idx <- which.max(bas_obj$size)
    return(extract_single_row(m_idx))
  }
  if (summary_type == "best") {
    m_idx <- which.max(as.numeric(bas_obj$postprobs))
    return(extract_single_row(m_idx))
  }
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
    if (!is.na(m_idx)) {
      return(extract_single_row(m_idx))
    }
    # MPM was not among visited models (e.g., MCMC/truncated BAS): refit exact single MPM model safely
    if (!is.null(refit_spec) && sum(mpm_mask) > 1L) {
      mpm_fit <- tryCatch(.bas_refit_single_model(mpm_mask, refit_spec), error = function(e) NULL)
      if (!is.null(mpm_fit)) {
        cm_mpm <- stats::coef(mpm_fit, estimator = "BMA")
        means <- as.numeric(cm_mpm$postmean)
        sds <- as.numeric(cm_mpm$postsd)
        df_m <- if (!is.null(cm_mpm$df) && length(cm_mpm$df) >= 1L) as.numeric(cm_mpm$df[1L]) else as.numeric(mpm_fit$n - sum(mpm_mask))
        crit <- if (is.finite(df_m) && df_m > 0) stats::qt((1 + ci_level) / 2, df_m) else stats::qnorm((1 + ci_level) / 2)
        ci_mat <- unname(cbind(means - crit * sds, means + crit * sds, means))
        return(list(means = means, sds = sds, ci_mat = ci_mat, coef_bma = coef_bma))
      }
    }
    # Final fallback: highest probability model
    return(extract_single_row(which.max(as.numeric(bas_obj$postprobs))))
  }

  # Averaged (BMA)
  run_ci <- function() {
    tryCatch(
      stats::confint(coef_bma, parm = seq_len(coef_bma$n.vars), level = ci_level, nsim = n_sim),
      error = function(e) {
        z <- stats::qnorm((1 + ci_level) / 2)
        cbind(coef_bma$postmean - z * coef_bma$postsd,
              coef_bma$postmean + z * coef_bma$postsd,
              coef_bma$postmean)
      }
    )
  }
  ci_mat <- if (!is.null(seed_val)) {
    jaspNg::jasp_with_seed(as.integer(seed_val), run_ci())
  } else {
    run_ci()
  }
  list(
    means = as.numeric(coef_bma$postmean),
    sds = as.numeric(coef_bma$postsd),
    ci_mat = unname(as.matrix(ci_mat)),
    coef_bma = coef_bma
  )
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
  disp_names <- .format_coef_labels(coef_names, amap$s2d, amap$safe_df, style = "paren")
  dep_disp <- .col_disp(data, dep)

  # Identify nuisance predictors (always included)
  nuis_flags <- bas_res$nuis_flags
  # Model labels in Model Comparison table
  n_models <- length(post_probs)
  model_labels <- vapply(seq_len(n_models), function(m) {
    inc <- which(which_mat[m, ] > 0L)
    # Drop intercept (index 1) and nuisance terms from non-null label
    inc_nonint <- inc[inc > 1L]
    if (length(nuis_flags) == length(coef_names)) {
      inc_non_nuis <- inc_nonint[!nuis_flags[inc_nonint]]
    } else {
      inc_non_nuis <- inc_nonint
    }
    if (length(inc_non_nuis) == 0L) {
      has_nuis <- length(nuis_flags) > 1L && any(nuis_flags[-1L])
      if (has_nuis) "Null model (incl. nuisance)" else "Null model"
    } else {
      paste(disp_names[inc_non_nuis], collapse = " + ")
    }
  }, character(1L))

  # Posterior odds & Bayes Factors vs reference model (Best or Null)
  ord <- order(log_post_probs, decreasing = TRUE)
  if (opts$bayes_factor_order == "nullModelTop") {
    # Locate null model index (smallest model size)
    null_idx <- which.min(bas_obj$size)
    ord <- c(null_idx, setdiff(ord, null_idx))
    ref_idx <- null_idx
  } else {
    ref_idx <- ord[1L]
  }

  # Compute model BFs directly on log marginal likelihood scale (avoids underflow & MCMC count distortion)
  log_marg <- as.numeric(bas_obj$logmarg)
  has_lm <- length(log_marg) == n_models && all(is.finite(log_marg))
  log_bf_ref <- if (has_lm) {
    log_marg - log_marg[ref_idx]
  } else {
    log_ev_fb <- ifelse(is.finite(log_post_probs) & is.finite(log_prior_probs),
                        log_post_probs - log_prior_probs, -Inf)
    log_ev_fb - log_ev_fb[ref_idx]
  }
  # Cancellation-free log-space model odds BF_M
  if (n_models <= 1L) {
    bf_m <- rep(1.0, n_models)
  } else if (!is.null(bas_res$log_bf_m) && length(bas_res$log_bf_m) == n_models) {
    bf_m <- jaspBayesNg::jb_safe_exp(bas_res$log_bf_m)
  } else {
    log_ev_m <- if (has_lm) log_marg else ifelse(is.finite(log_post_probs) & is.finite(log_prior_probs),
                                                 log_post_probs - log_prior_probs, -Inf)
    bf_m <- jaspBayesNg::jb_compute_model_posteriors(log_ev_m, prior_probs)$bf_m
  }

  shown_idx <- if (opts$models_shown == "limited") {
    ord[seq_len(min(length(ord), max(as.integer(opts$num_models_shown), 1L)))]
  } else {
    ord
  }

  bf_lbl <- jaspBayesNg::jb_bf_header(opts$bayes_factor_type)
  bf_incl_lbl <- jaspBayesNg::jb_bf_incl_header(opts$bayes_factor_type)

  # 1. Model Comparison Table
  mc_rows <- lapply(shown_idx, function(m) {
    list(
      Models = model_labels[m],
      priorProbModel = prior_probs[m],
      postProbModel = post_probs[m],
      BFM = bf_m[m],
      BF = jaspBayesNg::jb_recode_bf(NA_real_, opts$bayes_factor_type, log_bf10 = log_bf_ref[m]),
      R2 = if (!is.null(bas_obj$R2) && length(bas_obj$R2) >= m) bas_obj$R2[m] else NA_real_
    )
  })
  report$table("modelComparisonTable", paste0("Model Comparison - ", dep_disp), columns = list(
    jaspNg::jasp_col("Models", "Models", type = "string"),
    jaspNg::jasp_col("priorProbModel", "P(M)", type = "number"),
    jaspNg::jasp_col("postProbModel", "P(M|data)", type = "number"),
    jaspNg::jasp_col("BFM", "BF\u2098", type = "number"),
    jaspNg::jasp_col("BF", bf_lbl, type = "number"),
    jaspNg::jasp_col("R2", "R\u00b2", type = "number")
  ), rows = mc_rows)

  # 2. Posterior Summaries of Coefficients Table (gated on consumers)
  need_sum <- isTRUE(opts$posterior_summary_table) ||
    isTRUE(opts$posterior_summary_plot) ||
    (isTRUE(opts$marginal_posterior_plot) && length(coef_names) > 1L)
  sum_res <- if (need_sum) {
    if (identical(opts$summary_type, "averaged")) {
      if (isTRUE(opts$set_seed)) {
        .bas_summary_bma_step(
          bas_obj = bas_obj,
          which_mat = which_mat,
          ci_level = opts$posterior_summary_plot_ci_level,
          n_sim = as.integer(opts$numerical_accuracy),
          seed_val = as.integer(opts$seed)
        )
      } else {
        .bas_summary_impl(
          bas_obj = bas_obj,
          which_mat = which_mat,
          summary_type = "averaged",
          ci_level = opts$posterior_summary_plot_ci_level,
          n_sim = as.integer(opts$numerical_accuracy),
          seed_val = NULL,
          refit_spec = NULL
        )
      }
    } else {
      .bas_summary_step(
        bas_obj = bas_obj,
        which_mat = which_mat,
        summary_type = opts$summary_type,
        ci_level = opts$posterior_summary_plot_ci_level,
        refit_spec = if (identical(opts$summary_type, "median")) bas_res$refit_spec else NULL
      )
    }
  } else NULL

  inc_res <- if (need_sum || isTRUE(opts$inclusion_probabilities_plot)) {
    if (opts$effects_type == "matchedModels") {
      .matched_inclusion_bfs(
        post_probs = post_probs,
        prior_probs = prior_probs,
        which_mat = which_mat,
        term_names = coef_names,
        col_groups = bas_res$col_groups,
        log_post_probs = log_post_probs,
        log_prior_probs = log_prior_probs
      )
    } else {
      # Log-space all-models inclusion BFs (zero 1 - p cancellation; exact marginal prior under MCMC/truncated search)
      res_all <- jaspBayesNg::jb_inclusion_bfs(
        which_mat = which_mat,
        log_post_probs = log_post_probs,
        log_prior_probs = log_prior_probs,
        forced_mask = bas_res$nuis_flags,
        exact_prior_incl = bas_res$exact_prior_incl
      )
      # Under incomplete/MCMC searches, preserve exact analytical P(incl) even if a non-forced
      # predictor happened to be included in all or none of the visited models.
      if (!is.null(bas_res$exact_prior_incl) && length(bas_res$exact_prior_incl) == ncol(which_mat)) {
        for (j in seq_len(ncol(which_mat))) {
          if (length(nuis_flags) >= j && isTRUE(nuis_flags[j])) next
          pr_j <- as.numeric(bas_res$exact_prior_incl[j])
          if (!is.finite(pr_j) || pr_j <= 0.0 || pr_j >= 1.0) next
          col_j <- which_mat[, j] > 0L
          if (all(col_j)) {
            res_all$p_incl_prior[j] <- pr_j
            res_all$p_excl_prior[j] <- 1.0 - pr_j
            res_all$p_incl[j] <- 1.0
            res_all$p_excl[j] <- 0.0
            res_all$log_bf_incl[j] <- Inf
            res_all$bf_incl[j] <- Inf
          } else if (!any(col_j)) {
            res_all$p_incl_prior[j] <- pr_j
            res_all$p_excl_prior[j] <- 1.0 - pr_j
            res_all$p_incl[j] <- 0.0
            res_all$p_excl[j] <- 1.0
            res_all$log_bf_incl[j] <- -Inf
            res_all$bf_incl[j] <- 0.0
          }
        }
      }
      res_all
    }
  } else NULL

  ci_pct <- round(opts$posterior_summary_plot_ci_level * 100)
  ci_over <- sprintf("%g%% Credible Interval", ci_pct)
  if (isTRUE(opts$posterior_summary_table)) {
    ps_rows <- lapply(seq_along(coef_names), function(k) {
      lbf_k <- if (!is.null(inc_res$log_bf_incl) && length(inc_res$log_bf_incl) >= k) inc_res$log_bf_incl[k] else NULL
      list(
        coefficient = disp_names[k],
        pInclprior = inc_res$p_incl_prior[k],
        pExclprior = inc_res$p_excl_prior[k],
        pIncl = inc_res$p_incl[k],
        pExcl = inc_res$p_excl[k],
        BFincl = jaspBayesNg::jb_recode_bf(inc_res$bf_incl[k], opts$bayes_factor_type, log_bf10 = lbf_k),
        mean = sum_res$means[k],
        sd = sum_res$sds[k],
        lowerCri = sum_res$ci_mat[k, 1L],
        upperCri = sum_res$ci_mat[k, 2L]
      )
    })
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
    ), rows = ps_rows)
  }

  # 3. Descriptives Tables
  if (isTRUE(opts$descriptives) && !is.null(raw_df)) {
    num_vars <- if (is_logistic) covs else c(dep, covs)
    num_vars <- unique(num_vars[nzchar(num_vars)])
    if (length(num_vars) > 0L) {
      d_rows <- lapply(num_vars, function(vc) {
        vals <- raw_df[[vc]]
        vals <- vals[!is.na(vals)]
        list(v = .col_disp(data, vc), N = as.integer(length(vals)), mean = mean(vals), sd = stats::sd(vals))
      })
      report$table("descriptivesTable", if (is_logistic) "Covariate Descriptives" else "Descriptives", columns = list(
        jaspNg::jasp_col("v", "Variable", type = "string"),
        jaspNg::jasp_col("N", "N", type = "int"),
        jaspNg::jasp_col("mean", "Mean", type = "number"),
        jaspNg::jasp_col("sd", "SD", type = "number")
      ), rows = d_rows)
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
    isTRUE(opts$residuals_vs_fitted_plot),
    isTRUE(opts$qq_plot),
    isTRUE(opts$residuals_saved_to_data),
    isTRUE(opts$residual_sds_saved_to_data)
  )
  pred_info <- if (need_res) {
    pr <- .bas_predict_step(bas_obj = bas_obj, is_logistic = is_logistic)
    list(fitted = pr$fitted, residuals = as.numeric(y_obs - pr$fitted), res_sds = pr$res_sds)
  } else NULL

  # 5. Vega-Lite v6 Plots
  if (isTRUE(opts$posterior_summary_plot)) {
    idx <- seq_along(coef_names)
    if (isTRUE(opts$posterior_summary_plot_without_intercept) && length(idx) > 1L) idx <- idx[-1L]
    p <- .plot_bayesian_coef_summary(
      labels = disp_names[idx],
      est = sum_res$means[idx],
      lo = sum_res$ci_mat[idx, 1L],
      hi = sum_res$ci_mat[idx, 2L],
      ci_level = opts$posterior_summary_plot_ci_level
    )
    if (!is.null(p)) report$plot("posteriorSummaryPlot", "Posterior Coefficients with Credible Intervals", p)
  }

  if (isTRUE(opts$inclusion_probabilities_plot) && length(coef_names) > 1L) {
    idx <- 2:length(coef_names)
    p <- jaspGraphsNg::jg_bar_plot(
      groups = disp_names[idx],
      estimates = inc_res$p_incl[idx],
      group_label = "Predictor",
      value_label = "Marginal Inclusion Probability",
      fix_zero = TRUE
    )
    report$plot("inclusionProbabilitiesPlot", "Marginal Inclusion Probabilities", p)
  }

  if (isTRUE(opts$marginal_posterior_plot) && length(coef_names) > 1L) {
    cbma <- sum_res$coef_bma
    for (k in 2:length(coef_names)) {
      p <- .plot_bayesian_marginal_posterior(
        mean_val = sum_res$means[k],
        sd_val = sum_res$sds[k],
        p_incl = inc_res$p_incl[k],
        term_label = disp_names[k],
        cond_means = cbma$conditionalmeans[, k],
        cond_sds = cbma$conditionalsd[, k],
        model_probs = cbma$postprobs,
        ci_lower = sum_res$ci_mat[k, 1L],
        ci_upper = sum_res$ci_mat[k, 2L],
        ci_level = opts$posterior_summary_plot_ci_level,
        width = 460L,
        height = 300L
      )
      report$plot(paste0("marginalPosterior_", k - 1L), paste0("Marginal Posterior: ", disp_names[k]), p, width = 460L, height = 300L)
    }
  }

  if (isTRUE(opts$log_posterior_odds_plot) && length(coef_names) > 1L) {
    p <- .plot_bayesian_log_odds(
      which_mat = which_mat[, -1L, drop = FALSE],
      term_labels = disp_names[-1L],
      post_probs = post_probs
    )
    if (!is.null(p)) report$plot("logPosteriorOddsPlot", "Log Posterior Odds", p)
  }

  if (isTRUE(opts$model_complexity_plot)) {
    p <- .plot_bayesian_complexity(bas_obj$logmarg, bas_obj$size - 1L)
    if (!is.null(p)) report$plot("modelComplexityPlot", "Model Complexity: Log(P(data|M)) vs. Size", p)
  }

  if (isTRUE(opts$model_probabilities_plot)) {
    p <- .plot_bayesian_model_probs(post_probs)
    if (!is.null(p)) report$plot("modelProbabilitiesPlot", "Cumulative Model Probabilities", p)
  }

  if (isTRUE(opts$residuals_vs_fitted_plot) && !is.null(pred_info)) {
    p <- .plot_diag_scatter(pred_info$fitted, pred_info$residuals, row_ids = rids,
                            x_label = "Predicted Value", y_label = "Residuals")
    if (!is.null(p)) report$plot("residualsVsFittedPlot", "Residuals vs. Fitted (Model Averaged)", p)
  }

  if (isTRUE(opts$qq_plot) && !is.null(pred_info) && sum(is.finite(pred_info$residuals)) >= 2L) {
    p <- jaspGraphsNg::jg_qq_plot(pred_info$residuals, row_ids = rids,
                                  y_label = "Standardized Residuals", standardize = TRUE)
    report$plot("qqPlot", "Q-Q Plot of Model Averaged Residuals", p)
  }

  # 6. ExportBayesian Outputs
  if (isTRUE(opts$residuals_saved_to_data) && nzchar(trimws(opts$residuals_saved_to_data_column)) && !is.null(pred_info)) {
    report$output_column(
      key = "residualsSaved",
      name = trimws(opts$residuals_saved_to_data_column),
      values = pred_info$residuals,
      target = data,
      column_type = "scale",
      row_ids = rids,
      description = "Bayesian model-averaged residuals"
    )
  }
  if (isTRUE(opts$residual_sds_saved_to_data) && nzchar(trimws(opts$residual_sds_saved_to_data_column)) && !is.null(pred_info)) {
    report$output_column(
      key = "residualSdsSaved",
      name = trimws(opts$residual_sds_saved_to_data_column),
      values = pred_info$res_sds,
      target = data,
      column_type = "scale",
      row_ids = rids,
      description = "Bayesian predictive residual SDs"
    )
  }

  report
}
