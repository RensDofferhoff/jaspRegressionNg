library(testthat)
library(jaspRegressionNg)

# ==============================================================================
# BAS #1: Strong-evidence BF_incl never collapses to 1.0 (exact log-space BMA)
# ==============================================================================
test_that("BAS #1: strong linear signal yields exact finite log_bf_incl and huge BFincl (never 1.0)", {
  set.seed(2026)
  n <- 100L
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  x3 <- stats::rnorm(n)
  y <- 2.5 * x1 - 2.0 * x2 + stats::rnorm(n, sd = 0.2)
  df <- data.frame(y = y, x1 = x1, x2 = x2, x3 = x3)

  # All-models inclusion across BF10, BF01, LogBF10
  r_bf10 <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2", "x3"),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    modelPrior = "betaBinomial", priorRegressionCoefficients = "jzs",
    bayesFactorType = "BF10", setSeed = TRUE, seed = 1L
  ))
  r_bf01 <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2", "x3"),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    modelPrior = "betaBinomial", priorRegressionCoefficients = "jzs",
    bayesFactorType = "BF01", setSeed = TRUE, seed = 1L
  ))
  r_log <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2", "x3"),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    modelPrior = "betaBinomial", priorRegressionCoefficients = "jzs",
    bayesFactorType = "LogBF10", setSeed = TRUE, seed = 1L
  ))

  jaspNg::expect_valid_document(r_bf10$document)
  jaspNg::expect_valid_document(r_bf01$document)
  jaspNg::expect_valid_document(r_log$document)

  ps10 <- r_bf10$table("postSumTable")$rows
  ps01 <- r_bf01$table("postSumTable")$rows
  pslg <- r_log$table("postSumTable")$rows

  # Header parity with jaspBayesNg::jb_bf_incl_header
  find_col_label <- function(tbl, key) {
    for (col in tbl$columns) if (identical(col$key, key)) return(col$label)
    NULL
  }
  expect_equal(find_col_label(r_bf10$table("postSumTable"), "BFincl"), jaspBayesNg::jb_bf_incl_header("BF10"))
  expect_equal(find_col_label(r_bf01$table("postSumTable"), "BFincl"), jaspBayesNg::jb_bf_incl_header("BF01"))
  expect_equal(find_col_label(r_log$table("postSumTable"), "BFincl"), jaspBayesNg::jb_bf_incl_header("LogBF10"))

  # Intercept is forced -> BF_incl = 1 (log = 0)
  expect_equal(ps10[[1L]]$BFincl, 1.0)
  expect_equal(ps01[[1L]]$BFincl, 1.0)
  expect_equal(pslg[[1L]]$BFincl, 0.0)

  # Strong predictors x1, x2: exact finite huge log_bf_incl, huge BF10 (never 1.0!), tiny BF01
  for (idx in c(2L, 3L)) {
    expect_true(is.finite(pslg[[idx]]$BFincl) && pslg[[idx]]$BFincl > 100.0)
    expect_true(ps10[[idx]]$BFincl > 1e40)
    expect_false(isTRUE(all.equal(ps10[[idx]]$BFincl, 1.0)))
    expect_equal(ps10[[idx]]$BFincl, exp(pslg[[idx]]$BFincl), tolerance = 1e-10)
    expect_true(ps01[[idx]]$BFincl >= 0.0 && ps01[[idx]]$BFincl < 1e-40)
    expect_equal(ps01[[idx]]$BFincl, exp(-pslg[[idx]]$BFincl), tolerance = 1e-10)
  }

  # Matched-models inclusion under strong signal also stays exact in log-space
  r_match_log <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2", "x3"),
    posteriorSummaryTable = TRUE, effectsType = "matchedModels",
    modelPrior = "betaBinomial", priorRegressionCoefficients = "jzs",
    bayesFactorType = "LogBF10", setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_match_log$document)
  psm <- r_match_log$table("postSumTable")$rows
  expect_true(is.finite(psm[[2L]]$BFincl) && psm[[2L]]$BFincl > 100.0)
  expect_true(is.finite(psm[[3L]]$BFincl) && psm[[3L]]$BFincl > 100.0)

  # Extreme signal where exp(log_bf_incl) overflows float64 (> 709.78):
  # LogBF10 must STILL return exact finite log_bf_incl (never Inf/1.0), BF10 -> Inf, BF01 -> 0
  set.seed(2027)
  n_ext <- 200L
  xe1 <- stats::rnorm(n_ext)
  xe2 <- stats::rnorm(n_ext)
  xe3 <- stats::rnorm(n_ext)
  df_ext <- data.frame(y = 2.5 * xe1 - 2.0 * xe2 + stats::rnorm(n_ext, sd = 0.005), x1 = xe1, x2 = xe2, x3 = xe3)
  r_ext_log <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df_ext, options = list(
    dependent = "y", covariates = c("x1", "x2", "x3"),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    bayesFactorType = "LogBF10", setSeed = TRUE, seed = 1L
  ))
  r_ext_bf10 <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df_ext, options = list(
    dependent = "y", covariates = c("x1", "x2", "x3"),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    bayesFactorType = "BF10", setSeed = TRUE, seed = 1L
  ))
  r_ext_bf01 <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df_ext, options = list(
    dependent = "y", covariates = c("x1", "x2", "x3"),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    bayesFactorType = "BF01", setSeed = TRUE, seed = 1L
  ))
  expect_true(is.finite(r_ext_log$table("postSumTable")$rows[[2L]]$BFincl))
  expect_gt(r_ext_log$table("postSumTable")$rows[[2L]]$BFincl, 710.0)
  expect_identical(r_ext_bf10$table("postSumTable")$rows[[2L]]$BFincl, "Inf")
  expect_equal(r_ext_bf01$table("postSumTable")$rows[[2L]]$BFincl, 0.0)
})

test_that("BAS #1: strong Bayesian logistic signal yields exact finite log_bf_incl (never 1.0)", {
  set.seed(101)
  n <- 120L
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  y <- factor(stats::rbinom(n, 1L, stats::plogis(3.0 * x1)), levels = c(0L, 1L))
  df <- data.frame(y = y, x1 = x1, x2 = x2)

  r_log <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2"),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    priorRegressionCoefficients = "bic", modelPrior = "uniform",
    bayesFactorType = "LogBF10", setSeed = TRUE, seed = 1L
  ))
  r_bf10 <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2"),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    priorRegressionCoefficients = "bic", modelPrior = "uniform",
    bayesFactorType = "BF10", setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_log$document)
  jaspNg::expect_valid_document(r_bf10$document)

  lbf_x1 <- r_log$table("postSumTable")$rows[[2L]]$BFincl
  bf_x1 <- r_bf10$table("postSumTable")$rows[[2L]]$BFincl
  expect_true(is.finite(lbf_x1) && lbf_x1 > 10.0)
  expect_equal(bf_x1, exp(lbf_x1), tolerance = 1e-10)
  expect_gt(bf_x1, 1e4)
})

# ==============================================================================
# BAS #3: Incomplete / MCMC / truncated BAS search preserves exact analytical P(incl)
# ==============================================================================
test_that("BAS #3: MCMC and truncated BAS preserve exact P(incl) instead of biased subset renormalization", {
  set.seed(42)
  n <- 100L
  p <- 8L
  X <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  colnames(X) <- paste0("x", seq_len(p))
  y <- 1.5 * X[, 1L] - 1.0 * X[, 2L] + stats::rnorm(n, sd = 1.0)
  df <- as.data.frame(cbind(y = y, X))
  covs <- colnames(X)

  # 1. MCMC under uniform prior: BAS visits < 2^8 models, all free predictors must have exact P(incl) = 0.5
  r_mcmc_u <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = covs,
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    modelPrior = "uniform", priorRegressionCoefficients = "jzs",
    samplingMethod = "mcmc", samples = 400L,
    modelsShown = "unlimited", setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_mcmc_u$document)
  expect_lt(length(r_mcmc_u$table("modelComparisonTable")$rows), 256L)
  ps_u <- r_mcmc_u$table("postSumTable")$rows
  expect_equal(ps_u[[1L]]$pInclprior, 1.0, tolerance = 1e-12)
  for (k in 2:(p + 1L)) {
    expect_equal(ps_u[[k]]$pInclprior, 0.5, tolerance = 1e-12)
    expect_equal(ps_u[[k]]$pExclprior, 0.5, tolerance = 1e-12)
  }

  # 2. MCMC under betaBinomial(1, 1): all free predictors must have exact P(incl) = 0.5
  r_mcmc_bb <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = covs,
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    modelPrior = "betaBinomial", betaBinomialParamA = 1.0, betaBinomialParamB = 1.0,
    priorRegressionCoefficients = "jzs",
    samplingMethod = "mcmc", samples = 400L,
    modelsShown = "unlimited", setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_mcmc_bb$document)
  expect_lt(length(r_mcmc_bb$table("modelComparisonTable")$rows), 256L)
  ps_bb <- r_mcmc_bb$table("postSumTable")$rows
  expect_equal(ps_bb[[1L]]$pInclprior, 1.0, tolerance = 1e-12)
  for (k in 2:(p + 1L)) {
    expect_equal(ps_bb[[k]]$pInclprior, 0.5, tolerance = 1e-12)
    expect_equal(ps_bb[[k]]$pExclprior, 0.5, tolerance = 1e-12)
  }

  # 3. Truncated BAS under asymmetric betaBinomial(2, 3): exact P(incl) = 2 / (2 + 3) = 0.4
  r_tr_bb <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = covs,
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    modelPrior = "betaBinomial", betaBinomialParamA = 2.0, betaBinomialParamB = 3.0,
    priorRegressionCoefficients = "jzs",
    samplingMethod = "bas", numberOfModels = 40L,
    modelsShown = "unlimited", setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_tr_bb$document)
  expect_equal(length(r_tr_bb$table("modelComparisonTable")$rows), 40L)
  ps_tr <- r_tr_bb$table("postSumTable")$rows
  expect_equal(ps_tr[[1L]]$pInclprior, 1.0, tolerance = 1e-12)
  for (k in 2:(p + 1L)) {
    expect_equal(ps_tr[[k]]$pInclprior, 0.4, tolerance = 1e-12)
    expect_equal(ps_tr[[k]]$pExclprior, 0.6, tolerance = 1e-12)
  }

  # 4. Truncated BAS with nuisance predictor (x1 forced) under Wilson(lambda = 1):
  #    7 free predictors -> exact P(incl) = 1 / (1 + 7) = 0.125; nuisance x1 -> 1.0
  terms_nuis <- lapply(seq_along(covs), function(i) list(components = list(covs[i]), isNuisance = (i == 1L)))
  r_nuis <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = covs, modelTerms = terms_nuis,
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    modelPrior = "wilson", wilsonParamLambda = 1.0,
    priorRegressionCoefficients = "jzs",
    samplingMethod = "bas", numberOfModels = 30L,
    modelsShown = "unlimited", setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_nuis$document)
  ps_n <- r_nuis$table("postSumTable")$rows
  expect_equal(ps_n[[1L]]$pInclprior, 1.0, tolerance = 1e-12)
  expect_equal(ps_n[[2L]]$pInclprior, 1.0, tolerance = 1e-12)
  expect_equal(ps_n[[2L]]$BFincl, 1.0, tolerance = 1e-12)
  for (k in 3:(p + 1L)) {
    expect_equal(ps_n[[k]]$pInclprior, 1.0 / (1.0 + 7.0), tolerance = 1e-12)
  }

  # 5. Truncated Bayesian Logistic Regression under uniform prior: exact P(incl) = 0.5
  y_bin <- factor(stats::rbinom(n, 1L, stats::plogis(1.2 * X[, 1L] - 0.8 * X[, 2L])), levels = c(0L, 1L))
  df_log <- as.data.frame(cbind(y = y_bin, X[, 1:7]))
  df_log$y <- y_bin
  r_blog_tr <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df_log, options = list(
    dependent = "y", covariates = paste0("x", 1:7),
    posteriorSummaryTable = TRUE, effectsType = "allModels",
    priorRegressionCoefficients = "bic", modelPrior = "uniform",
    samplingMethod = "bas", numberOfModels = 30L,
    modelsShown = "unlimited", setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_blog_tr$document)
  expect_equal(length(r_blog_tr$table("modelComparisonTable")$rows), 30L)
  ps_bl <- r_blog_tr$table("postSumTable")$rows
  expect_equal(ps_bl[[1L]]$pInclprior, 1.0, tolerance = 1e-12)
  for (k in 2:8) {
    expect_equal(ps_bl[[k]]$pInclprior, 0.5, tolerance = 1e-12)
  }
})

# ==============================================================================
# Histogram pretty() binning & shared jaspBayesNg helper delegation
# ==============================================================================
test_that("Histogram binning uses jg_histogram_bin_edges pretty breaks and helpers delegate cleanly", {
  set.seed(7)
  df <- data.frame(y = stats::rnorm(60), x1 = stats::rnorm(60), x2 = stats::rnorm(60))
  r_lin <- jaspNg::jasp_test_run(RegressionLinear, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2"),
    residualHistogramPlot = TRUE, residualHistogramStandardizedPlot = TRUE
  ))
  jaspNg::expect_valid_document(r_lin$document)
  hist_spec <- r_lin$plot("residualHistogramPlot")$spec
  bar_vals <- hist_spec$layer[[1L]]$data$values
  expected_edges <- jaspGraphsNg::jg_histogram_bin_edges(
    stats::rstandard(stats::lm(y ~ x1 + x2, data = df)),
    bin_width_type = "sturges"
  )$edges
  expect_equal(as.numeric(bar_vals$bin_start), expected_edges[-length(expected_edges)], tolerance = 1e-12)
  expect_equal(as.numeric(bar_vals$bin_end), expected_edges[-1L], tolerance = 1e-12)

  # Correlation matrix plot diagonal histogram also uses jg_histogram_bin_edges pretty breaks
  r_cor <- jaspNg::jasp_test_run(Correlation, data = df, options = list(
    variables = c("y", "x1", "x2"), pearson = TRUE, pairwiseDisplay = FALSE,
    scatterPlot = TRUE, scatterPlotDensity = TRUE
  ))
  jaspNg::expect_valid_document(r_cor$document)
  mat_spec <- r_cor$plot("scatterPlot")$spec
  diag0_vals <- mat_spec$vconcat[[1L]]$hconcat[[1L]]$layer[[1L]]$data$values
  expected_y_edges <- jaspGraphsNg::jg_histogram_bin_edges(df$y, bin_width_type = "sturges")$edges
  expect_equal(as.numeric(diag0_vals$bin_start), expected_y_edges[-length(expected_y_edges)], tolerance = 1e-12)
  expect_equal(as.numeric(diag0_vals$bin_end), expected_y_edges[-1L], tolerance = 1e-12)

  # Backwards compatibility of internal helpers in common.R
  ns <- asNamespace("jaspRegressionNg")
  expect_equal(ns$.vovk_sellke_mpr(c(0.5, 0.01, 0.0, NA_real_)),
               jaspBayesNg::jb_vovk_sellke_mpr(c(0.5, 0.01, 0.0, NA_real_)))
  wm <- matrix(c(1, 0, 1, 1), nrow = 2L, byrow = TRUE)
  m_lin <- ns$.matched_inclusion_bfs(c(0.1, 0.9), c(0.5, 0.5), wm, c("Int", "x1"))
  expect_equal(m_lin$bf_incl[2L], 9.0, tolerance = 1e-12)
  m_log <- ns$.matched_inclusion_bfs(c(0.0, 1.0), c(0.5, 0.5), wm, c("Int", "x1"),
                                     log_post_probs = c(-100.0, 0.0),
                                     log_prior_probs = c(-log(2), -log(2)))
  expect_equal(m_log$log_bf_incl[2L], 100.0, tolerance = 1e-12)
})

test_that("Consolidation: opt_ci percent normalization, jg_correlation_matrix_grid posterior panels, opt_pairs, opt_terms", {
  set.seed(123)
  n <- 35L
  x1 <- stats::rnorm(n)
  x2 <- 0.5 * x1 + stats::rnorm(n)
  y  <- 1.2 + 0.6 * x1 - 0.3 * x2 + stats::rnorm(n, sd = 0.7)
  df <- data.frame(y = y, x1 = x1, x2 = x2)

  # 1. opt_ci accepts 0.90, 90, "90%", and QML list(value = 90) identically
  r_dec <- jaspNg::jasp_test_run(Correlation, data = df, options = list(
    variables = c("y", "x1"), pearson = TRUE, ci = TRUE, ciLevel = 0.90
  ))
  r_pct <- jaspNg::jasp_test_run(Correlation, data = df, options = list(
    variables = c("y", "x1"), pearson = TRUE, ci = TRUE, ciLevel = "90%"
  ))
  r_env <- jaspNg::jasp_test_run(Correlation, data = df, options = list(
    variables = c("y", "x1"), pearson = TRUE, ci = TRUE, ciLevel = list(value = 90)
  ))
  expect_equal(r_pct$table("mainTable")$rows[[1L]]$pearson_lower.ci,
               r_dec$table("mainTable")$rows[[1L]]$pearson_lower.ci, tolerance = 1e-12)
  expect_equal(r_env$table("mainTable")$rows[[1L]]$pearson_upper.ci,
               r_dec$table("mainTable")$rows[[1L]]$pearson_upper.ci, tolerance = 1e-12)

  # 2. CorrelationBayesian matrixPlot with matrixPlotPosterior = TRUE renders lower-triangle panels via jg_correlation_matrix_grid
  r_cb <- jaspNg::jasp_test_run(CorrelationBayesian, data = df, options = list(
    variables = c("y", "x1", "x2"), pearson = TRUE,
    matrixPlot = TRUE, matrixPlotDensity = TRUE, matrixPlotPosterior = TRUE,
    variablePairs = matrix(c("y", "x1"), nrow = 1L, ncol = 2L),
    scatterPlot = TRUE, ci = TRUE, ciLevel = "90%"
  ))
  jaspNg::expect_valid_document(r_cb$document)
  mp_spec <- r_cb$plot("matrixPlot")$spec
  lower_cell <- mp_spec$vconcat[[2L]]$hconcat[[1L]]
  expect_true(!is.null(lower_cell$layer) && length(lower_cell$layer) >= 1L)
  expect_false(grepl("jasp_zoom", jaspNg::jasp_to_json(mp_spec), fixed = TRUE))
  expect_true("scatterPair_1" %in% r_cb$node_ids)

  # 3. opt_terms with data.frame input + isNuisance in RegressionLinearBayesian
  terms_df <- data.frame(
    components = I(list("x1", "x2")),
    isNuisance = c(TRUE, FALSE)
  )
  r_blm <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2"),
    modelTerms = terms_df,
    posteriorSummaryTable = TRUE,
    posteriorSummaryPlotCiLevel = "90%"
  ))
  jaspNg::expect_valid_document(r_blm$document)
  mc_models <- vapply(r_blm$table("modelComparisonTable")$rows, `[[`, character(1L), "Models")
  expect_true(any(grepl("Null model \\(incl\\. nuisance\\)", mc_models)))
})

# ==============================================================================
# Wave 1 Vision P0 Fixes: BAS Cumulative Model Probabilities & BLogReg Q-Q Plot
# ==============================================================================
test_that("Wave 1 P0: modelProbabilitiesPlot uses Model Search Order and padded y-domain", {
  set.seed(601L)
  n <- 120L
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  x3 <- stats::rnorm(n)
  y <- 2.0 + 1.5 * x1 - 1.2 * x2 + 0.9 * x3 + stats::rnorm(n, sd = 0.35)
  df <- data.frame(y = y, x1 = x1, x2 = x2, x3 = x3)

  r <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = c("x1", "x2", "x3"),
    priorRegressionCoefficients = "jzs", jzsRScale = 0.354,
    modelPrior = "betaBinomial",
    modelProbabilitiesPlot = TRUE, qqPlot = TRUE,
    setSeed = TRUE, seed = 601L
  ), encoded = TRUE)
  jaspNg::expect_valid_document(r$document)
  jaspNg::expect_no_leaked_tokens(r$document)

  spec <- r$plot("modelProbabilitiesPlot")$spec
  expect_length(spec$layer, 2L)
  vals <- spec$layer[[1L]]$data$values
  orders <- as.integer(vals$order)
  cum_ps <- as.numeric(vals$cum_p)
  expect_equal(orders, seq_len(8L))
  # Starts near 0 at Null model (search order 1) and rises monotonically to 1.0
  expect_lt(cum_ps[1L], 0.01)
  expect_equal(cum_ps[length(cum_ps)], 1.0, tolerance = 1e-9)
  expect_true(all(diff(cum_ps) >= -1e-12))

  enc <- spec$layer[[1L]]$encoding
  expect_identical(enc$x$title, "Model Search Order")
  expect_equal(enc$x$axis$tickMinStep, 1L)
  expect_identical(enc$x$scale$zero, FALSE)
  expect_identical(enc$y$title, "Cumulative Probability")
  expect_equal(as.numeric(unlist(enc$y$scale$domain)), c(-0.05, 1.05))
  expect_identical(enc$y$scale$nice, FALSE)
  expect_identical(spec$layer[[1L]]$mark$interpolate, "monotone")
  expect_true(isTRUE(spec$layer[[1L]]$mark$clip))
  expect_true(isTRUE(spec$layer[[2L]]$mark$clip))

  # Linear BMA Q-Q plot keeps Standardized Residuals
  qq_spec <- r$plot("qqPlot")$spec
  expect_identical(qq_spec$layer[[2L]]$encoding$y$title, "Standardized Residuals")

  # Single-model edge case (only nuisance predictor)
  r_one <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "y", covariates = "x1",
    modelTerms = list(list(components = list("x1"), isNuisance = TRUE)),
    modelProbabilitiesPlot = TRUE
  ))
  jaspNg::expect_valid_document(r_one$document)
  sp1 <- r_one$plot("modelProbabilitiesPlot")$spec
  expect_equal(as.numeric(unlist(sp1$layer[[1L]]$encoding$x$scale$domain)), c(0.5, 1.5))
})

test_that("Wave 1 P0: RegressionLogisticBayesian Q-Q plot uses continuous Dunn-Smyth quantile residuals", {
  set.seed(704L)
  n <- 80L
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  arm <- factor(ifelse(stats::rnorm(n) > 0, "Zebra", "Alpha"), levels = c("Zebra", "Alpha"))
  eta <- 0.2 + 0.6 * x1 - 0.5 * x2 + ifelse(arm == "Alpha", 0.4, -0.4)
  y_bin <- factor(ifelse(stats::runif(n) < stats::plogis(eta), "Yes", "No"), levels = c("No", "Yes"))
  df <- stats::setNames(
    data.frame(y_bin, x1, x2, arm, check.names = FALSE),
    c("Outcome?", "Dosage [mg]", "Pre-Test \u03bc", "Arm (\u03b1/\u03b2)")
  )

  opts <- list(
    dependent = "Outcome?",
    covariates = c("Dosage [mg]", "Pre-Test \u03bc"),
    factors = "Arm (\u03b1/\u03b2)",
    modelTerms = list(
      list(components = list("Dosage [mg]"), isNuisance = FALSE),
      list(components = list("Pre-Test \u03bc"), isNuisance = FALSE),
      list(components = list("Arm (\u03b1/\u03b2)"), isNuisance = FALSE)
    ),
    priorRegressionCoefficients = "robust",
    modelPrior = "betaBinomial",
    qqPlot = TRUE,
    setSeed = TRUE,
    seed = 704L
  )

  r1 <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = opts, encoded = TRUE)
  r2 <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = opts, encoded = TRUE)
  jaspNg::expect_valid_document(r1$document)
  jaspNg::expect_no_leaked_tokens(r1$document)

  sp1 <- r1$plot("qqPlot")$spec
  sp2 <- r2$plot("qqPlot")$spec
  expect_identical(sp1$layer[[2L]]$encoding$y$title, "Quantile Residuals")

  pts1 <- sp1$layer[[2L]]$data$values
  pts2 <- sp2$layer[[2L]]$data$values
  samp1 <- as.numeric(pts1$sample)
  theo1 <- as.numeric(pts1$theoretical)
  samp2 <- as.numeric(pts2$sample)

  expect_equal(samp1, samp2, tolerance = 1e-12)
  expect_true(all(is.finite(samp1)))
  # Continuous around zero (no bimodal binary split gap between -0.85 and +0.65)
  expect_gte(sum(samp1 > -0.6 & samp1 < 0.6), 15L)
  expect_gt(stats::cor(theo1, samp1), 0.95)

  # Unseeded run succeeds cleanly
  opts_unseeded <- opts
  opts_unseeded$setSeed <- FALSE
  r_u <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = opts_unseeded)
  jaspNg::expect_valid_document(r_u$document)
  expect_false(is.null(r_u$plot("qqPlot")))
})
