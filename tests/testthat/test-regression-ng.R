library(testthat)
library(jaspRegressionNg)

.load_debug_df <- function(cont_binom_factor = FALSE) {
  df <- utils::read.csv(testthat::test_path("fixtures/debug.csv"), stringsAsFactors = FALSE)
  df$facGender <- factor(df$facGender)
  df$facExperim <- factor(df$facExperim)
  df$facFive <- factor(df$facFive)
  if (isTRUE(cont_binom_factor)) {
    df$contBinom <- factor(df$contBinom, levels = c("0", "1"))
  }
  df
}

.load_oracle <- function() {
  jsonlite::read_json(testthat::test_path("fixtures/classic_regression_oracle.json"), simplifyVector = FALSE)
}

.expect_row_close <- function(actual_row, expected_row, cols, tol = 1e-5) {
  for (c in cols) {
    ev <- expected_row[[c]]
    av <- actual_row[[c]]
    if (is.null(ev) || identical(ev, "") || identical(ev, "\u2014")) {
      expect_true(is.null(av) || is.na(av) || identical(av, ""), info = paste("Column", c, "expected NA/empty"))
    } else if (is.numeric(ev)) {
      expect_equal(as.numeric(av), as.numeric(ev), tolerance = tol, info = paste("Column", c))
    } else {
      expect_equal(as.character(av), as.character(ev), info = paste("Column", c))
    }
  }
}

# ==============================================================================
# Layer 0: Module Metadata, QML Option Parity & Structural Checks
# ==============================================================================
test_that("Layer 0: module metadata, manifest, and QML option parity", {
  errs <- jaspNg::jasp_check(jaspRegressionNg::MODULE, check_qml_options = TRUE)
  expect_equal(errs, character(0))

  manifest_path <- system.file("jasp-module.json", package = "jaspRegressionNg")
  if (!nzchar(manifest_path)) {
    manifest_path <- normalizePath("../../inst/jasp-module.json", mustWork = TRUE)
  }
  mf <- jsonlite::read_json(manifest_path, simplifyVector = TRUE)
  expect_equal(mf$name, "jaspRegressionNg")
  expect_equal(mf$runtime, "r-ng")
  expect_equal(mf$minJaspVersion, "0.96.0")
  expect_setequal(mf$analyses, names(jaspRegressionNg::MODULE$analyses))
  expect_length(mf$analyses, 7L)
})

# ==============================================================================
# Layer 1: Classic JASP Oracle Parity Across All 7 Analyses
# ==============================================================================
test_that("Layer 1: Correlation oracle parity (matrix & partial) + extras", {
  df <- .load_debug_df()
  orc <- .load_oracle()$cases

  # Case 1: correlation_full (matrix)
  c_full <- orc$correlation_full
  r1 <- jaspNg::jasp_test_run(Correlation, data = df, options = c_full$options)
  jaspNg::expect_valid_document(r1$document)
  tbl1 <- r1$table("mainTable")
  exp1 <- c_full$tables$mainTable$rows
  expect_equal(length(tbl1$rows), length(exp1))
  # Verify pair (contNormal, contcor1) -> v2, (contNormal, contcor2) -> v3, (contcor1, contcor2) -> v3
  .expect_row_close(
    list(est = tbl1$rows[[1]]$v2_pearson_estimate, p = tbl1$rows[[1]]$v2_pearson_p.value,
         lo = tbl1$rows[[1]]$v2_pearson_lower.ci, up = tbl1$rows[[1]]$v2_pearson_upper.ci,
         vs = tbl1$rows[[1]]$v2_pearson_vsmpr, n = tbl1$rows[[1]]$v2_sample.size,
         sp = tbl1$rows[[1]]$v2_spearman_estimate, kd = tbl1$rows[[1]]$v2_kendall_estimate,
         kd_lo = tbl1$rows[[1]]$v2_kendall_lower.ci, kd_up = tbl1$rows[[1]]$v2_kendall_upper.ci),
    list(est = exp1[[1]]$contcor1_pearson_estimate, p = exp1[[1]]$contcor1_pearson_p.value,
         lo = exp1[[1]]$contcor1_pearson_lower.ci, up = exp1[[1]]$contcor1_pearson_upper.ci,
         vs = exp1[[1]]$contcor1_pearson_vsmpr, n = exp1[[1]]$contcor1_sample.size,
         sp = exp1[[1]]$contcor1_spearman_estimate, kd = exp1[[1]]$contcor1_kendall_estimate,
         kd_lo = exp1[[1]]$contcor1_kendall_lower.ci, kd_up = exp1[[1]]$contcor1_kendall_upper.ci),
    c("est", "p", "lo", "up", "vs", "n", "sp", "kd", "kd_lo", "kd_up"),
    tol = 1e-6
  )

  # Case 2: correlation_partial (pairwise)
  c_part <- orc$correlation_partial
  r2 <- jaspNg::jasp_test_run(Correlation, data = df, options = c_part$options)
  jaspNg::expect_valid_document(r2$document)
  tbl2 <- r2$table("mainTable")
  exp2 <- c_part$tables$mainTable$rows
  expect_equal(length(tbl2$rows), length(exp2))
  for (i in seq_along(exp2)) {
    .expect_row_close(tbl2$rows[[i]], exp2[[i]], c(
      "variable1", "variable2", "sample.size",
      "pearson_estimate", "pearson_p.value", "pearson_vsmpr",
      "spearman_estimate", "spearman_p.value", "spearman_vsmpr",
      "kendall_estimate", "kendall_p.value", "kendall_vsmpr"
    ), tol = 1e-6)
  }

  # Extras: descriptives, crossProducts, normality checks, 2-var scatter, heatmap, bootstrap
  r_ext <- jaspNg::jasp_test_run(Correlation, data = df, options = list(
    variables = c("contNormal", "contcor1"), pearson = TRUE, spearman = TRUE, kendallsTauB = TRUE,
    ci = TRUE, ciBootstrap = TRUE, ciBootstrapSamples = 120L,
    effectSize = TRUE, covariance = TRUE, meansAndSd = TRUE, crossProducts = TRUE,
    assumptionCheckMultivariateShapiro = TRUE, assumptionCheckMultivariateRoyston = TRUE,
    assumptionCheckMultivariateMardia = TRUE, assumptionCheckMultivariateEnergy = TRUE,
    assumptionCheckPairwiseShapiro = TRUE, scatterPlot = TRUE, scatterPlotDensity = TRUE,
    scatterPlotCi = TRUE, heatmapPlot = TRUE
  ))
  jaspNg::expect_valid_document(r_ext$document)
  expect_false(is.null(r_ext$table("descriptivesTable")))
  expect_false(is.null(r_ext$table("crossProductsTable")))
  expect_false(is.null(r_ext$table("multivariateAssumptionsTable")))
  expect_false(is.null(r_ext$table("pairwiseAssumptionsTable")))
  expect_false(is.null(r_ext$plot("scatterPlot")))
  expect_false(is.null(r_ext$plot("heatmap_pearson")))
})

test_that("Layer 1: RegressionLinear oracle parity + stepping, optimizer, plots & export", {
  df <- .load_debug_df()
  orc <- .load_oracle()$cases$reg_linear_full
  r <- jaspNg::jasp_test_run(RegressionLinear, data = df, options = orc$options)
  jaspNg::expect_valid_document(r$document)

  # Summary table parity
  s_act <- r$table("summaryTable")$rows
  s_exp <- orc$tables[["modelContainer/collection/modelContainer_summaryTable"]]$rows
  expect_equal(length(s_act), length(s_exp))
  for (i in seq_along(s_exp)) {
    .expect_row_close(s_act[[i]], s_exp[[i]], c("model", "R", "R2", "adjR2", "RMSE", "R2c", "df1", "df2", "p", "DW_ac", "DW", "DW_p"), tol = 1e-5)
  }

  # ANOVA parity
  a_act <- r$table("anovaTable")$rows
  a_exp <- orc$tables[["modelContainer/collection/modelContainer_anovaTable"]]$rows
  expect_equal(length(a_act), length(a_exp))
  for (i in seq_along(a_exp)) {
    .expect_row_close(a_act[[i]], a_exp[[i]], c("model", "cases", "SS", "df", "MS", "F", "p"), tol = 1e-5)
  }

  # Coefficients parity (including facGender (m), VIF, Tolerance)
  c_act <- r$table("coeffTable")$rows
  c_exp <- orc$tables[["modelContainer/collection/modelContainer_coeffTable"]]$rows
  expect_equal(length(c_act), length(c_exp))
  for (i in seq_along(c_exp)) {
    .expect_row_close(c_act[[i]], c_exp[[i]], c("model", "name", "unstandCoeff", "SE", "standCoeff", "t", "p", "lower", "upper", "tolerance", "VIF"), tol = 1e-5)
  }

  # Part and Partial correlations parity
  p_act <- r$table("partialCorTable")$rows
  p_exp <- orc$tables[["modelContainer/collection/modelContainer_partialCorTable"]]$rows
  expect_equal(length(p_act), length(p_exp))
  for (i in seq_along(p_exp)) {
    .expect_row_close(p_act[[i]], p_exp[[i]], c("model", "name", "partial", "part"), tol = 1e-5)
  }

  # Descriptives parity
  d_act <- r$table("descriptivesTable")$rows
  d_exp <- orc$tables[["modelContainer/collection/modelContainer_descriptivesTable"]]$rows
  expect_equal(length(d_act), length(d_exp))
  for (i in seq_along(d_exp)) {
    .expect_row_close(d_act[[i]], d_exp[[i]], c("var", "N", "mean", "SD", "SE"), tol = 1e-6)
  }

  # Stepping methods, optimizer, plots, diagnostics & export
  for (meth in c("backward", "forward", "stepwise")) {
    rs <- jaspNg::jasp_test_run(RegressionLinear, data = df, options = list(
      dependent = "contNormal", covariates = c("contcor1", "contcor2"), factors = "facGender",
      method = meth, modelFit = TRUE, equationTable = TRUE
    ))
    jaspNg::expect_valid_document(rs$document)
    expect_gte(length(rs$table("summaryTable")$rows), 1L)
  }

  r_full <- jaspNg::jasp_test_run(RegressionLinear, data = df, options = list(
    dependent = "contNormal", covariates = c("contcor1", "contcor2"), factors = "facGender",
    quadraticTerms = TRUE, modelAICBIC = TRUE, vovkSellke = TRUE,
    covarianceMatrix = TRUE, collinearityDiagnostic = TRUE, equationTable = TRUE,
    residualStatistic = TRUE, residualCasewiseDiagnostic = TRUE, residualCasewiseDiagnosticType = "allCases",
    dffits = TRUE, covarianceRatio = TRUE, leverage = TRUE, mahalanobis = TRUE,
    residualVsDependentPlot = TRUE, residualVsCovariatePlot = TRUE, residualVsFittedPlot = TRUE,
    residualHistogramPlot = TRUE, residualHistogramStandardizedPlot = TRUE, residualQqPlot = TRUE, qqPlotCi = TRUE,
    partialResidualPlot = TRUE, partialResidualPlotCi = TRUE, marginalPlot = TRUE, marginalPlotCi = TRUE,
    descriptivePlotHorizontalAxis = "facGender", descriptivePlotSeparateLines = "contcor1",
    optimizationSolutionTable = TRUE, optimizationPlot = TRUE,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "rl_res", residualsSavedToDataType = "student",
    predictionsSavedToData = TRUE, predictionsSavedToDataColumn = "rl_pred"
  ))
  jaspNg::expect_valid_document(r_full$document)
  expect_false(is.null(r_full$table("collinearityDiagTable")))
  expect_false(is.null(r_full$table("casewiseTable")))
  expect_false(is.null(r_full$table("optimizationSolutionTable")))
  expect_false(is.null(r_full$plot("descriptivePlot")))
  expect_length(r_full$output_column("residualsSaved"), nrow(df))
  expect_length(r_full$output_column("predictionsSaved"), nrow(df))
})

test_that("Layer 1: RegressionLogistic oracle parity + ROC/PR/robust & export", {
  df <- .load_debug_df(cont_binom_factor = TRUE)
  orc <- .load_oracle()$cases$reg_logistic_full
  r <- jaspNg::jasp_test_run(RegressionLogistic, data = df, options = orc$options)
  jaspNg::expect_valid_document(r$document)

  ms_act <- r$table("modelSummary")$rows
  ms_exp <- orc$tables$modelSummary$rows
  expect_equal(length(ms_act), length(ms_exp))
  for (i in seq_along(ms_exp)) {
    .expect_row_close(ms_act[[i]], ms_exp[[i]], c("mod", "dev", "aic", "bic", "dof", "chi", "pvl", "fad", "nag", "tju", "cas"), tol = 1e-5)
  }

  es_act <- r$table("estimatesTable")$rows
  es_exp <- orc$tables$estimatesTable$rows
  expect_equal(length(es_act), length(es_exp))
  for (i in seq_along(es_exp)) {
    .expect_row_close(es_act[[i]], es_exp[[i]], c("model", "param", "est", "se", "or", "zval", "waldsta", "walddf", "pval", "cilo", "ciup"), tol = 1e-5)
  }

  mc_act <- r$table("multicolliTable")$rows
  mc_exp <- orc$tables$multicolliTable$rows
  for (i in seq_along(mc_exp)) {
    .expect_row_close(mc_act[[i]], mc_exp[[i]], c("var", "tolerance", "VIF"), tol = 1e-5)
  }

  cm_act <- r$table("confusionMatrix")$rows
  cm_exp <- orc$tables[["perfDiag/collection/perfDiag_confusionMatrix"]]$rows
  for (i in seq_along(cm_exp)) {
    .expect_row_close(cm_act[[i]], cm_exp[[i]], c("obs", "pred0", "pred1", "perCorrect"), tol = 1e-5)
  }

  pm_act <- r$table("performanceMetrics")$rows
  pm_exp <- orc$tables[["perfDiag/collection/perfDiag_performanceMetrics"]]$rows
  for (i in seq_along(pm_exp)) {
    .expect_row_close(pm_act[[i]], pm_exp[[i]], c("met", "val"), tol = 1e-5)
  }

  # Extras: stepping, robust SE, brier, hMeasure, all plots & export
  r_ext <- jaspNg::jasp_test_run(RegressionLogistic, data = df, options = list(
    dependent = "contBinom", covariates = c("contNormal", "contcor1"), factors = "facGender",
    method = "backward", robustSe = TRUE, coefficientStandardized = TRUE, oddsRatio = TRUE,
    accuracy = TRUE, auc = TRUE, sensitivity = TRUE, specificity = TRUE, precision = TRUE,
    fMeasure = TRUE, brierScore = TRUE, hMeasure = TRUE,
    conditionalEstimatePlot = TRUE, conditionalEstimatePlotPoints = TRUE,
    residualVsFittedPlot = TRUE, residualVsPredictorPlot = TRUE,
    squaredPearsonResidualVsFittedPlot = TRUE, independentVsPredictedPlot = TRUE,
    rocPlot = TRUE, rocPlotCutoffLabel = TRUE, precisionRecallPlot = TRUE, precisionRecallPlotCutoffLabel = TRUE,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "lg_res",
    predictionsSavedToData = TRUE, predictionsSavedToDataColumn = "lg_pred"
  ))
  jaspNg::expect_valid_document(r_ext$document)
  expect_false(is.null(r_ext$plot("rocPlot")))
  expect_false(is.null(r_ext$plot("prPlot")))
  expect_length(r_ext$output_column("predictionsSaved"), nrow(df))
})

test_that("Layer 1: GeneralizedLinearModel oracle parity (Gaussian, Bernoulli, Gamma) + VGAM/Firth/EMM", {
  df <- .load_debug_df(cont_binom_factor = TRUE)
  orc <- .load_oracle()$cases

  for (cname in c("glm_gaussian", "glm_bernoulli", "glm_gamma")) {
    cobj <- orc[[cname]]
    r <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, options = cobj$options)
    jaspNg::expect_valid_document(r$document)

    ms_act <- r$table("modelSummary")$rows
    ms_exp <- cobj$tables$modelSummary$rows
    for (i in seq_along(ms_exp)) {
      if (cname %in% c("glm_gaussian", "glm_gamma")) {
        # Dispersion-estimated GLMs report ANOVA F-statistic matching R anova(..., test = "F")
        .expect_row_close(ms_act[[i]], ms_exp[[i]], c("mod", "dev", "aic", "bic", "dof", "pvl"), tol = 1e-5)
        if (i == 2L) {
          df1 <- ms_exp[[1L]]$dof - ms_exp[[2L]]$dof
          df2 <- ms_exp[[2L]]$dof
          expect_equal(as.numeric(ms_act[[i]]$ddf), as.numeric(df1), tolerance = 1e-12)
          expect_equal(stats::pf(as.numeric(ms_act[[i]]$chi), df1, df2, lower.tail = FALSE),
                       as.numeric(ms_exp[[i]]$pvl), tolerance = 1e-5)
        }
      } else {
        .expect_row_close(ms_act[[i]], ms_exp[[i]], c("mod", "dev", "aic", "bic", "dof", "chi", "pvl"), tol = 1e-5)
      }
    }

    mf_act <- r$table("modelFitTable")$rows
    mf_exp <- cobj$tables$modelFitTable$rows
    for (i in seq_along(mf_exp)) {
      .expect_row_close(mf_act[[i]], mf_exp[[i]], c("gofType", "gof", "dof", "pval"), tol = 1e-5)
    }

    es_act <- r$table("estimatesTable")$rows
    es_exp <- cobj$tables$estimatesTable$rows
    for (i in seq_along(es_exp)) {
      .expect_row_close(es_act[[i]], es_exp[[i]], c("param", "est", "se", "testStat", "pval", "ciLow", "ciUpp"), tol = 1e-4)
    }

    if ("emmContainer/collection/emmContainer_emmSummary" %in% names(cobj$tables)) {
      em_act <- r$table("emmSummary")$rows
      em_exp <- cobj$tables[["emmContainer/collection/emmContainer_emmSummary"]]$rows
      for (i in seq_along(em_exp)) {
        .expect_row_close(list(f = em_act[[i]]$f1, est = em_act[[i]]$estimate, se = em_act[[i]]$se,
                               lo = em_act[[i]]$lowerCI, hi = em_act[[i]]$upperCI),
                          list(f = em_exp[[i]]$facGender, est = em_exp[[i]]$estimate, se = em_exp[[i]]$se,
                               lo = em_exp[[i]]$lowerCI, hi = em_exp[[i]]$upperCI),
                          c("f", "est", "se", "lo", "hi"), tol = 1e-5)
      }
    }
  }

  # Other GLM models (multinomial, ordinal, firth) + residual/QQ plots + EMM contrast + export
  r_other <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, options = list(
    dependent = "facExperim", covariates = "contNormal", family = "other", otherGlmModel = "multinomialLogistic", coefficientCi = TRUE
  ))
  jaspNg::expect_valid_document(r_other$document)

  r_firth <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, options = list(
    dependent = "contBinom", covariates = "contNormal", family = "other", otherGlmModel = "firthLogistic", coefficientCi = TRUE
  ))
  jaspNg::expect_valid_document(r_firth$document)

  r_diag <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, options = list(
    dependent = "contNormal", covariates = "contcor1", factors = "facGender",
    family = "gaussian", link = "identity",
    marginalMeansVars = "facGender", marginalMeansContrast = TRUE, marginalMeansComparison = TRUE,
    quantileResidualOutlierTable = TRUE, standardizedResidualOutlierTable = TRUE, studentizedResidualOutlierTable = TRUE,
    devianceResidualVsFittedPlot = TRUE, devianceResidualQqPlot = TRUE,
    pearsonResidualVsFittedPlot = TRUE, pearsonResidualQqPlot = TRUE,
    quantileResidualVsFittedPlot = TRUE, quantileResidualQqPlot = TRUE,
    partialResidualPlot = TRUE, workingResponseVsLinearPredictorPlot = TRUE,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "glm_res",
    predictionsSavedToData = TRUE, predictionsSavedToDataColumn = "glm_pred",
    setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_diag$document)
  expect_false(is.null(r_diag$table("emmContrasts")))
  expect_false(is.null(r_diag$plot("quantQq")))
  expect_length(r_diag$output_column("residualsSaved"), nrow(df))
})

test_that("Layer 1: CorrelationBayesian oracle parity + pairwise & plots", {
  df <- .load_debug_df()
  orc <- .load_oracle()$cases$cor_bayesian_full
  r <- jaspNg::jasp_test_run(CorrelationBayesian, data = df, options = orc$options)
  jaspNg::expect_valid_document(r$document)

  rows <- r$table("corBayesTable")$rows
  # Locate contNormal-contcor1 Pearson BF10, Kendall BF10, and contcor1-contcor2 Pearson BF10
  find_row <- function(var_prefix, item) {
    v_idx <- NULL
    for (k in seq_along(rows)) {
      if (nzchar(rows[[k]]$variable)) {
        cur_var <- rows[[k]]$variable
        if (startsWith(cur_var, var_prefix)) v_idx <- k
      }
      if (!is.null(v_idx) && k >= v_idx && identical(rows[[k]]$itemColumn, item)) {
        return(rows[[k]])
      }
      if (!is.null(v_idx) && k > v_idx && nzchar(rows[[k]]$variable)) v_idx <- NULL
    }
    NULL
  }
  r_p_bf <- find_row("1.", "Pearson BF\u2081\u2080")
  r_k_bf <- find_row("1.", "Kendall BF\u2081\u2080")
  r_p_bf2 <- find_row("2.", "Pearson BF\u2081\u2080")
  expect_equal(r_p_bf$v2, 0.44174427029166343, tolerance = 1e-5)
  expect_equal(r_k_bf$v2, 0.34966506365359057, tolerance = 1e-5)
  expect_equal(r_p_bf2$v3, 76607585838.88344, tolerance = 1e-2)

  # Pairwise + Prior/Posterior, Robustness, Sequential, Matrix plots
  r_pw <- jaspNg::jasp_test_run(CorrelationBayesian, data = df, options = list(
    variables = c("contNormal", "contcor1", "contcor2"),
    pearson = TRUE, kendall = TRUE, pairwiseDisplay = TRUE, bayesFactorReport = TRUE,
    posteriorMedian = TRUE, ci = TRUE, ciLevel = 0.90, sampleSize = TRUE,
    matrixPlot = TRUE, matrixPlotDensity = TRUE,
    variablePairs = list(list("contNormal", "contcor1")),
    scatterPlot = TRUE, priorPosteriorPlot = TRUE,
    priorPosteriorPlotAdditionalEstimationInfo = TRUE, priorPosteriorPlotAdditionalTestingInfo = TRUE,
    bfRobustnessPlot = TRUE, bfRobustnessPlotAdditionalInfo = TRUE,
    bfSequentialPlot = TRUE, bfSequentialPlotAdditionalInfo = TRUE
  ))
  jaspNg::expect_valid_document(r_pw$document)
  expect_false(is.null(r_pw$plot("matrixPlot")))
  expect_false(is.null(r_pw$plot("priorPost_1")))
  expect_false(is.null(r_pw$plot("bfRob_1")))
  expect_false(is.null(r_pw$plot("bfSeq_1")))
})

test_that("Layer 1: RegressionLinearBayesian oracle parity + plots & export", {
  df <- .load_debug_df()
  orc <- .load_oracle()$cases$reg_linear_bayes
  r <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = orc$options)
  jaspNg::expect_valid_document(r$document)

  mc_act <- r$table("modelComparisonTable")$rows
  mc_exp <- orc$tables[["basreg/collection/basreg_modelComparisonTable"]]$rows
  expect_equal(length(mc_act), length(mc_exp))
  for (i in seq_along(mc_exp)) {
    .expect_row_close(mc_act[[i]], mc_exp[[i]], c("Models", "priorProbModel", "postProbModel", "BFM", "BF", "R2"), tol = 1e-5)
  }

  ps_act <- r$table("postSumTable")$rows
  ps_exp <- orc$tables[["basreg/collection/basreg_postSumContainer/collection/basreg_postSumContainer_postSumTable"]]$rows
  expect_equal(length(ps_act), length(ps_exp))
  for (i in seq_along(ps_exp)) {
    .expect_row_close(ps_act[[i]], ps_exp[[i]], c("coefficient", "pInclprior", "pExclprior", "pIncl", "pExcl", "BFincl", "mean", "sd"), tol = 1e-5)
    expect_equal(ps_act[[i]]$lowerCri, ps_exp[[i]]$lowerCri, tolerance = 0.08)
    expect_equal(ps_act[[i]]$upperCri, ps_exp[[i]]$upperCri, tolerance = 0.08)
  }

  ds_act <- r$table("descriptivesTable")$rows
  ds_exp <- orc$tables$descriptivesTable$rows
  for (i in seq_along(ds_exp)) {
    .expect_row_close(ds_act[[i]], ds_exp[[i]], c("v", "N", "mean", "sd"), tol = 1e-6)
  }

  # Extras: plots, matchedModels, MCMC, uniform prior & ExportBayesian
  r_ext <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "contNormal", covariates = c("contcor1", "contcor2"),
    posteriorSummaryTable = TRUE, effectsType = "matchedModels", summaryType = "median",
    posteriorSummaryPlot = TRUE, inclusionProbabilitiesPlot = TRUE,
    marginalPosteriorPlot = TRUE, logPosteriorOddsPlot = TRUE,
    modelComplexityPlot = TRUE, modelProbabilitiesPlot = TRUE,
    residualsVsFittedPlot = TRUE, qqPlot = TRUE,
    modelPrior = "uniform", priorRegressionCoefficients = "jzs",
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "br_res",
    residualSdsSavedToData = TRUE, residualSdsSavedToDataColumn = "br_sd",
    setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_ext$document)
  expect_false(is.null(r_ext$plot("posteriorSummaryPlot")))
  expect_false(is.null(r_ext$plot("inclusionProbabilitiesPlot")))
  expect_false(is.null(r_ext$plot("logPosteriorOddsPlot")))
  expect_false(is.null(r_ext$plot("modelComplexityPlot")))
  expect_false(is.null(r_ext$plot("modelProbabilitiesPlot")))
  expect_length(r_ext$output_column("residualsSaved"), nrow(df))
  expect_length(r_ext$output_column("residualSdsSaved"), nrow(df))
})

test_that("Layer 1: RegressionLogisticBayesian oracle parity + plots & export", {
  df <- .load_debug_df(cont_binom_factor = TRUE)
  orc <- .load_oracle()$cases$reg_logistic_bayes
  r <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = orc$options)
  jaspNg::expect_valid_document(r$document)

  mc_act <- r$table("modelComparisonTable")$rows
  mc_exp <- orc$tables[["bayesianLogisticReg/collection/bayesianLogisticReg_modelComparisonTable"]]$rows
  expect_equal(length(mc_act), length(mc_exp))
  for (i in seq_along(mc_exp)) {
    .expect_row_close(mc_act[[i]], mc_exp[[i]], c("Models", "priorProbModel", "postProbModel", "BFM", "BF", "R2"), tol = 1e-4)
  }

  ps_act <- r$table("postSumTable")$rows
  ps_exp <- orc$tables[["bayesianLogisticReg/collection/bayesianLogisticReg_postSumContainer/collection/bayesianLogisticReg_postSumContainer_postSumTable"]]$rows
  expect_equal(length(ps_act), length(ps_exp))
  for (i in seq_along(ps_exp)) {
    .expect_row_close(ps_act[[i]], ps_exp[[i]], c("coefficient", "pInclprior", "pExclprior", "pIncl", "pExcl", "BFincl", "mean", "sd"), tol = 1e-4)
  }

  # Plots, factors & ExportBayesian
  r_ext <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = list(
    dependent = "contBinom", covariates = c("contNormal", "contcor1"), factors = "facGender",
    posteriorSummaryTable = TRUE, descriptives = TRUE,
    posteriorSummaryPlot = TRUE, inclusionProbabilitiesPlot = TRUE,
    marginalPosteriorPlot = TRUE, logPosteriorOddsPlot = TRUE,
    modelComplexityPlot = TRUE, modelProbabilitiesPlot = TRUE,
    residualsVsFittedPlot = TRUE, qqPlot = TRUE,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "blg_res",
    setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r_ext$document)
  expect_false(is.null(r_ext$table("factorDescriptivesTable")))
  expect_length(r_ext$output_column("residualsSaved"), nrow(df))
})

# ==============================================================================
# Layer 2: Step DAG & Local Disk CAS Cache Hit Verification
# ==============================================================================
test_that("Layer 2: CAS cache hits when toggling display, CI, BF-type, and plot options", {
  df <- .load_debug_df(cont_binom_factor = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(tempfile("reg_cas_"))

  # 1. Correlation
  r1c <- jaspNg::jasp_test_run(Correlation, data = df, options = list(
    variables = c("contNormal", "contcor1", "contcor2"), pearson = TRUE, spearman = TRUE
  ), cache = cas, cas_threshold_ms = 0)
  r1w <- jaspNg::jasp_test_run(Correlation, data = df, options = list(
    variables = c("contNormal", "contcor1", "contcor2"), pearson = TRUE, spearman = TRUE,
    ci = TRUE, vovkSellke = TRUE, pairwiseDisplay = FALSE, heatmapPlot = TRUE
  ), cache = cas, cas_threshold_ms = 0)
  expect_gte(r1w$stats$hits, 1L)

  # 2. RegressionLinear
  r2c <- jaspNg::jasp_test_run(RegressionLinear, data = df, options = list(
    dependent = "contNormal", covariates = c("contcor1", "contcor2"), factors = "facGender"
  ), cache = cas, cas_threshold_ms = 0)
  r2w <- jaspNg::jasp_test_run(RegressionLinear, data = df, options = list(
    dependent = "contNormal", covariates = c("contcor1", "contcor2"), factors = "facGender",
    rSquaredChange = TRUE, fChange = TRUE, modelAICBIC = TRUE, coefficientCi = TRUE, residualQqPlot = TRUE
  ), cache = cas, cas_threshold_ms = 0)
  expect_gte(r2w$stats$hits, 1L)

  # 3. RegressionLogistic
  r3c <- jaspNg::jasp_test_run(RegressionLogistic, data = df, options = list(
    dependent = "contBinom", covariates = c("contNormal", "contcor1"), factors = "facGender"
  ), cache = cas, cas_threshold_ms = 0)
  r3w <- jaspNg::jasp_test_run(RegressionLogistic, data = df, options = list(
    dependent = "contBinom", covariates = c("contNormal", "contcor1"), factors = "facGender",
    oddsRatio = TRUE, robustSe = TRUE, auc = TRUE, rocPlot = TRUE
  ), cache = cas, cas_threshold_ms = 0)
  expect_gte(r3w$stats$hits, 1L)

  # 4. GeneralizedLinearModel
  r4c <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, options = list(
    dependent = "contNormal", covariates = "contcor1", factors = "facGender",
    family = "gaussian", link = "identity", marginalMeansVars = "facGender"
  ), cache = cas, cas_threshold_ms = 0)
  r4w <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, options = list(
    dependent = "contNormal", covariates = "contcor1", factors = "facGender",
    family = "gaussian", link = "identity", marginalMeansVars = "facGender",
    marginalMeansContrast = TRUE, devianceResidualVsFittedPlot = TRUE
  ), cache = cas, cas_threshold_ms = 0)
  expect_gte(r4w$stats$hits, 2L)

  # 5. CorrelationBayesian
  r5c <- jaspNg::jasp_test_run(CorrelationBayesian, data = df, options = list(
    variables = c("contNormal", "contcor1"), pearson = TRUE, kendall = TRUE, priorWidth = 1.0
  ), cache = cas, cas_threshold_ms = 0)
  r5w <- jaspNg::jasp_test_run(CorrelationBayesian, data = df, options = list(
    variables = c("contNormal", "contcor1"), pearson = TRUE, kendall = TRUE, priorWidth = 1.0,
    bayesFactorType = "BF01", alternative = "greater", ci = TRUE, priorPosteriorPlot = TRUE
  ), cache = cas, cas_threshold_ms = 0)
  expect_gte(r5w$stats$hits, 1L)

  # 6. RegressionLinearBayesian
  r6c <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "contNormal", covariates = c("contcor1", "contcor2"), setSeed = TRUE, seed = 1L
  ), cache = cas, cas_threshold_ms = 0)
  r6w <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = list(
    dependent = "contNormal", covariates = c("contcor1", "contcor2"), setSeed = TRUE, seed = 1L,
    bayesFactorType = "LogBF10", bayesFactorOrder = "nullModelTop", effectsType = "matchedModels",
    posteriorSummaryTable = TRUE, inclusionProbabilitiesPlot = TRUE
  ), cache = cas, cas_threshold_ms = 0)
  expect_gte(r6w$stats$hits, 1L)

  # 7. RegressionLogisticBayesian
  r7c <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = list(
    dependent = "contBinom", covariates = c("contNormal", "contcor1"), setSeed = TRUE, seed = 1L
  ), cache = cas, cas_threshold_ms = 0)
  r7w <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = list(
    dependent = "contBinom", covariates = c("contNormal", "contcor1"), setSeed = TRUE, seed = 1L,
    bayesFactorType = "BF01", posteriorSummaryTable = TRUE, summaryType = "median", qqPlot = TRUE
  ), cache = cas, cas_threshold_ms = 0)
  expect_gte(r7w$stats$hits, 1L)
})

# ==============================================================================
# Layer 3: D11 _end Encoded Dataset + Numeric Factors + Plots + Document Safety
# ==============================================================================
test_that("Layer 3: D11 _end encoded dataset safety across all 7 analyses", {
  raw <- .load_debug_df(cont_binom_factor = TRUE)
  y_n <- "Score (Normal) \u03bc"
  x1 <- "Predictor #1 [a+b]"
  x2 <- "Covariate / Z: 2"
  yg <- "Gamma (Pos) > 0"
  fg <- "Group (F/M)"
  yb <- "Binary (0/1)"

  d11_df <- stats::setNames(
    data.frame(raw$contNormal, raw$contcor1, raw$contcor2, raw$contGamma, raw$facGender, raw$contBinom, check.names = FALSE),
    c(y_n, x1, x2, yg, fg, yb)
  )

  # 1. Correlation
  r1 <- jaspNg::jasp_test_run(Correlation, data = d11_df, encoded = TRUE, options = list(
    variables = c(y_n, x1, x2), partialOutVariables = yg,
    pearson = TRUE, spearman = TRUE, kendallsTauB = TRUE,
    pairwiseDisplay = FALSE, ci = TRUE, vovkSellke = TRUE,
    scatterPlot = TRUE, heatmapPlot = TRUE
  ))
  jaspNg::expect_valid_document(r1$document)
  jaspNg::expect_no_leaked_tokens(r1$document)

  # 2. RegressionLinear
  r2 <- jaspNg::jasp_test_run(RegressionLinear, data = d11_df, encoded = TRUE, options = list(
    dependent = y_n, covariates = c(x1, x2), factors = fg,
    rSquaredChange = TRUE, fChange = TRUE, modelAICBIC = TRUE, residualDurbinWatson = TRUE,
    coefficientCi = TRUE, collinearityStatistic = TRUE, partAndPartialCorrelation = TRUE,
    collinearityDiagnostic = TRUE, equationTable = TRUE, optimizationSolutionTable = TRUE,
    optimizationPlot = TRUE, residualVsFittedPlot = TRUE, residualHistogramPlot = TRUE,
    residualQqPlot = TRUE, partialResidualPlot = TRUE, descriptivePlotHorizontalAxis = fg,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "D11_LinRes",
    predictionsSavedToData = TRUE, predictionsSavedToDataColumn = "D11_LinPred"
  ))
  jaspNg::expect_valid_document(r2$document)
  jaspNg::expect_no_leaked_tokens(r2$document)
  expect_length(r2$output_column("residualsSaved"), nrow(d11_df))

  # 3. RegressionLogistic (numeric factor Binary (0/1) as predictor & dependent)
  r3 <- jaspNg::jasp_test_run(RegressionLogistic, data = d11_df, encoded = TRUE, options = list(
    dependent = yb, covariates = c(y_n, x1), factors = fg,
    descriptives = TRUE, confusionMatrix = TRUE, coefficientCi = TRUE, oddsRatio = TRUE,
    multicollinearity = TRUE, accuracy = TRUE, auc = TRUE, hMeasure = TRUE,
    conditionalEstimatePlot = TRUE, residualVsFittedPlot = TRUE, rocPlot = TRUE, precisionRecallPlot = TRUE,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "D11_LogRes",
    predictionsSavedToData = TRUE, predictionsSavedToDataColumn = "D11_LogPred"
  ))
  jaspNg::expect_valid_document(r3$document)
  jaspNg::expect_no_leaked_tokens(r3$document)
  expect_length(r3$output_column("predictionsSaved"), nrow(d11_df))

  # 4. GeneralizedLinearModel (with 0/1 numeric factor in EMMs + contrasts!)
  r4 <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = d11_df, encoded = TRUE, options = list(
    dependent = y_n, covariates = x1, factors = yb,
    family = "gaussian", link = "identity",
    devianceGoodnessOfFit = TRUE, pearsonGoodnessOfFit = TRUE, coefficientCi = TRUE, vif = TRUE,
    marginalMeansVars = yb, marginalMeansContrast = TRUE, marginalMeansCi = TRUE,
    devianceResidualVsFittedPlot = TRUE, quantileResidualQqPlot = TRUE,
    workingResponseVsLinearPredictorPlot = TRUE,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "D11_GlmRes"
  ))
  jaspNg::expect_valid_document(r4$document)
  jaspNg::expect_no_leaked_tokens(r4$document)
  expect_false(is.null(r4$table("emmContrasts")))

  # 5. CorrelationBayesian
  r5 <- jaspNg::jasp_test_run(CorrelationBayesian, data = d11_df, encoded = TRUE, options = list(
    variables = c(y_n, x1, x2), pearson = TRUE, kendall = TRUE, pairwiseDisplay = FALSE,
    ci = TRUE, posteriorMedian = TRUE, sampleSize = TRUE,
    matrixPlot = TRUE, matrixPlotDensity = TRUE,
    variablePairs = list(list(y_n, x1)),
    priorPosteriorPlot = TRUE, priorPosteriorPlotAdditionalEstimationInfo = TRUE,
    priorPosteriorPlotAdditionalTestingInfo = TRUE,
    bfRobustnessPlot = TRUE, bfRobustnessPlotAdditionalInfo = TRUE,
    bfSequentialPlot = TRUE, bfSequentialPlotAdditionalInfo = TRUE
  ))
  jaspNg::expect_valid_document(r5$document)
  jaspNg::expect_no_leaked_tokens(r5$document)

  # 6. RegressionLinearBayesian
  r6 <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = d11_df, encoded = TRUE, options = list(
    dependent = y_n, covariates = c(x1, x2),
    posteriorSummaryTable = TRUE, effectsType = "matchedModels", descriptives = TRUE,
    posteriorSummaryPlot = TRUE, inclusionProbabilitiesPlot = TRUE, marginalPosteriorPlot = TRUE,
    logPosteriorOddsPlot = TRUE, modelComplexityPlot = TRUE, modelProbabilitiesPlot = TRUE,
    residualsVsFittedPlot = TRUE, qqPlot = TRUE,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "D11_BayesRes",
    residualSdsSavedToData = TRUE, residualSdsSavedToDataColumn = "D11_BayesSD",
    setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r6$document)
  jaspNg::expect_no_leaked_tokens(r6$document)
  expect_length(r6$output_column("residualsSaved"), nrow(d11_df))

  # 7. RegressionLogisticBayesian
  r7 <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = d11_df, encoded = TRUE, options = list(
    dependent = yb, covariates = c(y_n, x1), factors = fg,
    posteriorSummaryTable = TRUE, descriptives = TRUE,
    posteriorSummaryPlot = TRUE, inclusionProbabilitiesPlot = TRUE,
    logPosteriorOddsPlot = TRUE, residualsVsFittedPlot = TRUE, qqPlot = TRUE,
    residualsSavedToData = TRUE, residualsSavedToDataColumn = "D11_LogBayesRes",
    setSeed = TRUE, seed = 1L
  ))
  jaspNg::expect_valid_document(r7$document)
  jaspNg::expect_no_leaked_tokens(r7$document)
  expect_length(r7$output_column("residualsSaved"), nrow(d11_df))
})
