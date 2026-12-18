library(testthat)
library(jaspRegressionNg)

.find_3way_dir <- function() {
  cands <- c(
    "3way-test/regression",
    "../../../3way-test/regression",
    "../../../../3way-test/regression",
    "../../../../../3way-test/regression"
  )
  for (cdir in cands) {
    if (dir.exists(file.path(cdir, "datasets"))) {
      return(normalizePath(cdir, mustWork = TRUE))
    }
  }
  NULL
}

.read_3way_arrow <- function(fname) {
  root <- .find_3way_dir()
  skip_if(is.null(root), "3way-test/regression/datasets directory not available")
  path <- file.path(root, "datasets", fname)
  skip_if_not(file.exists(path), paste("Missing dataset:", fname))

  tbl <- arrow::read_ipc_file(path, as_data_frame = FALSE)
  cols <- list()
  for (nm in names(tbl)) {
    col <- tbl[[nm]]
    dt <- col$type
    if (inherits(dt, "DictionaryType")) {
      vals <- character(0)
      lvls <- NULL
      is_ord <- isTRUE(dt$ordered)
      for (ch in col$chunks) {
        dict_chr <- as.character(ch$dictionary()$cast(arrow::utf8()))
        if (is.null(lvls)) lvls <- dict_chr
        idx <- as.integer(ch$indices()$cast(arrow::int32()))
        vals <- c(vals, ifelse(is.na(idx), NA_character_, dict_chr[idx + 1L]))
      }
      cols[[nm]] <- factor(vals, levels = lvls, ordered = is_ord)
    } else {
      cols[[nm]] <- as.vector(col)
    }
  }
  df <- as.data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE)
  if (fname == "linear_clean.arrow" && "group" %in% names(df)) {
    df$group <- factor(as.character(df$group), levels = c("Control", "Medium", "High"), ordered = TRUE)
  } else if (fname == "binary_logistic.arrow") {
    if ("passed" %in% names(df)) df$passed <- factor(as.character(df$passed), levels = c("No", "Yes"))
    if ("program" %in% names(df)) df$program <- factor(as.character(df$program), levels = c("Standard", "Accelerated", "Online"))
  } else if (fname == "missing_and_small.arrow" && "bin_miss" %in% names(df)) {
    df$bin_miss <- factor(as.character(df$bin_miss), levels = c("No", "Yes"))
  } else if (fname == "tricky_names_and_levels.arrow") {
    if ("Outcome?" %in% names(df)) df[["Outcome?"]] <- factor(as.character(df[["Outcome?"]]), levels = c("No", "Yes"))
    if ("Arm (\u03b1/\u03b2)" %in% names(df)) df[["Arm (\u03b1/\u03b2)"]] <- factor(as.character(df[["Arm (\u03b1/\u03b2)"]]), levels = c("Zebra", "Alpha"))
  }
  df
}

.load_3way_scenario <- function(sid) {
  root <- .find_3way_dir()
  skip_if(is.null(root), "3way-test/regression directory not available")
  sc_path <- file.path(root, "scenarios.json")
  skip_if_not(file.exists(sc_path), "3way-test/regression/scenarios.json not available")
  scens <- jsonlite::read_json(sc_path, simplifyVector = FALSE)$scenarios
  for (s in scens) {
    if (identical(s$id, sid)) return(s)
  }
  stop("Unknown scenario id: ", sid)
}

.collect_doc_plots <- function(doc) {
  out <- list()
  walk <- function(el) {
    if (!is.list(el)) return()
    if (identical(el$type, "plot") && !is.null(el$spec)) {
      out[[length(out) + 1L]] <<- el
    }
    for (k in c("nodes", "children", "elements")) {
      if (!is.null(el[[k]]) && is.list(el[[k]])) {
        for (ch in el[[k]]) walk(ch)
      }
    }
  }
  walk(doc)
  out
}

.has_temporal_text_encoding <- function(spec) {
  found <- FALSE
  walk <- function(node) {
    if (!is.list(node)) return()
    if (!is.null(node$encoding) && is.list(node$encoding) && !is.null(node$encoding$text)) {
      te <- node$encoding$text
      if (is.list(te) && identical(te$type, "temporal")) found <<- TRUE
    }
    for (el in node) {
      if (is.list(el)) walk(el)
    }
  }
  walk(spec)
  found
}

.get_plot_xy <- function(plot_node) {
  sp <- plot_node$spec
  if (!is.null(sp$data$values) && "x" %in% names(sp$data$values) && "y" %in% names(sp$data$values)) {
    return(sp$data$values)
  }
  if (!is.null(sp$layer) && is.list(sp$layer)) {
    for (ly in sp$layer) {
      if (!is.null(ly$data$values) && "x" %in% names(ly$data$values) && "y" %in% names(ly$data$values)) {
        return(ly$data$values)
      }
    }
  }
  NULL
}

# ==============================================================================
# [Reg-R-P0-VL6] Zero vl_t() on string labels / zero text:temporal in VL6 specs
# ==============================================================================
test_that("[Reg-R-P0-VL6] no vl_t() calls in R source and no text:temporal encodings", {
  r_dir <- NULL
  for (cand in c("../../R", "R", "r/modules/jaspRegressionNg/R")) {
    if (dir.exists(cand)) {
      r_dir <- cand
      break
    }
  }
  if (!is.null(r_dir)) {
    r_files <- list.files(r_dir, pattern = "\\.R$", full.names = TRUE)
    hits <- unlist(lapply(r_files, function(f) {
      ln <- readLines(f, warn = FALSE)
      grep("\\bvl_t\\s*\\(", ln, value = TRUE)
    }))
    expect_length(hits, 0L)
  }

  # Verify VL6 specs on scenarios that emit heatmaps, correlation matrices, ROC/PR, and scatter plots
  df_lin <- .read_3way_arrow("linear_clean.arrow")
  sc_cor <- .load_3way_scenario("cor_clean_full")
  r_cor <- jaspNg::jasp_test_run(Correlation, data = df_lin, options = sc_cor$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_cor$document)
  jaspNg::expect_no_leaked_tokens(r_cor$document)
  for (pl in .collect_doc_plots(r_cor$document)) {
    expect_false(.has_temporal_text_encoding(pl$spec), info = paste("Plot", pl$id))
  }
})

# ==============================================================================
# [Reg-R-P0-1] blog_bic_uniform_matched: MPM no BAS crash, finite summary & P(M|data)
# ==============================================================================
test_that("[Reg-R-P0-1] blog_bic_uniform_matched computes MPM safely without BAS crash", {
  df <- .read_3way_arrow("binary_logistic.arrow")
  sc <- .load_3way_scenario("blog_bic_uniform_matched")
  r <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = sc$options, encoded = TRUE)
  jaspNg::expect_valid_document(r$document)
  jaspNg::expect_no_leaked_tokens(r$document)

  mc <- r$table("modelComparisonTable")$rows
  expect_length(mc, 8L)
  expect_equal(mc[[1L]]$Models, "Null model")
  expect_equal(mc[[1L]]$priorProbModel, 0.125, tolerance = 1e-6)
  expect_equal(mc[[1L]]$postProbModel, 0.0001390838, tolerance = 1e-6)
  expect_equal(mc[[2L]]$postProbModel, 0.5802259223, tolerance = 1e-6)
  expect_equal(mc[[2L]]$BFM, 9.6756366625, tolerance = 1e-5)
  expect_equal(mc[[2L]]$BF, 0.0002397062, tolerance = 1e-6)
  expect_equal(mc[[3L]]$postProbModel, 0.3434717300, tolerance = 1e-6)

  ps <- r$table("postSumTable")$rows
  expect_length(ps, 5L)
  expect_equal(ps[[1L]]$coefficient, "Intercept")
  expect_equal(ps[[1L]]$mean, -4.006068516, tolerance = 1e-5)
  expect_equal(ps[[1L]]$sd, 1.200825516, tolerance = 1e-5)
  expect_equal(ps[[1L]]$lowerCri, -6.393230636, tolerance = 1e-5)
  expect_equal(ps[[1L]]$upperCri, -1.618906397, tolerance = 1e-5)

  expect_equal(ps[[2L]]$coefficient, "hours")
  expect_equal(ps[[2L]]$pIncl, 0.977125454, tolerance = 1e-6)
  expect_equal(ps[[2L]]$BFincl, 0.023410040, tolerance = 1e-6)
  expect_equal(ps[[2L]]$mean, 0.301112025, tolerance = 1e-5)
  expect_equal(ps[[2L]]$sd, 0.087002602, tolerance = 1e-5)

  # Excluded from MPM (P(incl|data) = 0.3824 <= 0.5)
  expect_equal(ps[[3L]]$coefficient, "score")
  expect_equal(ps[[3L]]$pIncl, 0.382360285, tolerance = 1e-6)
  expect_equal(ps[[3L]]$mean, 0, tolerance = 1e-12)
  expect_equal(ps[[3L]]$sd, 0, tolerance = 1e-12)

  # Grouped factor levels included together in MPM
  expect_equal(ps[[4L]]$coefficient, "program (Accelerated)")
  expect_equal(ps[[4L]]$pIncl, 0.944960412, tolerance = 1e-6)
  expect_equal(ps[[4L]]$mean, 1.757804677, tolerance = 1e-5)
  expect_equal(ps[[5L]]$coefficient, "program (Online)")
  expect_equal(ps[[5L]]$pIncl, 0.944960412, tolerance = 1e-6)
  expect_equal(ps[[5L]]$mean, -0.442537330, tolerance = 1e-5)

  expect_false(is.null(r$plot("posteriorSummaryPlot")))
})

# ==============================================================================
# [Reg-R-P0-2] & [Reg-R-P0-3] blin_collinear_hyperg_mcmc: postprobs.RN + logmarg + matched BF
# ==============================================================================
test_that("[Reg-R-P0-2 & P0-3] blin_collinear_hyperg_mcmc uses postprobs.RN, logmarg BFs, and normalized matched inclusion", {
  df <- .read_3way_arrow("collinear_outliers.arrow")
  sc <- .load_3way_scenario("blin_collinear_hyperg_mcmc")
  r <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df, options = sc$options, encoded = TRUE)
  jaspNg::expect_valid_document(r$document)
  jaspNg::expect_no_leaked_tokens(r$document)

  mc <- r$table("modelComparisonTable")$rows
  expect_equal(mc[[1L]]$Models, "Null model")
  expect_equal(mc[[1L]]$postProbModel, 1.6309535e-17, tolerance = 1e-15)
  expect_equal(mc[[2L]]$Models, "x_a + x_b + x_c")
  expect_equal(mc[[2L]]$postProbModel, 0.942488569, tolerance = 1e-5)
  expect_equal(mc[[2L]]$BFM, 65.55139036, tolerance = 1e-4)
  expect_equal(mc[[2L]]$BF, 1.73047565e-17, tolerance = 1e-15)
  expect_equal(mc[[3L]]$Models, "x_a + x_c")
  expect_equal(mc[[3L]]$postProbModel, 0.057465744, tolerance = 1e-5)

  ps <- r$table("postSumTable")$rows
  expect_length(ps, 4L)
  expect_equal(ps[[2L]]$coefficient, "x_a")
  expect_equal(ps[[2L]]$pInclprior, 0.5, tolerance = 1e-6)
  expect_equal(ps[[2L]]$pIncl, 1.0, tolerance = 1e-6)
  expect_equal(ps[[2L]]$BFincl, 9.87969e-13, tolerance = 1e-11)
  expect_equal(ps[[3L]]$coefficient, "x_b")
  expect_equal(ps[[3L]]$pIncl, 0.942517748, tolerance = 1e-6)
  expect_equal(ps[[3L]]$BFincl, 0.060987978, tolerance = 1e-6)
  expect_equal(ps[[4L]]$coefficient, "x_c")
  expect_equal(ps[[4L]]$pIncl, 0.999954313, tolerance = 1e-6)
})

# ==============================================================================
# [Reg-R-P0-4] & [P1-5] blog_clean_cch_bas_plots & blin_clean_jzs_bas_plots
# ==============================================================================
test_that("[Reg-R-P0-4 & P1-5] blog_clean_cch_bas_plots groups multi-level factor dummies & 1-based marginalPosterior IDs", {
  df <- .read_3way_arrow("binary_logistic.arrow")
  sc <- .load_3way_scenario("blog_clean_cch_bas_plots")
  r <- jaspNg::jasp_test_run(RegressionLogisticBayesian, data = df, options = sc$options, encoded = TRUE)
  jaspNg::expect_valid_document(r$document)
  jaspNg::expect_no_leaked_tokens(r$document)

  mc <- r$table("modelComparisonTable")$rows
  expect_length(mc, 10L)
  expect_equal(mc[[1L]]$priorProbModel, 0.2, tolerance = 1e-6)
  expect_equal(mc[[1L]]$postProbModel, 0.896353337, tolerance = 1e-6)
  expect_equal(mc[[1L]]$BFM, 34.59265594, tolerance = 1e-5)
  expect_equal(mc[[2L]]$postProbModel, 0.061820032, tolerance = 1e-6)
  expect_equal(mc[[3L]]$postProbModel, 0.026159052, tolerance = 1e-6)
  expect_equal(mc[[4L]]$postProbModel, 0.009049831, tolerance = 1e-6)

  ps <- r$table("postSumTable")$rows
  expect_equal(ps[[5L]]$coefficient, "program (Accelerated)")
  expect_equal(ps[[6L]]$coefficient, "program (Online)")
  expect_equal(ps[[5L]]$pIncl, 0.996655748, tolerance = 1e-6)
  expect_equal(ps[[6L]]$pIncl, ps[[5L]]$pIncl, tolerance = 1e-12)
  expect_equal(ps[[5L]]$BFincl, 298.020527, tolerance = 1e-4)
  expect_equal(ps[[6L]]$BFincl, ps[[5L]]$BFincl, tolerance = 1e-10)

  # 1-based marginalPosterior plot IDs (not off-by-1 starting at 2)
  pids <- vapply(.collect_doc_plots(r$document), `[[`, character(1L), "id")
  expect_true(all(paste0("marginalPosterior_", 1:5) %in% pids))
  expect_false("marginalPosterior_6" %in% pids)

  # Also check RegressionLinearBayesian 1-based marginalPosterior_1..3
  df_lin <- .read_3way_arrow("linear_clean.arrow")
  sc_blin <- .load_3way_scenario("blin_clean_jzs_bas_plots")
  r_blin <- jaspNg::jasp_test_run(RegressionLinearBayesian, data = df_lin, options = sc_blin$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_blin$document)
  jaspNg::expect_no_leaked_tokens(r_blin$document)
  bpids <- vapply(.collect_doc_plots(r_blin$document), `[[`, character(1L), "id")
  expect_true(all(paste0("marginalPosterior_", 1:3) %in% bpids))
  expect_false("marginalPosterior_4" %in% bpids)
})

# ==============================================================================
# [Reg-R-P0-5], [Reg-R-P0-6], [Reg-R-P0-7] CorrelationBayesian fixes
# ==============================================================================
test_that("[Reg-R-P0-5] bcor_skewed_greater_bf01 computes 90% Kendall CrI (tauObs=) and exact Pearson CrI", {
  df <- .read_3way_arrow("collinear_outliers.arrow")
  sc <- .load_3way_scenario("bcor_skewed_greater_bf01")
  r <- jaspNg::jasp_test_run(CorrelationBayesian, data = df, options = sc$options, encoded = TRUE)
  jaspNg::expect_valid_document(r$document)
  jaspNg::expect_no_leaked_tokens(r$document)

  rows <- r$table("corBayesTable")$rows
  expect_length(rows, 3L)
  # rank_a - rank_b 90% Kendall CrI (was erroneously 95% [0.3642, 0.6818])
  expect_equal(rows[[1L]]$kendall_lower, 0.3901951, tolerance = 1e-4)
  expect_equal(rows[[1L]]$kendall_upper, 0.6568284, tolerance = 1e-4)
  # Exact numerical Pearson 90% one-sided CrI
  expect_equal(rows[[1L]]$pearson_lower, 0.5553244, tolerance = 1e-5)
  expect_equal(rows[[1L]]$pearson_upper, 0.7823196, tolerance = 1e-5)
  expect_equal(rows[[2L]]$pearson_lower, 0.00184806, tolerance = 1e-5)
  expect_equal(rows[[2L]]$pearson_upper, 0.09944400, tolerance = 1e-5)
})

test_that("[Reg-R-P0-6] bcor_clean_matrix_plots emits Linearity Test table matching Classic & Python NG", {
  df <- .read_3way_arrow("linear_clean.arrow")
  sc <- .load_3way_scenario("bcor_clean_matrix_plots")
  r <- jaspNg::jasp_test_run(CorrelationBayesian, data = df, options = sc$options, encoded = TRUE)
  jaspNg::expect_valid_document(r$document)
  jaspNg::expect_no_leaked_tokens(r$document)

  lin_tbl <- r$table("linearityTable")
  expect_false(is.null(lin_tbl))
  expect_length(lin_tbl$rows, 3L)
  expect_equal(lin_tbl$rows[[1L]]$pair, "x1 - y")
  expect_equal(lin_tbl$rows[[1L]]$bf_quad, 0.3342310, tolerance = 1e-5)
  expect_equal(lin_tbl$rows[[2L]]$pair, "x2 - y")
  expect_equal(lin_tbl$rows[[2L]]$bf_quad, 0.3690627, tolerance = 1e-5)
  expect_equal(lin_tbl$rows[[3L]]$pair, "x2 - x1")
  expect_equal(lin_tbl$rows[[3L]]$bf_quad, 0.4046972, tolerance = 1e-5)
})

test_that("[Reg-R-P0-7] bcor_missing_less_logbf10 computes exact stretched-beta one-sided Pearson CrI", {
  df <- .read_3way_arrow("missing_and_small.arrow")
  sc <- .load_3way_scenario("bcor_missing_less_logbf10")
  r <- jaspNg::jasp_test_run(CorrelationBayesian, data = df, options = sc$options, encoded = TRUE)
  jaspNg::expect_valid_document(r$document)
  jaspNg::expect_no_leaked_tokens(r$document)

  rows <- r$table("corBayesTable")$rows
  expect_length(rows, 3L)
  # m_y - m_x1 (observed r = +0.7154 opposing alternative = "less"): exact [-0.150323, -0.001090]
  expect_equal(rows[[1L]]$pearson_bf, -3.402477, tolerance = 1e-5)
  expect_equal(rows[[1L]]$pearson_lower, -0.1503233, tolerance = 1e-5)
  expect_equal(rows[[1L]]$pearson_upper, -0.00108986, tolerance = 1e-5)
  # m_y - m_x3
  expect_equal(rows[[2L]]$pearson_lower, -0.7554632, tolerance = 1e-5)
  expect_equal(rows[[2L]]$pearson_upper, -0.2815283, tolerance = 1e-5)
  # m_x1 - m_x3
  expect_equal(rows[[3L]]$pearson_lower, -0.4884994, tolerance = 1e-5)
  expect_equal(rows[[3L]]$pearson_upper, -0.0147044, tolerance = 1e-5)
})

# ==============================================================================
# [Reg-R-P0-8] & [P1-3] RegressionLogistic Model Summary, H-measure, GVIF, Std, Plots
# ==============================================================================
test_that("[Reg-R-P0-8 & P1-3] RegressionLogistic model summary, backward abs(), H-measure, GVIF, std & plots", {
  # 1. logreg_hierarchical_interaction
  df_log <- .read_3way_arrow("binary_logistic.arrow")
  sc_hier <- .load_3way_scenario("logreg_hierarchical_interaction")
  r_hier <- jaspNg::jasp_test_run(RegressionLogistic, data = df_log, options = sc_hier$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_hier$document)
  jaspNg::expect_no_leaked_tokens(r_hier$document)

  ms_h <- r_hier$table("modelSummary")$rows
  expect_length(ms_h, 2L)
  expect_equal(ms_h[[1L]]$mod, "M\u2080")
  expect_equal(ms_h[[2L]]$mod, "M\u2081")
  expect_equal(ms_h[[1L]]$fad, 0, tolerance = 1e-12)
  expect_equal(ms_h[[1L]]$nag, 0, tolerance = 1e-12)
  expect_equal(ms_h[[1L]]$cas, 0, tolerance = 1e-12)
  expect_equal(ms_h[[2L]]$chi, 21.167394, tolerance = 1e-5)
  expect_equal(ms_h[[2L]]$ddf, 5L)
  expect_equal(ms_h[[2L]]$pvl, 0.0007531384, tolerance = 1e-6)
  expect_equal(ms_h[[2L]]$fad, 0.1940575, tolerance = 1e-6)
  expect_equal(ms_h[[2L]]$nag, 0.2983832, tolerance = 1e-6)
  expect_equal(ms_h[[2L]]$cas, 0.2095819, tolerance = 1e-6)
  # Factor & interaction predictor plots included (9 total)
  pids_h <- vapply(.collect_doc_plots(r_hier$document), `[[`, character(1L), "id")
  expect_length(pids_h, 9L)
  expect_true(all(paste0("indepVsPredPlot_", 1:4) %in% pids_h))
  expect_true(all(paste0("residualVsPredictorPlot_", 1:3) %in% pids_h))

  # 2. logreg_backward_missing
  df_miss <- .read_3way_arrow("missing_and_small.arrow")
  sc_bw <- .load_3way_scenario("logreg_backward_missing")
  r_bw <- jaspNg::jasp_test_run(RegressionLogistic, data = df_miss, options = sc_bw$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_bw$document)
  jaspNg::expect_no_leaked_tokens(r_bw$document)

  ms_b <- r_bw$table("modelSummary")$rows
  expect_length(ms_b, 2L)
  expect_equal(ms_b[[1L]]$mod, "M\u2080")
  expect_equal(ms_b[[2L]]$mod, "M\u2081")
  expect_equal(ms_b[[2L]]$chi, 0.000829988, tolerance = 1e-6)
  expect_equal(ms_b[[2L]]$ddf, 1L)
  expect_equal(ms_b[[2L]]$pvl, 0.9770165, tolerance = 1e-5)
  expect_equal(ms_b[[1L]]$fad, 0, tolerance = 1e-12)
  expect_equal(ms_b[[2L]]$fad, -5.243915e-5, tolerance = 1e-7)

  # 3. logreg_clean_full: H-measure, raw GVIF, X-standardized coefs, factor conditionalEstimatePlot
  sc_full <- .load_3way_scenario("logreg_clean_full")
  r_full <- jaspNg::jasp_test_run(RegressionLogistic, data = df_log, options = sc_full$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_full$document)
  jaspNg::expect_no_leaked_tokens(r_full$document)

  pm <- r_full$table("performanceMetrics")$rows
  hm <- pm[[which(vapply(pm, function(x) identical(x$met, "H-measure"), logical(1L)))]]$val
  expect_equal(hm, 0.5430623917, tolerance = 1e-6)

  mc_tbl <- r_full$table("multicolliTable")$rows
  prog_row <- mc_tbl[[which(vapply(mc_tbl, function(x) identical(x$var, "program"), logical(1L)))]]
  expect_equal(prog_row$VIF, 1.2528071, tolerance = 1e-6)
  expect_equal(prog_row$tolerance, 0.7982075, tolerance = 1e-6)

  est <- r_full$table("estimatesTable")$rows
  find_est <- function(p) est[[which(vapply(est, function(x) identical(x$model, "M\u2081") && identical(x$param, p), logical(1L)))]]
  expect_equal(find_est("hours")$std, 1.0761261, tolerance = 1e-6)
  expect_equal(find_est("score")$std, 0.6731407, tolerance = 1e-6)
  expect_equal(find_est("age")$std, -0.7082323, tolerance = 1e-6)
  expect_equal(find_est("program (Accelerated)")$std, 2.2016804, tolerance = 1e-6)
  expect_equal(find_est("program (Online)")$std, 0.2148349, tolerance = 1e-6)

  pids_f <- vapply(.collect_doc_plots(r_full$document), `[[`, character(1L), "id")
  expect_length(pids_f, 6L)
  expect_true(all(paste0("conditionalEstimatePlot_", 1:4) %in% pids_f))
})

# ==============================================================================
# [Reg-R-P0-9] & [P1-4] GeneralizedLinearModel contrasts, EMM infer, Casewise, F, Plots
# ==============================================================================
test_that("[Reg-R-P0-9 & P1-4] GeneralizedLinearModel treatment contrasts, EMM stat/p, F-stat, Casewise & predictor plots", {
  df <- .read_3way_arrow("linear_clean.arrow")

  # 1. glm_gaussian_identity_emm
  sc_g <- .load_3way_scenario("glm_gaussian_identity_emm")
  r_g <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, options = sc_g$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_g$document)
  jaspNg::expect_no_leaked_tokens(r_g$document)

  ms_g <- r_g$table("modelSummary")$rows
  expect_equal(ms_g[[2L]]$chi, 25.8501127, tolerance = 1e-5)
  expect_equal(ms_g[[2L]]$ddf, 4L)

  est_g <- r_g$table("estimatesTable")$rows
  params_g <- vapply(est_g, `[[`, character(1L), "param")
  expect_equal(params_g, c("(Intercept)", "x1", "x2", "groupMedium", "groupHigh"))
  expect_equal(est_g[[1L]]$est, 7.1567105, tolerance = 1e-5)
  expect_equal(est_g[[4L]]$est, 1.4514148, tolerance = 1e-5)
  expect_equal(est_g[[5L]]$est, 2.9371154, tolerance = 1e-5)

  emm_g <- r_g$table("emmSummary")$rows
  expect_length(emm_g, 3L)
  expect_equal(vapply(emm_g, `[[`, numeric(1L), "stat"), c(0.8654560, 3.4819461, 6.1512850), tolerance = 1e-5)
  expect_equal(vapply(emm_g, `[[`, numeric(1L), "p"), c(0.3895486, 0.0016675, 1.033875e-7), tolerance = 1e-5)

  mc_g <- r_g$table("multicolliTable")$rows
  expect_equal(mc_g[[3L]]$var, "group")
  expect_equal(mc_g[[3L]]$VIF, 1.1773312, tolerance = 1e-5)

  # Standardized residuals on devVsFitted & centered partial residuals on glmPartialPlot
  pids_g <- vapply(.collect_doc_plots(r_g$document), `[[`, character(1L), "id")
  expect_length(pids_g, 5L)
  expect_true(all(c("devVsFitted", "devQq", "glmPartialPlot_1", "glmPartialPlot_2", "glmPartialPlot_3") %in% pids_g))
  gp1_xy <- .get_plot_xy(r_g$plot("glmPartialPlot_1"))
  expect_equal(mean(gp1_xy$y), 0, tolerance = 1e-10)
  dev_xy <- .get_plot_xy(r_g$plot("devVsFitted"))
  fit_ref <- stats::glm(y ~ x1 + x2 + factor(as.character(group), levels = c("Control", "Medium", "High")), data = df, family = stats::gaussian())
  expect_equal(dev_xy$y, as.numeric(stats::rstandard(fit_ref, type = "deviance")), tolerance = 1e-8)

  # 2. glm_gamma_log_nuisance: F-stat, 80-row Casewise Diagnostics, devVsPred_1..3
  sc_gam <- .load_3way_scenario("glm_gamma_log_nuisance")
  r_gam <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, options = sc_gam$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_gam$document)
  jaspNg::expect_no_leaked_tokens(r_gam$document)

  ms_gam <- r_gam$table("modelSummary")$rows
  expect_equal(ms_gam[[2L]]$chi, 13.2835909, tolerance = 1e-5)
  expect_equal(ms_gam[[2L]]$ddf, 3L)

  cw_tbl <- r_gam$table("casewiseTable")
  expect_false(is.null(cw_tbl))
  expect_length(cw_tbl$rows, 80L)
  expect_equal(cw_tbl$rows[[1L]]$stdResidual, 1.5653476, tolerance = 1e-5)
  expect_equal(cw_tbl$rows[[1L]]$cooksDistance, 0.0351200, tolerance = 1e-5)
  expect_equal(cw_tbl$rows[[1L]]$leverage, 0.0515565, tolerance = 1e-5)

  pids_gam <- vapply(.collect_doc_plots(r_gam$document), `[[`, character(1L), "id")
  expect_length(pids_gam, 4L)
  expect_true(all(c("devVsPred_1", "devVsPred_2", "devVsPred_3", "quantQq") %in% pids_gam))

  # 3. Also test pearson/quantile predictor plots + dfbetas under D11 encoding
  r_extra <- jaspNg::jasp_test_run(GeneralizedLinearModel, data = df, encoded = TRUE, options = list(
    dependent = "y_pos", covariates = c("x1", "x2"), factors = "group",
    family = "gamma", link = "log",
    residualCasewiseDiagnostic = TRUE, residualCasewiseDiagnosticType = "allCases",
    dfbetas = TRUE,
    pearsonResidualVsPredictorPlot = TRUE, quantileResidualVsPredictorPlot = TRUE
  ))
  jaspNg::expect_valid_document(r_extra$document)
  jaspNg::expect_no_leaked_tokens(r_extra$document)
  ex_pids <- vapply(.collect_doc_plots(r_extra$document), `[[`, character(1L), "id")
  expect_true(all(c("pearVsPred_1", "pearVsPred_2", "pearVsPred_3", "quantVsPred_1", "quantVsPred_2", "quantVsPred_3") %in% ex_pids))
})

# ==============================================================================
# [P1-1] Correlation: marginal covariance, normal-Z partial Kendall p, pairwise scatter
# ==============================================================================
test_that("[P1-1] cor_partial_greater reports marginal covariance, normal-Z Kendall p, and 3 scatter plots", {
  df <- .read_3way_arrow("linear_clean.arrow")
  sc <- .load_3way_scenario("cor_partial_greater")
  r <- jaspNg::jasp_test_run(Correlation, data = df, options = sc$options, encoded = TRUE)
  jaspNg::expect_valid_document(r$document)
  jaspNg::expect_no_leaked_tokens(r$document)

  rows <- r$table("mainTable")$rows
  expect_length(rows, 3L)
  expect_equal(vapply(rows, `[[`, numeric(1L), "pearson_cov"), c(5.3452659, -0.9011382, 4.6703747), tolerance = 1e-5)
  expect_equal(rows[[1L]]$kendall_p.value, 6.5381095e-6, tolerance = 1e-8)
  expect_equal(rows[[1L]]$kendall_vsmpr, 4713.31813, tolerance = 1e-3)

  pids <- vapply(.collect_doc_plots(r$document), `[[`, character(1L), "id")
  expect_equal(pids, c("scatterPlot_1_2", "scatterPlot_1_3", "scatterPlot_2_3"))
})

# ==============================================================================
# [P1-2] RegressionLinear: M0/M1 numbering, multi-model Cov/CollDiag, WLS std, AV partial plot, factor plots
# ==============================================================================
test_that("[P1-2] RegressionLinear multi-model cov/collinearity, WLS standardized coefs, factor plots & added-variable partial plot", {
  df <- .read_3way_arrow("linear_clean.arrow")

  # 1. linreg_clean_hierarchical
  sc_h <- .load_3way_scenario("linreg_clean_hierarchical")
  r_h <- jaspNg::jasp_test_run(RegressionLinear, data = df, options = sc_h$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_h$document)
  jaspNg::expect_no_leaked_tokens(r_h$document)

  sum_h <- r_h$table("summaryTable")$rows
  expect_equal(vapply(sum_h, `[[`, character(1L), "model"), c("M\u2080", "M\u2081"))

  cov_h <- r_h$table("covarianceMatrixTable")$rows
  expect_length(cov_h, 7L)
  expect_equal(sum(vapply(cov_h, function(x) identical(x$model, "M\u2080"), logical(1L))), 2L)
  expect_equal(sum(vapply(cov_h, function(x) identical(x$model, "M\u2081"), logical(1L))), 5L)

  cd_h <- r_h$table("collinearityDiagTable")$rows
  expect_length(cd_h, 9L)
  expect_equal(sum(vapply(cd_h, function(x) identical(x$model, "M\u2080"), logical(1L))), 3L)
  expect_equal(sum(vapply(cd_h, function(x) identical(x$model, "M\u2081"), logical(1L))), 6L)

  # Factor predictor included in marginalPlot (4 total -> 10 plots)
  pids_h <- vapply(.collect_doc_plots(r_h$document), `[[`, character(1L), "id")
  expect_length(pids_h, 10L)
  expect_true(all(paste0("marginalPlot_", 1:4) %in% pids_h))

  # Added-variable partial regression slope equals full-model coefficient
  av_xy <- .get_plot_xy(r_h$plot("partialResidualPlot_1"))
  av_slope <- unname(stats::coef(stats::lm(av_xy$y ~ av_xy$x))[2L])
  cf_h <- r_h$table("coeffTable")$rows
  b_x1 <- cf_h[[which(vapply(cf_h, function(x) identical(x$model, "M\u2081") && identical(x$name, "x1"), logical(1L)))]]$unstandCoeff
  expect_equal(av_slope, b_x1, tolerance = 1e-10)

  # 2. linreg_interaction_wls
  sc_w <- .load_3way_scenario("linreg_interaction_wls")
  r_w <- jaspNg::jasp_test_run(RegressionLinear, data = df, options = sc_w$options, encoded = TRUE)
  jaspNg::expect_valid_document(r_w$document)
  jaspNg::expect_no_leaked_tokens(r_w$document)

  cf_w <- r_w$table("coeffTable")$rows
  find_cf <- function(nm) cf_w[[which(vapply(cf_w, function(x) identical(x$model, "M\u2081") && identical(x$name, nm), logical(1L)))]]
  expect_equal(find_cf("x1")$standCoeff, 0.7821095, tolerance = 1e-6)
  expect_equal(find_cf("x2")$standCoeff, -0.4888276, tolerance = 1e-6)
  expect_equal(find_cf("group (Medium)")$VIF, 24.073008, tolerance = 1e-5)
  expect_true(is.null(find_cf("group (High)")$VIF) || is.na(find_cf("group (High)")$VIF))

  pids_w <- vapply(.collect_doc_plots(r_w$document), `[[`, character(1L), "id")
  expect_length(pids_w, 4L)
  expect_true(all(c("marginalPlot_1", "marginalPlot_2", "marginalPlot_3", "descriptivePlot") %in% pids_w))
})
