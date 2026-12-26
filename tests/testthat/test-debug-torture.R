# Regression tests for infinite inputs and extreme-scale multivariate normality in `jaspRegressionNg`.

test_that("Linear, GLM, and Bayesian Linear regression reject all-Inf columns cleanly without crashing", {
  set.seed(404)
  n <- 40L
  df <- data.frame(
    y_inf = rep(Inf, n),
    x1    = rnorm(n),
    x2    = rnorm(n)
  )

  expect_error(
    jaspNg::jasp_test_run(jaspRegressionNg::RegressionLinear, df, list(
      dependent = "y_inf", covariates = c("x1", "x2"), residual_qq_plot = TRUE
    )),
    class = "jasp_validation_error"
  )
  expect_error(
    jaspNg::jasp_test_run(jaspRegressionNg::GeneralizedLinearModel, df, list(
      dependent = "y_inf", covariates = "x1", family = "gaussian", link = "identity",
      deviance_residual_qq_plot = TRUE
    )),
    class = "jasp_validation_error"
  )
  expect_error(
    jaspNg::jasp_test_run(jaspRegressionNg::RegressionLinearBayesian, df, list(
      dependent = "y_inf", covariates = c("x1", "x2"), qq_plot = TRUE, set_seed = TRUE, seed = 1L
    )),
    class = "jasp_validation_error"
  )
})

test_that("Correlation Energy normality test is scale-invariant on 1e-100 and 1e99", {
  set.seed(405)
  n <- 60L
  x1 <- rnorm(n); x2 <- 0.5 * x1 + rnorm(n); x3 <- -0.4 * x1 + rnorm(n)
  df <- data.frame(
    b1 = x1, b2 = x2, b3 = x3,
    w1 = x1 * 1e99, w2 = x2 * 1e99, w3 = x3 * 1e99,
    n1 = x1 * 1e-100, n2 = x2 * 1e-100, n3 = x3 * 1e-100
  )

  get_energy <- function(vs) {
    r <- jaspNg::jasp_test_run(jaspRegressionNg::Correlation, df, list(
      variables = vs, assumption_check_multivariate_energy = TRUE
    ))
    r$table("multivariateAssumptionsTable")$rows[[1L]]
  }
  eb <- get_energy(c("b1", "b2", "b3"))
  ew <- get_energy(c("w1", "w2", "w3"))
  en <- get_energy(c("n1", "n2", "n3"))

  expect_true(is.finite(ew$statistic) && is.finite(ew$p))
  expect_true(is.finite(en$statistic) && is.finite(en$p))
  expect_equal(ew$statistic, eb$statistic, tolerance = 1e-3)
  expect_equal(en$statistic, eb$statistic, tolerance = 1e-3)
})
