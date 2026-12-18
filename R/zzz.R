#' Module descriptor for `jaspRegressionNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name = "jaspRegressionNg",
  version = "0.1.0",
  analyses = list(
    Correlation                = Correlation,
    RegressionLinear           = RegressionLinear,
    RegressionLogistic         = RegressionLogistic,
    GeneralizedLinearModel     = GeneralizedLinearModel,
    CorrelationBayesian        = CorrelationBayesian,
    RegressionLinearBayesian   = RegressionLinearBayesian,
    RegressionLogisticBayesian = RegressionLogisticBayesian
  )
)
