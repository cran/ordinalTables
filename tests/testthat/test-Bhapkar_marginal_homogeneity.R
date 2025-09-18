test_that("Bhapkar_marginal_homogeneity", {
  n <- vision_data
  result = Bhapkar_marginal_homogeneity(n)

  expect_true(abs(11.976 - result$chisq) <= 0.0005)
  expect_equal(result$df, 3)
}
)
