test_that("Bhapkar_quasi_symmetry", {
  n <- vision_data
  result <- Bhapkar_quasi_symmetry(n)

  expect_true(abs(7.22 - result$chisq) <= 0.005)
  expect_equal(3, result$df)
}
)
