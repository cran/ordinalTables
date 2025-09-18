test_that("McCullagh_quasi_symmetry", {
  n <- vision_data
  result <- McCullagh_quasi_symmetry(n)

  expect_true(abs(7.3 - result$chisq) <= 0.05)
  expect_equal(3, result$df)
}
)
