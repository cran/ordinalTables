test_that("McCullagh_conditional_symmetry", {
  n <- vision_data
  result <- McCullagh_conditional_symmetry(n)
  expect_true(abs(1.074 - result$theta) <= 0.0005)
  expect_true(abs(7.3 - result$chisq) <= 0.05)
  expect_equal(5, result$df, info=paste(5, result$df))
}
)
