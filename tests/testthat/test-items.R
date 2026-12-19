test_that("IRT and slope-intercept layouts agree", {
  a <- c(0.8, 1.5); b <- c(-0.5, 1)
  i1 <- ic_items(data.frame(a = a, b = b))
  i2 <- ic_items(data.frame(a1 = a, d = -a * b))
  expect_equal(i1$d, i2$d)
  expect_equal(ic_test_info(i1, 0.3), ic_test_info(i2, 0.3))
  # 2PL information formula a^2 P Q
  P <- plogis(a * (0.3 - b))
  expect_equal(ic_test_info(i1, 0.3), sum(a^2 * P * (1 - P)))
})

test_that("graded thresholds are checked and categories counted", {
  expect_error(ic_items(data.frame(a = 1, b1 = 1, b2 = 0), model = "GRM"), "increase")
  it <- ic_items(data.frame(a = 1, b1 = -1, b2 = 0, b3 = 1), model = "GRM")
  expect_equal(it$ncat, 4L)
  expect_error(ic_items(data.frame(a = 1, b = 0, c = 0.2), model = "GRM"))
})

test_that("gradient matches a numerical derivative for all models", {
  for (m in c("2PL", "3PL", "GRM", "GPCM")) {
    it <- ic_generate_items(8, m, n_cat = 4, n_dims = 2, seed = 1)
    x <- ic_simulate(it, matrix(c(0.2, -0.4), 1), seed = 2)[1, ]
    th <- c(0.1, -0.3)
    f <- function(t) irtchange:::.ll_parts(it, x, t)$ll
    g <- irtchange:::.ll_parts(it, x, th)$grad
    num <- sapply(1:2, function(k) { e <- c(0, 0); e[k] <- 1e-5; (f(th + e) - f(th - e)) / 2e-5 })
    expect_equal(g, num, tolerance = 1e-6)
  }
})

test_that("responses out of range are rejected", {
  it <- ic_items(data.frame(a = c(1, 1), b = c(0, 1)))
  expect_error(ic_theta(it, matrix(c(0, 2), 1)), "out of range")
  expect_error(ic_theta(it, matrix(0, 1, 3)), "columns")
})
