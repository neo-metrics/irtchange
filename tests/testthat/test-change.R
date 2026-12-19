it <- ic_generate_items(20, "2PL", seed = 11)

test_that("identical responses give no evidence of change", {
  pre <- ic_simulate(it, c(-1, 0, 1), seed = 1)
  fit <- ic_change(it, list(pre, pre))
  expect_equal(fit$results$stat_lr, rep(0, 3), tolerance = 1e-6)
  expect_true(all(fit$results$stat_wald < 1e-6))
  expect_true(all(fit$results$decision_score == "no change"))
})

test_that("unidimensional two-occasion Wald statistic is z squared", {
  pre <- ic_simulate(it, c(-1, 0, 1), seed = 1)
  post <- ic_simulate(it, c(0, 1, 1), seed = 2)
  fit <- ic_change(it, list(pre, post))
  expect_equal(fit$results$stat_wald, fit$results$z^2, tolerance = 1e-8)
  expect_true(all(is.finite(fit$results$p_lr)))
})

test_that("separate-information Wald matches theta estimates and SEs", {
  pre <- ic_simulate(it, 0, seed = 3); post <- ic_simulate(it, 1, seed = 4)
  fit <- ic_change(it, list(pre, post), tests = "wald", info_at = "separate")
  r <- fit$results
  expect_equal(r$stat_wald, ((r$theta_t2 - r$theta_t1) / sqrt(r$se_t1^2 + r$se_t2^2))^2,
               tolerance = 1e-8)
  th <- ic_theta(it, pre)
  expect_equal(th$theta1, r$theta_t1, tolerance = 1e-8)
})

test_that("different forms and missing responses are handled", {
  it2 <- ic_generate_items(15, "GRM", seed = 12)
  pre <- ic_simulate(it, c(0, 0.5), seed = 5)
  post <- ic_simulate(it2, c(0, 0.5), seed = 6)
  post[1, 1:5] <- NA
  fit <- ic_change(list(it, it2), list(pre, post))
  expect_equal(fit$results$n_items, c("20/10", "20/15"))
  expect_true(all(fit$results$p_score >= 0 & fit$results$p_score <= 1))
})

test_that("three occasions and two dimensions use (T-1)D degrees of freedom", {
  pre <- ic_simulate(it, rep(0, 3), seed = 7)
  fit <- ic_change(it, list(pre, pre, ic_simulate(it, rep(1, 3), seed = 8)))
  expect_false(is.null(fit$followup))
  expect_equal(nrow(fit$followup), 3 * 3)
  expect_equal(fit$results$p_lr, pchisq(fit$results$stat_lr, 2, lower.tail = FALSE))
  it2d <- ic_generate_items(20, "2PL", n_dims = 2, seed = 13)
  t1 <- matrix(0, 2, 2); t2 <- matrix(c(1, 0, 0, 0), 2, 2)
  fit2 <- ic_change(it2d, list(ic_simulate(it2d, t1, seed = 9), ic_simulate(it2d, t2, seed = 10)))
  expect_equal(fit2$results$p_wald, pchisq(fit2$results$stat_wald, 2, lower.tail = FALSE))
  expect_equal(nrow(fit2$followup), 2 * 2)
})

test_that("extreme patterns are flagged and do not break the tests", {
  pre <- matrix(1, 1, 20); post <- ic_simulate(it, 0, seed = 1)
  fit <- ic_change(it, list(pre, post))
  expect_true(fit$results$extreme)
  expect_true(is.finite(fit$results$stat_score))
  fitb <- ic_change(it, list(pre, post), extreme = "bound")
  expect_equal(abs(fitb$results$theta_t1), 6)
})

test_that("bootstrap p-values lie on the expected grid", {
  pre <- ic_simulate(it, 0, seed = 1); post <- ic_simulate(it, 0.5, seed = 2)
  fit <- ic_change(it, list(pre, post), p_method = "bootstrap", n_boot = 19, seed = 3)
  expect_true(all(fit$results$p_lr * 20 == round(fit$results$p_lr * 20)))
})

test_that("power helper and methods run", {
  pw <- ic_power(it, theta1 = c(0, 1), change = 1, n_rep = 50, seed = 1)
  expect_equal(nrow(pw), 2)
  expect_true(all(pw$reject_lr >= 0 & pw$reject_lr <= 1))
  pw0 <- ic_power(it, theta1 = 0, change = 2, n_rep = 100, seed = 2)
  expect_gt(pw0$reject_lr, 0.5)
  fit <- ic_change(it, list(ic_simulate(it, c(0, 1), seed = 1), ic_simulate(it, c(1, 1), seed = 2)))
  expect_output(print(fit), "Persons flagged")
  expect_output(print(summary(fit)), "Agreement")
  pdf(NULL); expect_invisible(plot(fit)); dev.off()
  expect_equal(ncol(ic_references()), 3)
})
