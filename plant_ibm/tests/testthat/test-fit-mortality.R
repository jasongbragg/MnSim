# tests/testthat/test-fit-mortality.R
#
# runner/fit_mortality.R (notes T61): the weighted local-linear ABC recovers a known parameter on a
# toy, and importance weights undo sampling inside a region.

repo_root <- normalizePath(file.path(proj_root, ".."))
source(file.path(proj_root, "runner", "abc_waves.R"))
source(file.path(proj_root, "runner", "fit_mortality.R"))

toy_fac <- data.frame(key = c("a", "b"), min = c(0, 0), max = c(1, 1))
toy_stat <- function(P, noise = 0.1)
  data.frame(s1 = plogis(4 * (P$a - 0.5) + rnorm(nrow(P), 0, noise)),
             s2 = plogis(3 * (P$b - 0.5) + rnorm(nrow(P), 0, noise)))

test_that("weighted local-linear ABC recovers the truth; weights act like repeated draws", {
  set.seed(1)
  P <- data.frame(a = runif(3000), b = runif(3000)); d <- cbind(i = seq_len(3000), seed = 0, P, toy_stat(P))
  z <- unlist(toy_stat(data.frame(a = 0.3, b = 0.7), noise = 0))
  r <- mort_abc(d, rep(1 / 3000, 3000), toy_fac, z, tol = 0.1)
  expect_lt(abs(wq(r$post$a, r$post$weight, 0.5) - 0.3), 0.05)
  expect_lt(abs(wq(r$post$b, r$post$weight, 0.5) - 0.7), 0.05)
  expect_equal(sum(r$post$weight), 1)
  expect_true(all(r$post$a > 0 & r$post$a < 1))
  # Doubling one draw's importance weight = that draw counted twice in the rejection weights
  w <- rep(1, 3000); w[r$post$i[1]] <- 2; w <- w / sum(w)
  r2 <- mort_abc(d, w, toy_fac, z, tol = 0.1)
  k <- r$post$weight * ifelse(r$post$i == r$post$i[1], 2, 1)
  expect_equal(r2$post$weight, k / sum(k))
})

test_that("importance weights from a two-stage design restore the prior", {
  set.seed(2)
  # Stage 1: 2000 uniform; stage 2: 2000 uniform inside a < 0.4 (volume 0.4). q = 0.5 + 0.5 * 1[a<0.4] / 0.4
  a <- c(runif(2000), runif(2000, 0, 0.4))
  q <- 0.5 + 0.5 * (a < 0.4) / 0.4
  w <- (1 / q) / sum(1 / q)
  expect_lt(abs(sum(w * a) - 0.5), 0.02)        # weighted mean back to the prior mean
  expect_gt(abs(mean(a) - 0.5), 0.1)            # unweighted is biased
})
