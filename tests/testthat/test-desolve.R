test_that("deSolve function matches the hand-written Lotka-Volterra rates", {
  f <- odebox_render_desolve(lv_model())
  p <- c(alpha = 0.55, beta = 0.028, gamma = 0.8, delta = 0.024)
  y <- c(u = 30, v = 4)
  rates <- f(0, y, p)[[1]]
  expect_equal(rates, c(
    (0.55 - 0.028 * 4) * 30,
    (-0.8 + 0.024 * 30) * 4
  ))
})

test_that("deSolve function resolves d() references", {
  weather <- data.frame(time = c(0, 10), Temp = c(10, 20))
  f <- odebox_render_desolve(dep_model(), forcing_data = weather)
  p <- c(a = 0.01, s = 0.02, Tb = 2)
  rates <- f(5, c(C = 0, L = 1, TT = 0), p)[[1]]
  dTT <- 15 - 2
  dL <- 0.01 * dTT - 0.02 * 1
  expect_equal(rates, c(0.5 * dL, dL, dTT))
})

test_that("forcing is interpolated linearly and held constant outside its range", {
  weather <- data.frame(time = c(0, 10), radiation = c(10, 20))
  f <- odebox_render_desolve(rue_model(), forcing_data = weather)
  # with a large kappa and r = 0 the rate equals the interpolated radiation
  p <- c(RUE = 1, kappa = 50, r = 0)
  expect_equal(f(5, c(B = 1), p)[[1]], 15, tolerance = 1e-12)
  expect_equal(f(-3, c(B = 1), p)[[1]], 10, tolerance = 1e-12)
  expect_equal(f(30, c(B = 1), p)[[1]], 20, tolerance = 1e-12)
  expect_error(odebox_render_desolve(rue_model()), "forcing_data")
})
