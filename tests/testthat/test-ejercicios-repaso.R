# Respuestas tomadas de "Ejercicios de Repaso Examen II" y
# "Ejercicios de Repaso Regresion 202520" (PyE II, 2025-20).

test_that("ANOVA 1 factor desde medias (Examen II, ej. 1)", {
  a <- anova1_resumen(c(78, 64, 48), c(30, 20, 17), c(16, 25, 25))
  expect_equal(a$tabla$F[1], 9.51, tolerance = 1e-3)
  ct <- contraste_medias(c(78, 64, 48), c(16, 25, 25), a$mse, a$gl_error,
                         c = c(-50, 100, -30), alternativa = "mayor", alpha = 0.01)
  expect_equal(ct$t, 1.99, tolerance = 1e-2)
})

test_that("Bloques desde medias marginales (Examen II, ej. 3)", {
  tab <- data.frame(fuente = c("Metodo", "Planta", "Error", "Total"),
                    gl = c(2, 4, NA, 14),
                    SC = c(ss_entre(c(27, 23.4, 38.4), 5),
                           ss_entre(c(29, 36.7, 24, 30, 28.3), 3),
                           NA, 14 * 8.39^2))
  r <- completar_anova(tab)
  expect_equal(r$tabla$F[1:2], c(20.38, 4.19), tolerance = 5e-3)
})

test_that("Dos factores desde medias por celda (Examen II, ej. 5)", {
  medias <- rbind(c(39.5, 46, 63, 60), c(43.5, 56.5, 69.5, 72.5), c(45.5, 58, 68.5, 67))
  sds <- rbind(c(2.12, 1.41, 8.48, 1.41), c(0.71, 0.71, 0.71, 0.71), c(2.12, 2.83, 2.12, 8.49))
  r <- anova2_resumen(medias, sds, r = 2)
  expect_equal(r$tabla$F[1:3], c(12.02, 56.31, 0.82), tolerance = 1e-2)
})

test_that("Tabla de 3 factores con huecos (Examen II, ej. 6)", {
  tab <- data.frame(
    fuente = c("marca", "tipo", "temperatura", "marca:tipo", "marca:temperatura",
               "tipo:temperatura", "marca:tipo:temperatura", "Residual", "Total"),
    SC = c(833.72, 1906.77, 160.44, 200.72, 187.05, NA, NA, 172, 3484.88),
    gl = c(2, 1, 1, 2, 2, 1, 2, 24, NA),
    MC = c(NA, NA, NA, NA, NA, NA, 7.58, NA, NA))
  r <- completar_anova(tab, N = 36)
  F <- stats::setNames(r$tabla$F, r$tabla$fuente)
  expect_equal(unname(F[c("marca", "tipo", "temperatura", "marca:tipo:temperatura")]),
               c(58.16, 266.06, 22.38, 1.06), tolerance = 2e-3)
  expect_equal(unname(F[c("marca:tipo", "marca:temperatura", "tipo:temperatura")]),
               c(14, 13.05, 1.25), tolerance = 1e-2)
})

test_that("Interaccion desde dos ANOVA de un factor y desviaciones (Examen II, ej. 7)", {
  sds <- rbind(c(12.05, 14.57), c(12.49, 12.58), c(12.49, 12.58))
  tab <- data.frame(fuente = c("Pintura", "Tiempo", "Pintura:Tiempo", "Error", "Total"),
                    gl = c(1, 2, 2, 12, 17),
                    SC = c(355.56, 27.44, NA, 2 * sum(sds^2), 4504.44))
  r <- completar_anova(tab)
  expect_equal(r$tabla$F[3], 6.54, tolerance = 1e-2)
})

test_that("Salarios: sector, Tukey y SS genero (Examen II, ej. 8)", {
  tab <- data.frame(fuente = c("Genero", "Sector", "Genero:Sector", "Error", "Total"),
                    gl = c(1, 2, 2, 12, NA),
                    SC = c(ss_entre(c(1178, 1300), 9), 166908, NA, 29266, 17 * 16900))
  r <- completar_anova(tab, N = 18)
  expect_equal(r$tabla$F[2], 34.22, tolerance = 1e-3)
  expect_equal(r$tabla$SC[1], 66978)
  expect_equal(r$tabla$SC[5], 287300)
  tk <- tukey_resumen(c(F = 1156, A = 1374, M = 1187), 6, r$mse, 12)
  expect_equal(tk$tabla$Q, c(10.81, 1.54, 9.28), tolerance = 1e-2)
})

test_that("Bloqueo cambia el F (Examen II, ej. 10)", {
  r1 <- completar_anova(data.frame(fuente = c("Variedad", "Residual", "Total"),
                                   gl = c(2, 18, 20), SC = c(98, NA, 360)))
  expect_equal(r1$tabla$F[1], 3.37, tolerance = 1e-2)
  r2 <- completar_anova(data.frame(fuente = c("Variedad", "Dia", "Residual", "Total"),
                                   gl = c(2, 6, NA, 20), SC = c(98, 120, NA, 360)))
  expect_equal(r2$tabla$F[1], 4.14, tolerance = 1e-2)
})

test_that("Levene y Brown-Forsythe (Examen II, ej. 11)", {
  y <- c(7, 2, 3, 6, 3, 6); g <- rep(1:2, each = 3)
  lv <- levene_paso_a_paso(y, g, "media")
  expect_equal(unname(lv$medias_z), c(2, 4 / 3))
  expect_equal(lv$W, 1)
  bf <- levene_paso_a_paso(y, g, "mediana")
  expect_equal(unname(bf$medias_z), c(5 / 3, 1))
})

test_that("Completar y agrupar factores no significativos (Examen II, ej. 12)", {
  tab <- data.frame(fuente = c("A", "B", "C", "B:C", "Error", "Total"),
                    gl = c(2, 2, 1, 2, NA, NA),
                    SC = c(ss_entre(c(40, 60, 65), 24), 10, 20, 30, NA, 9000))
  r <- completar_anova(tab, N = 72, agrupar = c("B", "C", "B:C"))
  expect_equal(r$tabla$F[1], 483, tolerance = 1e-3)
  tk <- tukey_resumen(c(`140` = 40, `160` = 60, `200` = 65), 24, r$mse, r$gl_error)
  expect_equal(tk$tabla$Q, c(33.2264949, 41.5331193, 8.30662386), tolerance = 1e-6)
})

test_that("Regresion desde (X'X)^-1 y X'Y (Regresion, ej. 1)", {
  A <- simetrica(c(2, 0, 8, 0, 0, 2, 0, 0, -1, 2.5)) / 8
  m <- ols_matrices(xtx_inv = A, xty = c(2, 1, -20, -10), n = 40, ssr = 720, sst = 850)
  expect_equal(m$anova$F[1], 66.4615, tolerance = 1e-5)
  b <- contraste_lineal(m$coef, c(0, 1, 2, 0), vcov = m$vcov, gl = 36)
  expect_equal(b$t, -2.4186, tolerance = 1e-4)
  ic <- contraste_lineal(m$coef, c(1, 10, 1, 0), vcov = m$vcov, gl = 36)
  expect_equal(ic$ic, c(-31.89, 45.39), tolerance = 1e-3)
  f <- f_parcial(q = 2, gl_error = 36, r2_r = 0.78, r2_c = 720 / 850)
  expect_equal(f$F, 7.8923, tolerance = 1e-4)
  expect_equal(c(r2_ajustado(40, 1, r2 = 0.78), r2_ajustado(40, 2, r2 = 0.79)),
               c(0.77421, 0.778648), tolerance = 1e-5)
})

test_that("F parcial y R2 ajustado con SSR (Regresion, ej. 2)", {
  expect_equal(f_parcial(1, 44, ssr_r = 600, ssr_c = 700, sst = 1000)$F, 14.666, tolerance = 1e-4)
  expect_equal(f_parcial(2, 45, ssr_r = 400, ssr_c = 600, sst = 1000)$F, 11.25)
  expect_equal(c(r2_ajustado(50, 2, ssr = 500, sst = 1000), r2_ajustado(50, 4, ssr = 600, sst = 1000)),
               c(0.47872, 0.56444), tolerance = 1e-4)
})

test_that("Contrastes con matriz de covarianzas tipo Stata (Regresion, ej. 3)", {
  nm <- c("X", "Z2", "Z3", "P", "PX", "cons")
  V <- simetrica(c(2.399279, -.49762209, 14.997362, .39060225, 9.3537838, 19.200512,
                   69.029055, -65.380422, -120.81941, 6754.7569,
                   -2.2697133, 2.3372653, 4.39141, -236.50191, 8.3081292,
                   -72.594446, 6.1335569, -21.606744, -2030.0856, 66.431308, 2206.5375), nm)
  b <- c(X = -9.495197, Z2 = -6.157865, Z3 = 3.38915, P = 400.8995, PX = -13.87214, cons = 445.0797)
  expect_equal(f_parcial(2, 44, ssr_r = 33968, ssr_c = 36932.8502, sst = 42196.82)$F,
               12.3911623, tolerance = 1e-5)
  expect_equal(contraste_lineal(b, c(PX = 1), h0 = -10, vcov = V, gl = 44)$t,
               -1.3433815, tolerance = 1e-5)
  expect_equal(contraste_lineal(b, c(Z2 = 1, Z3 = -1), vcov = V, gl = 44)$t,
               -2.4257086, tolerance = 1e-5)
})

test_that("Submatriz de X'X (Regresion, ej. 6)", {
  nm <- c("1", "X1", "X2", "X3", "X4", "X5")
  XtX <- simetrica(c(252, 5, 229, 2, -3, 61, -6, -14, -11, 67,
                     3, -5, -13, 7, 21, -7, -19, -3, 28, 5, 22), nm)
  s <- xtx_submodelo(XtX, x = c("X3", "X2", "X4"), y = "X5")
  expect_equal(unname(s$xtx), rbind(c(252, -6, 2, 3), c(-6, 67, -11, 7),
                                    c(2, -11, 61, -13), c(3, 7, -13, 21)))
  expect_equal(unname(s$xty), c(-7, 28, -3, 5))
})

test_that("Cambiar categoria de referencia (Regresion, ej. 7)", {
  b <- c(`(Intercept)` = 57.286, Y = 4.619, T = 18.857)
  v0 <- 1.973^2
  V <- matrix(c(v0, -v0, -v0, -v0, 2 * v0, v0, -v0, v0, 2 * v0), 3,
              dimnames = list(names(b), names(b)))
  d <- c(Youtube = "Y", Twitter = "T")
  r1 <- cambiar_referencia(b, d, "Facebook", "Youtube", vcov = V)
  expect_equal(unname(r1$coef), c(61.905, -4.619, 14.238))
  expect_equal(r1$tabla$ee, c(1.973, 2.790, 2.790), tolerance = 1e-3)
  r2 <- cambiar_referencia(b, d, "Facebook", "Twitter")
  expect_equal(unname(r2$coef), c(76.143, -18.857, -14.238))
  r3 <- cambiar_referencia(b, d, "Facebook", NULL)
  expect_equal(unname(r3$coef), c(57.286, 61.905, 76.143))
  expect_equal(names(r3$coef), c("Facebook", "Youtube", "Twitter"))
})

test_that("Cambiar referencia con pendientes por categoria (Regresion, ej. 4)", {
  b <- c(`(Intercept)` = -0.023, X1 = 0.08, X2 = 4.41, X3 = 3.32,
         `X1:X2` = 0.021, `X1:X3` = -0.0012)
  r <- cambiar_referencia(b, c(M320 = "X2", M380 = "X3"), "C900", "M320",
                          pendiente = "X1", interacciones = c(M320 = "X1:X2", M380 = "X1:X3"))
  expect_equal(unname(r$coef[c("(Intercept)", "C900", "M380", "X1", "X1:C900", "X1:M380")]),
               c(4.387, -4.41, -1.09, 0.101, -0.021, -0.0222))
})

test_that("ANOVA de una variable transformada (Examen II, ej. 4)", {
  x <- data.frame(fuente = c("Altura", "Error", "Total"), gl = c(2, 15, 17),
                  SC = c(80.56, 36.4, 116.96))
  y <- transformar_anova(x, a = 9 / 5, b = 32)
  expect_equal(y$tabla$SC, c(261.01, 117.94, 378.95), tolerance = 1e-4)
  expect_equal(y$tabla$F[1], completar_anova(x)$tabla$F[1])
})
