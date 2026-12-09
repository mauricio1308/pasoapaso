#' Prueba t e intervalo para una combinacion lineal de coeficientes
#'
#' Prueba \eqn{H_0: c^t\beta = h_0} usando
#' \eqn{t = (c^t\hat\beta - h_0) / \sqrt{c^t V c}}, donde \eqn{V} es la matriz
#' de varianzas y covarianzas de los estimadores. Sirve con la salida de
#' \code{lm()}, con \eqn{MSE (X^tX)^{-1}} dada en un enunciado o con una matriz
#' \code{vcov} copiada de Stata.
#'
#' @param coef Vector de coeficientes estimados, o un objeto \code{lm}.
#' @param c Vector de la combinacion lineal (mismo orden que \code{coef}).
#'   Si tiene nombres, se completan con 0 los coeficientes que no aparecen.
#' @param h0 Valor bajo la hipotesis nula.
#' @param vcov Matriz de varianzas y covarianzas. Si \code{coef} es \code{lm}
#'   se toma de ahi.
#' @param gl Grados de libertad del error.
#' @param alternativa "distinto", "mayor" o "menor" (la de H1).
#' @param alpha Nivel de significancia.
#' @return Objeto con estimacion, error estandar, t, valor critico, p-valor e
#'   intervalo de confianza.
#' @examples
#' A <- simetrica(c(2, 0, 8, 0, 0, 2, 0, 0, -1, 2.5)) / 8
#' b <- drop(A %*% c(2, 1, -20, -10))
#' mse <- 130 / 36
#' # H0: beta1 = -2 beta2  <=>  beta1 + 2 beta2 = 0
#' contraste_lineal(b, c(0, 1, 2, 0), vcov = mse * A, gl = 36)
#' # Intervalo para la media en x0 = (1, 10, 1, 0)
#' contraste_lineal(b, c(1, 10, 1, 0), vcov = mse * A, gl = 36)
#' @export
contraste_lineal <- function(coef, c, h0 = 0, vcov = NULL, gl = NULL,
                             alternativa = c("distinto", "mayor", "menor"),
                             alpha = 0.05) {
  alternativa <- match.arg(alternativa)
  if (inherits(coef, "lm")) {
    if (is.null(vcov)) vcov <- stats::vcov(coef)
    if (is.null(gl)) gl <- stats::df.residual(coef)
    coef <- stats::coef(coef)
  }
  if (is.null(vcov) || is.null(gl)) stop("Faltan 'vcov' y/o 'gl'.")
  if (!is.null(names(c)) && !is.null(names(coef))) {
    cc <- stats::setNames(rep(0, length(coef)), names(coef))
    cc[names(c)] <- c
    c <- cc
  }
  if (length(c) != length(coef)) stop("'c' y 'coef' deben tener la misma longitud.")
  est <- sum(c * coef)
  v <- drop(t(c) %*% vcov %*% c)
  ee <- sqrt(v)
  t_ep <- (est - h0) / ee
  signo <- c(distinto = "!=", mayor = ">", menor = "<")[alternativa]
  if (alternativa == "distinto") {
    crit <- stats::qt(1 - alpha / 2, gl); p <- 2 * stats::pt(-abs(t_ep), gl)
    rechazo <- abs(t_ep) > crit
    region <- sprintf("|t| > %s", fmt(crit))
  } else if (alternativa == "mayor") {
    crit <- stats::qt(1 - alpha, gl); p <- stats::pt(t_ep, gl, lower.tail = FALSE)
    rechazo <- t_ep > crit
    region <- sprintf("t > %s", fmt(crit))
  } else {
    crit <- -stats::qt(1 - alpha, gl); p <- stats::pt(t_ep, gl)
    rechazo <- t_ep < crit
    region <- sprintf("t < %s", fmt(crit))
  }
  t2 <- stats::qt(1 - alpha / 2, gl)
  ic <- est + c(-1, 1) * t2 * ee
  pasos <- c(
    sprintf("H0: c'b = %s   vs   H1: c'b %s %s", fmt(h0), signo, fmt(h0)),
    sprintf("c'b = %s", fmt(est)),
    sprintf("Var(c'b) = c' V c = %s;  ee = %s", fmt(v), fmt(ee)),
    sprintf("t = (%s - %s) / %s = %s  con %s gl", fmt(est), fmt(h0), fmt(ee), fmt(t_ep), gl),
    sprintf("Region de rechazo: %s;  p-valor = %s", region, fmt(p)),
    sprintf("IC %s%% para c'b: [%s ; %s]", 100 * (1 - alpha), fmt(ic[1]), fmt(ic[2]))
  )
  nueva_salida("contraste_lineal", "Prueba sobre una combinacion lineal", pasos,
               estimacion = est, ee = ee, t = t_ep, t_critico = crit, p_valor = p,
               ic = ic, gl = gl,
               conclusion = if (rechazo) "Decision: se rechaza H0." else "Decision: no se rechaza H0.")
}

#' Contraste de medias en un ANOVA
#'
#' Prueba \eqn{H_0: \sum c_i \mu_i = h_0} con
#' \eqn{Var = MSE \sum c_i^2 / n_i}.
#'
#' @param medias Medias de los niveles.
#' @param n Observaciones por nivel.
#' @param mse Cuadrado medio del error.
#' @param gl_error Grados de libertad del error.
#' @inheritParams contraste_lineal
#' @examples
#' # 100 compactos vs 50 subcompactos + 30 normales
#' a <- anova1_resumen(c(78, 64, 48), c(30, 20, 17), c(16, 25, 25))
#' contraste_medias(c(78, 64, 48), n = c(16, 25, 25), mse = a$mse,
#'                  gl_error = a$gl_error, c = c(-50, 100, -30),
#'                  alternativa = "mayor", alpha = 0.01)
#' @export
contraste_medias <- function(medias, n, mse, gl_error, c, h0 = 0,
                             alternativa = c("distinto", "mayor", "menor"),
                             alpha = 0.05) {
  n <- rep_len(n, length(medias))
  res <- contraste_lineal(medias, c, h0 = h0, vcov = diag(mse / n, length(n)),
                          gl = gl_error, alternativa = alternativa, alpha = alpha)
  res$pasos[3] <- sprintf("Var = MSE * sum c_i^2 / n_i = %s * (%s) = %s;  ee = %s",
                          fmt(mse), paste0(c, "^2/", n, collapse = " + "),
                          fmt(res$ee^2), fmt(res$ee))
  res$titulo <- "Contraste de medias"
  res
}
