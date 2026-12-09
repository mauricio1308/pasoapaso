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
  nombres <- if (is.null(names(coef))) paste0("beta_", seq_along(coef) - 1) else
    paste0("beta_", sub("^b([0-9]+)$", "\\1", sub("^\\(Intercept\\)$|^_cons$", "0", names(coef))))
  est <- sum(c * coef)
  v <- drop(t(c) %*% as.matrix(vcov) %*% c)
  calc <- list(
    estimacion = sprintf("%s = %s", combinacion(c, paste0("(", fmt(coef), ")")), fmt(est)),
    varianza = sprintf("c' V c = %s", fmt(v)))
  prueba_t(est, v, h0, gl, alternativa, alpha,
           parametro = combinacion(c, nombres), calc = calc,
           titulo = "Prueba sobre una combinacion lineal de coeficientes")
}

#' Contraste de medias en un ANOVA
#'
#' Prueba \eqn{H_0: \sum c_i \mu_i = h_0} con
#' \eqn{Var = MSE \sum c_i^2 / n_i}.
#'
#' @param medias Medias de los niveles (si tienen nombres, se usan en la
#'   hipotesis).
#' @param n Observaciones por nivel.
#' @param mse Cuadrado medio del error.
#' @param gl_error Grados de libertad del error.
#' @inheritParams contraste_lineal
#' @return Objeto de clase \code{c("contraste_lineal", "pasoapaso")}: una
#'   lista que se imprime con los pasos de la prueba, con los elementos
#'   \describe{
#'     \item{titulo, pasos, conclusion}{texto de la salida impresa;}
#'     \item{estimacion}{la estimacion \eqn{\sum c_i \bar y_i} del contraste;}
#'     \item{ee}{su error estandar;}
#'     \item{t, t_critico, p_valor}{estadistico t, valor critico y p-valor;}
#'     \item{ic}{intervalo de confianza bilateral de nivel \code{1 - alpha};}
#'     \item{gl}{grados de libertad (los del error).}
#'   }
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
  alternativa <- match.arg(alternativa)
  k <- length(medias)
  n <- rep_len(n, k)
  if (length(c) != k) stop("'c' debe tener un coeficiente por media.")
  nombres <- paste0("mu_", if (is.null(names(medias))) seq_len(k) else names(medias))
  est <- sum(c * medias)
  suma <- sum(c^2 / n)
  v <- mse * suma
  usados <- c != 0
  terminos <- paste0(ifelse(c[usados] < 0, paste0("(", fmt(c[usados]), ")"), fmt(c[usados])),
                     "^2/", n[usados])
  calc <- list(
    estimacion = sprintf("%s = %s", combinacion(c, paste0("(", fmt(medias), ")")), fmt(est)),
    varianza = sprintf("MSE * sum c_i^2/n_i = %s * [%s] = %s * %s = %s",
                       fmt(mse), paste(terminos, collapse = " + "), fmt(mse), fmt(suma), fmt(v)))
  prueba_t(est, v, h0, gl_error, alternativa, alpha,
           parametro = combinacion(c, nombres), calc = calc,
           titulo = "Contraste de medias")
}

# Nucleo comun de las pruebas t sobre una combinacion lineal
prueba_t <- function(est, v, h0, gl, alternativa, alpha, parametro, calc, titulo) {
  ee <- sqrt(v)
  t_ep <- (est - h0) / ee
  if (alternativa == "distinto") {
    crit <- stats::qt(1 - alpha / 2, gl); p <- 2 * stats::pt(-abs(t_ep), gl)
    rechazo <- abs(t_ep) > crit
    region <- sprintf("|t| > %s", fmt(crit)); signo <- "!="
    comp <- sprintf("|t| = %s %s %s", fmt(abs(t_ep)), if (rechazo) ">" else "<=", fmt(crit))
  } else if (alternativa == "mayor") {
    crit <- stats::qt(1 - alpha, gl); p <- stats::pt(t_ep, gl, lower.tail = FALSE)
    rechazo <- t_ep > crit
    region <- sprintf("t > %s", fmt(crit)); signo <- ">"
    comp <- sprintf("t = %s %s %s", fmt(t_ep), if (rechazo) ">" else "<=", fmt(crit))
  } else {
    crit <- -stats::qt(1 - alpha, gl); p <- stats::pt(t_ep, gl)
    rechazo <- t_ep < crit
    region <- sprintf("t < %s", fmt(crit)); signo <- "<"
    comp <- sprintf("t = %s %s %s", fmt(t_ep), if (rechazo) "<" else ">=", fmt(crit))
  }
  ic <- est + c(-1, 1) * stats::qt(1 - alpha / 2, gl) * ee
  pasos <- c(
    "H0" = sprintf("%s = %s", parametro, fmt(h0)),
    "H1" = sprintf("%s %s %s      (alpha = %s)", parametro, signo, fmt(h0), fmt(alpha)),
    "Estimacion" = calc$estimacion,
    "Varianza" = calc$varianza,
    "Error estandar" = sprintf("sqrt(%s) = %s", fmt(v), fmt(ee)),
    "Estadistico" = sprintf("t = (%s - %s) / %s = %s      (gl = %s)",
                            fmt(est), fmt(h0), fmt(ee), fmt(t_ep), fmt(gl)),
    "Region de rechazo" = region,
    "p-valor" = fmt_p(p),
    "IC" = sprintf("%s%% bilateral: [%s ; %s]", fmt(100 * (1 - alpha)), fmt(ic[1]), fmt(ic[2]))
  )
  nueva_salida("contraste_lineal", titulo, pasos,
               estimacion = est, ee = ee, t = t_ep, t_critico = crit, p_valor = p,
               ic = ic, gl = gl,
               conclusion = sprintf("Decision: %s H0  (%s).",
                                    if (rechazo) "se rechaza" else "no se rechaza", comp))
}
