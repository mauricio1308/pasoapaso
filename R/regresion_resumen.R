#' Prueba F parcial entre modelos anidados
#'
#' \eqn{F = [(SSE_R - SSE_C)/q] / [SSE_C / gl_C]}. Acepta la informacion en
#' la forma que la de el enunciado: SSE de ambos modelos, SSR de ambos (con
#' SST) o \eqn{R^2} de ambos.
#'
#' @param q Numero de restricciones (coeficientes que se quitan).
#' @param gl_error Grados de libertad del error del modelo completo (n - k - 1).
#' @param sse_r,sse_c SSE del modelo restringido y del completo.
#' @param ssr_r,ssr_c SSR del modelo restringido y del completo.
#' @param sst Suma de cuadrados total (necesaria con SSR).
#' @param r2_r,r2_c R cuadrado del restringido y del completo.
#' @param alpha Nivel de significancia.
#' @return Objeto de clase \code{c("f_parcial", "pasoapaso")}: una lista
#'   que se imprime con los pasos de la prueba, con los elementos
#'   \describe{
#'     \item{titulo, pasos, conclusion}{texto de la salida impresa;}
#'     \item{F}{el estadistico F parcial;}
#'     \item{F_critico}{el percentil \eqn{1 - \alpha} de la F con
#'       \code{q} y \code{gl_error} grados de libertad;}
#'     \item{p_valor}{el p-valor.}
#'   }
#' @examples
#' # Con SSR: modelo con X1..X5 (SSR = 700) vs sin X1 (SSR = 600)
#' f_parcial(q = 1, gl_error = 44, ssr_r = 600, ssr_c = 700, sst = 1000)
#' # Con R2
#' f_parcial(q = 2, gl_error = 36, r2_r = 0.78, r2_c = 720 / 850)
#' @export
f_parcial <- function(q, gl_error, sse_r = NULL, sse_c = NULL, ssr_r = NULL,
                      ssr_c = NULL, sst = NULL, r2_r = NULL, r2_c = NULL,
                      alpha = 0.05) {
  pasos <- character()
  if (!is.null(r2_r) && !is.null(r2_c)) {
    num <- (r2_c - r2_r) / q; den <- (1 - r2_c) / gl_error
    pasos <- c(pasos, "Formula" = "F = [(R2_C - R2_R) / q] / [(1 - R2_C) / gl]",
               "Reemplazando" = sprintf("F = [(%s - %s) / %s] / [(1 - %s) / %s]",
                                        fmt(r2_c), fmt(r2_r), q, fmt(r2_c), gl_error))
  } else {
    if (is.null(sse_r) || is.null(sse_c)) {
      if (is.null(ssr_r) || is.null(ssr_c) || is.null(sst))
        stop("Dar (sse_r, sse_c), (ssr_r, ssr_c, sst) o (r2_r, r2_c).")
      sse_r <- sst - ssr_r; sse_c <- sst - ssr_c
      pasos <- c(pasos,
                 "SSE restringido" = sprintf("= SST - SSR = %s - %s = %s", fmt(sst), fmt(ssr_r), fmt(sse_r)),
                 "SSE completo" = sprintf("= SST - SSR = %s - %s = %s", fmt(sst), fmt(ssr_c), fmt(sse_c)))
    }
    num <- (sse_r - sse_c) / q; den <- sse_c / gl_error
    pasos <- c(pasos, "Formula" = "F = [(SSE_R - SSE_C) / q] / [SSE_C / gl]",
               "Reemplazando" = sprintf("F = [(%s - %s) / %s] / [%s / %s]",
                                        fmt(sse_r), fmt(sse_c), q, fmt(sse_c), gl_error))
  }
  f <- num / den
  crit <- stats::qf(1 - alpha, q, gl_error)
  p <- stats::pf(f, q, gl_error, lower.tail = FALSE)
  pasos <- c("H0" = sprintf("los %d coeficientes que se quitan son 0 (el modelo restringido basta)", q),
             pasos,
             "Estadistico" = sprintf("F = %s / %s = %s      (gl = %s, %s)", fmt(num), fmt(den), fmt(f), q, gl_error),
             "Region de rechazo" = sprintf("F > %s", fmt(crit)),
             "p-valor" = fmt_p(p))
  nueva_salida("f_parcial", "Prueba F parcial (modelos anidados)", pasos,
               F = f, F_critico = crit, p_valor = p,
               conclusion = if (f > crit)
                 sprintf("Decision: se rechaza H0  (F = %s > %s): las variables quitadas si aportan.", fmt(f), fmt(crit))
               else sprintf("Decision: no se rechaza H0  (F = %s <= %s): se pueden quitar esas variables.", fmt(f), fmt(crit)))
}

#' R cuadrado ajustado
#'
#' @param n Numero de observaciones.
#' @param k Numero de variables explicativas (sin contar el intercepto).
#' @param r2 R cuadrado, o bien dar \code{sse} y \code{sst}.
#' @param sse,sst Sumas de cuadrados del error y total.
#' @param ssr Suma de cuadrados de la regresion (alternativa a \code{sse}).
#' @return R cuadrado ajustado (con el R cuadrado como atributo).
#' @examples
#' r2_ajustado(n = 50, k = 2, ssr = 500, sst = 1000)
#' @export
r2_ajustado <- function(n, k, r2 = NULL, sse = NULL, sst = NULL, ssr = NULL) {
  if (is.null(r2)) {
    if (is.null(sst)) stop("Falta 'sst'.")
    if (is.null(sse)) sse <- sst - ssr
    r2 <- 1 - sse / sst
  }
  adj <- 1 - (1 - r2) * (n - 1) / (n - k - 1)
  structure(adj, r2 = r2)
}

#' Minimos cuadrados a partir de matrices resumen
#'
#' Calcula \eqn{\hat\beta = (X^tX)^{-1} X^tY}, la tabla ANOVA de la regresion
#' y la matriz de varianzas y covarianzas \eqn{MSE (X^tX)^{-1}}.
#'
#' @param xtx Matriz \eqn{X^tX}. Alternativamente dar \code{xtx_inv}.
#' @param xty Vector \eqn{X^tY}.
#' @param n Numero de observaciones.
#' @param xtx_inv Matriz \eqn{(X^tX)^{-1}}.
#' @param sst,ssr,sse Sumas de cuadrados conocidas (al menos dos, o \code{yty}
#'   y \code{media_y}).
#' @param yty Suma de cuadrados no centrada \eqn{Y^tY}.
#' @param media_y Media de Y.
#' @param alpha Nivel de significancia.
#' @return Objeto de clase \code{c("ols_matrices", "pasoapaso")}: una lista
#'   que se imprime con los pasos del calculo, con los elementos
#'   \describe{
#'     \item{titulo, pasos}{texto de la salida impresa;}
#'     \item{tabla}{data frame con cada coeficiente, su estimacion, error
#'       estandar, estadistico t y p-valor;}
#'     \item{anova}{la tabla ANOVA de la regresion;}
#'     \item{coef}{vector de coeficientes estimados \eqn{\hat\beta};}
#'     \item{vcov}{matriz de varianzas y covarianzas \eqn{MSE (X^tX)^{-1}};}
#'     \item{mse, gl_error}{cuadrado medio y grados de libertad del error.}
#'   }
#' @examples
#' A <- simetrica(c(2, 0, 8, 0, 0, 2, 0, 0, -1, 2.5)) / 8
#' ols_matrices(xtx_inv = A, xty = c(2, 1, -20, -10), n = 40, ssr = 720, sst = 850)
#' @export
ols_matrices <- function(xtx = NULL, xty, n, xtx_inv = NULL, sst = NULL,
                         ssr = NULL, sse = NULL, yty = NULL, media_y = NULL,
                         alpha = 0.05) {
  if (is.null(xtx_inv)) xtx_inv <- solve(xtx)
  b <- drop(xtx_inv %*% xty)
  names(b) <- if (!is.null(rownames(xtx_inv))) rownames(xtx_inv) else paste0("b", seq_along(b) - 1)
  p <- length(b)
  pasos <- c("Coeficientes" = sprintf("b = (X'X)^-1 X'Y = (%s)", paste(fmt(b), collapse = ", ")))
  if (!is.null(yty) && !is.null(media_y)) {
    if (is.null(sst)) { sst <- yty - n * media_y^2; pasos <- c(pasos, "SS Total" = sprintf("= Y'Y - n ybar^2 = %s", fmt(sst))) }
    if (is.null(sse)) { sse <- yty - sum(b * xty); pasos <- c(pasos, "SS Error" = sprintf("= Y'Y - b'X'Y = %s", fmt(sse))) }
  }
  tab <- data.frame(fuente = c("Regresion", "Error", "Total"),
                    gl = c(p - 1, n - p, n - 1),
                    SC = c(if (is.null(ssr)) NA else ssr,
                           if (is.null(sse)) NA else sse,
                           if (is.null(sst)) NA else sst))
  an <- suppressWarnings(completar_anova(tab, alpha = alpha))
  mse <- an$mse
  V <- mse * xtx_inv
  coefs <- data.frame(coef = names(b), estimacion = b, ee = sqrt(diag(V)),
                      t = b / sqrt(diag(V)),
                      p_valor = 2 * stats::pt(-abs(b / sqrt(diag(V))), n - p))
  r2 <- an$tabla$SC[1] / an$tabla$SC[3]
  pasos <- c(pasos, an$pasos,
             "Var(b)" = sprintf("= MSE (X'X)^-1, con MSE = %s", fmt(mse)),
             "R2" = sprintf("= SSR / SST = %s / %s = %s", fmt(an$tabla$SC[1]), fmt(an$tabla$SC[3]), fmt(r2)),
             "R2 ajustado" = sprintf("= %s", fmt(r2_ajustado(n, p - 1, r2 = r2))))
  nueva_salida("ols_matrices", "Regresion desde X'X y X'Y", pasos,
               tabla = coefs, anova = an$tabla, coef = b, vcov = V, mse = mse,
               gl_error = n - p)
}

#' Extraer X'X y X'Y de un submodelo
#'
#' Si se conoce la matriz \eqn{X^tX} de un modelo con todas las variables
#' (incluida la columna de unos), las matrices de cualquier otra regresion
#' entre esas mismas variables son submatrices de ella. Ademas la respuesta
#' del nuevo modelo puede ser una de las X.
#'
#' @param xtx Matriz \eqn{X^tX} del modelo original (con nombres), puede
#'   pasarse solo el triangulo inferior a traves de \code{simetrica()}.
#' @param xty Vector \eqn{X^tY} del modelo original (opcional, con la Y original).
#' @param x Nombres de las variables explicativas del nuevo modelo (sin el intercepto).
#' @param y Nombre de la nueva respuesta: una columna de \code{xtx} o "Y".
#' @param intercepto Nombre de la columna de unos en \code{xtx}.
#' @return Lista con \code{xtx}, la matriz \eqn{X^tX} del nuevo modelo
#'   (intercepto y variables \code{x}, en ese orden), y \code{xty}, el
#'   vector \eqn{X^tY} con la nueva respuesta \code{y}.
#' @examples
#' nm <- c("1", "X1", "X2", "X3", "X4", "X5")
#' XtX <- simetrica(c(252, 5, 229, 2, -3, 61, -6, -14, -11, 67,
#'                    3, -5, -13, 7, 21, -7, -19, -3, 28, 5, 22), nm)
#' xtx_submodelo(XtX, x = c("X3", "X2", "X4"), y = "X5")
#' @export
xtx_submodelo <- function(xtx, x, y, xty = NULL, intercepto = "1") {
  cols <- c(intercepto, x)
  if (is.null(rownames(xtx))) stop("'xtx' necesita nombres de filas y columnas.")
  nueva_xtx <- xtx[cols, cols]
  nueva_xty <- if (y %in% colnames(xtx)) xtx[cols, y] else {
    if (is.null(xty)) stop("Para usar la Y original hay que dar 'xty'.")
    names(xty) <- rownames(xtx); xty[cols]
  }
  list(xtx = nueva_xtx, xty = nueva_xty)
}
