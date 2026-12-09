#' Cambiar la categoria de referencia de variables dummy
#'
#' Reexpresa los coeficientes de un modelo con una variable categorica
#' codificada con dummies (una categoria de referencia en el intercepto) para
#' otra categoria de referencia, o para el modelo sin intercepto con una dummy
#' por categoria (modelo de medias de celda). Si el modelo tiene una pendiente
#' que cambia por categoria (interacciones dummy por X), tambien las reexpresa.
#'
#' Se usa que el intercepto de la categoria \eqn{l} es
#' \eqn{\alpha_l = \beta_0 + \beta_{l}} (con \eqn{\beta_{ref} = 0}) y, si hay
#' interacciones, la pendiente de la categoria \eqn{l} es
#' \eqn{\gamma_l = \beta_X + \beta_{X:l}}. Como los coeficientes nuevos son
#' combinaciones lineales \eqn{T\beta} de los viejos, su matriz de varianzas y
#' covarianzas es \eqn{T V T^t}.
#'
#' @param coef Vector de coeficientes con nombres, o un objeto \code{lm}.
#' @param dummies Vector con nombres: los nombres son las categorias y los
#'   valores los nombres de sus coeficientes en \code{coef}, p. ej.
#'   \code{c(Youtube = "Y", Twitter = "T")}.
#' @param referencia Nombre de la categoria de referencia actual.
#' @param nueva Nombre de la nueva categoria de referencia. Si es \code{NULL},
#'   se devuelve el modelo sin intercepto (una dummy por categoria).
#' @param vcov Matriz de varianzas y covarianzas de \code{coef} (opcional).
#' @param intercepto Nombre del intercepto en \code{coef}.
#' @param pendiente Nombre del coeficiente de la variable continua cuya
#'   pendiente cambia por categoria (opcional).
#' @param interacciones Vector con nombres (categorias) de los coeficientes de
#'   interaccion de \code{pendiente} con cada dummy (opcional).
#' @return Objeto con la tabla de coeficientes nuevos, \code{coef},
#'   \code{vcov} (si se dio) y la matriz de transformacion \code{T}.
#' @examples
#' # Ventas por medio: Facebook es la referencia
#' b <- c(`(Intercept)` = 57.286, Y = 4.619, T = 18.857)
#' V <- matrix(c(3.892151, -3.892151, -3.892151,
#'               -3.892151, 7.784302, 3.892151,
#'               -3.892151, 3.892151, 7.784302), 3)
#' dimnames(V) <- list(names(b), names(b))
#' d <- c(Youtube = "Y", Twitter = "T")
#' cambiar_referencia(b, d, referencia = "Facebook", nueva = "Youtube", vcov = V)
#' cambiar_referencia(b, d, referencia = "Facebook", nueva = NULL)
#'
#' # Pendientes por tipo de avion (C900 es la referencia)
#' b2 <- c(`(Intercept)` = -0.023, X1 = 0.08, X2 = 4.41, X3 = 3.32,
#'         `X1:X2` = 0.021, `X1:X3` = -0.0012)
#' cambiar_referencia(b2, c(M320 = "X2", M380 = "X3"), referencia = "C900",
#'                    nueva = "M320", pendiente = "X1",
#'                    interacciones = c(M320 = "X1:X2", M380 = "X1:X3"))
#' @export
cambiar_referencia <- function(coef, dummies, referencia, nueva = NULL, vcov = NULL,
                               intercepto = "(Intercept)", pendiente = NULL,
                               interacciones = NULL) {
  if (inherits(coef, "lm")) {
    if (is.null(vcov)) vcov <- stats::vcov(coef)
    coef <- stats::coef(coef)
  }
  if (is.null(names(coef))) stop("'coef' necesita nombres.")
  if (is.null(names(dummies))) stop("'dummies' necesita nombres (las categorias).")
  falta <- setdiff(c(intercepto, dummies, pendiente, interacciones), names(coef))
  if (length(falta)) stop("No estan en 'coef': ", paste(falta, collapse = ", "))
  niveles <- c(referencia, names(dummies))
  if (!is.null(nueva) && !nueva %in% niveles) stop("'nueva' debe ser una de: ", paste(niveles, collapse = ", "))
  if (xor(is.null(pendiente), is.null(interacciones)))
    stop("Para pendientes por categoria hay que dar 'pendiente' e 'interacciones'.")

  p <- length(coef)
  fila <- function(nombres) { r <- stats::setNames(numeric(p), names(coef)); r[nombres] <- 1; r }
  # Intercepto (y pendiente) de cada categoria como combinacion de los coeficientes viejos
  alfa <- t(vapply(niveles, function(l)
    fila(c(intercepto, if (l != referencia) dummies[[l]])), numeric(p)))
  gama <- if (!is.null(pendiente)) t(vapply(niveles, function(l)
    fila(c(pendiente, if (l != referencia) interacciones[[l]])), numeric(p)))

  pasos <- c(
    sprintf("Intercepto de cada categoria: %s",
            paste(sprintf("%s = %s", niveles,
                          fmt(drop(alfa %*% coef))), collapse = "; ")))
  if (!is.null(gama))
    pasos <- c(pasos, sprintf("Pendiente de %s en cada categoria: %s", pendiente,
                              paste(sprintf("%s = %s", niveles, fmt(drop(gama %*% coef))),
                                    collapse = "; ")))

  otros <- setdiff(names(coef), c(intercepto, dummies, pendiente, interacciones))
  identidad <- if (length(otros)) t(vapply(otros, fila, numeric(p))) else NULL
  if (is.null(nueva)) {
    Tm <- rbind(alfa, if (!is.null(gama)) `rownames<-`(gama, paste0(pendiente, ":", niveles)))
    pasos <- c(pasos, "Modelo sin intercepto: cada dummy toma el intercepto de su categoria",
               if (!is.null(gama)) "y cada interaccion toma la pendiente de su categoria")
  } else {
    resto <- setdiff(niveles, nueva)
    dif <- alfa[resto, , drop = FALSE] - matrix(alfa[nueva, ], length(resto), p, byrow = TRUE)
    Tm <- rbind(`rownames<-`(alfa[nueva, , drop = FALSE], intercepto), dif)
    pasos <- c(pasos, sprintf(
      "Nueva referencia %s: intercepto = %s; cada dummy = intercepto de su categoria - %s",
      nueva, fmt(sum(alfa[nueva, ] * coef)), fmt(sum(alfa[nueva, ] * coef))))
    if (!is.null(gama)) {
      difg <- gama[resto, , drop = FALSE] - matrix(gama[nueva, ], length(resto), p, byrow = TRUE)
      Tm <- rbind(Tm, `rownames<-`(gama[nueva, , drop = FALSE], pendiente),
                  `rownames<-`(difg, paste0(pendiente, ":", resto)))
      pasos <- c(pasos, sprintf("Pendiente base = pendiente de %s; cada interaccion = su pendiente - esa",
                                nueva))
    }
  }
  Tm <- rbind(Tm, identidad)
  b_nuevo <- drop(Tm %*% coef)
  tabla <- data.frame(coef = names(b_nuevo), estimacion = unname(b_nuevo))
  V_nuevo <- NULL
  if (!is.null(vcov)) {
    vcov <- as.matrix(vcov)[names(coef), names(coef)]
    V_nuevo <- Tm %*% vcov %*% t(Tm)
    tabla$ee <- sqrt(diag(V_nuevo))
    pasos <- c(pasos, "V(b nuevo) = T V T'")
  }
  titulo <- if (is.null(nueva)) "Modelo sin intercepto (una dummy por categoria)" else
    sprintf("Coeficientes con %s como referencia", nueva)
  nueva_salida("cambiar_referencia", titulo, pasos, tabla = tabla,
               coef = b_nuevo, vcov = V_nuevo, T = Tm)
}

#' ANOVA de una variable transformada linealmente
#'
#' Si \eqn{Y = aX + b}, las sumas y cuadrados medios de la tabla ANOVA de Y son
#' los de X multiplicados por \eqn{a^2}; los grados de libertad, los F y los
#' p-valores no cambian (por eso un cambio de unidades no altera la conclusion).
#' Las medias se transforman como \eqn{a\bar x + b} y las desviaciones como
#' \eqn{|a| s}.
#'
#' @param tabla Tabla ANOVA de X: un \code{data.frame} como el de
#'   \code{completar_anova()} (puede tener huecos) o el resultado de esa funcion.
#' @param a,b Coeficientes de la transformacion \eqn{Y = aX + b}.
#' @param medias,sd Medias y desviaciones de X por nivel (opcionales).
#' @param ... Argumentos para \code{completar_anova()} (p. ej. \code{N}).
#' @return Resultado de \code{completar_anova()} para Y, con las medias y
#'   desviaciones transformadas si se dieron.
#' @examples
#' # Temperatura en Celsius -> Fahrenheit
#' x <- data.frame(fuente = c("Altura", "Error", "Total"), gl = c(2, 15, 17),
#'                 SC = c(80.56, 36.4, 116.96))
#' transformar_anova(x, a = 9 / 5, b = 32)
#' @export
transformar_anova <- function(tabla, a, b = 0, medias = NULL, sd = NULL, ...) {
  if (inherits(tabla, "completar_anova")) tabla <- tabla$tabla_completa
  tabla <- as.data.frame(tabla)
  keep <- intersect(c("fuente", "gl", "SC", "MC", "F"), names(tabla))
  tabla <- tabla[, keep]
  for (col in intersect(c("SC", "MC"), names(tabla))) tabla[[col]] <- a^2 * tabla[[col]]
  res <- completar_anova(tabla, ...)
  res$pasos <- c(sprintf(
    "Y = %s X + %s  =>  SC_Y = a^2 SC_X = %s SC_X (igual para MC); gl, F y p-valores no cambian",
    fmt(a), fmt(b), fmt(a^2)), res$pasos)
  if (!is.null(medias)) {
    res$medias <- a * medias + b
    res$pasos <- c(res$pasos, sprintf("Medias de Y = a*media_X + b = (%s)",
                                      paste(fmt(res$medias), collapse = ", ")))
  }
  if (!is.null(sd)) {
    res$sd <- abs(a) * sd
    res$pasos <- c(res$pasos, sprintf("Desviaciones de Y = |a|*s_X = (%s)",
                                      paste(fmt(res$sd), collapse = ", ")))
  }
  res$titulo <- "ANOVA de la variable transformada"
  res
}
