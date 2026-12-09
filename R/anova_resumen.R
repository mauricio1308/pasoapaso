#' Suma de cuadrados entre grupos a partir de medias
#'
#' \eqn{SS = \sum_i n_i (\bar y_i - \bar y)^2}. Sirve para cualquier factor
#' (o bloque) cuando se conocen las medias marginales de sus niveles.
#'
#' @param medias Medias de los niveles.
#' @param n Observaciones por nivel (un numero si es balanceado).
#' @param media_global Media global; por defecto la media ponderada.
#' @return La suma de cuadrados (numero), con el detalle como atributo
#'   \code{"pasos"}.
#' @examples
#' # Factor A con 3 niveles, 24 datos por nivel
#' ss_entre(c(40, 60, 65), n = 24)
#' @export
ss_entre <- function(medias, n, media_global = NULL) {
  n <- rep_len(n, length(medias))
  if (is.null(media_global)) media_global <- sum(n * medias) / sum(n)
  ss <- sum(n * (medias - media_global)^2)
  attr(ss, "pasos") <- sprintf(
    "SS = sum n_i (media_i - %s)^2 = %s", fmt(media_global),
    paste0(n, "*(", fmt(medias), " - ", fmt(media_global), ")^2", collapse = " + ")
  )
  ss
}

#' ANOVA de un factor a partir de medias, desviaciones y tamanos
#'
#' @param medias Medias muestrales por nivel.
#' @param sd Desviaciones estandar muestrales por nivel.
#' @param n Tamanos de muestra por nivel.
#' @param alpha Nivel de significancia.
#' @param nombres Nombres de los niveles (opcional).
#' @return Objeto con la tabla ANOVA, los pasos y \code{mse}, \code{gl_error}.
#' @examples
#' # Tiempo de entrega: subcompacto, compacto, normal
#' anova1_resumen(c(78, 64, 48), sd = c(30, 20, 17), n = c(16, 25, 25))
#' @export
anova1_resumen <- function(medias, sd, n, alpha = 0.05, nombres = NULL) {
  k <- length(medias)
  n <- rep_len(n, k); sd <- rep_len(sd, k)
  N <- sum(n)
  media_global <- sum(n * medias) / N
  ssa <- ss_entre(medias, n, media_global)
  sse <- sum((n - 1) * sd^2)
  pasos <- c(
    sprintf("Media global = sum(n_i * media_i) / N = %s", fmt(media_global)),
    attr(ssa, "pasos"), sprintf("SS_factor = %s", fmt(ssa)),
    sprintf("SSE = sum (n_i - 1) s_i^2 = %s = %s",
            paste0(n - 1, "*", fmt(sd), "^2", collapse = " + "), fmt(sse))
  )
  tabla <- data.frame(fuente = c("Factor", "Error", "Total"),
                      gl = c(k - 1, N - k, N - 1),
                      SC = c(ssa, sse, ssa + sse))
  res <- completar_anova(tabla, alpha = alpha)
  res$pasos <- c(pasos, res$pasos)
  res$titulo <- "ANOVA de un factor desde medias y desviaciones"
  res$medias <- stats::setNames(medias, nombres)
  res$n <- n
  res
}

#' ANOVA de dos factores con interaccion a partir de medias por celda
#'
#' Requiere un diseno balanceado (mismo numero de replicas por celda).
#'
#' @param medias Matriz de medias por celda (filas: factor A, columnas: factor B).
#' @param sd Matriz de desviaciones estandar por celda.
#' @param r Replicas por celda.
#' @param alpha Nivel de significancia.
#' @param nombres Nombres de los factores, por defecto \code{c("A", "B")}.
#' @return Objeto con la tabla ANOVA y los pasos.
#' @examples
#' medias <- rbind(c(39.5, 46, 63, 60), c(43.5, 56.5, 69.5, 72.5),
#'                 c(45.5, 58, 68.5, 67))
#' sds <- rbind(c(2.12, 1.41, 8.48, 1.41), c(0.71, 0.71, 0.71, 0.71),
#'              c(2.12, 2.83, 2.12, 8.49))
#' anova2_resumen(medias, sds, r = 2, nombres = c("Temperatura", "Catalizador"))
#' @export
anova2_resumen <- function(medias, sd, r, alpha = 0.05, nombres = c("A", "B")) {
  medias <- as.matrix(medias); sd <- as.matrix(sd)
  a <- nrow(medias); b <- ncol(medias); N <- a * b * r
  mg <- mean(medias)
  ma <- rowMeans(medias); mb <- colMeans(medias)
  ssa <- ss_entre(ma, b * r, mg)
  ssb <- ss_entre(mb, a * r, mg)
  ss_celdas <- ss_entre(as.vector(medias), r, mg)
  ssab <- ss_celdas - ssa - ssb
  sse <- (r - 1) * sum(sd^2)
  pasos <- c(
    sprintf("Media global = %s; medias de %s = (%s); medias de %s = (%s)",
            fmt(mg), nombres[1], paste(fmt(ma), collapse = ", "),
            nombres[2], paste(fmt(mb), collapse = ", ")),
    sprintf("SS_%s = b*r * sum (media_i. - media..)^2 = %s", nombres[1], fmt(ssa)),
    sprintf("SS_%s = a*r * sum (media_.j - media..)^2 = %s", nombres[2], fmt(ssb)),
    sprintf("SS_celdas = r * sum (media_ij - media..)^2 = %s", fmt(ss_celdas)),
    sprintf("SS_%s:%s = SS_celdas - SS_%s - SS_%s = %s",
            nombres[1], nombres[2], nombres[1], nombres[2], fmt(ssab)),
    sprintf("SSE = (r - 1) * sum s_ij^2 = %s", fmt(sse))
  )
  tabla <- data.frame(
    fuente = c(nombres, paste(nombres, collapse = ":"), "Error", "Total"),
    gl = c(a - 1, b - 1, (a - 1) * (b - 1), a * b * (r - 1), N - 1),
    SC = c(ssa, ssb, ssab, sse, ssa + ssb + ssab + sse)
  )
  res <- completar_anova(tabla, alpha = alpha)
  res$pasos <- c(pasos, res$pasos)
  res$titulo <- "ANOVA de dos factores con interaccion desde medias por celda"
  res
}

#' Prueba de Tukey a partir de medias
#'
#' Calcula \eqn{Q = |\bar y_i - \bar y_j| / \sqrt{(MSE/2)(1/n_i + 1/n_j)}}
#' (Tukey-Kramer; con n iguales es \eqn{|\bar y_i - \bar y_j| / \sqrt{MSE/n}}).
#'
#' @param medias Medias de los niveles (con nombres, idealmente).
#' @param n Observaciones por media.
#' @param mse Cuadrado medio del error.
#' @param gl_error Grados de libertad del error.
#' @param alpha Nivel de significancia.
#' @return Objeto con la tabla de comparaciones.
#' @examples
#' tukey_resumen(c(Financiero = 1156, Alimentos = 1374, Manufacturero = 1187),
#'               n = 6, mse = 29266 / 12, gl_error = 12)
#' @export
tukey_resumen <- function(medias, n, mse, gl_error, alpha = 0.05) {
  k <- length(medias)
  if (is.null(names(medias))) names(medias) <- seq_len(k)
  n <- rep_len(n, k)
  q_crit <- stats::qtukey(1 - alpha, k, gl_error)
  pares <- utils::combn(k, 2)
  tabla <- do.call(rbind, lapply(seq_len(ncol(pares)), function(j) {
    i1 <- pares[1, j]; i2 <- pares[2, j]
    dif <- medias[i1] - medias[i2]
    ee <- sqrt(mse / 2 * (1 / n[i1] + 1 / n[i2]))
    q <- abs(dif) / ee
    data.frame(comparacion = paste(names(medias)[i1], "vs", names(medias)[i2]),
               diferencia = unname(dif), ee = ee, Q = unname(q),
               Q_critico = q_crit,
               p_valor = stats::ptukey(q, k, gl_error, lower.tail = FALSE),
               diferentes = q > q_crit)
  }))
  pasos <- c(
    sprintf("Q critico = q(1 - %s; k = %d, gl = %s) = %s", alpha, k, gl_error, fmt(q_crit)),
    "Q = |media_i - media_j| / sqrt(MSE/2 * (1/n_i + 1/n_j)); se rechaza H0: mu_i = mu_j si Q > Q critico"
  )
  nueva_salida("tukey_resumen", "Comparaciones de Tukey desde medias", pasos, tabla = tabla)
}
