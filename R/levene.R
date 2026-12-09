#' Prueba de Levene / Brown-Forsythe mostrando los datos transformados
#'
#' Transforma cada dato en \eqn{z_{ij} = |y_{ij} - c_i|}, con \eqn{c_i} la
#' media (Levene) o la mediana (Brown-Forsythe) de su grupo, y hace un ANOVA
#' de un factor sobre los \eqn{z_{ij}}. El estadistico W es el F de ese ANOVA.
#' Da el mismo resultado que \code{car::leveneTest} pero muestra la tabla
#' transformada y las medias de los z.
#'
#' @param y Vector de respuestas.
#' @param grupo Factor (o vector) con el nivel de cada dato.
#' @param centro "media" (Levene) o "mediana" (Brown-Forsythe).
#' @param alpha Nivel de significancia.
#' @return Objeto de clase \code{c("levene_paso_a_paso", "pasoapaso")}:
#'   una lista que se imprime con los pasos de la prueba, con los elementos
#'   \describe{
#'     \item{titulo, pasos, conclusion}{texto de la salida impresa;}
#'     \item{datos}{data frame con el grupo, el dato \code{y}, el centro
#'       de su grupo y el dato transformado \code{z};}
#'     \item{medias_z}{vector con la media de los \code{z} de cada grupo;}
#'     \item{tabla}{la tabla ANOVA de un factor sobre los \code{z};}
#'     \item{W}{el estadistico de la prueba (el F de esa tabla).}
#'   }
#' @examples
#' y <- c(7, 2, 3, 6, 3, 6)
#' g <- rep(c("Nivel 1", "Nivel 2"), each = 3)
#' levene_paso_a_paso(y, g, "media")
#' levene_paso_a_paso(y, g, "mediana")
#' @export
levene_paso_a_paso <- function(y, grupo, centro = c("media", "mediana"), alpha = 0.05) {
  centro <- match.arg(centro)
  grupo <- as.factor(grupo)
  f <- if (centro == "media") mean else stats::median
  centros <- tapply(y, grupo, f)
  z <- abs(y - centros[as.character(grupo)])
  datos <- data.frame(grupo = grupo, y = y, centro = unname(centros[as.character(grupo)]), z = unname(z))
  medias_z <- tapply(z, grupo, mean)
  medias_z <- stats::setNames(as.vector(medias_z), names(medias_z))
  sd_z <- as.vector(tapply(z, grupo, stats::sd))
  n <- as.vector(table(grupo))
  an <- anova1_resumen(as.vector(medias_z), as.vector(sd_z), n, alpha = alpha)
  nombre <- if (centro == "media") "Levene" else "Brown-Forsythe"
  pasos <- c(
    "Centro por grupo" = sprintf("(%s): %s", centro,
                                 paste(names(centros), "=", fmt(centros), collapse = "; ")),
    "Transformacion" = "z_ij = |y_ij - centro_i|   (tabla completa en $datos)",
    "Medias de z" = paste(names(medias_z), "=", fmt(medias_z), collapse = "; "),
    "ANOVA de un factor sobre los z:",
    an$pasos
  )
  w <- an$tabla$F[1]
  nueva_salida("levene_paso_a_paso", sprintf("Prueba de %s", nombre), pasos,
               tabla = an$tabla, datos = datos, medias_z = medias_z, W = w,
               conclusion = sprintf(
                 "W = %s. %s", fmt(w),
                 if (an$tabla$p_valor[1] < alpha)
                   "Se rechaza H0: hay evidencia de varianzas distintas."
                 else "No se rechaza H0: no hay evidencia de varianzas distintas."))
}
