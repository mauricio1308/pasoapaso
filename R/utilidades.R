# Utilidades internas --------------------------------------------------------

fmt <- function(x, d = 4) {
  vapply(x, function(v) if (is.na(v)) "NA" else
    format(round(v, d), scientific = abs(v) < 1e-4 && v != 0, trim = TRUE, drop0trailing = TRUE),
    character(1))
}

nueva_salida <- function(.clase, .titulo, .pasos, ...) {
  structure(list(titulo = .titulo, pasos = .pasos, ...), class = c(.clase, "pasoapaso"))
}

#' @export
print.pasoapaso <- function(x, ...) {
  cat("==", x$titulo, "==\n\n")
  if (length(x$pasos)) {
    cat("Pasos:\n")
    cat(paste0("  ", seq_along(x$pasos), ". ", x$pasos), sep = "\n")
    cat("\n")
  }
  if (!is.null(x$tabla)) {
    print(redondear_tabla(x$tabla), row.names = FALSE)
    cat("\n")
  }
  if (!is.null(x$conclusion)) cat(x$conclusion, "\n")
  invisible(x)
}

redondear_tabla <- function(tab, d = 4) {
  tab[] <- lapply(tab, function(col) if (is.numeric(col)) round(col, d) else col)
  tab
}

#' Completar una matriz simetrica dada solo por su triangulo inferior
#'
#' En los ejercicios es comun recibir \eqn{(X^tX)^{-1}} o la matriz de
#' varianzas y covarianzas escrita como triangulo inferior. Esta funcion
#' copia el triangulo inferior en el superior.
#'
#' @param valores Vector con las entradas del triangulo inferior por filas
#'   (fila 1: 1 valor, fila 2: 2 valores, ...), o una matriz cuadrada con
#'   ceros/NA arriba de la diagonal.
#' @param nombres Nombres opcionales para filas y columnas.
#' @return Matriz simetrica.
#' @examples
#' # (XtX)^-1 = 1/8 * [2; 0 8; 0 0 2; 0 0 -1 2.5]
#' simetrica(c(2, 0, 8, 0, 0, 2, 0, 0, -1, 2.5)) / 8
#' @export
simetrica <- function(valores, nombres = NULL) {
  if (is.matrix(valores)) {
    m <- valores
    m[is.na(m)] <- 0
    m[upper.tri(m)] <- t(m)[upper.tri(m)]
  } else {
    p <- (sqrt(8 * length(valores) + 1) - 1) / 2
    if (p != round(p)) stop("La longitud no corresponde a un triangulo inferior.")
    m <- matrix(0, p, p)
    m[upper.tri(m, diag = TRUE)] <- valores   # por columnas del superior = por filas del inferior
    m <- t(m)
    m[upper.tri(m)] <- t(m)[upper.tri(m)]
  }
  if (!is.null(nombres)) dimnames(m) <- list(nombres, nombres)
  m
}
