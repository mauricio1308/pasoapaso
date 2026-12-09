# Utilidades internas --------------------------------------------------------
#
# Los textos se escriben en ASCII dentro del codigo (requisito de CRAN) y se
# embellecen al imprimir con bonito(): tildes, letras griegas y simbolos
# matematicos cuando la consola usa UTF-8.

fmt1 <- function(v) {
  if (is.na(v)) return("NA")
  if (is.infinite(v)) return(if (v > 0) "Inf" else "-Inf")
  if (abs(v - round(v)) < 1e-9 * max(1, abs(v))) return(format(round(v), scientific = FALSE, trim = TRUE))
  if (abs(v) < 1e-3) return(format(signif(v, 3), scientific = TRUE, trim = TRUE))
  d <- max(2, min(4, 4 - floor(log10(abs(v)))))
  format(round(v, d), nsmall = 0, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
}

fmt <- function(x) vapply(x, fmt1, character(1), USE.NAMES = FALSE)

fmt_p <- function(p) {
  vapply(p, function(v) if (is.na(v)) "" else if (v < 1e-4) "< 0.0001" else
    formatC(v, digits = 4, format = "f"), character(1))
}

# Termino "a x" para escribir combinaciones lineales: -50 mu_1 + 100 mu_2 - 30 mu_3
combinacion <- function(c, nombres) {
  keep <- c != 0
  c <- c[keep]; nombres <- nombres[keep]
  if (!length(c)) return("0")
  sep <- ifelse(startsWith(nombres, "("), "", " ")
  coef_txt <- ifelse(abs(c) == 1 & !startsWith(nombres, "("), "", paste0(fmt(abs(c)), sep))
  terms <- paste0(coef_txt, nombres)
  signos <- ifelse(c < 0, "- ", "+ ")
  out <- paste(paste0(signos, terms), collapse = " ")
  out <- sub("^\\+ ", "", out)
  sub("^- ", "-", out)
}

usa_utf8 <- function() isTRUE(l10n_info()[["UTF-8"]])

bonito <- function(x) {
  if (!usa_utf8()) return(x)
  rep <- c(
    "\\bmu_([A-Za-z0-9]+)" = "\u03bc\\1",
    "\\bbeta_([A-Za-z0-9().:]+)" = "\u03b2\\1",
    "\\bmu\\b" = "\u03bc",
    "\\balpha\\b" = "\u03b1",
    "\\bsum " = "\u03a3 ",
    "\\^2" = "\u00b2",
    "sqrt\\(" = "\u221a(",
    " \\* " = " \u00d7 ",
    "!=" = "\u2260", "<=" = "\u2264", ">=" = "\u2265",
    "\\bR2\\b" = "R\u00b2", "\\bR2_" = "R\u00b2_",
    "\\bTransformacion\\b" = "Transformaci\u00f3n", "\\bFormula\\b" = "F\u00f3rmula",
    "\\bsi aportan\\b" = "s\u00ed aportan",
    "\\bRegion\\b" = "Regi\u00f3n", "\\bDecision\\b" = "Decisi\u00f3n",
    "\\bHipotesis\\b" = "Hip\u00f3tesis", "\\bEstimacion\\b" = "Estimaci\u00f3n",
    "\\bestandar\\b" = "est\u00e1ndar", "\\bcritico\\b" = "cr\u00edtico",
    "\\bcrit\\." = "cr\u00edt.",
    "\\bcombinacion\\b" = "combinaci\u00f3n", "\\bRegresion\\b" = "Regresi\u00f3n",
    "\\binteraccion\\b" = "interacci\u00f3n", "\\bComparacion\\b" = "Comparaci\u00f3n",
    "\\bcategoria\\b" = "categor\u00eda", "\\bvariacion\\b" = "variaci\u00f3n",
    "\\btransformacion\\b" = "transformaci\u00f3n", "\\bpendiente\\b" = "pendiente",
    "\\bdesviacion\\b" = "desviaci\u00f3n", "\\bunica\\b" = "\u00fanica",
    "\\bEstadistico\\b" = "Estad\u00edstico", "\\binformacion\\b" = "informaci\u00f3n",
    "\\bSi\\?" = "S\u00ed", "\\bDiferentes\\?" = "\u00bfDiferentes?",
    "\\bInterpretacion\\b" = "Interpretaci\u00f3n", "\\bdummies\\b" = "dummies"
  )
  for (i in seq_along(rep)) x <- gsub(names(rep)[i], rep[[i]], x, perl = TRUE)
  x
}

linea <- function(titulo, ancho = 64) {
  r <- if (usa_utf8()) "\u2500" else "-"
  cab <- paste0(r, r, " ", titulo, " ")
  paste0(cab, strrep(r, max(3, ancho - nchar(cab))))
}

nueva_salida <- function(.clase, .titulo, .pasos, ...) {
  structure(list(titulo = .titulo, pasos = .pasos, ...), class = c(.clase, "pasoapaso"))
}

# Imprime pasos con nombre como "etiqueta   texto" alineado; sin nombre, como
# linea de seccion.
imprimir_pasos <- function(pasos) {
  if (!length(pasos)) return(invisible())
  etiquetas <- names(pasos)
  if (is.null(etiquetas)) etiquetas <- rep("", length(pasos))
  etiquetas <- bonito(etiquetas)
  ancho <- max(0, nchar(etiquetas))
  for (i in seq_along(pasos)) {
    texto <- bonito(pasos[[i]])
    if (etiquetas[i] == "") cat("  ", texto, "\n", sep = "")
    else cat("  ", formatC(etiquetas[i], width = -ancho), "   ", texto, "\n", sep = "")
  }
}

encabezados <- c(
  fuente = "Fuente", gl = "gl", SC = "SS", MC = "MS", F = "F", p_valor = "p-valor",
  F_critico = "F crit.", decision = "Decision", comparacion = "Comparacion",
  diferencia = "Diferencia", ee = "Error est.", Q = "Q", Q_critico = "Q crit.",
  diferentes = "Diferentes?", coef = "Coeficiente", estimacion = "Estimacion",
  t = "t", grupo = "Grupo", y = "y", centro = "Centro", z = "z"
)

formatear_tabla <- function(tab) {
  out <- lapply(names(tab), function(nm) {
    col <- tab[[nm]]
    if (nm == "p_valor") fmt_p(col)
    else if (is.logical(col)) ifelse(col, "Si?", "No")
    else if (is.numeric(col)) ifelse(is.na(col), "", fmt(col))
    else as.character(col)
  })
  out <- as.data.frame(out, stringsAsFactors = FALSE, optional = TRUE)
  nm <- ifelse(names(tab) %in% names(encabezados), encabezados[names(tab)], names(tab))
  names(out) <- bonito(nm)
  out[] <- lapply(out, bonito)
  out
}

#' @export
print.pasoapaso <- function(x, ...) {
  cat(bonito(linea(x$titulo)), "\n", sep = "")
  imprimir_pasos(x$pasos)
  if (!is.null(x$tabla)) {
    cat("\n")
    print(formatear_tabla(x$tabla), row.names = FALSE, right = TRUE)
  }
  if (!is.null(x$conclusion)) cat("\n", bonito(x$conclusion), "\n", sep = "")
  invisible(x)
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
