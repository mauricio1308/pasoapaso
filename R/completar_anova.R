#' Completar una tabla ANOVA con informacion incompleta
#'
#' Recibe una tabla ANOVA con huecos (\code{NA}) y la completa propagando las
#' identidades que la definen, como se hace a mano en los ejercicios
#' "tipo sudoku":
#' \itemize{
#'   \item \eqn{SC = MC \cdot gl}, \eqn{MC = SC / gl}, \eqn{gl = SC / MC} en cada fila;
#'   \item \eqn{F = MC / MSE} (y por tanto \eqn{MC = F \cdot MSE}, \eqn{MSE = MC / F});
#'   \item \eqn{SC_{Total} = \sum SC} y \eqn{gl_{Total} = \sum gl}, de donde se
#'         despeja la unica fila desconocida;
#'   \item \eqn{gl_{Total} = N - 1}.
#' }
#' Repite hasta que no se pueda deducir nada mas y deja registrado cada paso.
#'
#' @param tabla \code{data.frame} con una columna \code{fuente} y cualquiera de
#'   las columnas \code{gl}, \code{SC}, \code{MC}, \code{F} (las que falten se
#'   crean). Debe tener una fila de error ("Error", "Residual" o "Residuales")
#'   y puede tener una fila "Total".
#' @param N Numero total de observaciones (opcional).
#' @param agrupar Nombres de fuentes no significativas que se pasan al error
#'   (se suman sus SC y gl al error y se recalculan los F).
#' @param alpha Nivel de significancia para la columna de decision.
#' @return Objeto de clase \code{completar_anova} con \code{tabla} (final),
#'   \code{tabla_completa} (antes de agrupar), \code{pasos}, \code{mse},
#'   \code{gl_error}.
#' @examples
#' # ANOVA de 3 factores con huecos (ejercicio de detergentes)
#' tab <- data.frame(
#'   fuente = c("marca", "tipo", "temperatura", "marca:tipo", "marca:temperatura",
#'              "tipo:temperatura", "marca:tipo:temperatura", "Residual", "Total"),
#'   SC = c(833.72, 1906.77, 160.44, 200.72, 187.05, NA, NA, 172, 3484.88),
#'   gl = c(2, 1, 1, 2, 2, 1, 2, 24, NA),
#'   MC = c(NA, NA, NA, NA, NA, NA, 7.58, NA, NA))
#' completar_anova(tab, N = 36)
#'
#' # Pasar al error las fuentes no significativas
#' tab2 <- data.frame(fuente = c("A", "B", "C", "B:C", "Error", "Total"),
#'                    gl = c(2, 2, 1, 2, NA, NA),
#'                    SC = c(ss_entre(c(40, 60, 65), 24), 10, 20, 30, NA, 9000))
#' completar_anova(tab2, N = 72, agrupar = c("B", "C", "B:C"))
#' @export
completar_anova <- function(tabla, N = NULL, agrupar = NULL, alpha = 0.05) {
  tabla <- as.data.frame(tabla, stringsAsFactors = FALSE)
  if (!"fuente" %in% names(tabla)) stop("La tabla necesita una columna 'fuente'.")
  for (col in c("gl", "SC", "MC", "F")) if (!col %in% names(tabla)) tabla[[col]] <- NA_real_
  tabla <- tabla[, c("fuente", "gl", "SC", "MC", "F")]
  tabla$fuente <- as.character(tabla$fuente)
  tabla[, 2:5] <- lapply(tabla[, 2:5], as.numeric)

  err <- which(tolower(tabla$fuente) %in% c("error", "residual", "residuales", "residuos"))
  if (length(err) != 1) stop("Debe haber exactamente una fila de error.")
  tot <- which(tolower(tabla$fuente) == "total")
  if (!length(tot)) {
    tabla <- rbind(tabla, data.frame(fuente = "Total", gl = NA, SC = NA, MC = NA, F = NA))
    tot <- nrow(tabla)
  }
  efectos <- setdiff(seq_len(nrow(tabla)), c(err, tot))
  componentes <- setdiff(seq_len(nrow(tabla)), tot)

  pasos <- character()
  fijar <- function(i, col, valor, como) {
    tabla[i, col] <<- valor
    pasos <<- c(pasos, sprintf("%s[%s] = %s = %s", col, tabla$fuente[i], como, fmt(valor)))
    TRUE
  }
  conocido <- function(i, col) !is.na(tabla[i, col])

  if (!is.null(N) && !conocido(tot, "gl")) fijar(tot, "gl", N - 1, sprintf("N - 1 = %s - 1", N))

  for (iter in 1:100) {
    cambio <- FALSE
    for (i in seq_len(nrow(tabla))) {
      gl <- tabla$gl[i]; sc <- tabla$SC[i]; mc <- tabla$MC[i]
      if (is.na(sc) && !is.na(mc) && !is.na(gl))
        cambio <- fijar(i, "SC", mc * gl, sprintf("MC * gl = %s * %s", fmt(mc), fmt(gl)))
      else if (is.na(mc) && !is.na(sc) && !is.na(gl) && gl > 0)
        cambio <- fijar(i, "MC", sc / gl, sprintf("SC / gl = %s / %s", fmt(sc), fmt(gl)))
      else if (is.na(gl) && !is.na(sc) && !is.na(mc) && mc > 0)
        cambio <- fijar(i, "gl", round(sc / mc), sprintf("SC / MC = %s / %s", fmt(sc), fmt(mc)))
    }
    mse <- tabla$MC[err]
    for (i in efectos) {
      mc <- tabla$MC[i]; f <- tabla$F[i]
      if (is.na(f) && !is.na(mc) && !is.na(mse))
        cambio <- fijar(i, "F", mc / mse, sprintf("MC / MSE = %s / %s", fmt(mc), fmt(mse)))
      else if (is.na(mc) && !is.na(f) && !is.na(mse))
        cambio <- fijar(i, "MC", f * mse, sprintf("F * MSE = %s * %s", fmt(f), fmt(mse)))
      else if (is.na(mse) && !is.na(mc) && !is.na(f)) {
        cambio <- fijar(err, "MC", mc / f, sprintf("MC[%s] / F[%s] = %s / %s",
                                                   tabla$fuente[i], tabla$fuente[i], fmt(mc), fmt(f)))
        mse <- tabla$MC[err]
      }
    }
    for (col in c("gl", "SC")) {
      faltan <- componentes[is.na(tabla[componentes, col])]
      if (length(faltan) == 0 && !conocido(tot, col)) {
        cambio <- fijar(tot, col, sum(tabla[componentes, col]), "suma de las fuentes")
      } else if (length(faltan) == 1 && conocido(tot, col)) {
        otros <- setdiff(componentes, faltan)
        cambio <- fijar(faltan, col, tabla[tot, col] - sum(tabla[otros, col]),
                        sprintf("Total - resto = %s - %s", fmt(tabla[tot, col]),
                                fmt(sum(tabla[otros, col]))))
      }
    }
    if (is.null(N) && conocido(tot, "gl")) N <- tabla$gl[tot] + 1
    if (!cambio) break
  }

  faltantes <- sum(is.na(tabla[c(efectos, err), c("gl", "SC", "MC")])) +
    sum(is.na(tabla$F[efectos]))
  if (faltantes > 0)
    warning("No hay informacion suficiente para completar toda la tabla.", call. = FALSE)

  tabla <- agregar_pvalor(tabla, efectos, err, alpha)
  completa <- tabla

  if (!is.null(agrupar)) {
    idx <- match(agrupar, tabla$fuente)
    if (anyNA(idx)) stop("No se encontraron: ", paste(agrupar[is.na(idx)], collapse = ", "))
    sc_add <- sum(tabla$SC[idx]); gl_add <- sum(tabla$gl[idx])
    pasos <- c(pasos, sprintf(
      "Se pasan al error: %s. SSE nuevo = %s + %s = %s; gl error nuevo = %s + %s = %s",
      paste(agrupar, collapse = ", "), fmt(tabla$SC[err]), fmt(sc_add),
      fmt(tabla$SC[err] + sc_add), tabla$gl[err], gl_add, tabla$gl[err] + gl_add))
    tabla$SC[err] <- tabla$SC[err] + sc_add
    tabla$gl[err] <- tabla$gl[err] + gl_add
    tabla$MC[err] <- tabla$SC[err] / tabla$gl[err]
    tabla <- tabla[-idx, ]
    err <- which(seq_len(nrow(completa))[-idx] == err)
    tot <- nrow(tabla)
    efectos <- setdiff(seq_len(nrow(tabla)), c(err, tot))
    tabla$F[efectos] <- tabla$MC[efectos] / tabla$MC[err]
    pasos <- c(pasos, sprintf("MSE nuevo = %s; se recalculan los F", fmt(tabla$MC[err])))
    tabla <- agregar_pvalor(tabla, efectos, err, alpha)
  }
  rownames(tabla) <- NULL

  if (conocido(tot, "SC") && conocido(tot, "gl"))
    tabla$MC[tot] <- tabla$SC[tot] / tabla$gl[tot]   # MST, a veces lo dan como dato

  nueva_salida("completar_anova", "Tabla ANOVA completada", pasos,
               tabla = tabla, tabla_completa = completa,
               mse = tabla$MC[err], gl_error = tabla$gl[err])
}

agregar_pvalor <- function(tabla, efectos, err, alpha) {
  tabla$p_valor <- NA_real_
  tabla$F_critico <- NA_real_
  tabla$p_valor[efectos] <- stats::pf(tabla$F[efectos], tabla$gl[efectos], tabla$gl[err],
                                      lower.tail = FALSE)
  tabla$F_critico[efectos] <- stats::qf(1 - alpha, tabla$gl[efectos], tabla$gl[err])
  tabla$decision <- ""
  tabla$decision[efectos] <- ifelse(tabla$F[efectos] > tabla$F_critico[efectos],
                                    "Rechazo H0", "No rechazo H0")
  tabla
}
