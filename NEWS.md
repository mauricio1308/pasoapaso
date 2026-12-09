# pasoapaso (desarrollo)

* La documentación de `contraste_medias()`, `f_parcial()`,
  `levene_paso_a_paso()`, `ols_matrices()` y `xtx_submodelo()` describe el
  valor que devuelven (`\value`).
* `tests/testthat.R`: las pruebas ahora corren en `R CMD check`.
* `cambiar_referencia()`: reexpresa coeficientes (y su matriz de covarianzas)
  al cambiar la categoria de referencia de las dummies o al pasar al modelo sin
  intercepto; incluye pendientes por categoria.
* `transformar_anova()`: tabla ANOVA de Y = aX + b a partir de la de X.
* Salidas rediseñadas: pasos con etiquetas alineadas, hipótesis escritas con
  los parámetros, menos decimales, tablas sin NA, tildes y símbolos (μ, Σ, √, ≠)
  en consolas UTF-8, con versión ASCII en las demás.

# pasoapaso 0.1.0

* Primera versión.
* `completar_anova()`: completa tablas ANOVA con huecos y registra cada deducción;
  opción `agrupar` para pasar al error términos no significativos.
* `anova1_resumen()`, `anova2_resumen()`, `ss_entre()`: ANOVA desde medias,
  desviaciones y tamaños de muestra.
* `tukey_resumen()`, `contraste_medias()`, `contraste_lineal()`: comparaciones
  y contrastes desde resúmenes.
* `f_parcial()`, `r2_ajustado()`, `ols_matrices()`, `xtx_submodelo()`,
  `simetrica()`: regresión desde sumas de cuadrados y matrices resumen.
* `levene_paso_a_paso()`: Levene y Brown-Forsythe con los datos transformados.
