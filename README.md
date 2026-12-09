# pasoapaso

ANOVA y regresión **a partir de información resumida o incompleta**, mostrando cada paso en español.
Pensado para cursos de Probabilidad y Estadística II / Fundamentos de Modelado Estadístico.

```r
devtools::install("~/Downloads/pasoapaso")   # o devtools::load_all()
library(pasoapaso)
```

| Función | Qué resuelve |
|---|---|
| `completar_anova()` | Llena una tabla ANOVA con huecos (`NA`) usando SC = MC·gl, F = MC/MSE, sumas al total, gl = N−1. Opción `agrupar=` para pasar al error las fuentes no significativas. |
| `anova1_resumen()` | ANOVA de un factor desde medias, desviaciones y n. |
| `anova2_resumen()` | ANOVA de dos factores con interacción desde matrices de medias y desviaciones por celda. |
| `ss_entre()` | SS de un factor o bloque desde sus medias marginales (para alimentar `completar_anova`). |
| `tukey_resumen()` | Q de Tukey desde medias, n y MSE. |
| `contraste_medias()` | t para Σcᵢμᵢ = h₀ con MSE·Σcᵢ²/nᵢ. |
| `contraste_lineal()` | t e IC para c'β = h₀ con `lm`, con MSE(XᵗX)⁻¹ o con la vcov de Stata. |
| `f_parcial()` | F parcial desde SSE, SSR+SST o R². |
| `r2_ajustado()` | R² ajustado desde R², SSE o SSR. |
| `ols_matrices()` | β̂, tabla ANOVA y vcov desde XᵗX (o su inversa) y XᵗY. |
| `xtx_submodelo()` | XᵗX y XᵗY de un submodelo (incluso con una X como respuesta). |
| `simetrica()` | Arma una matriz simétrica a partir de su triángulo inferior, como aparece en los enunciados. |
| `cambiar_referencia()` | Coeficientes y errores estándar con otra categoría de referencia o sin intercepto. |
| `transformar_anova()` | Tabla ANOVA de Y = aX + b desde la de X. |
| `levene_paso_a_paso()` | Levene / Brown-Forsythe mostrando los zᵢⱼ y el ANOVA sobre ellos. |

Ejemplo (ANOVA de 3 factores con huecos):

```r
tab <- data.frame(
  fuente = c("marca", "tipo", "temperatura", "marca:tipo", "marca:temperatura",
             "tipo:temperatura", "marca:tipo:temperatura", "Residual", "Total"),
  SC = c(833.72, 1906.77, 160.44, 200.72, 187.05, NA, NA, 172, 3484.88),
  gl = c(2, 1, 1, 2, 2, 1, 2, 24, NA),
  MC = c(NA, NA, NA, NA, NA, NA, 7.58, NA, NA))
completar_anova(tab, N = 36)
```

Las pruebas (`tests/testthat`) reproducen las respuestas de los ejercicios de repaso
de Examen II y de Regresión (PyE II, 2025-20).
