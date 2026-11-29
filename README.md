https://github.com/dbustamantec-spec/st-2026-2-trabajo2-STLGQT.git

# README para el trabajo 2 - Series de Tiempo

### Código del equipo: STLGQT

| Integrantes |
| --- |
| Andrés Felipe López Díaz |
| Viviana Astrid León Orostegui |
| Daniel Bustamante Cortés |

**¿Qué hizo cada uno?**: De forma general, cada uno de nosotros tuvo participación en la mayoría de los puntos, intentando hacer un trabajo más en equipo que de repartición de trabajo, sin embargo algunos nos enfocamos más en algunos puntos que el resto de los integrantes. El README, creación del repositorio y su organización fueron más orientados por Daniel. Los puntos 2 y 3 estuvieron más enfocados por Andrés y Viviana tuvo mayot participación en los punto 3 y 4 (todos tuvimos participación en todos los puntos). El resto del trabajo, como códigos, puntos 5, 6, 7 y 8 se hicieron de forma equitativa. 


## Qué contiene el repositorio

| Archivo | Contenido | Autor |
| --- | --- | --- |
| `README.md` | Descripción del repositorio, cómo se corre, resumen de resultados, tabla de herramientas, implementación propia y declaración de uso de IA | Daniel |
| `.gitignore` | Excluye `.Rhistory`, `.RData`, `.Rproj.user` y `.Ruserdata` | Daniel |
| `st-2026-2-trabajo2-STLGQT.Rproj` | Proyecto de RStudio | Daniel |
| `datos/STLGQT-serie-1.csv`, `-2.csv`, `-3.csv` | Las tres series tal como se entregaron, sin modificar | Profesor (archivos originales) |
| `R/00-lectura.R` | `leer_serie()`: lectura y ficha técnica de cada serie | Equipo |
| `R/01-transformacion.R` | `boxcox_tr()`, `boxcox_inv()`, `perfil_lambda()` (con jacobiano), `lambda_redondeado()`, dispersión frente a nivel y gráficos de escala | Equipo |
| `R/02-integracion.R` | Diferencias, tabla de varianzas y r1, ADF aumentada propia (`prueba_adf_propia()`), `estrategia_adf()` y prueba t de θ0 | Equipo |
| `R/03-identificacion.R` | ACF y PACF con bandas, `eacf_propia()`, `calcular_eacf()` (usa `TSA::eacf`) y gráficos | Equipo |
| `R/04-modelos.R` | `ajustar_modelo()` (contrato fijo), `criterios()`, `estimacion_css_base()`, `tabla_estimacion()`, `escribir_modelo()`, `ajustar_candidatos()` | Equipo |
| `R/05-validacion.R` | `raices_modelo()`, `validar_parametros()`, `ljung_box()`, `prueba_jarque_bera()`, `sobreajuste()`, `validar_modelo_completo()` | Equipo |
| `analisis/correr-todo.R` | Carga `R/`, corre las tres series de principio a fin, guarda las figuras en `figs/`, verifica las piezas propias y escribe `sesion-info.txt` | Daniel |
| `informe/informe.qmd` | Informe en Quarto con el análisis de las secciones 2 a 7 | Equipo |
| `informe/informe.html` | El informe renderizado | Equipo |
| `figs/` | Figuras con el número de la serie en el nombre; se llena al correr `correr-todo.R` | Generado |
| `exposicion/STLGQT.pdf` | Diapositivas de la exposición (máximo siete) | Equipo |
| `sesion-info.txt` | Salida de `sessionInfo()` de la máquina en la que se cerró la entrega | Generado |

## Cómo se corre

**Paquetes** (versiones con las que se verificó la ejecución, con R 4.3.3):

| Paquete | Versión | Uso |
| --- | --- | --- |
| ggplot2 | 3.4.4 | Gráficos |
| kableExtra | 1.4.0 | Tablas del informe |
| knitr | 1.45 | Tablas y renderizado |
| urca | 1.3.3 | Solo para verificar la ADF propia (bono) y en el informe |
| TSA | 1.3.1 | Tabla EACF |
| forecast | 8.21.1 | Solo `auto.arima()` como contraste (6d) |
| patchwork | 1.2.0 | Composición de gráficos del informe |
| forcats | 1.0.0 | Ordenar etiquetas en el informe |

Instalación y ejecución, desde la raíz del repositorio:

```r
install.packages(c("ggplot2", "kableExtra", "knitr", "urca", "TSA",
                   "forecast", "patchwork", "forcats"))
source("analisis/correr-todo.R")
```

```bash
quarto render informe/informe.qmd
```

**Tiempo de ejecución observado:** `correr-todo.R` tarda unos 9 segundos.

## Resumen de resultados

Modelo elegido de cada serie. σ̂² es el de máxima verosimilitud exacta. AIC y SBC siguen la regla del curso, sobre la muestra común de N residuos de los tres candidatos de la serie (N = 151, 181 y 165). La prueba de Ljung–Box usa m = 12 con m − p − q grados de libertad.

| Serie | λ | Diferencias | Constante | Modelo elegido | σ̂² | AIC | SBC | p de Ljung–Box |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1. Ventas mensuales | 0 (logaritmo) | 1 | θ0 | ARIMA(1,1,0) | 0,0010085 | −1037,37 | −1031,34 | 0,338 |
| 2. Precio mayorista | 1 | 1 | θ0 | ARIMA(2,1,0) | 561,39 | 1150,32 | 1159,92 | 0,780 |
| 3. Peso vivo | 1 | 0 (recta) | β0 y β1 | AR(1) con recta | 224,53 | 897,50 | 906,82 | 0,226 |

## Tabla de herramientas

Una fila por cada función de paquete que interviene en una decisión del análisis.

| Función | Qué calcula | Argumentos fijados | Valores por defecto que afectan el resultado | Alternativa descartada | Cómo se verificó la salida |
| --- | --- | --- | --- | --- | --- |
| `stats::arima()` con `method = "ML"` (en `ajustar_modelo()`, `perfil_lambda()`, `sobreajuste()` y `validar_modelo_completo()`) | Estimación por máxima verosimilitud exacta de un ARMA, con errores estándar y log-verosimilitud | `order = c(p, 0, q)` sobre la serie ya diferenciada a mano; `include.mean = constante`; `xreg = t` cuando la serie es estacionaria alrededor de una recta; `method = "ML"` | `transform.pars = TRUE`, `optim.method = "BFGS"`, `SSinit = "Gardner1980"`; el `intercept` que devuelve es la media μ de W_t y no θ0 | `arima()` con `d > 0` (no deja constante); `method = "CSS-ML"` (el valor por defecto); `forecast::Arima()` | θ0 se reconstruye como μ(1 − Σφ) con error estándar por el método delta; los signos del promedio móvil se cambian (θ_j = −ma_j); `criterios()` reporta lado a lado el AIC propio y `AIC()` de R |
| `stats::arima()` con `method = "CSS"` | Estimación por mínimos cuadrados condicionales, para contrastar con la exacta (6b) | Mismos argumentos que arriba, con `method = "CSS"` | Condiciona en las primeras observaciones y toma los choques previos como cero | `method = "CSS-ML"` | Se contrasta con la exacta (diferencias menores de 0,42 errores estándar) y con `estimacion_css_base()` |
| `stats::acf()` y `stats::pacf()` | ACF y PACF muestrales | `lag.max = 20`, `plot = FALSE` | `type = "correlation"`, `demean = TRUE`; la PACF usa Yule–Walker | `forecast::Acf()` | Las bandas (1,96/√N y la de Bartlett) se calculan a mano en `calcular_acf_pacf()` |
| `TSA::eacf()` (en `calcular_eacf()`) | Tabla EACF con símbolos x y o | `ar.max = 5`, `ma.max = 5` | Umbral de significancia del 5 % para marcar cada celda | `eacf_propia()`, que no reproduce la tabla de `TSA::eacf` (ver Implementación propia) | La lectura de los vértices se contrasta con la ACF y la PACF de la misma serie |
| `stats::lm()` (en `prueba_adf_propia()`, el residuo de la recta y la pendiente de dispersión frente a nivel) | Mínimos cuadrados ordinarios | Regresión de Dickey y Fuller con rezago, rezagos elegidos por AIC; `lm(g ~ t)` para la recta | Errores estándar clásicos del OLS | `urca::ur.df()` para decidir | La ADF propia coincide con `urca::ur.df()` (diferencia 0) |
| `stats::qchisq()`, `qnorm()`, `qt()`, `pchisq()`, `pnorm()` y `pt()` | Valores críticos y valores p | `qchisq(0.95, 1)` para el IC de λ; `qnorm(0.975)` para los IC; `qt(0.975, n − 1)` para θ0 | Ninguno | Tablas impresas | Los valores críticos aparecen en cada prueba del informe |
| `forecast::auto.arima()` | Selección automática de orden, solo como contraste (6d) | `d = NA`, `seasonal = FALSE`, `ic = "aicc"`, `test = "kpss"`, `allowdrift = TRUE` (series 1 y 2) | `stepwise = TRUE`, `max.p = 5`, `max.q = 5`, nivel 5 % de la prueba KPSS | La selección propia por identificación (secciones 5 y 6) | Se compara el AICc del modelo automático con el del elegido; la diferencia se explica por el criterio y la prueba que usa la función |

## Implementación propia

Piezas escritas en R base, cada una con su bloque de verificación en `analisis/correr-todo.R` (sección «Verificación de las piezas propias»):

| Pieza | Archivo | Contraste en `correr-todo.R` | Diferencia observada |
| --- | --- | --- | --- |
| Perfil de log-verosimilitud de λ con el jacobiano | `R/01-transformacion.R`, `perfil_lambda()` | `arima()$loglik` más jacobiano en λ = 0, 0,5 y 1 | 0 |
| Regresión de Dickey y Fuller aumentada con selección de rezagos | `R/02-integracion.R`, `prueba_adf_propia()` | `urca::ur.df()` con la misma especificación y los mismos rezagos | 0 |
| Estimación por mínimos cuadrados condicionales con `optim()` | `R/04-modelos.R`, `estimacion_css_base()` | `arima(..., method = "CSS")` | 2,7 × 10⁻⁴ en los coeficientes (tolerancia del optimizador) |
| Prueba de Ljung y Box con m − p − q grados de libertad | `R/05-validacion.R`, `ljung_box()` | `Box.test(..., type = "Ljung-Box", fitdf = p + q)` con el mismo m | 3 × 10⁻⁵ en Q |

`eacf_propia()` (`R/03-identificacion.R`) existe en el repositorio, pero su tabla no coincide con la de `TSA::eacf()` en la serie 1. Por eso no se presenta para el bono, y las decisiones de identificación usan `TSA::eacf()`.

## Declaración de uso de IA

Se usó Claude (Anthropic) como asistente durante el trabajo.

- **Lo que se pidió:** funciones de estimación en notación del curso (`tabla_estimacion()`, `escribir_modelo()`, `ajustar_candidatos()`); orientación sobre cómo llamar las funciones para los puntos 6b, 6c, 7a, 7e y 7f; interpretación breve de los resultados de 5a, 5b, 6a y 6b; la reescritura de `analisis/correr-todo.R` y las secciones de este README posteriores a «¿Qué hizo cada uno?».
- **Lo que se recibió:** código en R, textos de interpretación y tablas de resultados.
- **Lo que se verificó por cuenta propia:** el código se ejecutó completo en una instalación limpia de R 4.3.3, y las salidas se contrastaron con `arima()` (por ejemplo, la conversión de μ a θ0, el cambio de signo del promedio móvil y los criterios de información). Las interpretaciones se revisaron contra los gráficos y las tablas del informe. Los resultados de las secciones 2 a 5 y las decisiones de modelado son del equipo.
