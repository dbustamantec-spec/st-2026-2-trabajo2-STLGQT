# ==============================================================================
# analisis/correr-todo.R  -  Equipo STLGQT
# Corre de principio a fin las tres series, sin intervención, desde la raíz del
# repositorio:   source("analisis/correr-todo.R")
# Usa solo rutas relativas y guarda las figuras en figs/ con el número de la serie.
# ==============================================================================
t_inicio <- proc.time()
options(warn = 1, width = 120)

if (!file.exists("R/00-lectura.R"))
  stop("Ejecute este script desde la raíz del repositorio: source(\"analisis/correr-todo.R\")")

cat("======================================================================\n")
cat("TRABAJO 2: MODELOS ARIMA EN SERIES TEMPORALES - EQUIPO STLGQT\n")
cat("======================================================================\n\n")

# 1. Módulos del proyecto -------------------------------------------------------
for (f in c("00-lectura", "01-transformacion", "02-integracion",
            "03-identificacion", "04-modelos", "05-validacion"))
  source(file.path("R", paste0(f, ".R")))

dir.create("figs", showWarnings = FALSE, recursive = TRUE)

guardar_gg <- function(grafico, nombre, ancho = 8, alto = 5)
  ggplot2::ggsave(file.path("figs", nombre), grafico, width = ancho, height = alto, dpi = 120)

# 2. Decisiones del equipo (justificadas en informe/informe.qmd) ----------------
# lambda: valor redondeado dentro del IC (sección 3); d y especificación: sección 4;
# candidatos: sección 5; elegido: secciones 6 y 7.
series <- list(
  list(id = 1, archivo = "datos/STLGQT-serie-1.csv",
       nombre = "Ventas mensuales de pollo en canal a supermercados",
       unidad = "millones de pesos", frecuencia = "mensual",
       lambda = 0, d = 1, tendencia = FALSE, tam_bloque = 12,
       candidatos = list("ARIMA(1,1,0)" = c(1,1,0), "ARIMA(0,1,2)" = c(0,1,2),
                         "ARIMA(1,1,1)" = c(1,1,1)),
       elegido = "ARIMA(1,1,0)"),
  list(id = 2, archivo = "datos/STLGQT-serie-2.csv",
       nombre = "Precio mayorista del pollo en canal",
       unidad = "pesos por kilogramo", frecuencia = "semanal",
       lambda = 1, d = 1, tendencia = FALSE, tam_bloque = 8,
       candidatos = list("ARIMA(2,1,0)" = c(2,1,0), "ARIMA(2,1,1)" = c(2,1,1),
                         "ARIMA(0,1,3)" = c(0,1,3)),
       elegido = "ARIMA(2,1,0)"),
  list(id = 3, archivo = "datos/STLGQT-serie-3.csv",
       nombre = "Peso vivo promedio de las aves al sacrificio",
       unidad = "gramos", frecuencia = "semanal",
       lambda = 1, d = 0, tendencia = TRUE, tam_bloque = 8,
       candidatos = list("AR(1) + recta" = c(1,0,0), "MA(1) + recta" = c(0,0,1),
                         "ARMA(1,2) + recta" = c(1,0,2)),
       elegido = "AR(1) + recta")
)

# Resumen de validación de todos los candidatos (sección 7f)
resumen_validacion <- function(y_trans, candidatos, constante = TRUE, tendencia = FALSE, m = 12) {
  do.call(rbind, lapply(names(candidatos), function(nm) {
    v <- suppressWarnings(validar_modelo_completo(y_trans, candidatos[[nm]], include.mean = constante,
                                                  tendencia = tendencia, m_lags = m))
    mods <- c(v$raices$ar$Modulo, v$raices$ma$Modulo)
    data.frame(Modelo = nm,
               Raiz_min   = if (length(mods)) min(mods) else NA,
               LB_p       = v$ljung_box[[1]]$p_valor,
               JB_p       = v$jb$p_valor,
               Sobre_AR_p = if (is.null(v$overfitting$ar_extra)) NA else v$overfitting$ar_extra$p_valor,
               Sobre_MA_p = if (is.null(v$overfitting$ma_extra)) NA else v$overfitting$ma_extra$p_valor)
  }))
}

resumen <- list()      # una fila por serie para el README
guardado <- list()     # objetos que usa la verificación del bono

for (S in series) {
  i <- S$id
  cat(sprintf("\n######################################################################\n"))
  cat(sprintf("# SERIE %d: %s\n", i, S$nombre))
  cat(sprintf("######################################################################\n"))
  
  # --- Punto 2: ficha --------------------------------------------------------
  s <- leer_serie(S$archivo, S$nombre, S$unidad, S$frecuencia)
  z <- s$datos$valor
  cat("\n>>> PUNTO 2: FICHA\n")
  print(s$ficha[, c("Archivo", "Nombre", "Unidad", "Frecuencia", "Rango_Fechas",
                    "T", "Minimo", "Maximo", "Media")], row.names = FALSE)
  
  # --- Punto 3: escala -------------------------------------------------------
  cat("\n>>> PUNTO 3: ESCALA Y ESTABILIZACIÓN DE LA VARIANZA\n")
  guardar_gg(graficar_serie(s$datos$fecha, z, sprintf("Serie %d: %s", i, S$nombre), S$unidad),
             sprintf("STLGQT-serie-%d-tiempo.png", i))
  
  dn <- analisis_dispersion_nivel(z, tam_bloque = S$tam_bloque)
  cat(sprintf("  Dispersión-nivel: pendiente = %.4f => lambda = 1 - pendiente = %.4f (%d bloques de %d)\n",
              dn$pendiente, dn$lambda_disp, dn$n_bloques, dn$tam_bloque))
  guardar_gg(graficar_dispersion_nivel(dn, sprintf("Serie %d: dispersión vs. nivel", i)),
             sprintf("STLGQT-serie-%d-dispersion-nivel.png", i))
  
  pl  <- perfil_lambda(z)
  lam_hat <- attr(pl, "lambda_hat"); ci <- attr(pl, "ci")
  lam_red <- lambda_redondeado(pl)
  cat(sprintf("  Perfil Box-Cox (ARIMA(0,1,1) base, con jacobiano): lambda_hat = %.2f, IC 95%% = [%.2f, %.2f]\n",
              lam_hat, ci[1], ci[2]))
  cat(sprintf("  Lambda redondeado dentro del IC = %s | lambda adoptado por el equipo = %s\n",
              format(lam_red), format(S$lambda)))
  guardar_gg(graficar_perfil_lambda(pl, sprintf("Serie %d: perfil de log-verosimilitud", i)),
             sprintf("STLGQT-serie-%d-perfil-lambda.png", i))
  
  g <- boxcox_tr(z, S$lambda)
  
  # --- Punto 4: orden de integración ----------------------------------------
  cat("\n>>> PUNTO 4: ORDEN DE INTEGRACIÓN\n")
  print(tabla_varianzas_acf(g), row.names = FALSE)
  guardar_gg(graficar_acf_d(g, sprintf("Serie %d: ACF según el número de diferencias", i)),
             sprintf("STLGQT-serie-%d-acf-diferencias.png", i), ancho = 10, alto = 4)
  cat("  Estrategia secuencial de Dickey y Fuller (rezagos por AIC, max_lags = 10):\n")
  print(estrategia_adf(g, criterio = "AIC", max_lags = 10), row.names = FALSE)
  
  # W_t: diferencia de g(Z_t) o residuo de la recta
  if (S$tendencia) {
    t_idx <- seq_along(g)
    W <- as.numeric(residuals(lm(g ~ t_idx)))
    cat("  Serie estacionaria alrededor de una recta: W_t = residuo de la recta.\n")
  } else {
    W <- diferenciar_serie(g, S$d)
    th0 <- prueba_constante_theta0(W)
    cat(sprintf("  Constante theta_0: media = %.6f, t = %.4f, p = %.4f => %s\n",
                th0$media, th0$t_stat, th0$p_valor, th0$decision))
  }
  constante <- if (S$tendencia) TRUE else th0$p_valor < 0.05
  
  # --- Punto 5: identificación --------------------------------------------------
  cat("\n>>> PUNTO 5: IDENTIFICACIÓN (ACF, PACF y EACF de W_t)\n")
  guardar_gg(graficar_acf_pacf(W, sprintf("Serie %d: ACF y PACF de W_t", i), max_lag = 20),
             sprintf("STLGQT-serie-%d-acf-pacf.png", i), ancho = 10, alto = 4)
  eacf_txt <- capture.output(calcular_eacf(W, ar_max = 5, ma_max = 5))
  writeLines(eacf_txt, sprintf("figs/STLGQT-serie-%d-eacf.txt", i))
  cat(eacf_txt, sep = "\n")
  
  # --- Punto 6: estimación y selección --------------------------------------
  cat("\n>>> PUNTO 6: ESTIMACIÓN POR MÁXIMA VEROSIMILITUD EXACTA\n")
  est <- ajustar_candidatos(z, S$candidatos, lambda = S$lambda,
                            constante = constante, tendencia = S$tendencia)
  for (nm in names(est$tablas)) {
    cat(sprintf("\n  -- %s --\n", nm))
    print(format(est$tablas[[nm]][, c("Parametro", "Estimado", "EE", "IC95_inf", "IC95_sup")],
                 digits = 4), row.names = FALSE)
    cat(sprintf("  sigma2 = %.6g | modelo: %s\n", est$ajustes[[nm]]$sigma2, est$modelos[[nm]]))
  }
  
  cat("\n  Criterios de información (muestra común de N residuos):\n")
  crit <- criterios(est$ajustes)
  print(crit, row.names = FALSE)
  
  cat("\n  ML exacta frente a CSS del modelo elegido:\n")
  o_el <- S$candidatos[[S$elegido]]
  ml  <- ajustar_modelo(z, o_el, S$lambda, constante, S$tendencia, "ML")
  css <- ajustar_modelo(z, o_el, S$lambda, constante, S$tendencia, "CSS")
  tm <- tabla_estimacion(ml, o_el, S$tendencia); tc <- tabla_estimacion(css, o_el, S$tendencia)
  print(data.frame(Parametro = tm$Parametro, ML = tm$Estimado, CSS = tc$Estimado,
                   Dif_en_EE = (tc$Estimado - tm$Estimado) / tm$EE), row.names = FALSE)
  
  # --- Punto 7: validación ---------------------------------------------------
  cat("\n>>> PUNTO 7: VALIDACIÓN DEL MODELO ELEGIDO\n")
  v <- validar_modelo_completo(g, order = o_el, include.mean = constante,
                               tendencia = S$tendencia, m_lags = c(12, 18))
  cat("  Raíces:\n"); print(v$raices)
  cat("  Prueba t y correlación de estimadores:\n"); print(v$params)
  cat("  Ljung-Box:\n"); print(do.call(rbind, v$ljung_box), row.names = FALSE)
  cat("  Jarque-Bera:\n"); print(v$jb, row.names = FALSE)
  cat("  Sobreajuste:\n"); print(v$overfitting)
  
  res <- as.numeric(v$fit$residuals)
  guardar_gg(graficar_acf_pacf(res, sprintf("Serie %d: ACF y PACF de los residuos", i), max_lag = 20),
             sprintf("STLGQT-serie-%d-residuos-acf-pacf.png", i), ancho = 10, alto = 4)
  png(sprintf("figs/STLGQT-serie-%d-residuos.png", i), width = 1000, height = 450)
  par(mfrow = c(1, 2))
  plot(res, type = "h", xlab = "t", ylab = "Residuo",
       main = sprintf("Serie %d: residuos en el tiempo", i)); abline(h = 0)
  qqnorm(res, main = sprintf("Serie %d: gráfico cuantil-cuantil", i)); qqline(res, col = "red")
  dev.off()
  
  cat("\n  Ciclo completo: validación de todos los candidatos (sección 7f)\n")
  print(resumen_validacion(g, S$candidatos, constante, S$tendencia, m = 12), row.names = FALSE)
  
  fila_crit <- crit[crit$Modelo == S$elegido, ]
  resumen[[i]] <- data.frame(Serie = i, lambda = S$lambda,
                             diferencias = if (S$tendencia) "0 (recta)" else S$d,
                             constante = if (S$tendencia) "beta_0 y beta_1" else if (constante) "theta_0" else "no",
                             modelo = S$elegido, sigma2 = ml$sigma2,
                             AIC = fila_crit$AIC_curso, SBC = fila_crit$SBC_curso,
                             LB_p = v$ljung_box$lb_12$p_valor)
  guardado[[i]] <- list(z = z, g = g, W = W, v = v)
}

cat("\n======================================================================\n")
cat("RESUMEN DE RESULTADOS (modelo elegido por serie)\n")
cat("======================================================================\n")
tabla_resumen <- do.call(rbind, resumen)
print(tabla_resumen, row.names = FALSE, digits = 5)
write.csv(tabla_resumen, "figs/STLGQT-resumen-resultados.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# BONO DE IMPLEMENTACIÓN PROPIA: verificación contra funciones de paquete
# ------------------------------------------------------------------------------
cat("\n>>> VERIFICACIÓN DE LAS PIEZAS PROPIAS (BONO, INSTRUCCIÓN 4)\n")
z1 <- guardado[[1]]$z; g1 <- guardado[[1]]$g; w1 <- guardado[[1]]$W
lams <- c(0, 0.5, 1)

# 1. Perfil de log-verosimilitud de lambda con jacobiano
prof_verif <- perfil_lambda(z1, grid_lambda = lams)
ll_pkg <- sapply(lams, function(l)
  stats::arima(boxcox_tr(z1, l), order = c(0, 1, 1), method = "ML")$loglik + (l - 1) * sum(log(z1)))
cat(sprintf("1. Perfil de lambda: max |propia - arima()+jacobiano| = %.3g\n",
            max(abs(prof_verif$log_lik - ll_pkg))))

# 2. ADF aumentada propia frente a urca::ur.df con los mismos rezagos
if (requireNamespace("urca", quietly = TRUE)) {
  adf_p <- prueba_adf_propia(g1, type = "trend", max_lags = 4, criterio = "AIC")
  adf_u <- urca::ur.df(g1, type = "trend", lags = adf_p$rezagos, selectlags = "Fixed")
  cat(sprintf("2. ADF (rezagos = %d): |tau propia - tau urca| = %.3g\n",
              adf_p$rezagos, abs(adf_p$tau_obs - adf_u@teststat[1])))
}

# 3. CSS propia con optim() frente a arima(method = "CSS")
css_p <- estimacion_css_base(w1, p = 1, q = 0, incluir_media = TRUE)
css_r <- stats::arima(w1, order = c(1, 0, 0), include.mean = TRUE, method = "CSS")
cat(sprintf("3. CSS: max |coef propia - coef arima| = %.3g\n",
            max(abs(css_p$coef - coef(css_r)[c("intercept", "ar1")]))))

# 4. EACF propia frente a TSA::eacf (compara la tabla de símbolos x/o)
if (requireNamespace("TSA", quietly = TRUE)) {
  e_p <- eacf_propia(w1, ar_max = 4, ma_max = 4)$eacf
  e_t <- suppressMessages(capture.output(tt <- TSA::eacf(w1, ar.max = 4, ma.max = 4)))
  cat(sprintf("4. EACF: la tabla de símbolos coincide con TSA::eacf = %s\n",
              identical(unname(e_p), unname(tt$symbol))))
}

# 5. Ljung-Box propia con m - p - q grados de libertad frente a Box.test
res1 <- as.numeric(guardado[[1]]$v$fit$residuals)
lb_p <- ljung_box(res1, m = 12, p = 1, q = 0)
lb_r <- stats::Box.test(res1, lag = 12, type = "Ljung-Box", fitdf = 1)
cat(sprintf("5. Ljung-Box: |Q propia - Q Box.test| = %.3g\n",
            abs(lb_p$Q_Stat - as.numeric(lb_r$statistic))))

# ------------------------------------------------------------------------------
# Información de la sesión y tiempo total
# ------------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), "sesion-info.txt")
t_total <- proc.time() - t_inicio
cat(sprintf("\n>>> Terminado. Sesión guardada en 'sesion-info.txt'. Tiempo total: %.1f s <<<\n",
            t_total[["elapsed"]]))
