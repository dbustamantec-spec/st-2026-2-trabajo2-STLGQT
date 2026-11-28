# ==============================================================================
# analisis/correr-todo.R
# Script Principal de Ejecución Automatizada - Equipo STLGQT
# ==============================================================================
t_inicio <- proc.time()

cat("======================================================================\n")
cat("TRABAJO 2: MODELOS ARIMA EN SERIES TEMPORALES - EQUIPO STLGQT\n")
cat("======================================================================\n\n")

# 1. Cargar módulos desde R/
source("R/00-lectura.R")
source("R/01-transformacion.R")
source("R/02-integracion.R")
source("R/03-identificacion.R")
source("R/04-modelos.R")
source("R/05-validacion.R")

if (!dir.exists("figs")) dir.create("figs", recursive = TRUE)

# ------------------------------------------------------------------------------
# PUNTO 2: LECTURA DE SERIES Y FICHAS TÉCNICAS
# ------------------------------------------------------------------------------
cat(">>> PUNTO 2: CONTEXTO Y FICHAS TÉCNICAS <<<\n")

s1 <- leer_serie(
  ruta = "datos/STLGQT-serie-1.csv",
  nombre_serie = "Ventas mensuales de pollo en canal a supermercados",
  unidad_medida = "millones de pesos",
  frecuencia_serie = "mensual",
  cantidad_mide = "Ventas facturadas mensualmente en millones de pesos corrientes.",
  rasgo_determinante = "Nivel de ventas y persistencia de choques a 60 días. Cobro diferido exige financiación de cartera al 1.9% mensual si se excede o inmoviliza capital si cae."
)

s2 <- leer_serie(
  ruta = "datos/STLGQT-serie-2.csv",
  nombre_serie = "Precio mayorista del pollo en canal",
  unidad_medida = "pesos por kilogramo",
  frecuencia_serie = "semanal",
  cantidad_mide = "Precio mayorista promedio semanal por kg de pollo entero.",
  rasgo_determinante = "Crecimiento semanal y persistencia a 8 semanas. Contratos fijos sobre 420 t/semana: subprecio genera costo de oportunidad; sobreprecio desplaza clientes."
)

s3 <- leer_serie(
  ruta = "datos/STLGQT-serie-3.csv",
  nombre_serie = "Peso vivo promedio de las aves al sacrificio",
  unidad_medida = "gramos",
  frecuencia_serie = "semanal",
  cantidad_mide = "Peso vivo promedio por ave entregada en planta de beneficio.",
  rasgo_determinante = "Estabilidad del nivel frente al umbral crítico de 2 650 g. Exceder el límite reduce la velocidad de línea 12% y exige turnos extra; recalibrar cuesta $380M."
)

fichas_tecnicas <- rbind(s1$ficha, s2$ficha, s3$ficha)
print(fichas_tecnicas[, c("Archivo", "Nombre", "Unidad", "Rango_Fechas", "T", "Minimo", "Maximo", "Media")])

# ------------------------------------------------------------------------------
# PUNTO 3: ESCALA Y ESTABILIZACIÓN DE LA VARIANZA
# ------------------------------------------------------------------------------
cat("\n======================================================================\n")
cat("PUNTO 3: ESCALA Y ESTABILIZACIÓN DE LA VARIANZA\n")
cat("======================================================================\n")

series_list <- list(S1 = s1, S2 = s2, S3 = s3)

for (i in 1:3) {
  s_obj <- series_list[[i]]
  y_val <- s_obj$datos$valor
  
  cat(sprintf("\n=== SERIE %d: %s ===\n", i, s_obj$ficha$Nombre))
  
  dn_res <- analisis_dispersion_nivel(y_val, num_bloques = 10)
  cat(sprintf("  3.1 Dispersión-Nivel: Pendiente beta_1 = %.4f => Lambda derivado = %.4f\n", 
              dn_res$pendiente, dn_res$lambda_disp))
  
  prof_res <- perfil_lambda(y_val)
  lam_hat  <- attr(prof_res, "lambda_hat")
  ci_lam   <- attr(prof_res, "ci")
  cat(sprintf("  3.2 Perfil Box-Cox: Lambda_hat = %.4f | IC 95%% = [%.2f, %.2f]\n", 
              lam_hat, ci_lam[1], ci_lam[2]))
  
  # Guardar gráfico de perfil Box-Cox
  png(sprintf("figs/STLGQT-serie-%d-perfil-lambda.png", i), width = 800, height = 500)
  plot(prof_res$lambda, prof_res$log_lik, type = "l", lwd = 2,
       xlab = expression(lambda), ylab = "Log-Verosimilitud Perfil",
       main = sprintf("Perfil Box-Cox - Serie %d (lambda_hat = %.2f)", i, lam_hat))
  abline(v = lam_hat, col = "red", lty = 2)
  abline(v = ci_lam, col = "blue", lty = 3)
  dev.off()
}

# Series transformadas elegidas g(Z_t)
g1 <- boxcox_tr(s1$datos$valor, lambda = 0) # Logaritmo natural (lambda = 0)
g2 <- boxcox_tr(s2$datos$valor, lambda = 1) # Escala original (lambda = 1)
g3 <- boxcox_tr(s3$datos$valor, lambda = 1) # Escala original (lambda = 1)

# ------------------------------------------------------------------------------
# PUNTO 4: ORDEN DE INTEGRACIÓN Y PRUEBAS ADF
# ------------------------------------------------------------------------------
cat("\n>>> PUNTO 4: ORDEN DE INTEGRACIÓN (d), ADF Y CONSTANTE theta_0 <<<\n")

g_list <- list(g1, g2, g3)
for (i in 1:3) {
  cat(sprintf("\n--- Serie %d ---\n", i))
  print(tabla_varianzas_acf(g_list[[i]])$resumen)
  
  adf_nivel <- prueba_adf_propia(g_list[[i]], type = "trend", criterio = "AIC")
  adf_diff1 <- prueba_adf_propia(diff(g_list[[i]]), type = "drift", criterio = "AIC")
  cat(sprintf("  ADF Nivel (trend, p=%d): tau = %.4f => %s\n", adf_nivel$rezagos, adf_nivel$tau_obs, adf_nivel$decision))
  cat(sprintf("  ADF Diff1 (drift, p=%d): tau = %.4f => %s\n", adf_diff1$rezagos, adf_diff1$tau_obs, adf_diff1$decision))
}

w1 <- diferenciar_serie(g1, d = 1)
w2 <- diferenciar_serie(g2, d = 1)
w3 <- diferenciar_serie(g3, d = 1)

t1_theta0 <- prueba_constante_theta0(w1)
t2_theta0 <- prueba_constante_theta0(w2)
t3_theta0 <- prueba_constante_theta0(w3)

cat(sprintf("\nTheta_0 S1: media = %.6f, t = %.4f, p = %.4f => %s\n", t1_theta0$media, t1_theta0$t_stat, t1_theta0$p_valor, t1_theta0$decision))
cat(sprintf("Theta_0 S2: media = %.4f, t = %.4f, p = %.4f => %s\n", t2_theta0$media, t2_theta0$t_stat, t2_theta0$p_valor, t2_theta0$decision))
cat(sprintf("Theta_0 S3: media = %.4f, t = %.4f, p = %.4f => %s\n", t3_theta0$media, t3_theta0$t_stat, t3_theta0$p_valor, t3_theta0$decision))

# ------------------------------------------------------------------------------
# PUNTO 5: IDENTIFICACIÓN (ACF, PACF Y EACF)
# ------------------------------------------------------------------------------
cat("\n>>> PUNTO 5: IDENTIFICACIÓN (ACF, PACF Y EACF) <<<\n")
w_list <- list(w1, w2, w3)
for (i in 1:3) {
  cat(sprintf("\n--- EACF Serie %d ---\n", i))
  print(eacf_propia(w_list[[i]], ar_max = 5, ma_max = 5)$eacf)
}

# ------------------------------------------------------------------------------
# PUNTO 6: ESTIMACIÓN ML EXACTA Y CRITERIOS (CONTRATO ajustar_modelo)
# ------------------------------------------------------------------------------
cat("\n>>> PUNTO 6: ESTIMACIÓN ML EXACTA DE MODELOS DEFINITIVOS <<<\n")

# Ajustar según la decisión de constante de cada serie (revisar t*_theta0$decision)
inc_c1 <- t1_theta0$p_valor < 0.05
inc_c2 <- t2_theta0$p_valor < 0.05
inc_c3 <- t3_theta0$p_valor < 0.05

aj1_def <- ajustar_modelo(s1$datos$valor, orden = c(1, 1, 0), lambda = 0, constante = inc_c1, metodo = "ML")
aj2_def <- ajustar_modelo(s2$datos$valor, orden = c(2, 1, 0), lambda = 1, constante = inc_c2, metodo = "ML")
aj3_def <- ajustar_modelo(s3$datos$valor, orden = c(0, 1, 2), lambda = 1, constante = inc_c3, metodo = "ML")

print(criterios(list(S1_ARIMA110 = aj1_def), p_max = 1))
print(criterios(list(S2_ARIMA210 = aj2_def), p_max = 2))
print(criterios(list(S3_ARIMA012 = aj3_def), p_max = 0))

# ------------------------------------------------------------------------------
# PUNTO 7: VALIDACIÓN COMPLETA Y DIAGNÓSTICO RESIDUAL
# ------------------------------------------------------------------------------
cat("\n>>> PUNTO 7: VALIDACIÓN Y DIAGNÓSTICO COMPLETO <<<\n")

v1_diag <- validar_modelo_completo(g1, order = c(1, 1, 0), include.mean = inc_c1)
v2_diag <- validar_modelo_completo(g2, order = c(2, 1, 0), include.mean = inc_c2)
v3_diag <- validar_modelo_completo(g3, order = c(0, 1, 2), include.mean = inc_c3)

cat("S1 Ljung-Box (m=12): Q =", v1_diag$ljung_box$lb_12$Q_Stat, "p-val =", v1_diag$ljung_box$lb_12$p_valor, "| JB p-val =", v1_diag$jb$p_valor, "\n")
cat("S2 Ljung-Box (m=12): Q =", v2_diag$ljung_box$lb_12$Q_Stat, "p-val =", v2_diag$ljung_box$lb_12$p_valor, "| JB p-val =", v2_diag$jb$p_valor, "\n")
cat("S3 Ljung-Box (m=12): Q =", v3_diag$ljung_box$lb_12$Q_Stat, "p-val =", v3_diag$ljung_box$lb_12$p_valor, "| JB p-val =", v3_diag$jb$p_valor, "\n")

for (i in 1:3) {
  fit_tmp <- list(v1_diag$fit, v2_diag$fit, v3_diag$fit)[[i]]
  png(sprintf("figs/STLGQT-serie-%d-diagnostico.png", i), width = 800, height = 600)
  tsdiag(fit_tmp)
  dev.off()
}

# ------------------------------------------------------------------------------
# BONO DE IMPLEMENTACIÓN PROPIA: VERIFICACIÓN CONTRA PAQUETES (INSTRUCCIÓN 4)
# ------------------------------------------------------------------------------
cat("\n>>> VERIFICACIÓN DEL BONO DE IMPLEMENTACIÓN PROPIA <<<\n")

# 1. Perfil Box-Cox vs arima()$loglik + jacobiano en 3 valores de lambda
prof_verif <- perfil_lambda(s1$datos$valor, grid_lambda = c(0, 0.5, 1))
ll_pkg <- sapply(c(0, 0.5, 1), function(l) {
  stats::arima(boxcox_tr(s1$datos$valor, l), order = c(0, 1, 1), method = "ML")$loglik + (l - 1) * sum(log(s1$datos$valor))
})
cat("1. Max diff Perfil Box-Cox:", max(abs(prof_verif$log_lik - ll_pkg)), "\n")

# 2. ADF propia vs urca::ur.df
if (requireNamespace("urca", quietly = TRUE)) {
  adf_p <- prueba_adf_propia(g1, type = "trend", max_lags = 4, criterio = "AIC")
  adf_u <- urca::ur.df(g1, type = "trend", lags = adf_p$rezagos, selectlags = "Fixed")
  cat("2. Diff estadístico ADF:", abs(adf_p$tau_obs - adf_u@teststat[1]), "\n")
}

# 3. Estimación CSS propia vs arima(..., method = "CSS")
css_p <- estimacion_css_base(w1, p = 1, q = 0, incluir_media = TRUE)
css_r <- stats::arima(w1, order = c(1, 0, 0), include.mean = TRUE, method = "CSS")
cat("3. Max diff coefs CSS:", max(abs(css_p$coef - coef(css_r)[c("intercept", "ar1")])), "\n")

# 4. EACF propia vs TSA::eacf
if (requireNamespace("TSA", quietly = TRUE)) {
  e_p <- eacf_propia(w1, ar_max = 4, ma_max = 4)$eacf
  e_t <- TSA::eacf(w1, ar.max = 4, ma.max = 4)$eacf
  cat("4. Coincidencia exacta tabla EACF:", identical(unname(e_p), unname(e_t)), "\n")
}

# 5. Ljung-Box propia vs Box.test
lb_p <- ljung_box(v1_diag$fit$residuals, m = 12, p = 1, q = 0)
lb_r <- stats::Box.test(v1_diag$fit$residuals, lag = 12, type = "Ljung-Box", fitdf = 1)
cat("5. Diff Q Ljung-Box:", abs(lb_p$Q_Stat - as.numeric(lb_r$statistic)), "\n")

# ------------------------------------------------------------------------------
# GUARDAR INFORMACIÓN DE LA SESIÓN (PUNTO 1B)
# ------------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), "sesion-info.txt")
t_total <- proc.time() - t_inicio
cat(sprintf("\n>>> Sesión guardada en 'sesion-info.txt'. Tiempo total: %.2f s <<<\n", t_total["elapsed"]))