# 1. Verificación de Raíces AR y MA (Estacionariedad e Invertibilidad, Sección 7a)
raices_modelo <- function(fit){
  coefs <- fit$coef
  ar_coefs <- coefs[grep("^ar", names(coefs))]
  ma_coefs <- coefs[grep("^ma", names(coefs))]
  
  res_ar <- NULL
  if (length(ar_coefs) > 0){
    roots_ar <- polyroot(c(1, -ar_coefs))
    res_ar <- data.frame(
      Tipo         = "AR",
      Raiz         = as.character(round(roots_ar, 4)),
      Modulo       = round(abs(roots_ar), 4),
      Estacionario = all(abs(roots_ar) > 1),
      stringsAsFactors = FALSE
    )
  }
  
  res_ma <- NULL
  if (length(ma_coefs) > 0){
    # En stats::arima el polinomio es 1 + theta_1 B + ... + theta_q B^q
    roots_ma <- polyroot(c(1, ma_coefs))
    res_ma <- data.frame(
      Tipo       = "MA",
      Raiz       = as.character(round(roots_ma, 4)),
      Modulo     = round(abs(roots_ma), 4),
      Invertible = all(abs(roots_ma) > 1),
      stringsAsFactors = FALSE
    )
  }
  return(list(ar = res_ar, ma = res_ma))
}

# 2. Matriz de Correlación de Estimadores y Prueba t de Coeficientes (Sección 7b)
validar_parametros <- function(fit){
  coefs  <- fit$coef
  se     <- sqrt(diag(fit$var.coef))
  t_stat <- coefs / se
  p_val  <- 2 * (1 - stats::pnorm(abs(t_stat)))
  
  # cov2cor maneja correctamente tanto matrices 1x1 como kxk
  mat_corr <- stats::cov2cor(fit$var.coef)
  
  tabla_summary <- data.frame(Estimado  = round(coefs, 4),
    Error_Est = round(se, 4),
    t_stat= round(t_stat, 4),
    t_crit_5pct = round(stats::qnorm(0.975), 4),
    p_valor = round(p_val, 4),
    Significativo_5pct = p_val < 0.05)
  return(list(tabla = tabla_summary, corr = round(mat_corr, 4)))
}

# 3. Prueba de Ljung-Box propia en R base con df = m - p - q (Sección 7c y Bono)
ljung_box <- function(residuos, m = 12, p = 0, q = 0){
  residuos <- as.numeric(residuos)
  n <- length(residuos)
  df_adj <- m - p - q
  
  if (df_adj <= 0) {
    stop("El número de rezagos 'm' debe ser estrictamente mayor que p + q.")
  }
  
  r_k <- as.numeric(stats::acf(residuos, lag.max = m, plot = FALSE)$acf[-1])
  k_vec <- seq_len(m)
  q_stat <- n * (n + 2) * sum((r_k^2) / (n - k_vec))
  
  crit_val <- stats::qchisq(0.95, df = df_adj)
  p_val    <- 1 - stats::pchisq(q_stat, df = df_adj)
  
  return(data.frame(
    Rezagos_m       = m,
    df              = df_adj,
    Q_Stat          = round(q_stat, 4),
    Valor_Critico   = round(crit_val, 4),
    p_valor         = round(p_val, 4),
    Es_Ruido_Blanco = p_val > 0.05
  ))
}

# 4. Prueba de Normalidad de Jarque-Bera
prueba_jarque_bera <- function(residuos){
  residuos <- as.numeric(residuos)
  n <- length(residuos)
  res_c <- residuos - mean(residuos)
  
  m2 <- sum(res_c^2) / n
  s  <- (sum(res_c^3) / n) / (m2^1.5)
  k  <- (sum(res_c^4) / n) / (m2^2)
  
  jb_stat  <- (n / 6) * (s^2 + ((k - 3)^2) / 4)
  crit_val <- stats::qchisq(0.95, df = 2)
  p_val    <- 1 - stats::pchisq(jb_stat, df = 2)
  
  return(data.frame(
    Asimetria     = round(s, 4),
    Curtosis      = round(k, 4),
    JB_Stat       = round(jb_stat, 4),
    Valor_Critico = round(crit_val, 4),
    p_valor       = round(p_val, 4),
    Es_Normal     = p_val > 0.05
  ))
}

# 5. Evaluación de Sobreajuste 
sobreajuste <- function(w, order_base, include.mean = TRUE, tendencia = FALSE){
  p <- order_base[1]
  q <- order_base[3]
  xreg_t <- if (tendencia) seq_along(w) else NULL
  
  fit_ar1 <- tryCatch({
    stats::arima(w, order = c(p + 1, 0, q), xreg = xreg_t, include.mean = include.mean, method = "ML")
  }, error = function(e) NULL)
  
  fit_ma1 <- tryCatch({
    stats::arima(w, order = c(p, 0, q + 1), xreg = xreg_t, include.mean = include.mean, method = "ML")
  }, error = function(e) NULL)
  
  extraer <- function(fit, name) {
    if (is.null(fit) || !(name %in% names(fit$coef))) return(NULL)
    se  <- sqrt(diag(fit$var.coef))[name]
    t_v <- fit$coef[name] / se
    p_v <- 2 * (1 - stats::pnorm(abs(t_v)))
    return(data.frame(
      Param   = name,
      Coef    = round(fit$coef[name], 4),
      SE      = round(se, 4),
      t_stat  = round(t_v, 4),
      p_valor = round(p_v, 4),
      Robusto = p_v > 0.05,
      row.names = NULL
    ))
  }
  
  return(list(
    ar_extra = extraer(fit_ar1, paste0("ar", p + 1)),
    ma_extra = extraer(fit_ma1, paste0("ma", q + 1))
  ))
}

# Alias para compatibilidad con nombres anteriores
validar_raices       <- raices_modelo
prueba_ljung_box_adj <- ljung_box
evaluar_sobreajuste  <- sobreajuste

# 6. Función Master de Validación Completa
validar_modelo_completo <- function(y_trans, order, include.mean = TRUE, tendencia = FALSE, m_lags = c(12, 18)) {
  p_order <- order[1]
  d_order <- order[2]
  q_order <- order[3]
  
  w <- if (d_order > 0) diff(y_trans, differences = d_order) else y_trans
  xreg_t <- if (tendencia) seq_along(w) else NULL
  
  fit <- stats::arima(
    w,
    order        = c(p_order, 0, q_order),
    xreg         = xreg_t,
    include.mean = include.mean,
    method       = "ML"
  )
  
  lb_list <- lapply(m_lags, function(m) ljung_box(fit$residuals, m = m, p = p_order, q = q_order))
  names(lb_list) <- paste0("lb_", m_lags)
  
  return(list(
    fit         = fit,
    raices      = raices_modelo(fit),
    params      = validar_parametros(fit),
    ljung_box   = lb_list,
    jb          = prueba_jarque_bera(fit$residuals),
    overfitting = sobreajuste(w, order, include.mean = include.mean, tendencia = tendencia)
  ))
}