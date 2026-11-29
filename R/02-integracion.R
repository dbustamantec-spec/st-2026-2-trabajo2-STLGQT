# Diferenciación:
library(ggplot2)
diferenciar_serie <- function(y, d = 1) {
  if (d == 0) return(y)
  return(diff(y, differences = d))
}

# Tabla de Varianzas, r1 y ACF Muestrales para g(Z), grad g(Z) y grad^2 g(Z):
tabla_varianzas_acf <- function(z, max_lag = 10) {
  g0 <- z
  g1 <- diff(z, differences = 1)
  g2 <- diff(z, differences = 2)
  
  acf0 <- stats::acf(g0, lag.max = max_lag, plot = FALSE)$acf[-1]
  acf1 <- stats::acf(g1, lag.max = max_lag, plot = FALSE)$acf[-1]
  acf2 <- stats::acf(g2, lag.max = max_lag, plot = FALSE)$acf[-1]
  
  res <- data.frame(
    Diferencias = c("d = 0 (Nivel g(Z))", "d = 1 (Primera diff grad g(Z))", "d = 2 (Segunda diff grad^2 g(Z))"),
    Varianza    = c(var(g0, na.rm = TRUE), var(g1, na.rm = TRUE), var(g2, na.rm = TRUE)),
    r1          = c(acf0[1], acf1[1], acf2[1]),
    stringsAsFactors = FALSE
  )
  
  return((resumen = res))
}

# Prueba de Dickey-Fuller Aumentada propia en R base (para bono de implementación):
prueba_adf_propia <- function(y, type = c("trend", "drift", "none"), max_lags = NULL, criterio = c("AIC", "BIC")) {
  type <- match.arg(type)
  criterio <- match.arg(criterio)
  n <- length(y)
  
  if (is.null(max_lags)) {
    max_lags <- trunc((n - 1)^(1 / 3))
  }
  
  dy <- diff(y)
  # Muestra común para comparar criterios de información entre p = 0, ..., max_lags
  idx_start <- max_lags + 1
  idx_end   <- length(dy)
  n_eff     <- idx_end - idx_start + 1
  
  target <- dy[idx_start:idx_end]
  y_lag1 <- y[idx_start:idx_end]
  t_vec  <- (idx_start + 1):(idx_end + 1)
  
  # Construir matriz de rezagos de dy
  lag_mat <- NULL
  if (max_lags > 0) {
    lag_mat <- sapply(1:max_lags, function(k) dy[(idx_start - k):(idx_end - k)])
    colnames(lag_mat) <- paste0("dy_lag", 1:max_lags)
  }
  
  ic_vals <- numeric(max_lags + 1)
  fits    <- vector("list", max_lags + 1)
  
  for (p in 0:max_lags) {
    df_reg <- data.frame(target = target, y_lag1 = y_lag1) 
    if (type == "trend") df_reg$trend <- t_vec
    if (p > 0) df_reg <- cbind(df_reg, lag_mat[, 1:p, drop = FALSE])
    
    form <- if (type == "none") target ~ . - 1 else target ~ .
    fit <- stats::lm(form, data = df_reg)
    fits[[p + 1]] <- fit
    
    rss <- sum(stats::resid(fit)^2)
    k_params <- length(stats::coef(fit))
    penalizacion <- if (criterio == "AIC") 2 else log(n_eff)
    ic_vals[p + 1] <- n_eff * log(rss / n_eff) + penalizacion * k_params
  }
  
  best_idx <- which.min(ic_vals)
  best_p   <- best_idx - 1
  best_fit <- fits[[best_idx]]
  
  # Reajustar con toda la muestra disponible para el rezago elegido p (igual que urca::ur.df)
  idx_s2 <- best_p + 1
  target2 <- dy[idx_s2:idx_end]
  y_lag1_2 <- y[idx_s2:idx_end]
  t_vec2 <- (idx_s2 + 1):(idx_end + 1)
  
  df_final <- data.frame(target = target2, y_lag1 = y_lag1_2)
  if (type == "trend") df_final$trend <- t_vec2
  if (best_p > 0) {
    lag_mat2 <- sapply(1:best_p, function(k) dy[(idx_s2 - k):(idx_end - k)])
    colnames(lag_mat2) <- paste0("dy_lag", 1:best_p)
    df_final <- cbind(df_final, lag_mat2)
  }
  
  form_final <- if (type == "none") (target ~ . - 1) else (target ~ .)
  fit_final <- stats::lm(form_final, data = df_final)
  sum_fit <- summary(fit_final)$coefficients
  
  tau_obs <- sum_fit["y_lag1", "t value"]
  
  # Valores críticos aproximados al 5% (Tabla Dickey-Fuller / MacKinnon para n ~ 150-200)
  cval_5 <- switch(type,
                   "trend" = -3.43,
                   "drift" = -2.88,
                   "none"  = -1.95)
  
  decision <- if (tau_obs < cval_5) "Rechazar H0 (Sin raíz unitaria)" else "No Rechazar H0 (Raíz Unitaria)"
  
  return(list(
    type        = type,
    criterio    = criterio,
    rezagos     = best_p,
    tau_obs     = as.numeric(tau_obs),
    cval_5_aprox = cval_5,
    decision    = decision,
    modelo_ols  = fit_final
  ))
}

# Prueba t para la Constante theta_0 en la serie diferenciada (regla de S_w / HAC):
prueba_constante_theta0 <- function(diff_y, max_lag = NULL){
  n <- length(diff_y)
  if (is.null(max_lag)) max_lag <- min(10, floor(n / 4))
  
  mean_w <- mean(diff_y, na.rm = TRUE)
  s2_w   <- var(diff_y, na.rm = TRUE)
  
  r_k <- stats::acf(diff_y, lag.max = max_lag, plot = FALSE)$acf[-1]
  pesos <- 1 - (1:length(r_k)) / (length(r_k) + 1)
  factor_autocorr <- 1 + 2 * sum(r_k * pesos)
  
  # Evitar varianza negativa en muestras finitas si r_1 es muy negativo
  factor_autocorr <- max(0.05, factor_autocorr)
  se_w <- sqrt((s2_w / n) * factor_autocorr)
  
  df <- n - 1
  t_stat <- mean_w / se_w
  t_crit <- qt(0.975, df = df)
  p_val  <- 2 * (1 - pt(abs(t_stat), df = df))
  
  decision <- if (p_val < 0.05) "Rechazar theta_0 = 0 (Incluir Constante)" else "No Rechazar theta_0 = 0 (Sin Constante)"
  
  return(list(
    media    = mean_w,
    se_w     = se_w,
    t_stat   = t_stat,
    t_crit   = t_crit,
    df       = df,
    p_valor  = p_val,
    decision = decision
  ))
}


graficar_acf_d <- function(z, titulo, max_lag = 20) {
  etiquetas <- c("g(Z)", "∇g(Z)", "∇²g(Z)")
  piezas <- lapply(0:2, function(d) {
    w <- if (d == 0) z else diff(z, differences = d)
    a <- stats::acf(w, lag.max = max_lag, plot = FALSE)
    data.frame(rezago = as.numeric(a$lag[-1]), acf = as.numeric(a$acf[-1]),
               banda = qnorm(0.975) / sqrt(length(w)),
               d = etiquetas[d + 1])
  })
  df <- do.call(rbind, piezas)
  df$d <- factor(df$d, levels = etiquetas)
  ggplot(df, aes(rezago, acf)) +
    geom_segment(aes(xend = rezago, yend = 0)) +
    geom_hline(aes(yintercept =  banda), linetype = "dashed", colour = "blue") +
    geom_hline(aes(yintercept = -banda), linetype = "dashed", colour = "blue") +
    geom_hline(yintercept = 0) +
    facet_wrap(~ d, nrow = 1) +
    labs(title = titulo, x = "Rezago", y = "ACF muestral") +
    theme_minimal()
}


estrategia_adf <- function(g, criterio = "AIC", max_lags = NULL) {
  pasos <- list(list(z = g,                      tp = "trend", lab = "g(Z)"),
                list(z = diff(g),                tp = "drift", lab = "∇g(Z)"),
                list(z = diff(g, differences = 2), tp = "none",  lab = "∇²g(Z)"))
  filas <- list()
  for (p in pasos) {
    r <- prueba_adf_propia(p$z, p$tp, max_lags = max_lags, criterio = criterio)
    rechaza <- r$tau_obs < r$cval_5_aprox
    filas[[length(filas) + 1]] <- data.frame(
      Serie = p$lab, Especificacion = p$tp, Criterio = criterio, Rezagos = r$rezagos,
      tau = r$tau_obs, VC_5pct = r$cval_5_aprox, Rechaza = rechaza)
    if (rechaza) break          # estrategia secuencial: se detiene al rechazar
  }
  do.call(rbind, filas)
}
