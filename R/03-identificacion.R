# Cálculo de ACF y PACF muestrales con bandas (ruido blanco y Bartlett):
library(ggplot2)
calcular_acf_pacf <- function(w, max_lag = 15){
  n <- length(w)
  banda_rb <- 1.96 / sqrt(n)
  
  acf_obj  <- stats::acf(w, lag.max = max_lag, plot = FALSE)
  pacf_obj <- stats::pacf(w, lag.max = max_lag, plot = FALSE)
  
  r_vals <- as.numeric(acf_obj$acf[-1])
  
  # Banda de Bartlett para la ACF: 1.96 * sqrt((1 + 2 * sum_{i=1}^{k-1} r_i^2) / n)
  banda_bartlett <- numeric(max_lag)
  for (k in 1:max_lag) {
    suma_r2 <- if (k == 1) 0 else sum(r_vals[1:(k - 1)]^2)
    banda_bartlett[k] <- 1.96 * sqrt((1 + 2 * suma_r2) / n)
  }
  
  df_acf <- data.frame(
    Lag            = 1:max_lag,
    ACF            = r_vals,
    PACF           = as.numeric(pacf_obj$acf[1:max_lag]),
    Banda_RB       = banda_rb,
    Banda_Bartlett = banda_bartlett
  )
  
  return(df_acf)
}

# Implementación propia de EACF por regresiones iteradas (Tsay & Tiao, 1984) en R base:
eacf_propia <- function(w, ar_max = 5, ma_max = 5){
  w_c <- as.numeric(w - mean(w, na.rm = TRUE))
  n <- length(w_c)
  
  symbol_matrix <- matrix("", nrow = ar_max + 1, ncol = ma_max + 1)
  rownames(symbol_matrix) <- paste0("AR-", 0:ar_max)
  colnames(symbol_matrix) <- paste0("MA-", 0:ma_max)
  
  # Lista para almacenar los residuos iterados e^{(p, q-1)} de cada fila p
  res_prev <- vector("list", ar_max + 1)
  
  for (q in 0:ma_max){
    for (p in 0:ar_max){
      if (q == 0){
        if (p == 0){
          res <- w_c
        } else {
          # Regresión AR(p) por OLS en R base
          idx <- (p + 1):n
          X_ar <- sapply(1:p, function(j) w_c[idx - j])
          fit <- stats::lm.fit(x = X_ar, y = w_c[idx])
          res <- fit$residuals
        }
      } else{
        # Regresión iterada: w_t sobre w_{t-1}...w_{t-p} y e^{(p, q-1)}_{t-1}...e^{(p, q-1)}_{t-q}
        e_prev <- res_prev[[p + 1]]
        # Alinear índices: e_prev tiene longitud n - p - (q - 1)
        m <- length(e_prev)
        # Necesitamos q rezagos de e_prev, así que usamos los últimos (m - q) puntos
        n_reg <- m - q
        y_reg <- w_c[(n - n_reg + 1):n]
        
        X_list <- list()
        if (p > 0) {
          X_ar <- sapply(1:p, function(j) w_c[(n - n_reg + 1 - j):(n - j)])
          X_list[[length(X_list) + 1]] <- X_ar
        }
        X_ma <- sapply(1:q, function(j) e_prev[(m - n_reg + 1 - j):(m - j)])
        X_list[[length(X_list) + 1]] <- X_ma
        
        X_mat <- do.call(cbind, X_list)
        fit <- stats::lm.fit(x = X_mat, y = y_reg)
        res <- fit$residuals
      }
      
      # Guardar residuos para la iteración q + 1
      res_prev[[p + 1]] <- res
      
      # Autocorrelación muestral en el rezago q + 1
      r_k <- stats::acf(res, lag.max = q + 1, plot = FALSE)$acf[q + 2]
      se  <- 2 / sqrt(n - p - q)
      
      symbol_matrix[p + 1, q + 1] <- if (abs(r_k) <= se) "o" else "x"
    }
  }
  
  return(list(eacf = symbol_matrix,
    ar.max = ar_max,
    ma.max = ma_max))
}

# Función envoltorio para cálculo de EACF (usaTSA::eacf o eacf_propia):
calcular_eacf <- function(w, ar_max = 5, ma_max = 5){
  if (!requireNamespace("TSA", quietly = TRUE)){
    return(eacf_propia(w, ar_max, ma_max))
  }
  return(TSA::eacf(w, ar.max = ar_max, ma.max = ma_max))
}

graficar_acf_pacf <- function(w, titulo, max_lag = 20) {
  d <- calcular_acf_pacf(w, max_lag)
  acf_df  <- data.frame(Rezago = d$Lag, valor = d$ACF,  panel = "ACF muestral",
                        rb = d$Banda_RB, bart = d$Banda_Bartlett)
  pacf_df <- data.frame(Rezago = d$Lag, valor = d$PACF, panel = "PACF muestral",
                        rb = d$Banda_RB, bart = NA_real_)
  df <- rbind(acf_df, pacf_df)
  df$panel <- factor(df$panel, levels = c("ACF muestral", "PACF muestral"))
  ggplot(df, aes(Rezago, valor)) +
    geom_hline(yintercept = 0) +
    geom_segment(aes(xend = Rezago, yend = 0)) +
    geom_hline(aes(yintercept =  rb), linetype = "dashed", colour = "blue") +
    geom_hline(aes(yintercept = -rb), linetype = "dashed", colour = "blue") +
    geom_step(aes(y =  bart), colour = "red", na.rm = TRUE) +
    geom_step(aes(y = -bart), colour = "red", na.rm = TRUE) +
    facet_wrap(~ panel, nrow = 1) +
    labs(title = titulo, x = "Rezago", y = NULL) +
    theme_minimal()
}
