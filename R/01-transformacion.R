# Transformación Box-Cox:
boxcox_tr <- function(y, lambda) {
  if (abs(lambda) < 1e-6) {
    return(log(y))
  } else {
    return((y^lambda - 1) / lambda)
  }
}

# Transformación Box-Cox inversa:
boxcox_inv <- function(z, lambda) {
  if (abs(lambda) < 1e-6) {
    return(exp(z))
  } else {
    base <- z * lambda + 1
    return(base^(1 / lambda))
  }
}

# Perfil de Log-Verosimilitud de Lambda con Jacobiano:
perfil_lambda <- function(y, grid_lambda = seq(-1, 2, by = 0.01), orden = c(0, 1, 1)) {
  if (any(y <= 0, na.rm = TRUE)) {
    stop("Error en perfil_lambda: La serie contiene valores nulos o negativos.")
  }
  
  sum_log_y <- sum(log(y))
  results <- data.frame(lambda = grid_lambda, log_lik = NA_real_)
  
  for (i in seq_along(grid_lambda)) {
    lam <- grid_lambda[i]
    z <- boxcox_tr(y, lam)
    
    fit <- tryCatch({
      stats::arima(z, order = orden, method = "ML")
    }, error = function(e) NULL)
    
    if (!is.null(fit)) {
      # Log-verosimilitud ARIMA + Jacobiano: (lambda - 1) * sum(log(y_t))
      results$log_lik[i] <- fit$loglik + (lam - 1) * sum_log_y
    }
  }
  
  results <- results[!is.na(results$log_lik), ]
  max_idx <- which.max(results$log_lik)
  lambda_hat <- results$lambda[max_idx]
  max_ll <- results$log_lik[max_idx]
  
  # Punto crítico Chi-cuadrado 95% (qchisq(0.95, 1) / 2 ≈ 1.9207)
  cutoff <- max_ll - 0.5 * qchisq(0.95, df = 1)
  in_ci <- results$lambda[results$log_lik >= cutoff]
  
  attr(results, "lambda_hat") <- lambda_hat
  attr(results, "ci")         <- c(min(in_ci), max(in_ci))
  attr(results, "orden_base") <- orden
  
  return(results)
}

# Análisis de Dispersión vs Nivel:
analisis_dispersion_nivel <- function(y, num_bloques = 10) {
  n <- length(y)
  tam_bloque <- floor(n / num_bloques)
  diff_y <- diff(y)
  
  medios <- numeric(num_bloques)
  stds   <- numeric(num_bloques)
  
  for (b in 1:num_bloques) {
    idx_start <- (b - 1) * tam_bloque + 1
    idx_end   <- if (b == num_bloques) n else b * tam_bloque
    
    medios[b] <- mean(y[idx_start:idx_end])
    stds[b]   <- sd(diff_y[idx_start:min(idx_end - 1, length(diff_y))])
  }
  
  df_log <- data.frame(log_mean = log(medios), log_sd = log(stds))
  fit_lm <- lm(log_sd ~ log_mean, data = df_log)
  
  pendiente <- unname(coef(fit_lm)[2])
  lambda_disp <- 1 - pendiente
  
  return(list(
    bloques     = data.frame(media = medios, sd_diff = stds),
    regresion   = fit_lm,
    pendiente   = pendiente,
    lambda_disp = lambda_disp
  ))
}
