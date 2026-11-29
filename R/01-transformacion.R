library(ggplot2)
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
analisis_dispersion_nivel <- function(y, tam_bloque) {
  n  <- length(y)
  nb <- n %/% tam_bloque
  y  <- y[(n - nb * tam_bloque + 1):n]
  bloque <- rep(seq_len(nb), each = tam_bloque)
  
  medios <- as.numeric(tapply(y, bloque, mean))
  stds   <- as.numeric(tapply(y, bloque, function(x) sd(diff(x))))
  
  fit_lm <- lm(log(stds) ~ log(medios))
  pendiente <- unname(coef(fit_lm)[2])
  
  list(bloques = data.frame(media = medios, sd_diff = stds),
       regresion = fit_lm,
       pendiente = pendiente,
       ic_pendiente = confint(fit_lm)[2, ],
       lambda_disp = 1 - pendiente,
       n_bloques = nb, tam_bloque = tam_bloque,
       descartadas = n %% tam_bloque)
}

graficar_serie <- function(fechas, y, titulo, unidad) {
  ggplot(data.frame(fecha = fechas, valor = y), aes(fecha, valor)) +
    geom_line() +
    scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
    labs(title = titulo, x = "Fecha", y = unidad,
         caption = paste0("T = ", length(y), " observaciones")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

graficar_dispersion_nivel <- function(res, titulo) {
  ggplot(res$bloques, aes(media, sd_diff)) +
    geom_point(size = 2) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "red") +
    scale_x_log10() +
    scale_y_log10() +
    labs(title = titulo,
         x = "Nivel medio del bloque (escala log)",
         y = "Desv. est. de la primera diferencia (escala log)",
         subtitle = sprintf("pendiente = %.2f  →  λ = 1 − pendiente = %.2f",
                            res$pendiente, res$lambda_disp),
         caption = sprintf("%d bloques de %d observaciones",
                           res$n_bloques, res$tam_bloque)) +
    theme_minimal()
}

graficar_perfil_lambda <- function(perfil, titulo) {
  lam_hat <- attr(perfil, "lambda_hat")
  ci      <- attr(perfil, "ci")
  corte   <- max(perfil$log_lik) - 0.5 * qchisq(0.95, df = 1)
  
  ggplot(perfil, aes(lambda, log_lik)) +
    geom_line() +
    geom_hline(yintercept = corte, linetype = "dashed") +
    geom_vline(xintercept = lam_hat, colour = "red", linetype = "dashed") +
    geom_vline(xintercept = ci, colour = "blue", linetype = "dotted") +
    labs(title = titulo,
         subtitle = sprintf("λ̂ = %.2f, IC 95 %% = [%.2f, %.2f]", lam_hat, ci[1], ci[2]),
         x = expression(lambda), y = "Log-verosimilitud perfil (con jacobiano)",
         caption = sprintf("Modelo base ARIMA(%d,%d,%d)", attr(perfil, "orden_base")[1],
                           attr(perfil, "orden_base")[2], attr(perfil, "orden_base")[3])) +
    theme_minimal()
}

# Valor "redondeado" dentro del IC: entre los candidatos admitidos, el de mayor log-verosimilitud
lambda_redondeado <- function(perfil, candidatos = c(-1, -0.5, 0, 0.5, 1)) {
  ci <- attr(perfil, "ci")
  dentro <- candidatos[candidatos >= ci[1] & candidatos <= ci[2]]
  if (length(dentro) == 0) return(NA_real_)
  ll <- sapply(dentro, function(l) perfil$log_lik[which.min(abs(perfil$lambda - l))])
  dentro[which.max(ll)]
}
