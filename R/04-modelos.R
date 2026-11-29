# Requiere boxcox_tr() de 01-transformacion.R

# Contrato obligatorio (Sección 1): recibe z en escala original
ajustar_modelo <- function(z, orden, lambda = 1, constante = TRUE, tendencia = FALSE, 
                           metodo = "ML") {
  metodo <- match.arg(metodo, choices = c("ML", "CSS", "CSS-ML"))
  
  # 1. Transformación Box-Cox sobre la serie original z
  g_z <- if (abs(lambda - 1) < 1e-6){
    as.numeric(z)
  } else if (abs(lambda) < 1e-6){
    log(as.numeric(z))
  } else {
    (as.numeric(z)^lambda - 1) / lambda
  }
  
  d <- orden[2]
  n <- length(g_z)
  
  # 2. Ajuste según especificación determinista (recta vs diferenciación)
  if (tendencia){
    # Caso estacionario alrededor de una recta: g(Z_t) = beta_0 + beta_1 * t + W_t
    t_vec <- seq_len(n)
    fit <- stats::arima(
      g_z,
      order        = c(orden[1], 0, orden[3]),
      xreg         = t_vec,
      include.mean = constante,
      method       = metodo
    )
  } else if (d > 0){
    # Diferenciación explícita para controlar la constante theta_0 en d >= 1
    w <- diff(g_z, differences = d)
    fit <- stats::arima(
      w,
      order        = c(orden[1], 0, orden[3]),
      include.mean = constante,
      method       = metodo
    )
  } else{
    fit <- stats::arima(
      g_z,
      order = orden,
      include.mean = constante,
      method = metodo
    )
  }
  
  # 3. Coeficientes, errores estándar e intervalos del 95%
  coefs   <- stats::coef(fit)
  vcov_m  <- fit$var.coef
  se_coef <- sqrt(diag(vcov_m))
  
  # Notación del curso: theta(B) = 1 - theta_1 B - ... (invierte signo de ma* de stats::arima)
  coefs_curso <- coefs
  idx_ma <- grep("^ma", names(coefs_curso))
  if (length(idx_ma) > 0) {
    coefs_curso[idx_ma] <- -coefs_curso[idx_ma]
  }
  
  tabla_coef <- data.frame(Estimado_R  = coefs,
                           Estimado_Curso = coefs_curso,
                           Error_Est = se_coef,
                           IC_95_Inf = coefs_curso - 1.96 * se_coef,
                           IC_95_Sup = coefs_curso + 1.96 * se_coef,
                           t_Stat= coefs_curso / se_coef,
                           p_Valor  = 2 * (1 - stats::pnorm(abs(coefs_curso / se_coef)))
  )
  
  return(list(modelo = fit,
              coeficientes = tabla_coef,
              sigma2= fit$sigma2,
              covarianza = vcov_m,
              residuos = as.numeric(stats::residuals(fit))
  ))
}

# Criterios AIC y SBC bajo la regla del curso (muestra común de N residuos, Sección 6c):
criterios <- function(lista_ajustes, p_max = NULL){
  # Permite pasar un único ajuste o una lista nombrada de candidatos
  if (!is.null(lista_ajustes$modelo)){
    lista_ajustes <- list(Modelo = lista_ajustes)
  }
  
  if (is.null(p_max)){
    p_max <- max(sapply(lista_ajustes, function(x) x$modelo$arma[1]))
  }
  
  filas <- lapply(names(lista_ajustes), function(nombre) {
    obj <- lista_ajustes[[nombre]]
    fit <- obj$modelo
    res <- obj$residuos
    
    # Muestra común arrancando en t = p_max + 1
    res_comun <- res[(p_max + 1):length(res)]
    N <- length(res_comun)
    S_star <- sum(res_comun^2, na.rm = TRUE)
    sigma2_hat <- S_star / N
    
    # M: número de parámetros estimados sin contar sigma_a^2
    M <- length(stats::coef(fit))
    
    aic_curso <- N * log(sigma2_hat) + 2 * M
    sbc_curso <- N * log(sigma2_hat) + M * log(N)
    
    data.frame(Modelo = nombre,
               N_comun = N,
               M_params = M,
               Sigma2_comun = sigma2_hat,
               AIC_curso   = aic_curso,
               SBC_curso  = sbc_curso,
               AIC_R  = stats::AIC(fit),
               BIC_R = stats::BIC(fit),
               stringsAsFactors = FALSE
    )
  })
  
  return(do.call(rbind, filas))
}

# Estimación por mínimos cuadrados condicionales (CSS) en R base con optim() (Bono):
estimacion_css_base <- function(w, p = 1, q = 0, incluir_media = TRUE) {
  w <- as.numeric(w)
  n <- length(w)
  inicio <- max(p, q) + 1
  
  fun_ss <- function(par) {
    idx <- 1
    if (incluir_media) {
      mu <- par[idx]
      idx <- idx + 1
    } else {
      mu <- 0
    }
    
    phi <- if (p > 0) par[idx:(idx + p - 1)] else numeric(0)
    idx <- idx + p
    theta <- if (q > 0) par[idx:(idx + q - 1)] else numeric(0)
    
    a <- numeric(n)
    w_c <- w - mu
    
    for (t in inicio:n) {
      ar_term <- if (p > 0) sum(phi * w_c[(t - 1):(t - p)]) else 0
      ma_term <- if (q > 0) sum(theta * a[(t - 1):(t - q)]) else 0
      a[t] <- w_c[t] - ar_term - ma_term
    }
    
    return(sum(a[inicio:n]^2))
  }
  
  n_par <- as.integer(incluir_media) + p + q
  init_par <- rep(0, n_par)
  if (incluir_media) init_par[1] <- mean(w)
  
  opt <- stats::optim(init_par, fun_ss, method = "BFGS", hessian = TRUE)
  
  n_eff <- n - max(p, q)
  sigma2_css <- opt$value / n_eff
  cov_css <- 2 * sigma2_css * solve(opt$hessian)
  se_css <- sqrt(diag(cov_css))
  
  nombres <- c(
    if (incluir_media) "intercept" else NULL,
    if (p > 0) paste0("ar", 1:p) else NULL,
    if (q > 0) paste0("ma", 1:q) else NULL
  )
  names(opt$par) <- nombres
  names(se_css)  <- nombres
  
  return(list(
    coef = opt$par,
    se = se_css,
    sigma2 = sigma2_css,
    covarianza = cov_css,
    ss = opt$value
  ))
}


# Tabla de coeficientes en notación del curso a partir de un objeto de ajustar_modelo().
# theta_0 se obtiene por el método delta: Var = g' V g, con g = (1 - sum(phi), -mu, ..., -mu).
tabla_estimacion <- function(aj, orden, tendencia = FALSE, nivel = 0.95) {
  fit   <- aj$modelo
  coefs <- stats::coef(fit)
  V     <- aj$covarianza
  p     <- orden[1]; d <- if (tendencia) 0 else orden[2]
  z_crit <- stats::qnorm(1 - (1 - nivel) / 2)
  
  nombres_R <- names(coefs)
  nom_curso <- sapply(nombres_R, function(nm) {
    if (grepl("^ar", nm)) paste0("phi_", sub("ar", "", nm))
    else if (grepl("^ma", nm)) paste0("theta_", sub("ma", "", nm))
    else if (nm == "intercept") if (tendencia) "beta_0" else if (d > 0) "mu_W" else "mu"
    else if (nm %in% c("xreg", "t_vec")) "beta_1"
    else nm
  })
  
  est <- coefs
  es_ma <- grepl("^ma", nombres_R)
  est[es_ma] <- -est[es_ma]                    # theta_j = -ma_j
  ee  <- sqrt(diag(V))
  
  tab <- data.frame(Parametro = unname(nom_curso), Nombre_R = nombres_R,
                    Estimado = unname(est), EE = unname(ee), stringsAsFactors = FALSE)
  
  # theta_0 (solo cuando se diferencia y el modelo lleva constante)
  if (!tendencia && d > 0 && "intercept" %in% nombres_R) {
    mu   <- coefs[["intercept"]]
    nph  <- paste0("ar", seq_len(p))
    suma <- if (p > 0) sum(coefs[nph]) else 0
    grad <- c(1 - suma, if (p > 0) rep(-mu, p))
    idx  <- c("intercept", if (p > 0) nph)
    th0  <- mu * (1 - suma)
    ee0  <- sqrt(as.numeric(t(grad) %*% V[idx, idx, drop = FALSE] %*% grad))
    tab  <- rbind(tab, data.frame(Parametro = "theta_0", Nombre_R = "mu(1-sum phi)",
                                  Estimado = th0, EE = ee0, stringsAsFactors = FALSE))
  }
  
  # mu_W es solo auxiliar (media de W_t); el parámetro del curso es theta_0
  if ("theta_0" %in% tab$Parametro) tab <- tab[tab$Parametro != "mu_W", ]
  tab$IC95_inf <- tab$Estimado - z_crit * tab$EE
  tab$IC95_sup <- tab$Estimado + z_crit * tab$EE
  tab$t_obs    <- tab$Estimado / tab$EE
  tab$p_valor  <- 2 * (1 - stats::pnorm(abs(tab$t_obs)))
  rownames(tab) <- NULL
  
  attr(tab, "sigma2") <- aj$sigma2
  attr(tab, "loglik") <- fit$loglik
  attr(tab, "n_res")  <- length(aj$residuos)
  tab
}

# Cadena LaTeX del modelo estimado en la notación del curso.
escribir_modelo <- function(aj, orden, lambda = 1, tendencia = FALSE, digitos = 3) {
  tab <- tabla_estimacion(aj, orden, tendencia)
  p <- orden[1]; q <- orden[3]; d <- if (tendencia) 0 else orden[2]
  num <- function(x) formatC(abs(x), format = "f", digits = digitos)
  signo <- function(x) if (x < 0) "-" else "+"
  
  # polinomio en B: 1 -/+ c1 B ... (para phi: 1 - phi_j B^j; para theta: 1 - theta_j B^j)
  poli <- function(prefijo, k) {
    if (k == 0) return("")
    cf <- tab$Estimado[match(paste0(prefijo, "_", seq_len(k)), tab$Parametro)]
    trm <- sapply(seq_len(k), function(j) {
      # 1 - c B^j  => signo del termino es el opuesto al de c
      s <- if (cf[j] > 0) "-" else "+"
      b <- if (j == 1) "B" else paste0("B^{", j, "}")
      sprintf("%s %s%s", s, num(cf[j]), b)
    })
    paste0("(1 ", paste(trm, collapse = " "), ")")
  }
  
  g <- if (abs(lambda) < 1e-6) "\\ln Z_t" else if (abs(lambda - 1) < 1e-6) "Z_t" else
    sprintf("\\frac{Z_t^{%g}-1}{%g}", lambda, lambda)
  
  if (tendencia) {
    b0 <- tab$Estimado[tab$Parametro == "beta_0"]; b1 <- tab$Estimado[tab$Parametro == "beta_1"]
    sprintf("%s = %s %s %st + W_t,\\qquad %sW_t = %sa_t,\\quad \\hat\\sigma_a^2 = %s",
            g, formatC(b0, format = "f", digits = digitos), signo(b1), num(b1),
            poli("phi", p), if (q == 0) "" else paste0(poli("theta", q), "\\,"),
            formatC(aj$sigma2, format = "f", digits = digitos))
  } else {
    th0 <- tab$Estimado[tab$Parametro == "theta_0"]
    cte <- if (length(th0) == 1) formatC(th0, format = "f", digits = max(digitos, 4)) else "0"
    dif <- if (d == 0) "" else if (d == 1) "(1-B)" else sprintf("(1-B)^{%d}", d)
    sprintf("%s%s\\,%s = %s + %sa_t,\\quad \\hat\\sigma_a^2 = %s",
            poli("phi", p), dif, g, cte, if (q == 0) "" else paste0(poli("theta", q), "\\,"),
            formatC(aj$sigma2, format = "g", digits = 4))
  }
}

# Ajusta y resume todos los candidatos de una serie por ML exacta.
# candidatos: lista nombrada de vectores c(p, d, q); z en la escala original.
ajustar_candidatos <- function(z, candidatos, lambda = 1, constante = TRUE, tendencia = FALSE) {
  ajustes <- lapply(candidatos, function(o)
    ajustar_modelo(z, orden = o, lambda = lambda, constante = constante,
                   tendencia = tendencia, metodo = "ML"))
  names(ajustes) <- names(candidatos)
  tablas <- Map(function(aj, o) tabla_estimacion(aj, o, tendencia), ajustes, candidatos)
  modelos <- Map(function(aj, o) escribir_modelo(aj, o, lambda, tendencia), ajustes, candidatos)
  list(ajustes = ajustes, tablas = tablas, modelos = modelos)
}