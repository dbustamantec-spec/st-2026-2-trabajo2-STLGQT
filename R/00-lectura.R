library(kableExtra)
leer_serie <- function(ruta, nombre_serie, unidad_medida, 
                       frecuencia_serie, cantidad_mide = "", 
                       rasgo_determinante = "", ...){
  datos <- read.csv(ruta, stringsAsFactors = FALSE)
  colnames(datos) <- c("fecha", "valor")
  datos$fecha <- as.Date(datos$fecha)
  datos <- datos[order(datos$fecha), ]
  
  n_obs <- nrow(datos)
  rango_fechas <- paste(min(datos$fecha), "a", max(datos$fecha))
  min_val      <- min(datos$valor, na.rm = TRUE)
  max_val      <- max(datos$valor, na.rm = TRUE)
  media_val    <- mean(datos$valor, na.rm = TRUE)
  
  ficha <- data.frame(Archivo = basename(ruta),
    Nombre= nombre_serie,
    Unidad = unidad_medida,
    Frecuencia  = frecuencia_serie,
    Rango_Fechas = rango_fechas,
    T = n_obs,
    Minimo = round(min_val, 2),
    Maximo= round(max_val, 2),
    Media = round(media_val, 2),
    Cantidad_Mide = cantidad_mide,
    Rasgo_Determinante = rasgo_determinante,
    stringsAsFactors= FALSE
  )
  
  return(list(datos = datos, ficha = ficha))
}