leer_serie <- function(ruta, nombre_serie, unidad_medida, frecuencia_serie) {

  datos <- read.csv(ruta, stringsAsFactors = FALSE)
  
  datos$fecha <- as.Date(datos$fecha)
  datos <- datos[order(datos$fecha), ]
  
  T_obs  <- nrow(datos)
  fecha_inicio <- min(datos$fecha)
  fecha_fin <- max(datos$fecha)
  rango_txt  <- paste(fecha_inicio, "a", fecha_fin)
  
  val_min  <- min(datos$valor)
  val_max<- max(datos$valor)
  val_media <- mean(datos$valor)
  

  ficha <- data.frame(Archivo = basename(ruta),
    Nombre  = nombre_serie,
    Unidad  = unidad_medida,
    Frecuencia = frecuencia_serie,
    Rango_Fechas = rango_txt,
    T_ = T_obs,
    Minimo  = round(val_min, 2),
    Maximo = round(val_max, 2),
    Media  = round(val_media, 2),
    stringsAsFactors = FALSE)
  
  return(list(datos = datos, ficha = ficha))
}
