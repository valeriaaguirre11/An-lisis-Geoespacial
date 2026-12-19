########## ANÁLISIS ESPACIAL DE ALERTAS DE DEFORESTACIÓN ##########
# Proyecto reproducible: abrir TrabajoFinal.Rproj y mantener la carpeta Datos
# dentro de la carpeta principal del proyecto.

#1.  ANÁLISIS COBERTURA DE MANGLAR 

# 1.1. LIBRERÍAS Y CONFIGURACIÓN ---------------------------------------------
library(sf)
library(ggplot2)
library(showtext)
library(spatstat.geom)
library(spatstat.explore)
library(spatstat.model)

# Fuente: utiliza Times New Roman cuando está disponible en el computador.
# Si no está instalada, utiliza una fuente serif equivalente.
ruta_fuente <- "C:/Windows/Fonts/times.ttf"
if (file.exists(ruta_fuente)) {
  font_add("Times New Roman", ruta_fuente)
  showtext_auto()
  familia_grafica <- "Times New Roman"
} else {
  familia_grafica <- "serif"
}

# La carpeta Datos debe estar dentro de la carpeta principal del proyecto.
# Abrir TrabajoFinal.Rproj antes de ejecutar este script.
ruta_datos <- file.path(getwd(), "Datos")
stopifnot(dir.exists(ruta_datos))

# Verificar que estén disponibles las capas necesarias.
archivos_requeridos <- c(
  file.path(ruta_datos, "Limite", "LimiteManglaresBuffer.shp"),
  file.path(ruta_datos, "Limite", "LimiteManglares.shp"),
  file.path(ruta_datos, "Limite", "LimiteUsoSostenibleBuffer.shp"),
  file.path(ruta_datos, "Limite", "LimiteUsoSostenible.shp"),
  file.path(ruta_datos, "Deforestacion", "DeforestacionManglaresBuffer.shp"),
  file.path(ruta_datos, "Deforestacion", "DeforestacionUsoSostenibleBuffer.shp")
)
if (!all(file.exists(archivos_requeridos))) {
  stop("Faltan uno o más shapefiles. Verifica la estructura de la carpeta Datos.")
}

# 1.2. CARGA Y PREPARACIÓN DE DATOS -----------------------------------------
limite_manglar <- st_read(
  file.path(ruta_datos, "Limite", "LimiteManglaresBuffer.shp"), quiet = TRUE
)
puntos_manglar <- st_read(
  file.path(ruta_datos, "Deforestacion", "DeforestacionManglaresBuffer.shp"), quiet = TRUE
)

# Límite del área de manglar (se muestra únicamente en el primer mapa).
limite_base_manglar <- st_read(
  file.path(ruta_datos, "Limite", "LimiteManglares.shp"), quiet = TRUE
)

limite_manglar <- st_transform(limite_manglar, st_crs(puntos_manglar))
limite_base_manglar <- st_transform(limite_base_manglar, st_crs(puntos_manglar))
stopifnot(!st_is_longlat(puntos_manglar))

# Resumen básico de los datos.
nrow(puntos_manglar)
sum(puntos_manglar$Area_ha, na.rm = TRUE)

# 1.3. DISTRIBUCIÓN ESPACIAL DE LAS ALERTAS -------------------------------
ggplot() +
  geom_sf(data = limite_manglar, fill = "gray95", color = "gray30", linewidth = 0.5) +
  geom_sf(data = limite_base_manglar, fill = NA, color = "black",
          linewidth = 0.7, linetype = "dashed") +
  geom_sf(data = puntos_manglar, color = "darkred", size = 0.6, alpha = 0.6) +
  labs(
    title = "Distribución espacial de alertas de deforestación",
    subtitle = "Área de manglar y buffer de 1 km",
    x = "Este (m)", y = "Norte (m)",
    caption = "Fuente: Global Forest Watch"
  ) +
  theme_minimal(base_family = familia_grafica)

# Concentración por cuadrículas hexagonales de 1 km.
hexagonos_manglar <- st_make_grid(limite_manglar, cellsize = 1000, square = FALSE) |>
  st_sf() |>
  st_intersection(limite_manglar)

hexagonos_manglar$n_puntos <- lengths(st_intersects(hexagonos_manglar, puntos_manglar))

ggplot() +
  geom_sf(data = hexagonos_manglar, aes(fill = n_puntos), color = "white", linewidth = 0.2) +
  geom_sf(data = limite_manglar, fill = NA, color = "gray20", linewidth = 0.5) +
  scale_fill_gradient(low = "white", high = "darkred", name = "Número de puntos") +
  labs(
    title = "Concentración espacial de alertas",
    subtitle = "Cuadrículas hexagonales de 1 km",
    x = "Este (m)", y = "Norte (m)", caption = "Fuente: Global Forest Watch."
  ) +
  theme_minimal(base_family = familia_grafica)

# CONSTRUCCIÓN DEL PATRÓN DE PUNTOS EN KILÓMETROS 
# Las capas sf permanecen en metros para la cartografía. El patrón ppp se
# transforma a km: distancias en km, K en km² e intensidad en puntos/km².
ventana_manglar <- as.owin(limite_manglar)
ventana_km <- rescale(ventana_manglar, s = 1000, unitname = "km")
coordenadas_km <- st_coordinates(puntos_manglar) / 1000

patron_manglar <- ppp(
  x = coordenadas_km[, 1],
  y = coordenadas_km[, 2],
  window = ventana_km
)

# 1.4. ANÁLISIS POR CUADRANTES ----------------------------------------------
cuadrantes_manglar <- st_make_grid(limite_manglar, n = c(10, 5)) |>
  st_sf() |>
  st_intersection(limite_manglar)

cuadrantes_manglar$n_puntos <- lengths(st_intersects(cuadrantes_manglar, puntos_manglar))

ggplot() +
  geom_sf(data = cuadrantes_manglar, aes(fill = n_puntos), color = "gray50", linewidth = 0.3) +
  geom_sf(data = limite_manglar, fill = NA, color = "gray25", linewidth = 0.6) +
  geom_sf(data = puntos_manglar, color = "#800020", size = 0.4, alpha = 0.7) +
  geom_sf_text(data = cuadrantes_manglar, aes(label = n_puntos), color = "gray20",
               size = 3, family = familia_grafica) +
  scale_fill_gradient(low = "white", high = "#B8A0A8", name = "Puntos por\ncuadrante") +
  labs(title = "Distribución de alertas por cuadrantes",
       subtitle = "Cuadrícula regular de 10 × 5", x = "Este (m)", y = "Norte (m)") +
  theme_minimal(base_family = familia_grafica)

# Prueba chi-cuadrado de aleatoriedad espacial (CSR).
prueba_cuadrantes_manglar <- quadrat.test(patron_manglar, nx = 10, ny = 5)
prueba_cuadrantes_manglar

# 1.5. FUNCIÓN K DE RIPLEY Y ENVOLVENTE BAJO CSR -----------------------------

K_manglar <- Kest(
  patron_manglar, correction = c("isotropic", "translate", "border"))
distancias <- K_manglar$r

plot(
  K_manglar,
  main = "Función K de Ripley",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )")
)

# Envolvente bajo CSR
set.seed(421060)

env_K_CSR <- envelope(
  patron_manglar,
  fun = Kest,
  nsim = 99,
  correction = "isotropic"
)

plot(
  env_K_CSR,
  main = "Envolvente de la función K bajo CSR",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )"),
  ylim = c(0, 100),
  lwd = 2,
  family = "Times New Roman"
)

# 1.6. FUNCIÓN L DE RIPLEY ---------------------------------------------------
L_manglar <- Lest(patron_manglar, correction = c("isotropic", "translate", "border"))

plot(
  L_manglar,
  main = "Función L de Ripley",
  xlab = "Distancia (km)",
  ylab = "L(r) (km)",
  lwd = 2,
  family = "Times New Roman")

# 1.7. DENSIDAD ESPACIAL DE ALERTAS -------------------------------------------

# Calcular densidad espacial (puntos/km²)
densidad_manglar <- density(patron_manglar)

# Convertir superficie a data frame
df_densidad_manglar <- as.data.frame(densidad_manglar)

# Convertir coordenadas de km a metros
df_densidad_manglar$x <- df_densidad_manglar$x * 1000
df_densidad_manglar$y <- df_densidad_manglar$y * 1000

# Tamaño de las celdas
res_x <- median(diff(sort(unique(df_densidad_manglar$x))))
res_y <- median(diff(sort(unique(df_densidad_manglar$y))))

# Gráfico de densidad espacial
ggplot() +
  geom_tile(
    data = df_densidad_manglar,
    aes(x = x, y = y, fill = value),
    width = res_x,
    height = res_y
  ) +
  geom_sf(
    data = limite_manglar,
    fill = NA,
    color = "grey25",
    linewidth = 0.5
  ) +
  geom_sf(
    data = puntos_manglar,
    color = "black",
    size = 0.35,
    alpha = 0.4
  ) +
  scale_fill_gradientn(
    colors = c("#F5E6E8", "#D8A7B1", "#A64D65", "#800020"),
    name = "Densidad\n(puntos/km²)"
  ) +
  coord_sf(
    crs = st_crs(limite_manglar),
    datum = st_crs(limite_manglar)
  ) +
  labs(
    title = "Densidad espacial de alertas de deforestación",
    subtitle = "Área de manglar y buffer de 1 km",
    x = "Este (m)",
    y = "Norte (m)"
  ) +
  theme_minimal(base_family = familia_grafica)

# 1.8. MODELOS DETERMINANTALES AJUSTADOS POR PALM ---------------------------------------------

modelo_gauss_manglar <- dppm(patron_manglar ~ 1, dppGauss, method = "palm")
modelo_cauchy_dpp_manglar <- dppm(patron_manglar ~ 1, dppCauchy, method = "palm")
modelo_matern_dpp_manglar <- dppm(patron_manglar ~ 1, dppMatern, method = "palm")
modelo_bessel_manglar <- dppm(patron_manglar ~ 1, dppBessel, method = "palm")

#CÁLCULO DE LAS FUNCIONES K TEÓRICAS 

distancias <- K_manglar$r

K_determinantales <- list(
  Gaussian = Kmodel(modelo_gauss_manglar)(distancias),
  Cauchy = Kmodel(modelo_cauchy_dpp_manglar)(distancias),
  Matern = Kmodel(modelo_matern_dpp_manglar)(distancias),
  Bessel = Kmodel(modelo_bessel_manglar)(distancias)
)

#COMPARACIÓN GRÁFICA DE LOS MODELOS 

# K empírica como curva inicial
plot(
  distancias, K_manglar$iso,
  type = "l",
  col = "black",
  lwd = 2,
  main = "Comparación de modelos determinantales",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )")
)

# Agregar progresivamente las curvas teóricas
lines(distancias, K_determinantales$Gaussian,
      col = "#800020", lwd = 2)

lines(distancias, K_determinantales$Cauchy,
      col = "#C06080", lwd = 2)

lines(distancias, K_determinantales$Matern,
      col = "#D4A017", lwd = 2)

lines(distancias, K_determinantales$Bessel,
      col = "#426B69", lwd = 2)

legend(
  "topleft",
  legend = c(
    "K empírica",
    "Gaussian",
    "Cauchy",
    "Matérn",
    "Bessel"
  ),
  col = c("black", "#800020", "#C06080", "#D4A017", "#426B69"),
  lty = 1,
  lwd = 2,
  bty = "n"
)

# COMPARACIÓN DEL DESEMPEÑO DE LOS MODELOS 

comparacion_determinantales <- data.frame(
  Modelo = c("Gaussian", "Cauchy", "Matérn", "Bessel"),
  LogLik = c(
    as.numeric(logLik(modelo_gauss_manglar)),
    as.numeric(logLik(modelo_cauchy_dpp_manglar)),
    as.numeric(logLik(modelo_matern_dpp_manglar)),
    as.numeric(logLik(modelo_bessel_manglar))
  ),
  AIC = c(
    AIC(modelo_gauss_manglar),
    AIC(modelo_cauchy_dpp_manglar),
    AIC(modelo_matern_dpp_manglar),
    AIC(modelo_bessel_manglar)
  )
)

comparacion_determinantales <- comparacion_determinantales[
  order(comparacion_determinantales$AIC),
]

comparacion_determinantales

# PARÁMETROS ESTIMADOS 

parameters(modelo_gauss_manglar)
parameters(modelo_cauchy_dpp_manglar)
parameters(modelo_matern_dpp_manglar)
parameters(modelo_bessel_manglar)

# 1.9. MODELOS NEYMAN-SCOTT AJUSTADOS POR PALM ----------------------------

modelo_thomas_palm <- kppm(
  patron_manglar, clusters = "Thomas", method = "palm"
)

modelo_matern_palm <- kppm(
  patron_manglar, clusters = "MatClust", method = "palm"
)

modelo_cauchy_palm <- kppm(
  patron_manglar, clusters = "Cauchy", method = "palm"
)

modelo_vargamma_palm <- kppm(
  patron_manglar, clusters = "VarGamma", nu = 1, method = "palm"
)

# COMPARACIÓN GRÁFICA DE LOS MODELOS 
# Calcular las funciones K teóricas de los cuatro modelos Palm
K_NeymanScott_palm <- list(
  Thomas = Kmodel(modelo_thomas_palm)(distancias),
  `Matern Cluster` = Kmodel(modelo_matern_palm)(distancias),
  Cauchy = Kmodel(modelo_cauchy_palm)(distancias),
  `Variance Gamma` = Kmodel(modelo_vargamma_palm)(distancias))

plot(
  distancias, K_manglar$iso,
  type = "l",
  col = "black",
  lwd = 2,
  ylim = range(c(K_manglar$iso, unlist(K_NeymanScott_palm)), na.rm = TRUE),
  main = "Comparación de modelos Neyman–Scott (Palm)",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )")
)

# Agregar progresivamente las curvas teóricas
lines(distancias, K_NeymanScott_palm$Thomas,
      col = "#800020", lwd = 2)

lines(distancias, K_NeymanScott_palm$`Matern Cluster`,
      col = "#D4A017", lwd = 2)

lines(distancias, K_NeymanScott_palm$Cauchy,
      col = "#2878A0", lwd = 2)

lines(distancias, K_NeymanScott_palm$`Variance Gamma`,
      col = "#56876D", lwd = 2)

legend(
  "topleft",
  legend = c(
    "K empírica",
    "Thomas",
    "Matérn Cluster",
    "Cauchy",
    "Variance Gamma"
  ),
  col = c("black", "#800020", "#D4A017", "#2878A0", "#56876D"),
  lty = 1,
  lwd = 2,
  bty = "n"
)
# COMPARACIÓN MEDIANTE AIC 

modelos_palm <- list(
  Thomas = modelo_thomas_palm,
  `Matern Cluster` = modelo_matern_palm,
  Cauchy = modelo_cauchy_palm,
  `Variance Gamma` = modelo_vargamma_palm
)

comparacion_palm <- data.frame(
  Modelo = names(modelos_palm),
  LogLik = sapply(modelos_palm, function(x) as.numeric(logLik(x))),
  AIC = sapply(modelos_palm, AIC)
)

comparacion_palm$Delta_AIC <- 
  comparacion_palm$AIC - min(comparacion_palm$AIC)

comparacion_palm <- comparacion_palm[
  order(comparacion_palm$AIC),
]

print(comparacion_palm, digits = 8)

# PARÁMETROS ESTIMADOS 

parameters(modelo_thomas_palm)
parameters(modelo_matern_palm)
parameters(modelo_cauchy_palm)

modelo_vargamma_palm$clustpar
modelo_vargamma_palm$modelpar
modelo_vargamma_palm$clustargs

# 1.10. MODELOS NEYMAN-SCOTT AJUSTADOS POR MINCON ----------------------------

modelo_thomas_mincon <- kppm(
  patron_manglar, clusters = "Thomas", method = "mincon"
)

modelo_matern_mincon <- kppm(
  patron_manglar, clusters = "MatClust", method = "mincon"
)

modelo_cauchy_mincon <- kppm(
  patron_manglar, clusters = "Cauchy", method = "mincon"
)

modelo_vargamma_mincon <- kppm(
  patron_manglar, clusters = "VarGamma", nu = 1, method = "mincon"
)

# FUNCIONES K TEÓRICAS 

K_NeymanScott_mincon <- list(
  Thomas = Kmodel(modelo_thomas_mincon)(distancias),
  `Matern Cluster` = Kmodel(modelo_matern_mincon)(distancias),
  Cauchy = Kmodel(modelo_cauchy_mincon)(distancias),
  `Variance Gamma` = Kmodel(modelo_vargamma_mincon)(distancias)
)

# COMPARACIÓN GRÁFICA

plot(
  distancias, K_manglar$iso,
  type = "l",
  col = "black",
  lwd = 2,
  ylim = range(c(K_manglar$iso, unlist(K_NeymanScott_mincon)), na.rm = TRUE),
  main = "Modelos Neyman–Scott ajustados por mínimo contraste",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )"),
  family = familia_grafica
)

# Agregar progresivamente las curvas teóricas
lines(distancias, K_NeymanScott_mincon$Thomas, col = "#800020", lwd = 2)
lines(distancias, K_NeymanScott_mincon$`Matern Cluster`, col = "#D4A017", lwd = 2)
lines(distancias, K_NeymanScott_mincon$Cauchy, col = "#2878A0", lwd = 2)
lines(distancias, K_NeymanScott_mincon$`Variance Gamma`, col = "#56876D", lwd = 2)

legend(
  "topleft",
  legend = c("K empírica", "Thomas", "Matérn Cluster", "Cauchy", "Variance Gamma"),
  col = c("black", "#800020", "#D4A017", "#2878A0", "#56876D"),
  lty = 1,
  lwd = 2,
  bty = "n",
  text.font = 1
)

# COMPARACIÓN DEL AJUSTE

modelos_mincon <- list(
  Thomas = modelo_thomas_mincon,
  `Matern Cluster` = modelo_matern_mincon,
  Cauchy = modelo_cauchy_mincon,
  `Variance Gamma` = modelo_vargamma_mincon
)

comparacion_mincon <- data.frame(
  Modelo = names(modelos_mincon),
  
  Contraste = sapply(modelos_mincon, function(x) {
    x$Fit$mcfit$opt$value
  }),
  
  RMSE = sapply(K_NeymanScott_mincon, function(x) {
    sqrt(mean((K_manglar$iso - x)^2, na.rm = TRUE))
  }),
  
  Convergencia = sapply(modelos_mincon, function(x) {
    x$Fit$mcfit$opt$convergence
  })
)

comparacion_mincon <- comparacion_mincon[
  order(comparacion_mincon$Contraste),
]

print(comparacion_mincon, digits = 8)

# PARÁMETROS ESTIMADOS

parameters(modelo_thomas_mincon)
parameters(modelo_matern_mincon)
parameters(modelo_cauchy_mincon)

modelo_vargamma_mincon$clustpar
modelo_vargamma_mincon$modelpar
modelo_vargamma_mincon$clustargs

# 1.11. MODELOS COX - LOG-GAUSSIAN COX PROCESS -------------------------------

# MODELO COX - LOG-GAUSSIAN CON COVARIANZA EXPONENCIAL

modelo_cox_exp_manglar <- kppm(
  patron_manglar,
  clusters = "LGCP",
  model = "exponential",
  method = "mincon"
)

# MODELO COX - LOG-GAUSSIAN CON COVARIANZA MATERN

modelo_cox_matern_manglar <- kppm(
  patron_manglar,
  clusters = "LGCP",
  model = "matern",
  nu = 1.5,
  method = "mincon"
)

# FUNCIONES K TEORICAS DE LOS MODELOS COX

K_cox_exp_manglar <- Kmodel(modelo_cox_exp_manglar)(distancias)

K_cox_matern_manglar <- Kmodel(modelo_cox_matern_manglar)(distancias)

# GRAFICO COMPARATIVO

plot(
  distancias, K_manglar$iso,
  type = "l",
  col = "black",
  lwd = 2,
  ylim = range(c(K_manglar$iso, K_cox_exp_manglar,
                 K_cox_matern_manglar), na.rm = TRUE),
  main = "Modelos Cox LGCP - Manglar",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )"),
  family = familia_grafica
)

lines(distancias, K_cox_exp_manglar, col = "#800020", lwd = 2)
lines(distancias, K_cox_matern_manglar, col = "#56876D", lwd = 2)

legend(
  "topleft",
  legend = c("K empírica", "Cox LGCP exponencial", "Cox LGCP Matern"),
  col = c("black", "#800020", "#56876D"),
  lty = 1,
  lwd = 2,
  bty = "n",
  text.font = 1
)

# COMPARACIÓN DEL AJUSTE

modelos_cox_mincon <- list(
  Exponencial = modelo_cox_exp_manglar,
  Matern = modelo_cox_matern_manglar
)

K_Cox_mincon <- list(
  Exponencial = K_cox_exp_manglar,
  Matern = K_cox_matern_manglar
)

comparacion_cox_mincon <- data.frame(
  Modelo = names(modelos_cox_mincon),
  
  Contraste = sapply(modelos_cox_mincon, function(x) {
    x$Fit$mcfit$opt$value
  }),
  
  RMSE = sapply(K_Cox_mincon, function(x) {
    sqrt(mean((K_manglar$iso - x)^2, na.rm = TRUE))
  }),
  
  Convergencia = sapply(modelos_cox_mincon, function(x) {
    x$Fit$mcfit$opt$convergence
  })
)

comparacion_cox_mincon <- comparacion_cox_mincon[
  order(comparacion_cox_mincon$Contraste),
]

print(comparacion_cox_mincon, digits = 8)

# PARÁMETROS ESTIMADOS

parameters(modelo_cox_exp_manglar)
parameters(modelo_cox_matern_manglar)

# 1.12. COMPARACIÓN DEL RMSE ENTRE FAMILIAS -------------------------------

comparacion_RMSE_familias <- rbind(
  data.frame(Familia = "Neyman-Scott", Modelo = comparacion_mincon$Modelo,
             RMSE = comparacion_mincon$RMSE),
  data.frame(Familia = "Cox LGCP", Modelo = comparacion_cox_mincon$Modelo,
             RMSE = comparacion_cox_mincon$RMSE)
)

comparacion_RMSE_familias <- comparacion_RMSE_familias[
  order(comparacion_RMSE_familias$RMSE),
]

print(comparacion_RMSE_familias, digits = 8)

###### MODELO PRE- SELCCIONADO: Cox LGCP-Exponencial: 
# 1.13. ENVOLVENTE K DEL MODELO COX LGCP EXPONENCIAL -------------------------

set.seed(421060)

env_K_cox_exp <- envelope(
  modelo_cox_exp_manglar,
  fun = Kest,
  nsim = 99,
  correction = "isotropic"
)

# GRÁFICO DE LA ENVOLVENTE

# ENVOLVENTE K DEL MODELO COX LGCP EXPONENCIAL

par(
  family = familia_grafica,
  cex.axis = 1.2,
  cex.lab = 1.3,
  cex.main = 1.3,
  mar = c(5, 5, 3, 2)
)

plot(
  env_K_cox_exp$r, env_K_cox_exp$obs,
  type = "n",
  ylim = range(c(env_K_cox_exp$lo, env_K_cox_exp$hi,
                 K_cox_exp_manglar), na.rm = TRUE),
  main = "Envolvente K del modelo Cox LGCP exponencial",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )")
)

polygon(
  c(env_K_cox_exp$r, rev(env_K_cox_exp$r)),
  c(env_K_cox_exp$lo, rev(env_K_cox_exp$hi)),
  col = "gray90", border = NA
)

lines(env_K_cox_exp$r, env_K_cox_exp$obs,
      col = "black", lwd = 3)

lines(env_K_cox_exp$r, K_cox_exp_manglar,
      col = "#800020", lwd = 3)

legend(
  "topleft",
  legend = c("K empírica", "K teórica Cox exponencial", "Envolvente"),
  col = c("black", "#800020", "gray70"),
  lty = c(1, 1, NA),
  lwd = c(3, 3, NA),
  pch = c(NA, NA, 15),
  pt.cex = 2,
  cex = 1.1,
  bty = "n"
)

# DESEMPEÑO DE LA ENVOLVENTE COX LGCP EXPONENCIAL

K_observada <- env_K_cox_exp$obs
K_inferior <- env_K_cox_exp$lo
K_superior <- env_K_cox_exp$hi

dentro <- K_observada >= K_inferior & K_observada <= K_superior
exceso <- pmax(K_inferior - K_observada, 0) + pmax(K_observada - K_superior, 0)

evaluacion_env <- data.frame(
  Distancias_evaluadas = length(dentro),
  Dentro_envolvente = sum(dentro, na.rm = TRUE),
  Fuera_envolvente = sum(!dentro, na.rm = TRUE),
  Porcentaje_dentro = round(mean(dentro, na.rm = TRUE) * 100, 2),
  Desviacion_promedio = round(mean(exceso, na.rm = TRUE), 4)
)

print(evaluacion_env)


#2. ANÁLISIS COBERTURA DE USOS SOTENIBLE-----------

# La carpeta Datos debe estar dentro de la carpeta principal del proyecto.
ruta_datos <- file.path(getwd(), "Datos")
stopifnot(dir.exists(ruta_datos))

# Verificar que estén disponibles las capas necesarias.
archivos_requeridos <- c(
  file.path(ruta_datos, "Limite", "LimiteUsoSostenibleBuffer.shp"),
  file.path(ruta_datos, "Limite", "LimiteUsoSostenible.shp"),
  file.path(ruta_datos, "Deforestacion", "DeforestacionUsoSostenibleBuffer.shp")
)
if (!all(file.exists(archivos_requeridos))) {
  stop("Faltan uno o más shapefiles. Verifica la estructura de la carpeta Datos.")
}

# 2.1. CARGA Y PREPARACIÓN DE DATOS -----------------------------------------
limite_uso <- st_read(
  file.path(ruta_datos, "Limite", "LimiteUsoSostenibleBuffer.shp"), quiet = TRUE
)

puntos_uso <- st_read(
  file.path(ruta_datos, "Deforestacion", "DeforestacionUsoSostenibleBuffer.shp"), quiet = TRUE
)

# Límite del área de uso sostenible (se muestra únicamente en el primer mapa).
limite_base_uso <- st_read(
  file.path(ruta_datos, "Limite", "LimiteUsoSostenible.shp"), quiet = TRUE
)

limite_uso <- st_transform(limite_uso, st_crs(puntos_uso))
limite_base_uso <- st_transform(limite_base_uso, st_crs(puntos_uso))
stopifnot(!st_is_longlat(puntos_uso))

# Resumen básico de los datos.
nrow(puntos_uso)
sum(puntos_uso$Area_ha, na.rm = TRUE)

# 2.2. DISTRIBUCIÓN ESPACIAL DE LAS ALERTAS -------------------------------
ggplot() +
  geom_sf(data = limite_uso, fill = "gray95", color = "gray30", linewidth = 0.5) +
  geom_sf(data = limite_base_uso, fill = NA, color = "black",
          linewidth = 0.7, linetype = "dashed") +
  geom_sf(data = puntos_uso, color = "darkred", size = 0.6, alpha = 0.6) +
  labs(
    title = "Distribución espacial de alertas de deforestación",
    subtitle = "Área de uso sostenible y buffer de 1 km",
    x = "Este (m)", y = "Norte (m)",
    caption = "Fuente: Global Forest Watch"
  ) +
  theme_minimal(base_family = familia_grafica)

# 3.1. Concentración por cuadrículas hexagonales de 1 km.
hexagonos_uso <- st_make_grid(limite_uso, cellsize = 1000, square = FALSE) |>
  st_sf() |>
  st_intersection(limite_uso)

hexagonos_uso$n_puntos <- lengths(st_intersects(hexagonos_uso, puntos_uso))

ggplot() +
  geom_sf(data = hexagonos_uso, aes(fill = n_puntos), color = "white", linewidth = 0.2) +
  geom_sf(data = limite_uso, fill = NA, color = "gray20", linewidth = 0.5) +
  scale_fill_gradient(low = "white", high = "darkred", name = "Número de puntos") +
  labs(
    title = "Concentración espacial de alertas",
    subtitle = "Cuadrículas hexagonales de 1 km",
    x = "Este (m)", y = "Norte (m)", caption = "Fuente: Global Forest Watch."
  ) +
  theme_minimal(base_family = familia_grafica)

# 2.3 CONSTRUCCIÓN DEL PATRÓN DE PUNTOS EN KILÓMETROS -----------------------
# Las capas sf permanecen en metros para la cartografía. El patrón ppp se
# transforma a km: distancias en km, K en km² e intensidad en puntos/km².
ventana_uso <- as.owin(limite_uso)
ventana_uso_km <- rescale(ventana_uso, s = 1000, unitname = "km")
coordenadas_uso_km <- st_coordinates(puntos_uso) / 1000

patron_uso <- ppp(
  x = coordenadas_uso_km[, 1],
  y = coordenadas_uso_km[, 2],
  window = ventana_uso_km
)

# 2.4. ANÁLISIS POR CUADRANTES ----------------------------------------------
cuadrantes_uso <- st_make_grid(limite_uso, n = c(10, 5)) |>
  st_sf() |>
  st_intersection(limite_uso)

cuadrantes_uso$n_puntos <- lengths(st_intersects(cuadrantes_uso, puntos_uso))

ggplot() +
  geom_sf(data = cuadrantes_uso, aes(fill = n_puntos), color = "gray50", linewidth = 0.3) +
  geom_sf(data = limite_uso, fill = NA, color = "gray25", linewidth = 0.6) +
  geom_sf(data = puntos_uso, color = "#800020", size = 0.4, alpha = 0.7) +
  geom_sf_text(data = cuadrantes_uso, aes(label = n_puntos), color = "gray20",
               size = 3, family = familia_grafica) +
  scale_fill_gradient(low = "white", high = "#B8A0A8", name = "Puntos por\ncuadrante") +
  labs(
    title = "Distribución de alertas por cuadrantes",
    subtitle = "Cuadrícula regular de 10 × 5",
    x = "Este (m)", y = "Norte (m)"
  ) +
  theme_minimal(base_family = familia_grafica)

# Prueba chi-cuadrado de aleatoriedad espacial (CSR).
prueba_cuadrantes_uso <- quadrat.test(patron_uso, nx = 10, ny = 5)
prueba_cuadrantes_uso

# 2.5 FUNCIÓN K DE RIPLEY Y ENVOLVENTE BAJO CSR -----------------------------
K_uso <- Kest(patron_uso, correction = c("isotropic", "translate", "border"))
distancias_uso <- K_uso$r

plot(
  K_uso,
  main = "Función K de Ripley",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )"),
  family = familia_grafica
)

# Envolvente bajo CSR.
set.seed(421060)
env_K_CSR_uso <- envelope(
  patron_uso,
  fun = Kest,
  nsim = 99,
  correction = "isotropic"
)

plot(
  env_K_CSR_uso,
  main = "Envolvente de la función K bajo CSR",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )"),
  lwd = 2,
  family = familia_grafica
)

# 2.6. FUNCIÓN L DE RIPLEY ---------------------------------------------------
L_uso <- Lest(patron_uso, correction = c("isotropic", "translate", "border"))

plot(
  L_uso,
  main = "Función L de Ripley",
  xlab = "Distancia (km)",
  ylab = "L(r) (km)",
  lwd = 2,
  family = familia_grafica
)

# 2.7. DENSIDAD ESPACIAL DE ALERTAS -----------------------------------------

# Calcular densidad espacial (puntos/km²).
densidad_uso <- density(patron_uso)

# Convertir superficie a data frame.
df_densidad_uso <- as.data.frame(densidad_uso)

# Convertir coordenadas de km a metros.
df_densidad_uso$x <- df_densidad_uso$x * 1000
df_densidad_uso$y <- df_densidad_uso$y * 1000

# Tamaño de las celdas.
res_x <- median(diff(sort(unique(df_densidad_uso$x))))
res_y <- median(diff(sort(unique(df_densidad_uso$y))))

# Gráfico de densidad espacial.
ggplot() +
  geom_tile(
    data = df_densidad_uso,
    aes(x = x, y = y, fill = value),
    width = res_x,
    height = res_y
  ) +
  geom_sf(
    data = limite_uso,
    fill = NA,
    color = "grey25",
    linewidth = 0.5
  ) +
  geom_sf(
    data = puntos_uso,
    color = "black",
    size = 0.35,
    alpha = 0.4
  ) +
  scale_fill_gradientn(
    colors = c("#F5E6E8", "#D8A7B1", "#A64D65", "#800020"),
    name = "Densidad\n(puntos/km²)"
  ) +
  coord_sf(
    crs = st_crs(limite_uso),
    datum = st_crs(limite_uso)
  ) +
  labs(
    title = "Densidad espacial de alertas de deforestación",
    subtitle = "Área de uso sostenible y buffer de 1 km",
    x = "Este (m)",
    y = "Norte (m)"
  ) +
  theme_minimal(base_family = familia_grafica)

# 2.8. MODELOS NEYMAN–SCOTT AJUSTADOS POR MÍNIMO CONTRASTE -------------------

modelo_thomas_mincon_uso <- kppm(
  patron_uso, clusters = "Thomas", method = "mincon"
)

modelo_matern_mincon_uso <- kppm(
  patron_uso, clusters = "MatClust", method = "mincon"
)

modelo_cauchy_mincon_uso <- kppm(
  patron_uso, clusters = "Cauchy", method = "mincon"
)

modelo_vargamma_mincon_uso <- kppm(
  patron_uso, clusters = "VarGamma", nu = 1, method = "mincon"
)

# FUNCIONES K TEÓRICAS.
K_NeymanScott_mincon_uso <- list(
  Thomas = Kmodel(modelo_thomas_mincon_uso)(distancias_uso),
  `Matern Cluster` = Kmodel(modelo_matern_mincon_uso)(distancias_uso),
  Cauchy = Kmodel(modelo_cauchy_mincon_uso)(distancias_uso),
  `Variance Gamma` = Kmodel(modelo_vargamma_mincon_uso)(distancias_uso)
)

# COMPARACIÓN GRÁFICA.
plot(
  distancias_uso, K_uso$iso,
  type = "l",
  col = "black",
  lwd = 2,
  ylim = range(c(K_uso$iso, unlist(K_NeymanScott_mincon_uso)), na.rm = TRUE),
  main = "Modelos Neyman–Scott ajustados por mínimo contraste",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )"),
  family = familia_grafica
)

lines(distancias_uso, K_NeymanScott_mincon_uso$Thomas, col = "#800020", lwd = 2)
lines(distancias_uso, K_NeymanScott_mincon_uso$`Matern Cluster`, col = "#D4A017", lwd = 2)
lines(distancias_uso, K_NeymanScott_mincon_uso$Cauchy, col = "#2878A0", lwd = 2)
lines(distancias_uso, K_NeymanScott_mincon_uso$`Variance Gamma`, col = "#56876D", lwd = 2)

legend(
  "topleft",
  legend = c("K empírica", "Thomas", "Matérn Cluster", "Cauchy", "Variance Gamma"),
  col = c("black", "#800020", "#D4A017", "#2878A0", "#56876D"),
  lty = 1,
  lwd = 2,
  bty = "n"
)

# COMPARACIÓN DEL AJUSTE.
modelos_mincon_uso <- list(
  Thomas = modelo_thomas_mincon_uso,
  `Matern Cluster` = modelo_matern_mincon_uso,
  Cauchy = modelo_cauchy_mincon_uso,
  `Variance Gamma` = modelo_vargamma_mincon_uso
)

comparacion_mincon_uso <- data.frame(
  Modelo = names(modelos_mincon_uso),
  Contraste = sapply(modelos_mincon_uso, function(x) x$Fit$mcfit$opt$value),
  RMSE = sapply(K_NeymanScott_mincon_uso, function(x)
    sqrt(mean((K_uso$iso - x)^2, na.rm = TRUE))),
  Convergencia = sapply(modelos_mincon_uso, function(x) x$Fit$mcfit$opt$convergence)
)

comparacion_mincon_uso <- comparacion_mincon_uso[
  order(comparacion_mincon_uso$Contraste),
]

print(comparacion_mincon_uso, digits = 8)

# PARÁMETROS ESTIMADOS.
parameters(modelo_thomas_mincon_uso)
parameters(modelo_matern_mincon_uso)
parameters(modelo_cauchy_mincon_uso)
modelo_vargamma_mincon_uso$clustpar
modelo_vargamma_mincon_uso$modelpar
modelo_vargamma_mincon_uso$clustargs

# 2.9. MODELOS COX - LOG-GAUSSIAN COX PROCESS -------------------------------

# MODELO COX - LOG-GAUSSIAN CON COVARIANZA EXPONENCIAL.
modelo_cox_exp_mincon_uso <- kppm(
  patron_uso,
  clusters = "LGCP",
  model = "exponential",
  method = "mincon"
)

# MODELO COX - LOG-GAUSSIAN CON COVARIANZA MATÉRN.
modelo_cox_matern_mincon_uso <- kppm(
  patron_uso,
  clusters = "LGCP",
  model = "matern",
  nu = 1.5,
  method = "mincon"
)

# FUNCIONES K TEÓRICAS DE LOS MODELOS COX.
K_cox_exp_mincon_uso <- Kmodel(modelo_cox_exp_mincon_uso)(distancias_uso)
K_cox_matern_mincon_uso <- Kmodel(modelo_cox_matern_mincon_uso)(distancias_uso)

# GRÁFICO COMPARATIVO.
plot(
  distancias_uso, K_uso$iso,
  type = "l",
  col = "black",
  lwd = 2,
  ylim = range(c(K_uso$iso, K_cox_exp_mincon_uso,
                 K_cox_matern_mincon_uso), na.rm = TRUE),
  main = "Modelos Cox LGCP - Uso sostenible",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )"),
  family = familia_grafica
)

lines(distancias_uso, K_cox_exp_mincon_uso, col = "#800020", lwd = 2)
lines(distancias_uso, K_cox_matern_mincon_uso, col = "#56876D", lwd = 2)

legend(
  "topleft",
  legend = c("K empírica", "Cox LGCP exponencial", "Cox LGCP Matérn"),
  col = c("black", "#800020", "#56876D"),
  lty = 1,
  lwd = 2,
  bty = "n"
)

# COMPARACIÓN DEL AJUSTE.
modelos_cox_mincon_uso <- list(
  Exponencial = modelo_cox_exp_mincon_uso,
  Matern = modelo_cox_matern_mincon_uso
)

K_Cox_mincon_uso <- list(
  Exponencial = K_cox_exp_mincon_uso,
  Matern = K_cox_matern_mincon_uso
)

comparacion_cox_mincon_uso <- data.frame(
  Modelo = names(modelos_cox_mincon_uso),
  Contraste = sapply(modelos_cox_mincon_uso, function(x) x$Fit$mcfit$opt$value),
  RMSE = sapply(K_Cox_mincon_uso, function(x)
    sqrt(mean((K_uso$iso - x)^2, na.rm = TRUE))),
  Convergencia = sapply(modelos_cox_mincon_uso, function(x) x$Fit$mcfit$opt$convergence)
)

comparacion_cox_mincon_uso <- comparacion_cox_mincon_uso[
  order(comparacion_cox_mincon_uso$Contraste),
]

print(comparacion_cox_mincon_uso, digits = 8)

# PARÁMETROS ESTIMADOS.
parameters(modelo_cox_exp_mincon_uso)
parameters(modelo_cox_matern_mincon_uso)

# 2.10. COMPARACIÓN DEL RMSE ENTRE FAMILIAS -------------------------------

comparacion_RMSE_familias_uso <- rbind(
  data.frame(
    Familia = "Neyman-Scott",
    Modelo = comparacion_mincon_uso$Modelo,
    RMSE = comparacion_mincon_uso$RMSE
  ),
  data.frame(
    Familia = "Cox LGCP",
    Modelo = comparacion_cox_mincon_uso$Modelo,
    RMSE = comparacion_cox_mincon_uso$RMSE
  )
)

comparacion_RMSE_familias_uso <- comparacion_RMSE_familias_uso[
  order(comparacion_RMSE_familias_uso$RMSE),
]

print(comparacion_RMSE_familias_uso, digits = 8)

# 2.11. MODELO PRESELECCIONADO: Cox LGCP - Exponencial (Uso sostenible)

# 2.12. ENVOLVENTE K DEL MODELO COX LGCP EXPONENCIAL -------------------------

set.seed(421060)

env_K_cox_exp_uso <- envelope(
  modelo_cox_exp_mincon_uso,
  fun = Kest,
  nsim = 99,
  correction = "isotropic"
)

# GRÁFICO DE LA ENVOLVENTE

par(
  family = familia_grafica,
  cex.axis = 1.2,
  cex.lab = 1.3,
  cex.main = 1.3,
  mar = c(5, 5, 3, 2)
)

plot(
  env_K_cox_exp_uso$r, env_K_cox_exp_uso$obs,
  type = "n",
  ylim = range(c(env_K_cox_exp_uso$lo, env_K_cox_exp_uso$hi,
                 K_cox_exp_mincon_uso), na.rm = TRUE),
  main = "Envolvente K del modelo Cox LGCP exponencial - Uso sostenible",
  xlab = "Distancia (km)",
  ylab = expression(K(r) ~ "(km"^2*" )")
)

polygon(
  c(env_K_cox_exp_uso$r, rev(env_K_cox_exp_uso$r)),
  c(env_K_cox_exp_uso$lo, rev(env_K_cox_exp_uso$hi)),
  col = "gray90", border = NA
)

lines(env_K_cox_exp_uso$r, env_K_cox_exp_uso$obs,
      col = "black", lwd = 3)

lines(env_K_cox_exp_uso$r, K_cox_exp_mincon_uso,
      col = "#800020", lwd = 3)

legend(
  "topleft",
  legend = c("K empírica", "K teórica Cox exponencial", "Envolvente"),
  col = c("black", "#800020", "gray70"),
  lty = c(1, 1, NA),
  lwd = c(3, 3, NA),
  pch = c(NA, NA, 15),
  pt.cex = 2,
  cex = 1.1,
  bty = "n"
)

# DESEMPEÑO DE LA ENVOLVENTE COX LGCP EXPONENCIAL

K_observada_uso <- env_K_cox_exp_uso$obs
K_inferior_uso <- env_K_cox_exp_uso$lo
K_superior_uso <- env_K_cox_exp_uso$hi

dentro_uso <- K_observada_uso >= K_inferior_uso &
  K_observada_uso <= K_superior_uso

exceso_uso <- pmax(K_inferior_uso - K_observada_uso, 0) +
  pmax(K_observada_uso - K_superior_uso, 0)

evaluacion_env_uso <- data.frame(
  Distancias_evaluadas = length(dentro_uso),
  Dentro_envolvente = sum(dentro_uso, na.rm = TRUE),
  Fuera_envolvente = sum(!dentro_uso, na.rm = TRUE),
  Porcentaje_dentro = round(mean(dentro_uso, na.rm = TRUE) * 100, 2),
  Desviacion_promedio = round(mean(exceso_uso, na.rm = TRUE), 4)
)

print(evaluacion_env_uso)















