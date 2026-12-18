Análisis geoespacial — DRMI Bahía de Cispatá, La Balsa y Tinajones
================

<style>
body, body *, pre, code, kbd, samp, .hljs, .MathJax { font-family: "Times New Roman", Times, serif !important; }
</style>

# Regresión Ponderada Geográficamente (GWR) aplicada a los datos

## 1. Planteamiento del análisis

La pérdida de cobertura arbórea al interior de un área protegida puede
presentar diferentes patrones espaciales en función de las
características ambientales del territorio y de las dinámicas de
ocupación y aprovechamiento de sus recursos naturales.

En este contexto, se busca evaluar si la asociación entre la
zonificación ambiental y la pérdida de cobertura arbórea en el DRMI
Bahía de Cispatá, La Balsa y Tinajones es homogénea en el territorio o
si, por el contrario, presenta variaciones espaciales y temporales.

### Pregunta de investigación

¿Cómo varía espacialmente la relación entre la zonificación ambiental y
la pérdida de cobertura arbórea en el DRMI Bahía de Cispatá, La Balsa y
Tinajones, y cómo cambia esta relación entre los periodos anterior y
posterior a su declaratoria?

### Objetivo

Evaluar la variabilidad espacial y temporal de la asociación entre la
zonificación ambiental y la pérdida de cobertura arbórea mediante
modelos de regresión global, local y multiescala.

Se consideran dos periodos de seis años:

- Periodo anterior: 2004–2009.
- Segundo periodo: 2010–2015.

El año 2010 se considera un año de transición asociado a la declaratoria
del área protegida.

## 2. Preparación de los datos

Se conserva la cuadrícula de 1 km × 1 km utilizada en los análisis
anteriores, así como la clasificación de la zonificación ambiental en
tres categorías generales: preservación, restauración y uso sostenible.

``` r
library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)
library(spdep)
library(GWmodel)
library(knitr)

set.seed(2026)

knitr::opts_chunk$set(
  fig.width = 10,
  fig.height = 6,
  message = FALSE,
  warning = FALSE
)

theme_set(theme_minimal(base_size = 12))

raiz <- if (dir.exists("Datos/Shapes")) {
  "."
} else if (dir.exists("Entrega2/Datos/Shapes")) {
  "Entrega2"
} else {
  stop("El Rmd debe estar ubicado junto a la carpeta Datos.")
}

shapes <- file.path(raiz, "Datos", "Shapes")

archivo_cob <- file.path(
  shapes, "CoberturasDRMI.shp"
)

archivo_lim <- file.path(
  shapes, "Limite", "runap_id_pnn_03100001.shp"
)

archivo_def <- file.path(
  shapes, "Deforestacion_2004_2015.shp"
)

leer <- function(p) {
  st_read(p, quiet = TRUE) |>
    st_transform(32618) |>
    st_make_valid()
}

cob <- leer(archivo_cob)
limite <- st_union(leer(archivo_lim))
def <- leer(archivo_def)

normalizar <- function(x) {
  iconv(
    tolower(trimws(as.character(x))),
    to = "ASCII//TRANSLIT"
  )
}

z <- normalizar(cob$ZONIF_ACTU)
d <- normalizar(cob$ZON_Detall)

cob$ZON_GENERAL <- case_when(
  d == "uso sostenible del bosque de mangle" ~
    "Preservacion",
  z == "preservacion" ~ "Preservacion",
  z == "recuperacion" ~ "Restauracion",
  z %in% c(
    "proteccion",
    "produccion tipo a",
    "produccion tipo b"
  ) ~ "Uso sostenible",
  TRUE ~ NA_character_
)

# Exclusión de la cobertura de mares y océanos
stopifnot("COB_CORI" %in% names(cob))
cob <- cob |>
  filter(
    is.na(COB_CORI) |
    !grepl("(^|[^a-z])mares y oceanos($|[^a-z])",
            normalizar(COB_CORI))
  )

zona <- cob

territorio <- st_union(st_geometry(cob))

origen <- floor(
  st_bbox(territorio)[c("xmin", "ymin")] / 1000
) * 1000

malla <- st_make_grid(
  territorio,
  cellsize = 1000,
  square = TRUE,
  offset = origen
)

grid <- st_sf(
  ID_CELDA = seq_along(malla),
  geometry = malla
)

grid <- grid[
  lengths(st_intersects(grid, territorio)) > 0,
]

grid <- st_intersection(grid, territorio)

grid <- grid[
  as.numeric(st_area(grid)) > 0,
]

grid <- st_sf(
  id_celda = seq_len(nrow(grid)),
  geometry = st_geometry(grid)
)

grid <- st_intersection(grid, limite)

grid <- grid[
  as.numeric(st_area(grid)) > 0,
]

grid$area_ha <- as.numeric(st_area(grid)) / 10000

n_inicial <- nrow(grid)

codigo <- as.integer(as.character(def$gridcode))

def$anio <- ifelse(
  codigo >= 2000,
  codigo,
  codigo + 2000
)

def <- def[def$anio %in% 2004:2015, ]

zona$cat <- trimws(as.character(zona$ZON_GENERAL))

zona_valida <- zona |>
  filter(!is.na(cat), cat != "")

zc <- st_intersection(
  grid["id_celda"],
  zona_valida["cat"]
)

zt <- zc |>
  mutate(ha = as.numeric(st_area(geometry)) / 10000) |>
  st_drop_geometry() |>
  group_by(id_celda, cat) |>
  summarise(ha = sum(ha), .groups = "drop")

dic <- data.frame(cat = sort(unique(zt$cat)))

dic$variable <- make.names(
  paste0("Z_", dic$cat),
  unique = TRUE
)

zt <- left_join(zt, dic, by = "cat")

zw <- zt |>
  select(id_celda, variable, ha) |>
  pivot_wider(
    names_from = variable,
    values_from = ha,
    values_fill = 0
  )

base <- left_join(grid, zw, by = "id_celda")

vars <- dic$variable

for (v in vars) {
  base[[v]] <- replace_na(base[[v]], 0) /
    base$area_ha * 100
}

base$cobertura_zonificacion <- rowSums(
  st_drop_geometry(base)[vars]
)

if (any(base$cobertura_zonificacion > 100.1)) {
  stop("Se detectaron posibles solapamientos de zonificación.")
}

base <- base |>
  filter(
    cobertura_zonificacion >= 99.9,
    cobertura_zonificacion <= 100.1
  )

ref <- "Z_Uso.sostenible"

stopifnot(ref %in% vars)

x <- setdiff(vars, ref)

dc <- st_intersection(
  base["id_celda"],
  def["anio"]
)

dt <- dc |>
  mutate(
    ha = as.numeric(st_area(geometry)) / 10000,
    periodo = if_else(
      anio <= 2009,
      "antes",
      "despues"
    )
  ) |>
  st_drop_geometry()

per <- dt |>
  group_by(id_celda, periodo) |>
  summarise(ha = sum(ha), .groups = "drop") |>
  pivot_wider(
    names_from = periodo,
    values_from = ha,
    values_fill = 0
  )

base <- left_join(base, per, by = "id_celda")

for (v in c("antes", "despues")) {
  if (!v %in% names(base)) {
    base[[v]] <- 0
  }
  base[[v]] <- replace_na(base[[v]], 0)
}

base <- base |>
  mutate(
    cambio = despues - antes,
    p_antes = 100 * antes / area_ha,
    p_despues = 100 * despues / area_ha,
    p_cambio = p_despues - p_antes
  )

stopifnot(
  all(base$area_ha > 0),
  all(base$p_antes >= 0),
  all(base$p_despues >= 0),
  all(base$p_antes + base$p_despues <= 100.1)
)

datos <- st_drop_geometry(base)

puntos <- st_point_on_surface(base)

spdatos <- as(puntos, "Spatial")

coords <- st_coordinates(puntos)

DM <- gw.dist(dp.locat = coords)

# Verificar y alinear las salidas espaciales con las celdas originales.
stopifnot(!anyDuplicated(base$id_celda),
          !anyDuplicated(as.data.frame(coords)),
          identical(as.integer(spdatos@data$id_celda),
                    as.integer(base$id_celda)))

datos_locales <- function(sdf) {
  xy <- sp::coordinates(sdf)
  if (nrow(xy) != nrow(coords) || ncol(xy) != ncol(coords)) {
    stop("La salida espacial no coincide con la cuadrícula analizada.")
  }
  # Emparejar por coordenadas, no por el orden supuesto de las filas.
  idx <- vapply(seq_len(nrow(coords)), function(i) {
    candidatos <- which(abs(xy[, 1] - coords[i, 1]) <= 1e-6 &
                        abs(xy[, 2] - coords[i, 2]) <= 1e-6)
    if (length(candidatos) != 1L) {
      stop("No se pudo identificar de forma única la celda ", base$id_celda[i])
    }
    candidatos
  }, integer(1))
  stopifnot(!anyDuplicated(idx), nrow(sdf@data) == nrow(coords))
  sdf@data[idx, , drop = FALSE]
}

etiquetas <- c(
  Z_Preservacion = "Preservación",
  Z_Restauracion = "Restauración",
  Z_Uso.sostenible = "Uso sostenible",
  Intercept = "Intercepto",
  "(Intercept)" = "Intercepto"
)

periodos <- c(
  p_antes = "2004–2009",
  p_despues = "2010–2015",
  p_cambio = "Cambio entre periodos"
)

respuestas <- c("p_antes", "p_despues", "p_cambio")

fmt <- function(x, dig = 2) {
  formatC(
    x,
    digits = dig,
    format = "f",
    decimal.mark = ",",
    big.mark = "."
  )
}
```

### Variables consideradas

La variable respuesta corresponde al porcentaje de la superficie de cada
celda que presentó pérdida de cobertura arbórea durante cada periodo.

Las variables explicativas corresponden a la proporción de la celda
perteneciente a cada categoría de zonificación ambiental.

| Variable | Descripcion | Unidad | Funcion |
|:---|:---|:---|:---|
| p_antes | Pérdida de cobertura arbórea 2004–2009 | % | Respuesta |
| p_despues | Pérdida de cobertura arbórea 2010–2015 | % | Respuesta |
| p_cambio | Diferencia entre los dos periodos | Puntos porcentuales | Respuesta complementaria |
| Z_Preservacion | Superficie en preservación | % | Predictora |
| Z_Restauracion | Superficie en restauración | % | Predictora |
| Z_Uso.sostenible | Superficie en uso sostenible | % | Categoría de referencia |

| Indicador                 | Resultado |
|:--------------------------|----------:|
| Número inicial de celdas  |    338.00 |
| Celdas excluidas          |      0.00 |
| Celdas analizadas         |    338.00 |
| Superficie analizada (ha) |  26512.18 |

La base espacial definitiva está conformada por 338 celdas. Las celdas
sin registros de pérdida arbórea se mantienen en el análisis con valor
cero, bajo el supuesto de que cuentan con información válida del
producto de Global Forest Watch.

Se utiliza la categoría de uso sostenible como referencia, debido a que
las proporciones de las tres categorías suman aproximadamente el 100 %
de la superficie de cada celda. Incluir simultáneamente las tres
variables y el intercepto generaría dependencia lineal.

Por consiguiente, los coeficientes de preservación y restauración deben
interpretarse como asociaciones relativas a la categoría de uso
sostenible.

### Distribución espacial de la zonificación ambiental

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-zonificacion-1.png)<!-- -->![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-zonificacion-2.png)<!-- -->

Estos mapas permiten identificar la distribución espacial de las
variables explicativas antes de ajustar los modelos. Son especialmente
importantes para interpretar posteriormente los coeficientes locales,
debido a que la disponibilidad y variabilidad de cada categoría dentro
de los vecindarios condicionan la estabilidad de las estimaciones GWR.

## 3. Análisis exploratorio de la pérdida de cobertura arbórea

Antes de evaluar su asociación con la zonificación ambiental, se analiza
la magnitud, distribución y estructura espacial de la pérdida de
cobertura arbórea.

### 3.1. Variación temporal

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-temporal-1.png)<!-- -->

| Periodo | Perdida_ha | Promedio_anual_ha | Porcentaje_territorio | Celdas_afectadas |
|:---|---:|---:|---:|---:|
| 2004–2009 | 76.389 | 12.732 | 0.288 | 104 |
| 2010–2015 | 177.388 | 29.565 | 0.669 | 154 |

Durante el periodo 2004–2009 se registraron 76,39 ha de pérdida de
cobertura arbórea, mientras que durante 2010–2015 se registraron 177,39
ha.

Esto representa una variación del 132,22 % entre ambos periodos.

La comparación evidencia un cambio en la magnitud de la pérdida de
cobertura arbórea. Sin embargo, este resultado no permite atribuir dicho
cambio a la declaratoria del área protegida, debido a que no se dispone
de un diseño de evaluación causal ni se han incorporado otras variables
explicativas.

### 3.2. Pérdida de cobertura arbórea por categoría de zonificación

La comparación de superficies absolutas puede estar condicionada por la
extensión de cada categoría. Por esta razón, se calcula adicionalmente
el porcentaje de superficie afectada respecto al área disponible de cada
zona dentro de las celdas analizadas.

| Categoria      | Periodo   | Area_zona_ha | Perdida_ha | Porcentaje_afectado |
|:---------------|:----------|-------------:|-----------:|--------------------:|
| Preservación   | 2004–2009 |     8878.830 |      2.028 |               0.023 |
| Preservación   | 2010–2015 |     8878.830 |     11.866 |               0.134 |
| Restauración   | 2004–2009 |     5390.628 |     31.053 |               0.576 |
| Restauración   | 2010–2015 |     5390.628 |     55.320 |               1.026 |
| Uso sostenible | 2004–2009 |    12242.719 |     43.309 |               0.354 |
| Uso sostenible | 2010–2015 |    12242.719 |    110.202 |               0.900 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-perdida-zonas-1.png)<!-- -->

La categoría con mayor proporción de superficie afectada durante
2004–2009 fue Restauración, mientras que durante 2010–2015 fue
Restauración.

Este resultado constituye una primera aproximación a la relación entre
zonificación y pérdida de cobertura arbórea. No obstante, corresponde a
una comparación descriptiva y no permite establecer todavía si dicha
relación es estadísticamente significativa o si presenta variaciones
dentro del territorio.

Adicionalmente, el porcentaje calculado representa la superficie
territorial afectada y no la proporción del bosque inicialmente
disponible que se perdió.

### 3.3. Distribución espacial y cambio entre periodos

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-mapas-perdida-1.png)<!-- -->![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-mapas-perdida-2.png)<!-- -->

| Comportamiento            | Celdas | Porcentaje |
|:--------------------------|-------:|-----------:|
| Aumento de la pérdida     |    119 |      35.21 |
| Disminución de la pérdida |     71 |      21.01 |
| Sin cambio                |    148 |      43.79 |

El cambio temporal no necesariamente ocurre de manera uniforme dentro
del área protegida. Se identifican 119 celdas donde aumentó la pérdida
de cobertura arbórea y 71 donde disminuyó.

Los sectores representados en rojo corresponden a incrementos en la
proporción de superficie afectada, mientras que los sectores azules
representan disminuciones.

Esta distribución permite orientar el análisis hacia la identificación
de relaciones espacialmente diferenciadas con la zonificación ambiental.

### 3.4. Autocorrelación espacial

Se utiliza el índice global de Moran para determinar si las celdas con
valores similares de pérdida arbórea tienden a localizarse próximas
entre sí.

Se emplea una matriz de pesos espaciales basada en los ocho vecinos más
cercanos, simetrizada y estandarizada por filas. Esta estructura se
mantiene para todos los diagnósticos posteriores.

| Periodo               | Moran_I | p_valor | Interpretacion           |
|:----------------------|--------:|--------:|:-------------------------|
| 2004–2009             |  0.0612 |  0.0000 | Autocorrelación positiva |
| 2010–2015             |  0.1456 |  0.0000 | Autocorrelación positiva |
| Cambio entre periodos |  0.0302 |  0.0424 | Autocorrelación positiva |

La autocorrelación espacial positiva indica que las celdas con valores
similares tienden a localizarse próximas entre sí. Una autocorrelación
negativa indica una tendencia a la proximidad entre valores
contrastantes.

La existencia de autocorrelación espacial en la variable respuesta no
demuestra por sí sola que los coeficientes de regresión sean
espacialmente variables. Esta última hipótesis se evalúa posteriormente
mediante GWR y la prueba de Monte Carlo.

### Síntesis del análisis exploratorio

| Pregunta | Resultado |
|:---|:---|
| ¿Cuánto cambió la pérdida arbórea? | 76,39 ha frente a 177,39 ha; variación de 132,22 %. |
| ¿Qué categoría presentó mayor afectación? | Restauración 2004–2009; Restauración 2010–2015 |
| ¿El cambio fue espacialmente uniforme? | 119 celdas aumentaron y 71 disminuyeron. |
| ¿Existe autocorrelación espacial? | 2004–2009: Autocorrelación positiva; 2010–2015: Autocorrelación positiva; Cambio entre periodos: Autocorrelación positiva |

## 4. Modelo de regresión global (OLS)

El modelo de mínimos cuadrados ordinarios permite establecer una primera
aproximación a la asociación entre la zonificación ambiental y la
pérdida de cobertura arbórea, suponiendo que los coeficientes son
constantes en toda el área protegida.

Se ajusta un modelo para cada periodo y un modelo complementario para la
diferencia entre ambos.

Los coeficientes representan el cambio esperado en puntos porcentuales
de pérdida arbórea asociado al incremento de un punto porcentual de
preservación o restauración, en sustitución de uso sostenible y
manteniendo constante la otra categoría.

| Periodo | Variable | Coeficiente | Error_estandar | p_valor | Significancia |
|:---|:---|---:|---:|---:|:---|
| 2004–2009 | Intercepto | 0.17959 | 0.39289 | 0.64790 | No significativo |
| 2004–2009 | Preservación | -0.00232 | 0.00618 | 0.70738 | No significativo |
| 2004–2009 | Restauración | 0.01826 | 0.00713 | 0.01091 | Significativo |
| 2010–2015 | Intercepto | 0.80898 | 0.17463 | 0.00001 | Significativo |
| 2010–2015 | Preservación | -0.00707 | 0.00275 | 0.01051 | Significativo |
| 2010–2015 | Restauración | -0.00048 | 0.00317 | 0.88082 | No significativo |
| Cambio entre periodos | Intercepto | 0.62939 | 0.43184 | 0.14593 | No significativo |
| Cambio entre periodos | Preservación | -0.00475 | 0.00679 | 0.48518 | No significativo |
| Cambio entre periodos | Restauración | -0.01873 | 0.00784 | 0.01741 | Significativo |

| Periodo               | Modelo |     R2 | R2_ajustado |     AICc |   RMSE | Moran_I | p_valor |
|:----------------------|:-------|-------:|------------:|---------:|-------:|--------:|--------:|
| 2004–2009             | OLS    | 0.0253 |      0.0195 | 1984.340 | 4.5017 |  0.0550 |  0.0000 |
| 2010–2015             | OLS    | 0.0217 |      0.0159 | 1436.197 | 2.0009 |  0.1275 |  0.0000 |
| Cambio entre periodos | OLS    | 0.0169 |      0.0111 | 2048.232 | 4.9480 |  0.0314 |  0.0393 |

### 4.1. Interpretación de los coeficientes globales

- **2004–2009 — Preservación:** asociación negativa, sin evidencia
  estadística suficiente al nivel del 5 % (coeficiente = -0,00232; p =
  0,7074).
- **2004–2009 — Restauración:** asociación positiva, estadísticamente
  significativa (coeficiente = 0,01826; p = 0,0109).
- **2010–2015 — Preservación:** asociación negativa, estadísticamente
  significativa (coeficiente = -0,00707; p = 0,0105).
- **2010–2015 — Restauración:** asociación negativa, sin evidencia
  estadística suficiente al nivel del 5 % (coeficiente = -0,00048; p =
  0,8808).
- **Cambio entre periodos — Preservación:** asociación negativa, sin
  evidencia estadística suficiente al nivel del 5 % (coeficiente =
  -0,00475; p = 0,4852).
- **Cambio entre periodos — Restauración:** asociación negativa,
  estadísticamente significativa (coeficiente = -0,01873; p = 0,0174).

### 4.2. Capacidad explicativa y limitaciones del modelo global

Para **2004–2009**, la zonificación ambiental explica el 2,53 % de la
variabilidad de la variable respuesta. Los residuos presentan
autocorrelación espacial significativa, lo que indica que permanece una
estructura espacial sin explicar.

Para **2010–2015**, la zonificación ambiental explica el 2,17 % de la
variabilidad de la variable respuesta. Los residuos presentan
autocorrelación espacial significativa, lo que indica que permanece una
estructura espacial sin explicar.

Para **Cambio entre periodos**, la zonificación ambiental explica el
1,69 % de la variabilidad de la variable respuesta. Los residuos
presentan autocorrelación espacial significativa, lo que indica que
permanece una estructura espacial sin explicar.

Los resultados del modelo global permiten establecer la capacidad
explicativa inicial de la zonificación ambiental. Sin embargo, un
coeficiente global representa una asociación promedio y puede ocultar
diferencias importantes entre sectores del área protegida.

Por esta razón, se evalúa si permitir la variación espacial de los
coeficientes mejora el ajuste y aporta información adicional sobre la
distribución de la pérdida de cobertura arbórea.

## 5. Regresión Ponderada Geográficamente (GWR)

A diferencia del modelo OLS, la regresión ponderada geográficamente
permite que los coeficientes de regresión varíen en función de la
localización.

Esto permite evaluar si una misma categoría de zonificación presenta
asociaciones diferentes con la pérdida arbórea dependiendo del sector
del área protegida.

### 5.1. Influencia del ancho de banda

El ancho de banda determina la extensión del vecindario empleado para
estimar cada modelo local.

Un ancho de banda pequeño permite representar variaciones espaciales más
detalladas, pero puede generar estimaciones inestables. Un ancho de
banda grande produce estimaciones más suavizadas y cercanas a las
obtenidas mediante regresión global.

Se comparan tres anchos de banda fijos de 5, 10 y 20 km, utilizando un
kernel gaussiano, y posteriormente se identifica el ancho de banda fijo
óptimo mediante AICc.

    ## Fixed bandwidth: 19441.63 AICc value: 1977.537 
    ## Fixed bandwidth: 12017.99 AICc value: 1968.836 
    ## Fixed bandwidth: 7429.929 AICc value: 1958.239 
    ## Fixed bandwidth: 4594.351 AICc value: 1956.069 
    ## Fixed bandwidth: 2841.868 AICc value: 1949.774 
    ## Fixed bandwidth: 1758.774 AICc value: 1935.208 
    ## Fixed bandwidth: 1089.385 AICc value: 1947.885 
    ## Fixed bandwidth: 2172.479 AICc value: 1941.64 
    ## Fixed bandwidth: 1503.09 AICc value: 1933.005 
    ## Fixed bandwidth: 1345.069 AICc value: 1934.387 
    ## Fixed bandwidth: 1600.753 AICc value: 1933.431 
    ## Fixed bandwidth: 1442.731 AICc value: 1933.161 
    ## Fixed bandwidth: 1540.394 AICc value: 1933.083 
    ## Fixed bandwidth: 1480.035 AICc value: 1933.02 
    ## Fixed bandwidth: 1517.339 AICc value: 1933.021 
    ## Fixed bandwidth: 1494.284 AICc value: 1933.005 
    ## Fixed bandwidth: 1488.841 AICc value: 1933.008 
    ## Fixed bandwidth: 1497.648 AICc value: 1933.004 
    ## Fixed bandwidth: 1499.726 AICc value: 1933.004 
    ## Fixed bandwidth: 1496.363 AICc value: 1933.004 
    ## Fixed bandwidth: 1498.442 AICc value: 1933.004 
    ## Fixed bandwidth: 19441.63 AICc value: 1432.795 
    ## Fixed bandwidth: 12017.99 AICc value: 1428.57 
    ## Fixed bandwidth: 7429.929 AICc value: 1422.705 
    ## Fixed bandwidth: 4594.351 AICc value: 1414.264 
    ## Fixed bandwidth: 2841.868 AICc value: 1405.59 
    ## Fixed bandwidth: 1758.774 AICc value: 1419.647 
    ## Fixed bandwidth: 3511.257 AICc value: 1408.124 
    ## Fixed bandwidth: 2428.163 AICc value: 1406.972 
    ## Fixed bandwidth: 3097.552 AICc value: 1406.128 
    ## Fixed bandwidth: 2683.847 AICc value: 1405.716 
    ## Fixed bandwidth: 2939.531 AICc value: 1405.703 
    ## Fixed bandwidth: 2781.509 AICc value: 1405.589 
    ## Fixed bandwidth: 2744.206 AICc value: 1405.618 
    ## Fixed bandwidth: 2804.564 AICc value: 1405.583 
    ## Fixed bandwidth: 2818.813 AICc value: 1405.583 
    ## Fixed bandwidth: 2795.758 AICc value: 1405.585 
    ## Fixed bandwidth: 2810.007 AICc value: 1405.583 
    ## Fixed bandwidth: 2813.371 AICc value: 1405.583

| Periodo | Escenario | Ancho_km | R2 | R2_ajustado | AICc | RMSE | Moran_I | p_valor |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| 2004–2009 | 5 km | 5.0000 | 0.1402 | 0.1057 | 1963.137 | 4.2281 | -0.0171 | 0.2295 |
| 2004–2009 | 10 km | 10.0000 | 0.0913 | 0.0747 | 1966.949 | 4.3468 | 0.0117 | 0.1536 |
| 2004–2009 | 20 km | 20.0000 | 0.0462 | 0.0354 | 1978.664 | 4.4532 | 0.0411 | 0.0000 |
| 2004–2009 | Óptimo fijo | 1.4984 | 0.3797 | 0.2376 | 1981.436 | 3.5912 | -0.1056 | 0.0000 |
| 2010–2015 | 5 km | 5.0000 | 0.1163 | 0.0808 | 1423.031 | 1.9018 | 0.0415 | 0.0412 |
| 2010–2015 | 10 km | 10.0000 | 0.0600 | 0.0428 | 1429.000 | 1.9614 | 0.0932 | 0.0000 |
| 2010–2015 | 20 km | 20.0000 | 0.0335 | 0.0225 | 1433.746 | 1.9888 | 0.1174 | 0.0000 |
| 2010–2015 | Óptimo fijo | 2.8100 | 0.1984 | 0.1286 | 1422.012 | 1.8112 | -0.0213 | 0.4018 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-sensibilidad-1.png)<!-- -->

La comparación permite evaluar cómo cambia el ajuste del modelo al
modificar la extensión espacial de los vecindarios.

El ancho de banda no debe seleccionarse únicamente a partir del mayor
R², debido a que los modelos con vecindarios pequeños pueden aumentar
artificialmente la capacidad de ajuste. El AICc permite considerar
simultáneamente el ajuste y la complejidad del modelo.

### 5.2. Selección del modelo GWR

Para el análisis principal se utiliza un kernel bisquare adaptativo, que
permite trabajar con un número determinado de vecinos cuya distancia
física puede variar según su localización.

El ancho de banda se selecciona mediante la minimización del AICc.

    ## Adaptive bandwidth (number of nearest neighbours): 216 AICc value: 1959.432 
    ## Adaptive bandwidth (number of nearest neighbours): 141 AICc value: 1957.582 
    ## Adaptive bandwidth (number of nearest neighbours): 94 AICc value: 1957.758 
    ## Adaptive bandwidth (number of nearest neighbours): 169 AICc value: 1958.069 
    ## Adaptive bandwidth (number of nearest neighbours): 122 AICc value: 1957.126 
    ## Adaptive bandwidth (number of nearest neighbours): 112 AICc value: 1957.586 
    ## Adaptive bandwidth (number of nearest neighbours): 130 AICc value: 1958.105 
    ## Adaptive bandwidth (number of nearest neighbours): 119 AICc value: 1957.292 
    ## Adaptive bandwidth (number of nearest neighbours): 126 AICc value: 1956.971 
    ## Adaptive bandwidth (number of nearest neighbours): 126 AICc value: 1956.971 
    ## Adaptive bandwidth (number of nearest neighbours): 216 AICc value: 1412.162 
    ## Adaptive bandwidth (number of nearest neighbours): 141 AICc value: 1404.72 
    ## Adaptive bandwidth (number of nearest neighbours): 94 AICc value: 1399.699 
    ## Adaptive bandwidth (number of nearest neighbours): 65 AICc value: 1405.467 
    ## Adaptive bandwidth (number of nearest neighbours): 111 AICc value: 1400.897 
    ## Adaptive bandwidth (number of nearest neighbours): 82 AICc value: 1401.199 
    ## Adaptive bandwidth (number of nearest neighbours): 100 AICc value: 1399.19 
    ## Adaptive bandwidth (number of nearest neighbours): 105 AICc value: 1400.446 
    ## Adaptive bandwidth (number of nearest neighbours): 98 AICc value: 1399.848 
    ## Adaptive bandwidth (number of nearest neighbours): 102 AICc value: 1400.213 
    ## Adaptive bandwidth (number of nearest neighbours): 99 AICc value: 1399.239 
    ## Adaptive bandwidth (number of nearest neighbours): 101 AICc value: 1399.139 
    ## Adaptive bandwidth (number of nearest neighbours): 101 AICc value: 1399.139 
    ## Adaptive bandwidth (number of nearest neighbours): 216 AICc value: 2037.148 
    ## Adaptive bandwidth (number of nearest neighbours): 141 AICc value: 2034.444 
    ## Adaptive bandwidth (number of nearest neighbours): 94 AICc value: 2031.233 
    ## Adaptive bandwidth (number of nearest neighbours): 65 AICc value: 2029.862 
    ## Error in eval(expr, envir) : inv(): matrix is singular
    ## Adaptive bandwidth (number of nearest neighbours): 47 AICc value: Inf 
    ## Adaptive bandwidth (number of nearest neighbours): 76 AICc value: 2029.531 
    ## Adaptive bandwidth (number of nearest neighbours): 83 AICc value: 2028.154 
    ## Adaptive bandwidth (number of nearest neighbours): 87 AICc value: 2030.213 
    ## Adaptive bandwidth (number of nearest neighbours): 80 AICc value: 2028.833 
    ## Adaptive bandwidth (number of nearest neighbours): 84 AICc value: 2028.14 
    ## Adaptive bandwidth (number of nearest neighbours): 86 AICc value: 2029.869 
    ## Adaptive bandwidth (number of nearest neighbours): 84 AICc value: 2028.14

| Periodo               | Vecinos | Porcentaje_celdas |
|:----------------------|--------:|------------------:|
| 2004–2009             |     126 |             37.28 |
| 2010–2015             |     101 |             29.88 |
| Cambio entre periodos |      84 |             24.85 |

| Periodo               | Modelo |     R2 | R2_ajustado |     AICc |   RMSE | Moran_I | p_valor |
|:----------------------|:-------|-------:|------------:|---------:|-------:|--------:|--------:|
| 2004–2009             | GWR    | 0.1662 |      0.1161 | 1966.332 | 4.1638 | -0.0292 |  0.0303 |
| 2010–2015             | GWR    | 0.2016 |      0.1436 | 1410.824 | 1.8077 | -0.0222 |  0.3813 |
| Cambio entre periodos | GWR    | 0.1725 |      0.1013 | 2042.393 | 4.5397 | -0.0452 |  0.0164 |

### Interpretación de la escala espacial del GWR

Para **2004–2009**, el ancho de banda óptimo corresponde a 126 vecinos,
equivalentes al 37,28 % de las celdas analizadas.

Para **2010–2015**, el ancho de banda óptimo corresponde a 101 vecinos,
equivalentes al 29,88 % de las celdas analizadas.

Para **Cambio entre periodos**, el ancho de banda óptimo corresponde a
84 vecinos, equivalentes al 24,85 % de las celdas analizadas.

Un ancho de banda relativamente pequeño indica que el modelo requiere
información de vecindarios más restringidos para representar las
asociaciones espaciales. Por el contrario, un ancho de banda próximo al
número total de observaciones indica un comportamiento más cercano al
global.

Estas diferencias representan escalas de estimación del modelo y no
necesariamente distancias físicas de influencia de los procesos
ambientales.

### 5.3. ¿Mejora el GWR respecto al modelo global?

| Periodo               | Modelo |     R2 | R2_ajustado |     AICc |   RMSE | Moran_I | p_valor |
|:----------------------|:-------|-------:|------------:|---------:|-------:|--------:|--------:|
| 2004–2009             | OLS    | 0.0253 |      0.0195 | 1984.340 | 4.5017 |  0.0550 |  0.0000 |
| 2010–2015             | OLS    | 0.0217 |      0.0159 | 1436.197 | 2.0009 |  0.1275 |  0.0000 |
| Cambio entre periodos | OLS    | 0.0169 |      0.0111 | 2048.232 | 4.9480 |  0.0314 |  0.0393 |
| 2004–2009             | GWR    | 0.1662 |      0.1161 | 1966.332 | 4.1638 | -0.0292 |  0.0303 |
| 2010–2015             | GWR    | 0.2016 |      0.1436 | 1410.824 | 1.8077 | -0.0222 |  0.3813 |
| Cambio entre periodos | GWR    | 0.1725 |      0.1013 | 2042.393 | 4.5397 | -0.0452 |  0.0164 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-vs-ols-1.png)<!-- -->

| Periodo | R2_OLS | AICc_OLS | R2_GWR | AICc_GWR | Mejora_R2_pp | Reduccion_AICc |
|:---|---:|---:|---:|---:|---:|---:|
| 2004–2009 | 0.025 | 1984.340 | 0.166 | 1966.333 | 14.084 | 18.007 |
| 2010–2015 | 0.022 | 1436.197 | 0.202 | 1410.824 | 17.983 | 25.373 |
| Cambio entre periodos | 0.017 | 2048.232 | 0.172 | 2042.393 | 15.554 | 5.838 |

En **2004–2009**, el GWR modifica la capacidad explicativa del modelo en
14,08 puntos porcentuales respecto al OLS. La reducción del AICc
favorece al modelo GWR frente al modelo global.

En **2010–2015**, el GWR modifica la capacidad explicativa del modelo en
17,98 puntos porcentuales respecto al OLS. La reducción del AICc
favorece al modelo GWR frente al modelo global.

En **Cambio entre periodos**, el GWR modifica la capacidad explicativa
del modelo en 15,55 puntos porcentuales respecto al OLS. La reducción
del AICc favorece al modelo GWR frente al modelo global.

El aumento del R² permite identificar cuánto mejora el ajuste al
considerar relaciones locales. Sin embargo, la capacidad explicativa
absoluta también debe tenerse en cuenta: una mejora considerable
respecto al OLS no implica necesariamente que la zonificación explique
la mayor parte de la pérdida arbórea.

### 5.4. Evaluación de la colinealidad local

Debido a que las categorías de zonificación presentan una distribución
espacial diferenciada, algunos vecindarios pueden contener poca
variabilidad en las variables explicativas.

Esta condición puede generar coeficientes locales inestables, incluso
cuando el modelo produce estimaciones numéricas.

Se utiliza el número de condición local como diagnóstico, considerando
valores superiores a 30 como indicativos de posibles problemas de
colinealidad.

| Periodo | Celdas_CN_mayor_30 | Celdas_no_evaluables | Porcentaje_CN_mayor_30 |
|:---|---:|---:|---:|
| 2004–2009 | 3 | 0 | 0.89 |
| 2010–2015 | 13 | 0 | 3.85 |
| Cambio entre periodos | 19 | 0 | 5.62 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-colinealidad-1.png)<!-- -->

Los sectores con números de condición elevados deben interpretarse con
precaución, debido a que la magnitud y el signo de los coeficientes
pueden estar condicionados por la estructura local de las variables
explicativas.

Los coeficientes se conservan en los mapas posteriores, de manera que la
ausencia de color no se confunda con ausencia de información. El
diagnóstico de colinealidad se presenta de forma independiente.

### 5.5. Variabilidad espacial de los coeficientes

Se analiza la distribución de los coeficientes locales de preservación y
restauración para determinar si las asociaciones mantienen una misma
dirección en todo el territorio o si existen sectores con
comportamientos contrastantes.

| Periodo | Variable | Celdas_estables | Minimo | Mediana | Maximo | Desviacion | Positivos_pct | Negativos_pct |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| 2004–2009 | Preservación | 335 | -0.01681 | -0.00098 | 0.00730 | 0.00445 | 20.00000 | 80.00000 |
| 2004–2009 | Restauración | 335 | -0.00916 | -0.00045 | 0.09137 | 0.02878 | 45.37313 | 54.62687 |
| 2010–2015 | Preservación | 325 | -0.04271 | -0.00278 | 0.00347 | 0.01058 | 27.69231 | 72.30769 |
| 2010–2015 | Restauración | 325 | -0.01620 | -0.00164 | 0.03477 | 0.00734 | 37.23077 | 62.76923 |
| Cambio entre periodos | Preservación | 319 | -0.04571 | -0.00016 | 0.05519 | 0.01534 | 47.33542 | 52.66458 |
| Cambio entre periodos | Restauración | 319 | -0.13377 | -0.00125 | 0.04052 | 0.03502 | 29.15361 | 70.84639 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-coeficientes-1.png)<!-- -->![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-coeficientes-2.png)<!-- -->

Los coeficientes positivos indican que una mayor proporción de la
categoría analizada se asocia con una mayor pérdida arbórea respecto al
uso sostenible. Los coeficientes negativos indican la asociación
contraria.

La utilización de una escala de colores común para ambos periodos
permite comparar directamente la magnitud y dirección de los
coeficientes.

Los coeficientes representados en estos mapas corresponden a relaciones
estimadas en cada vecindario y no a la categoría de zonificación
presente exclusivamente en cada celda.

### Interpretación de los coeficientes locales

**Preservación — 2004–2009:** los coeficientes varían entre -0,01681 y
0,00730, con una mediana de -0,00098. El 20,00 % de las estimaciones
estables presenta signo positivo y el 80,00 % presenta signo negativo.
Esto evidencia asociaciones estimadas de dirección contrastante dentro
del territorio.

**Restauración — 2004–2009:** los coeficientes varían entre -0,00916 y
0,09137, con una mediana de -0,00045. El 45,37 % de las estimaciones
estables presenta signo positivo y el 54,63 % presenta signo negativo.
Esto evidencia asociaciones estimadas de dirección contrastante dentro
del territorio.

**Preservación — 2010–2015:** los coeficientes varían entre -0,04271 y
0,00347, con una mediana de -0,00278. El 27,69 % de las estimaciones
estables presenta signo positivo y el 72,31 % presenta signo negativo.
Esto evidencia asociaciones estimadas de dirección contrastante dentro
del territorio.

**Restauración — 2010–2015:** los coeficientes varían entre -0,01620 y
0,03477, con una mediana de -0,00164. El 37,23 % de las estimaciones
estables presenta signo positivo y el 62,77 % presenta signo negativo.
Esto evidencia asociaciones estimadas de dirección contrastante dentro
del territorio.

**Preservación — Cambio entre periodos:** los coeficientes varían entre
-0,04571 y 0,05519, con una mediana de -0,00016. El 47,34 % de las
estimaciones estables presenta signo positivo y el 52,66 % presenta
signo negativo. Esto evidencia asociaciones estimadas de dirección
contrastante dentro del territorio.

**Restauración — Cambio entre periodos:** los coeficientes varían entre
-0,13377 y 0,04052, con una mediana de -0,00125. El 29,15 % de las
estimaciones estables presenta signo positivo y el 70,85 % presenta
signo negativo. Esto evidencia asociaciones estimadas de dirección
contrastante dentro del territorio.

La existencia de coeficientes positivos y negativos en diferentes
sectores constituye evidencia descriptiva de heterogeneidad. Sin
embargo, es necesario evaluar si esta variación supera la esperada por
azar y si los coeficientes individuales presentan respaldo estadístico.

### 5.6. Significancia de los coeficientes locales

Se evalúa la significancia de los coeficientes locales mediante sus
estadísticos t.

Debido a que se realizan múltiples pruebas simultáneamente, se aplica
una corrección de Holm sobre los coeficientes de las variables
explicativas de cada modelo.

Los resultados se interpretan únicamente en las celdas que no presentan
alertas de colinealidad elevada.

| Periodo | Variable | Evaluables | Positivos | Negativos | No_significativos | Inestables | Significativos | Porcentaje_significativo |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| 2004–2009 | Preservación | 335 | 0 | 0 | 335 | 3 | 0 | 0.00 |
| 2004–2009 | Restauración | 335 | 48 | 0 | 287 | 3 | 48 | 14.33 |
| 2010–2015 | Preservación | 325 | 0 | 26 | 299 | 13 | 26 | 8.00 |
| 2010–2015 | Restauración | 325 | 0 | 0 | 325 | 13 | 0 | 0.00 |
| Cambio entre periodos | Preservación | 319 | 0 | 0 | 319 | 19 | 0 | 0.00 |
| Cambio entre periodos | Restauración | 319 | 0 | 33 | 286 | 19 | 33 | 10.34 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-significancia-1.png)<!-- -->

### Interpretación de la significancia local

**Preservación — 2004–2009:** de 335 celdas evaluables, 0 presentan
asociaciones positivas significativas y 0 asociaciones negativas
significativas. Aunque los mapas pueden mostrar diferencias en los
coeficientes, estas no cuentan con evidencia estadística local
suficiente después de la corrección por pruebas múltiples.

**Restauración — 2004–2009:** de 335 celdas evaluables, 48 presentan
asociaciones positivas significativas y 0 asociaciones negativas
significativas. Las asociaciones significativas representan el 14,33 %
de las celdas evaluables.

**Preservación — 2010–2015:** de 325 celdas evaluables, 0 presentan
asociaciones positivas significativas y 26 asociaciones negativas
significativas. Las asociaciones significativas representan el 8,00 % de
las celdas evaluables.

**Restauración — 2010–2015:** de 325 celdas evaluables, 0 presentan
asociaciones positivas significativas y 0 asociaciones negativas
significativas. Aunque los mapas pueden mostrar diferencias en los
coeficientes, estas no cuentan con evidencia estadística local
suficiente después de la corrección por pruebas múltiples.

**Preservación — Cambio entre periodos:** de 319 celdas evaluables, 0
presentan asociaciones positivas significativas y 0 asociaciones
negativas significativas. Aunque los mapas pueden mostrar diferencias en
los coeficientes, estas no cuentan con evidencia estadística local
suficiente después de la corrección por pruebas múltiples.

**Restauración — Cambio entre periodos:** de 319 celdas evaluables, 0
presentan asociaciones positivas significativas y 33 asociaciones
negativas significativas. Las asociaciones significativas representan el
10,34 % de las celdas evaluables.

La significancia local permite diferenciar los sectores donde existe
evidencia estadística de una asociación de aquellos donde los
coeficientes únicamente representan tendencias estimadas por el modelo.

### 5.7. Prueba de Monte Carlo para la variabilidad espacial

La prueba de Monte Carlo permite evaluar si la variabilidad espacial de
los coeficientes es mayor que la esperada bajo una hipótesis de
estacionariedad espacial.

Las hipótesis consideradas son:

- H0: el coeficiente no presenta variabilidad espacial significativa.
- H1: el coeficiente presenta variabilidad espacial significativa.

Se realizan 99 permutaciones, manteniendo el ancho de banda seleccionado
para cada modelo.

    ## 
    ## Tests based on the Monte Carlo significance test
    ## 
    ##                p-value
    ## (Intercept)       0.28
    ## Z_Preservacion    0.00
    ## Z_Restauracion    0.14
    ## 
    ## Tests based on the Monte Carlo significance test
    ## 
    ##                p-value
    ## (Intercept)       0.00
    ## Z_Preservacion    0.00
    ## Z_Restauracion    0.01
    ## 
    ## Tests based on the Monte Carlo significance test
    ## 
    ##                p-value
    ## (Intercept)       0.00
    ## Z_Preservacion    0.00
    ## Z_Restauracion    0.34

| Periodo | Variable | p_valor | Resultado |
|:---|:---|---:|:---|
| 2004–2009 | Intercepto | 0.29 | Variabilidad espacial no significativa |
| 2004–2009 | Preservación | 0.01 | Variabilidad espacial significativa |
| 2004–2009 | Restauración | 0.15 | Variabilidad espacial no significativa |
| 2010–2015 | Intercepto | 0.01 | Variabilidad espacial significativa |
| 2010–2015 | Preservación | 0.01 | Variabilidad espacial significativa |
| 2010–2015 | Restauración | 0.02 | Variabilidad espacial significativa |
| Cambio entre periodos | Intercepto | 0.01 | Variabilidad espacial significativa |
| Cambio entre periodos | Preservación | 0.01 | Variabilidad espacial significativa |
| Cambio entre periodos | Restauración | 0.35 | Variabilidad espacial no significativa |

### Interpretación de la variabilidad espacial

**Preservación:** En 2004–2009 se obtuvo un valor p de 0,010,
correspondiente a variabilidad espacial significativa. En 2010–2015 se
obtuvo un valor p de 0,010, correspondiente a variabilidad espacial
significativa.

**Restauración:** En 2004–2009 se obtuvo un valor p de 0,150,
correspondiente a variabilidad espacial no significativa. En 2010–2015
se obtuvo un valor p de 0,020, correspondiente a variabilidad espacial
significativa.

Esta prueba permite establecer si la utilización de coeficientes
espacialmente variables se encuentra respaldada estadísticamente.

Es importante distinguir entre la significancia de la variabilidad
espacial de un coeficiente y la significancia de sus estimaciones
locales. Un coeficiente puede presentar variabilidad espacial
significativa sin que todas sus estimaciones individuales sean
estadísticamente diferentes de cero.

Asimismo, encontrar variabilidad significativa en un periodo y no en
otro no demuestra directamente que ambos periodos sean estadísticamente
diferentes.

## 6. Comparación temporal de las asociaciones espaciales

Una vez identificadas las asociaciones locales, se analiza cómo cambian
entre 2004–2009 y 2010–2015.

Este análisis constituye uno de los principales resultados del estudio,
debido a que permite identificar los sectores donde la relación entre la
zonificación ambiental y la pérdida de cobertura arbórea se fortalece,
se debilita o cambia de dirección.

### 6.1. Diferencia entre coeficientes locales

Se calcula la diferencia entre los coeficientes estimados para ambos
periodos:

$$\Delta\beta_k(s_i) =
\beta_{k,2010-2015}(s_i) -
\beta_{k,2004-2009}(s_i)$$

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-diferencia-coeficientes-1.png)<!-- -->![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-diferencia-coeficientes-2.png)<!-- -->

| Variable | Celdas_estables | Cambio_mediano | Aumento_coeficiente | Disminucion_coeficiente | Negativo_a_positivo | Positivo_a_negativo |
|:---|---:|---:|---:|---:|---:|---:|
| Preservación | 325 | -0.00023 | 148 | 177 | 74 | 51 |
| Restauración | 325 | -0.00126 | 78 | 247 | 58 | 89 |

Un cambio positivo del coeficiente indica que la asociación estimada se
desplaza hacia valores más positivos durante el segundo periodo. Esto
puede representar el fortalecimiento de una asociación positiva o el
debilitamiento de una asociación negativa.

De manera análoga, un cambio negativo indica un desplazamiento hacia
valores más negativos.

Las diferencias entre coeficientes deben interpretarse como cambios
descriptivos, dado que los modelos de cada periodo pueden emplear
diferentes anchos de banda y sus estimaciones no son independientes.

### 6.2. Cambios en la dirección de las asociaciones

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-cambio-signo-1.png)<!-- -->

Para la categoría de **Preservación** se identificaron 74 celdas donde
la asociación estimada pasó de negativa a positiva y 51 celdas donde
pasó de positiva a negativa, considerando únicamente estimaciones sin
alertas de colinealidad en ambos periodos.

Para la categoría de **Restauración** se identificaron 58 celdas donde
la asociación estimada pasó de negativa a positiva y 89 celdas donde
pasó de positiva a negativa, considerando únicamente estimaciones sin
alertas de colinealidad en ambos periodos.

Los cambios de signo permiten identificar sectores donde el
comportamiento de las asociaciones estimadas es diferente entre
periodos. No obstante, un cambio de signo no necesariamente implica un
cambio estadísticamente significativo, especialmente cuando los
coeficientes se encuentran próximos a cero.

### 6.3. ¿Existe evidencia estadística de cambios temporales?

Para complementar la comparación descriptiva de los coeficientes, se
utiliza como variable respuesta la diferencia entre los porcentajes de
pérdida arbórea de ambos periodos.

$$\Delta Y_i =
Y_{i,2010-2015} -
Y_{i,2004-2009}$$

Este modelo permite evaluar directamente si los cambios en la pérdida de
cobertura arbórea se encuentran asociados con la composición de la
zonificación ambiental.

| Periodo | Variable | Coeficiente | Error_estandar | p_valor | Significancia |
|:---|:---|---:|---:|---:|:---|
| Cambio entre periodos | Intercepto | 0.62939 | 0.43184 | 0.14593 | No significativo |
| Cambio entre periodos | Preservación | -0.00475 | 0.00679 | 0.48518 | No significativo |
| Cambio entre periodos | Restauración | -0.01873 | 0.00784 | 0.01741 | Significativo |

| Periodo | Variable | Evaluables | Positivos | Negativos | No_significativos | Inestables | Significativos | Porcentaje_significativo |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| Cambio entre periodos | Preservación | 319 | 0 | 0 | 319 | 19 | 0 | 0.000 |
| Cambio entre periodos | Restauración | 319 | 0 | 33 | 286 | 19 | 33 | 10.345 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-modelo-cambio-1.png)<!-- -->

Para **Preservación** no se identificaron asociaciones locales
significativas con el cambio temporal después de la corrección por
pruebas múltiples.

Para **Restauración** se identificaron 33 celdas con asociaciones
significativas con el cambio temporal de la pérdida arbórea.

El modelo de diferencias proporciona una evaluación complementaria de la
asociación entre zonificación y cambio temporal, aunque no constituye
una prueba formal de igualdad entre las superficies de coeficientes
obtenidas mediante dos GWR con anchos de banda diferentes.

## 7. Regresión Ponderada Geográficamente Multiescala (MGWR)

El modelo GWR convencional utiliza un mismo ancho de banda para todas
las variables explicativas. Sin embargo, las asociaciones con
preservación y restauración pueden manifestarse a diferentes escalas
espaciales.

El modelo MGWR permite estimar un ancho de banda independiente para cada
coeficiente, incluyendo el intercepto.

Se ajusta el modelo multiescala para los dos periodos principales.

### 7.1. Ajuste del modelo multiescala

    ## Calculate the initial beta0 from the above bandwidths.
    ## End of calculating the inital beta0.
    ## Find the optimum bandwidths for each independent variable.
    ##  Iteration 1
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 336
    ## The bandwidth used in the last iteration is: 126 and the difference in bandwidths is: 210
    ## The bandwidth for variable Intercept will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 336
    ## The bandwidth used in the last iteration is: 126 and the difference in bandwidths is: 210
    ## The bandwidth for variable Z_Preservacion will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 57
    ## The bandwidth used in the last iteration is: 126 and the difference in bandwidths is: 69
    ## The bandwidth for variable Z_Restauracion will be continually selected in the next iteration.
    ## Iteration 1 change of RSS (dCVR) is 0.169645.
    ##  Iteration 2
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged for 1 times. It will be continually optimized in the next 4 times
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged for 1 times. It will be continually optimized in the next 4 times
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 57
    ## The bandwidth used in the last iteration is: 57 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged for 1 times. It will be continually optimized in the next 4 times
    ## Iteration 2 change of RSS (dCVR) is 0.00452998.
    ##  Iteration 3
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged for 2 times. It will be continually optimized in the next 3 times
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged for 2 times. It will be continually optimized in the next 3 times
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 57
    ## The bandwidth used in the last iteration is: 57 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged for 2 times. It will be continually optimized in the next 3 times
    ## Iteration 3 change of RSS (dCVR) is 0.0041998.
    ##  Iteration 4
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged for 3 times. It will be continually optimized in the next 2 times
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged for 3 times. It will be continually optimized in the next 2 times
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 57
    ## The bandwidth used in the last iteration is: 57 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged for 3 times. It will be continually optimized in the next 2 times
    ## Iteration 4 change of RSS (dCVR) is 0.00304185.
    ##  Iteration 5
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged for 4 times. It will be continually optimized in the next 1 times
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged for 4 times. It will be continually optimized in the next 1 times
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 57
    ## The bandwidth used in the last iteration is: 57 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged for 4 times. It will be continually optimized in the next 1 times
    ## Iteration 5 change of RSS (dCVR) is 0.00214226.
    ##  Iteration 6
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged and will be kept the same in the following iterations.
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged and will be kept the same in the following iterations.
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 57
    ## The bandwidth used in the last iteration is: 57 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged and will be kept the same in the following iterations.
    ## Iteration 6 change of RSS (dCVR) is 0.00153729.
    ##  Iteration 7
    ## Iteration 7 change of RSS (dCVR) is 0.00112982.
    ##  Iteration 8
    ## Iteration 8 change of RSS (dCVR) is 0.000848704.
    ##  Iteration 9
    ## Iteration 9 change of RSS (dCVR) is 0.000649098.
    ##  Iteration 10
    ## Iteration 10 change of RSS (dCVR) is 0.000503309.
    ##  Iteration 11
    ## Iteration 11 change of RSS (dCVR) is 0.000394166.
    ##  Iteration 12
    ## Iteration 12 change of RSS (dCVR) is 0.000310833.
    ##  Iteration 13
    ## Iteration 13 change of RSS (dCVR) is 0.000246266.
    ##  Iteration 14
    ## Iteration 14 change of RSS (dCVR) is 0.000195716.
    ##  Iteration 15
    ## Iteration 15 change of RSS (dCVR) is 0.000155857.
    ##  Iteration 16
    ## Iteration 16 change of RSS (dCVR) is 0.00012428.
    ##  Iteration 17
    ## Iteration 17 change of RSS (dCVR) is 9.91839e-05.
    ##  Iteration 18
    ## Iteration 18 change of RSS (dCVR) is 7.91989e-05.
    ##  Iteration 19
    ## Iteration 19 change of RSS (dCVR) is 6.32629e-05.
    ##  Iteration 20
    ## Iteration 20 change of RSS (dCVR) is 5.05447e-05.
    ##  Iteration 21
    ## Iteration 21 change of RSS (dCVR) is 4.03892e-05.
    ##  Iteration 22
    ## Iteration 22 change of RSS (dCVR) is 3.22771e-05.
    ##  Iteration 23
    ## Iteration 23 change of RSS (dCVR) is 2.57958e-05.
    ##  Iteration 24
    ## Iteration 24 change of RSS (dCVR) is 2.06167e-05.
    ##  Iteration 25
    ## Iteration 25 change of RSS (dCVR) is 1.64779e-05.
    ##  Iteration 26
    ## Iteration 26 change of RSS (dCVR) is 1.31701e-05.
    ##  Iteration 27
    ## Iteration 27 change of RSS (dCVR) is 1.05265e-05.
    ##  Iteration 28
    ## Iteration 28 change of RSS (dCVR) is 8.41347e-06.
    ## Calculate the initial beta0 from the above bandwidths.
    ## End of calculating the inital beta0.
    ## Find the optimum bandwidths for each independent variable.
    ##  Iteration 1
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 68
    ## The bandwidth used in the last iteration is: 101 and the difference in bandwidths is: 33
    ## The bandwidth for variable Intercept will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 155
    ## The bandwidth used in the last iteration is: 101 and the difference in bandwidths is: 54
    ## The bandwidth for variable Z_Preservacion will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 336
    ## The bandwidth used in the last iteration is: 101 and the difference in bandwidths is: 235
    ## The bandwidth for variable Z_Restauracion will be continually selected in the next iteration.
    ## Iteration 1 change of RSS (dCVR) is 0.0736799.
    ##  Iteration 2
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 116
    ## The bandwidth used in the last iteration is: 68 and the difference in bandwidths is: 48
    ## The bandwidth for variable Intercept will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 231
    ## The bandwidth used in the last iteration is: 155 and the difference in bandwidths is: 76
    ## The bandwidth for variable Z_Preservacion will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged for 1 times. It will be continually optimized in the next 4 times
    ## Iteration 2 change of RSS (dCVR) is 0.205201.
    ##  Iteration 3
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 116
    ## The bandwidth used in the last iteration is: 116 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged for 1 times. It will be continually optimized in the next 4 times
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 245
    ## The bandwidth used in the last iteration is: 231 and the difference in bandwidths is: 14
    ## The bandwidth for variable Z_Preservacion will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged for 2 times. It will be continually optimized in the next 3 times
    ## Iteration 3 change of RSS (dCVR) is 0.0560433.
    ##  Iteration 4
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 116
    ## The bandwidth used in the last iteration is: 116 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged for 2 times. It will be continually optimized in the next 3 times
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 267
    ## The bandwidth used in the last iteration is: 245 and the difference in bandwidths is: 22
    ## The bandwidth for variable Z_Preservacion will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged for 3 times. It will be continually optimized in the next 2 times
    ## Iteration 4 change of RSS (dCVR) is 0.0437969.
    ##  Iteration 5
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 116
    ## The bandwidth used in the last iteration is: 116 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged for 3 times. It will be continually optimized in the next 2 times
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 289
    ## The bandwidth used in the last iteration is: 267 and the difference in bandwidths is: 22
    ## The bandwidth for variable Z_Preservacion will be continually selected in the next iteration.
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged for 4 times. It will be continually optimized in the next 1 times
    ## Iteration 5 change of RSS (dCVR) is 0.0366707.
    ##  Iteration 6
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 116
    ## The bandwidth used in the last iteration is: 116 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged for 4 times. It will be continually optimized in the next 1 times
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 289
    ## The bandwidth used in the last iteration is: 289 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged for 1 times. It will be continually optimized in the next 4 times
    ## Now select an optimum bandwidth for the variable: Z_Restauracion
    ## The newly selected bandwidth for variable: Z_Restauracion is 336
    ## The bandwidth used in the last iteration is: 336 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Restauracion seems to be converged and will be kept the same in the following iterations.
    ## Iteration 6 change of RSS (dCVR) is 0.0141286.
    ##  Iteration 7
    ## Now select an optimum bandwidth for the variable: Intercept
    ## The newly selected bandwidth for variable: Intercept is 116
    ## The bandwidth used in the last iteration is: 116 and the difference in bandwidths is: 0
    ## The bandwidth for variable Intercept seems to be converged and will be kept the same in the following iterations.
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 289
    ## The bandwidth used in the last iteration is: 289 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged for 2 times. It will be continually optimized in the next 3 times
    ## Iteration 7 change of RSS (dCVR) is 0.00875475.
    ##  Iteration 8
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 289
    ## The bandwidth used in the last iteration is: 289 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged for 3 times. It will be continually optimized in the next 2 times
    ## Iteration 8 change of RSS (dCVR) is 0.00713098.
    ##  Iteration 9
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 289
    ## The bandwidth used in the last iteration is: 289 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged for 4 times. It will be continually optimized in the next 1 times
    ## Iteration 9 change of RSS (dCVR) is 0.00654055.
    ##  Iteration 10
    ## Now select an optimum bandwidth for the variable: Z_Preservacion
    ## The newly selected bandwidth for variable: Z_Preservacion is 289
    ## The bandwidth used in the last iteration is: 289 and the difference in bandwidths is: 0
    ## The bandwidth for variable Z_Preservacion seems to be converged and will be kept the same in the following iterations.
    ## Iteration 10 change of RSS (dCVR) is 0.00613668.
    ##  Iteration 11
    ## Iteration 11 change of RSS (dCVR) is 0.00573108.
    ##  Iteration 12
    ## Iteration 12 change of RSS (dCVR) is 0.00530849.
    ##  Iteration 13
    ## Iteration 13 change of RSS (dCVR) is 0.00488354.
    ##  Iteration 14
    ## Iteration 14 change of RSS (dCVR) is 0.00447007.
    ##  Iteration 15
    ## Iteration 15 change of RSS (dCVR) is 0.00407684.
    ##  Iteration 16
    ## Iteration 16 change of RSS (dCVR) is 0.00370849.
    ##  Iteration 17
    ## Iteration 17 change of RSS (dCVR) is 0.00336695.
    ##  Iteration 18
    ## Iteration 18 change of RSS (dCVR) is 0.00305246.
    ##  Iteration 19
    ## Iteration 19 change of RSS (dCVR) is 0.00276433.
    ##  Iteration 20
    ## Iteration 20 change of RSS (dCVR) is 0.00250127.
    ##  Iteration 21
    ## Iteration 21 change of RSS (dCVR) is 0.00226176.
    ##  Iteration 22
    ## Iteration 22 change of RSS (dCVR) is 0.00204411.
    ##  Iteration 23
    ## Iteration 23 change of RSS (dCVR) is 0.00184665.
    ##  Iteration 24
    ## Iteration 24 change of RSS (dCVR) is 0.00166771.
    ##  Iteration 25
    ## Iteration 25 change of RSS (dCVR) is 0.00150571.
    ##  Iteration 26
    ## Iteration 26 change of RSS (dCVR) is 0.00135916.
    ##  Iteration 27
    ## Iteration 27 change of RSS (dCVR) is 0.00122666.
    ##  Iteration 28
    ## Iteration 28 change of RSS (dCVR) is 0.00110693.
    ##  Iteration 29
    ## Iteration 29 change of RSS (dCVR) is 0.000998767.
    ##  Iteration 30
    ## Iteration 30 change of RSS (dCVR) is 0.000901093.
    ##  Iteration 31
    ## Iteration 31 change of RSS (dCVR) is 0.000812911.
    ##  Iteration 32
    ## Iteration 32 change of RSS (dCVR) is 0.000733315.
    ##  Iteration 33
    ## Iteration 33 change of RSS (dCVR) is 0.00066148.
    ##  Iteration 34
    ## Iteration 34 change of RSS (dCVR) is 0.000596659.
    ##  Iteration 35
    ## Iteration 35 change of RSS (dCVR) is 0.000538172.
    ##  Iteration 36
    ## Iteration 36 change of RSS (dCVR) is 0.000485406.
    ##  Iteration 37
    ## Iteration 37 change of RSS (dCVR) is 0.000437804.
    ##  Iteration 38
    ## Iteration 38 change of RSS (dCVR) is 0.000394864.
    ##  Iteration 39
    ## Iteration 39 change of RSS (dCVR) is 0.00035613.
    ##  Iteration 40
    ## Iteration 40 change of RSS (dCVR) is 0.000321192.
    ##  Iteration 41
    ## Iteration 41 change of RSS (dCVR) is 0.000289679.
    ##  Iteration 42
    ## Iteration 42 change of RSS (dCVR) is 0.000261256.
    ##  Iteration 43
    ## Iteration 43 change of RSS (dCVR) is 0.00023562.
    ##  Iteration 44
    ## Iteration 44 change of RSS (dCVR) is 0.000212499.
    ##  Iteration 45
    ## Iteration 45 change of RSS (dCVR) is 0.000191645.
    ##  Iteration 46
    ## Iteration 46 change of RSS (dCVR) is 0.000172838.
    ##  Iteration 47
    ## Iteration 47 change of RSS (dCVR) is 0.000155876.
    ##  Iteration 48
    ## Iteration 48 change of RSS (dCVR) is 0.000140578.
    ##  Iteration 49
    ## Iteration 49 change of RSS (dCVR) is 0.000126782.
    ##  Iteration 50
    ## Iteration 50 change of RSS (dCVR) is 0.000114339.
    ##  Iteration 51
    ## Iteration 51 change of RSS (dCVR) is 0.000103117.
    ##  Iteration 52
    ## Iteration 52 change of RSS (dCVR) is 9.29965e-05.
    ##  Iteration 53
    ## Iteration 53 change of RSS (dCVR) is 8.38693e-05.
    ##  Iteration 54
    ## Iteration 54 change of RSS (dCVR) is 7.56378e-05.
    ##  Iteration 55
    ## Iteration 55 change of RSS (dCVR) is 6.82141e-05.
    ##  Iteration 56
    ## Iteration 56 change of RSS (dCVR) is 6.15191e-05.
    ##  Iteration 57
    ## Iteration 57 change of RSS (dCVR) is 5.54811e-05.
    ##  Iteration 58
    ## Iteration 58 change of RSS (dCVR) is 5.00357e-05.
    ##  Iteration 59
    ## Iteration 59 change of RSS (dCVR) is 4.51248e-05.
    ##  Iteration 60
    ## Iteration 60 change of RSS (dCVR) is 4.06959e-05.
    ##  Iteration 61
    ## Iteration 61 change of RSS (dCVR) is 3.67016e-05.
    ##  Iteration 62
    ## Iteration 62 change of RSS (dCVR) is 3.30994e-05.
    ##  Iteration 63
    ## Iteration 63 change of RSS (dCVR) is 2.98507e-05.
    ##  Iteration 64
    ## Iteration 64 change of RSS (dCVR) is 2.69209e-05.
    ##  Iteration 65
    ## Iteration 65 change of RSS (dCVR) is 2.42787e-05.
    ##  Iteration 66
    ## Iteration 66 change of RSS (dCVR) is 2.18957e-05.
    ##  Iteration 67
    ## Iteration 67 change of RSS (dCVR) is 1.97467e-05.
    ##  Iteration 68
    ## Iteration 68 change of RSS (dCVR) is 1.78086e-05.
    ##  Iteration 69
    ## Iteration 69 change of RSS (dCVR) is 1.60607e-05.
    ##  Iteration 70
    ## Iteration 70 change of RSS (dCVR) is 1.44843e-05.
    ##  Iteration 71
    ## Iteration 71 change of RSS (dCVR) is 1.30627e-05.
    ##  Iteration 72
    ## Iteration 72 change of RSS (dCVR) is 1.17806e-05.
    ##  Iteration 73
    ## Iteration 73 change of RSS (dCVR) is 1.06243e-05.
    ##  Iteration 74
    ## Iteration 74 change of RSS (dCVR) is 9.5816e-06.

| Periodo   | Modelo |     R2 | R2_ajustado |     AICc |   RMSE | Moran_I | p_valor |
|:----------|:-------|-------:|------------:|---------:|-------:|--------:|--------:|
| 2004–2009 | MGWR   | 0.2279 |      0.1938 | 1931.703 | 4.0066 | -0.0681 |   0.000 |
| 2010–2015 | MGWR   | 0.1447 |      0.1119 | 1412.929 | 1.8709 |  0.0149 |   0.416 |

| Periodo   | Variable     | Vecinos | Porcentaje_celdas |
|:----------|:-------------|--------:|------------------:|
| 2004–2009 | Intercepto   |     336 |             99.41 |
| 2004–2009 | Preservación |     336 |             99.41 |
| 2004–2009 | Restauración |      57 |             16.86 |
| 2010–2015 | Intercepto   |     116 |             34.32 |
| 2010–2015 | Preservación |     289 |             85.50 |
| 2010–2015 | Restauración |     336 |             99.41 |

### 7.2. Escalas espaciales de las asociaciones

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-mgwr-escalas-1.png)<!-- -->

Durante **2004–2009**, la categoría de Restauración presenta la escala
de estimación más local, con 57 vecinos, mientras que Preservación
presenta una escala más amplia, con 336 vecinos.

Durante **2010–2015**, la categoría de Preservación presenta la escala
de estimación más local, con 289 vecinos, mientras que Restauración
presenta una escala más amplia, con 336 vecinos.

El principal aporte del MGWR consiste en identificar si las asociaciones
requieren diferentes extensiones espaciales para su representación. Si
las variables presentan anchos de banda similares, el modelo multiescala
puede aportar poca información adicional respecto al GWR convencional.

### 7.3. Comparación espacial entre GWR y MGWR

En lugar de generar mapas independientes para cada modelo, se compara
directamente la diferencia entre sus coeficientes.

Esto permite identificar los sectores donde considerar diferentes
escalas espaciales modifica de manera importante las asociaciones
estimadas.

| Periodo | Variable | Celdas_comparables | Correlacion | Diferencia_absoluta_media | Coincidencia_signo_pct |
|:---|:---|---:|---:|---:|---:|
| 2004–2009 | Preservación | 335 | 0.10123 | 0.00309 | 80.00000 |
| 2004–2009 | Restauración | 335 | 0.80378 | 0.00855 | 77.31343 |
| 2010–2015 | Preservación | 325 | 0.62809 | 0.00885 | 72.30769 |
| 2010–2015 | Restauración | 325 | 0.17129 | 0.00547 | 62.76923 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-mgwr-comparacion-1.png)<!-- -->![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-mgwr-comparacion-2.png)<!-- -->

### Interpretación de las diferencias entre modelos

Para **Preservación durante 2004–2009**, los coeficientes GWR y MGWR
presentan una correlación de 0,101 y una coincidencia de signo del 80,00
%. La diferencia absoluta media es de 0,00309.

Para **Restauración durante 2004–2009**, los coeficientes GWR y MGWR
presentan una correlación de 0,804 y una coincidencia de signo del 77,31
%. La diferencia absoluta media es de 0,00855.

Para **Preservación durante 2010–2015**, los coeficientes GWR y MGWR
presentan una correlación de 0,628 y una coincidencia de signo del 72,31
%. La diferencia absoluta media es de 0,00885.

Para **Restauración durante 2010–2015**, los coeficientes GWR y MGWR
presentan una correlación de 0,171 y una coincidencia de signo del 62,77
%. La diferencia absoluta media es de 0,00547.

Una elevada coincidencia de signo y correlación entre los coeficientes
indica que ambos modelos representan patrones espaciales similares. En
contraste, una menor coincidencia indica que la incorporación de
diferentes escalas espaciales modifica la representación de las
asociaciones.

Estas diferencias son descriptivas y no constituyen una prueba
estadística de superioridad del MGWR.

Además, el diagnóstico de colinealidad del GWR se utiliza aquí como
filtro de comparación, pero no reemplaza un diagnóstico específico de
estabilidad para el MGWR.

## 8. Comparación integrada de los modelos

Se comparan los modelos OLS, GWR y MGWR mediante su capacidad
explicativa, error de ajuste, AICc y autocorrelación espacial de los
residuos.

La comparación se realiza dentro de cada periodo, debido a que los
criterios de información no deben compararse directamente entre modelos
con diferentes variables respuesta.

| Periodo               | Modelo |     R2 | R2_ajustado |     AICc |   RMSE | Moran_I | p_valor |
|:----------------------|:-------|-------:|------------:|---------:|-------:|--------:|--------:|
| 2004–2009             | OLS    | 0.0253 |      0.0195 | 1984.340 | 4.5017 |  0.0550 |  0.0000 |
| 2004–2009             | GWR    | 0.1662 |      0.1161 | 1966.332 | 4.1638 | -0.0292 |  0.0303 |
| 2004–2009             | MGWR   | 0.2279 |      0.1938 | 1931.703 | 4.0066 | -0.0681 |  0.0000 |
| 2010–2015             | OLS    | 0.0217 |      0.0159 | 1436.197 | 2.0009 |  0.1275 |  0.0000 |
| 2010–2015             | GWR    | 0.2016 |      0.1436 | 1410.824 | 1.8077 | -0.0222 |  0.3813 |
| 2010–2015             | MGWR   | 0.1447 |      0.1119 | 1412.929 | 1.8709 |  0.0149 |  0.4160 |
| Cambio entre periodos | OLS    | 0.0169 |      0.0111 | 2048.232 | 4.9480 |  0.0314 |  0.0393 |
| Cambio entre periodos | GWR    | 0.1725 |      0.1013 | 2042.393 | 4.5397 | -0.0452 |  0.0164 |

![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-comparacion-final-1.png)<!-- -->![](Entrega_Regresion_Ponderada_Geograficamente_files/figure-gfm/gwr-comparacion-final-2.png)<!-- -->

### 8.1. Selección e interpretación de los modelos

**Periodo 2004–2009**

El modelo con mayor capacidad explicativa es MGWR, con un R² de 22,79 %.
El menor AICc corresponde al modelo MGWR, con un valor de 1.931,70.
Ningún modelo presentó evidencia suficiente para considerar resuelta la
estructura espacial residual.

**Periodo 2010–2015**

El modelo con mayor capacidad explicativa es GWR, con un R² de 20,16 %.
El menor AICc corresponde al modelo GWR, con un valor de 1.410,82. No se
detectó autocorrelación residual significativa en: GWR, MGWR.

**Periodo Cambio entre periodos**

El modelo con mayor capacidad explicativa es GWR, con un R² de 17,25 %.
El menor AICc corresponde al modelo GWR, con un valor de 2.042,39.
Ningún modelo presentó evidencia suficiente para considerar resuelta la
estructura espacial residual.

La selección del modelo no debe fundamentarse exclusivamente en el R².
Un modelo con mayor capacidad explicativa puede presentar mayor
complejidad, coeficientes inestables o autocorrelación residual
significativa.

Por consiguiente, se consideran conjuntamente los criterios de ajuste,
parsimonia, estabilidad e interpretación ambiental.

El RMSE presentado corresponde al ajuste sobre las observaciones
utilizadas para estimar los modelos y no representa una evaluación de
capacidad predictiva fuera de muestra.

## 9. Síntesis de los principales resultados

| Pregunta | Resultado |
|:---|:---|
| ¿Cambió la magnitud de la pérdida arbórea? | 76,39 ha frente a 177,39 ha; variación de 132,22 %. |
| ¿Qué categoría presentó mayor afectación? | Restauración 2004–2009; Restauración 2010–2015 |
| ¿El GWR aporta información adicional al OLS? | 2004–2009: 14,08 puntos porcentuales; 2010–2015: 17,98 puntos porcentuales; Cambio entre periodos: 15,55 puntos porcentuales |
| ¿Existe variabilidad espacial significativa? | Preservación: 2004–2009; Preservación: 2010–2015; Restauración: 2010–2015 |
| ¿Cambió la dirección de las asociaciones? | Preservación: 125 celdas con cambio de signo; Restauración: 147 celdas con cambio de signo |
| ¿Existen asociaciones locales significativas con el cambio temporal? | Preservación: 0 celdas significativas; Restauración: 33 celdas significativas |
| ¿Las asociaciones presentan diferentes escalas espaciales? | Intercepto (2004–2009): 336 vecinos; Preservación (2004–2009): 336 vecinos; Restauración (2004–2009): 57 vecinos; Intercepto (2010–2015): 116 vecinos; Preservación (2010–2015): 289 vecinos; Restauración (2010–2015): 336 vecinos |

## 10. Conclusiones

1.  La pérdida de cobertura arbórea pasó de 76,39 ha durante 2004–2009 a
    177,39 ha durante 2010–2015, lo que representa una variación del
    132,22 %. Este cambio no puede atribuirse directamente a la
    declaratoria del área protegida.

2.  La comparación descriptiva por categorías permitió identificar que
    las zonas con mayor proporción de superficie afectada fueron
    Restauración en 2004–2009 y Restauración en 2010–2015. La extensión
    de las categorías fue considerada para evitar que la comparación
    dependiera exclusivamente de las superficies absolutas perdidas.

3.  La comparación entre OLS y GWR permitió cuantificar el aporte de
    considerar asociaciones espacialmente variables. Las diferencias en
    capacidad explicativa fueron: 2004–2009: 14,08 puntos porcentuales;
    2010–2015: 17,98 puntos porcentuales; Cambio entre periodos: 15,55
    puntos porcentuales. La interpretación de estas mejoras debe
    considerar el AICc y la estructura espacial residual.

4.  La prueba de Monte Carlo permitió evaluar la hipótesis de
    estacionariedad espacial. Los resultados para las variables
    explicativas fueron: Preservación: 2004–2009; Preservación:
    2010–2015; Restauración: 2010–2015. Esto permite distinguir la
    variabilidad visual de los coeficientes de aquella respaldada por
    una prueba estadística.

5.  La comparación temporal de los coeficientes identificó sectores con
    asociaciones de dirección contrastante entre periodos: Preservación:
    125 celdas con cambio de signo; Restauración: 147 celdas con cambio
    de signo. Estos cambios son descriptivos y deben interpretarse
    conjuntamente con la significancia local y los diagnósticos de
    colinealidad.

6.  La incorporación del MGWR permitió explorar la existencia de
    diferentes escalas espaciales de asociación. Su aporte respecto al
    GWR depende de las diferencias entre anchos de banda, la estabilidad
    de los coeficientes y los criterios de ajuste disponibles, por lo
    que una mayor complejidad no implica necesariamente un mejor modelo.

7.  La zonificación ambiental constituye una aproximación parcial a la
    explicación de la pérdida de cobertura arbórea. La incorporación de
    variables relacionadas con accesibilidad, proximidad a
    asentamientos, actividades productivas y disponibilidad inicial de
    cobertura forestal podría contribuir a explicar la variabilidad no
    representada por los modelos.

## 11. Alcances y limitaciones

La información de pérdida de cobertura arbórea de Global Forest Watch no
representa necesariamente procesos de deforestación permanente.

La zonificación ambiental se emplea retrospectivamente y no se dispone
de una reconstrucción histórica de sus categorías para cada año
analizado.

Los porcentajes de pérdida se calculan respecto a la superficie
territorial de las celdas y no respecto a la cobertura forestal
inicialmente disponible.

Los modelos gaussianos utilizados tienen un carácter exploratorio,
debido a que la variable respuesta es una proporción acotada y puede
presentar numerosos valores iguales a cero.

La comparación de coeficientes entre periodos no constituye una
evaluación causal de la declaratoria ni una prueba formal de igualdad
entre superficies de coeficientes estimadas con diferentes anchos de
banda.

Finalmente, la interpretación de los coeficientes locales debe
considerar las limitaciones asociadas con la colinealidad, las pruebas
múltiples y la resolución espacial de la cuadrícula utilizada.
