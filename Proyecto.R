library(dplyr)
library(lubridate)

#deje la proporcion min. de días con dato para aceptar el promedio de un mes
#asi solo hay 5 meses con datos faltantes: enero, febrero, marzo y abril 2001, y noviembre 2013
umbral <- 0.50

#carga de datos
mp25 <- read.csv2("mp25.csv")
names(mp25) <- c("fecha", "hora", "validados", "preliminares", "no_validados", "X")
mp25$X <- NULL


#arreglo fecha
mp25$dia <- ymd(sprintf("%06d", mp25$fecha))
range(mp25$dia)


#considera valores "validos",
#en "no validos" se eliminan los que estan bajo el minimo de los validos, que son 9 datos
mp25$valor <- coalesce(mp25$validados, mp25$preliminares, mp25$no_validados)
mp25$origen <- case_when(!is.na(mp25$validados)    ~ "validado",
                         !is.na(mp25$preliminares) ~ "preliminar",
                         !is.na(mp25$no_validados) ~ "no validado",
                         TRUE                      ~ "sin dato")
table(mp25$origen)

minimo_validado <- min(mp25$validados, na.rm = TRUE)
minimo_validado
sospechoso <- mp25$origen == "no validado" & mp25$valor < minimo_validado

summary(sospechoso) # No hay datos sospechosos

sum(is.na(mp25$valor))

#promedio mensual
mensual <- mp25 %>%
  group_by(mes = floor_date(dia, "month")) %>%
  summarise(dias_mes  = days_in_month(first(dia)),
            n_validos = sum(!is.na(valor)),
            mp25_mes  = if_else(n_validos / dias_mes >= umbral, mean(valor, na.rm = TRUE), NA_real_),
            .groups = "drop")

#Revisar que no falte ningún mes en el calendario
stopifnot(identical(mensual$mes, seq(min(mensual$mes), max(mensual$mes), by = "month")))
nrow(mensual)

#Meses que quedan sin dato
mensual %>% filter(is.na(mp25_mes))
sum(is.na(mensual$mp25_mes))

#Serie de tiempo con los meses sin dato como NA
y_na <- ts(mensual$mp25_mes, start = c(2000, 1), frequency = 12)

plot(y_na, main = "Serie de tiempo mensual de mp2.5 con NA", ylab = "mp2.5", xlab = "Año")

Y <- forecast::na.interp(y_na) # Interpola usando forecast que toma en cuenta la estacionalidad

plot(Y, main = "Serie de tiempo mensual de mp2.5 interpolada", ylab = "mp2.5", xlab = "Año")

# ACF y PACF
par(mfrow = c(1, 2))
acf(Y, lag.max = 24, main = "ACF mp2.5 mensual")
pacf(Y, lag.max = 24, main = "PACF mp2.5 mensual")

par(mfrow = c(1, 1))

LSTS::periodogram(Y, plot = T)


# Probar con auto.arima
mod <- forecast::auto.arima(Y, lambda = 0, allowdrift = T, d = 0)
mod
lmtest::coeftest(mod) # Coeficientes de la parte ARMA(2,2) no son significativos

## mod$arma guarda los ordenes en ESTE orden: p, q, P, Q, s, d, D
mod$arma
p <- mod$arma[1]
q <- mod$arma[2]
P <- mod$arma[3]
Q <- mod$arma[4]
s <- mod$arma[5]
d <- mod$arma[6]
D <- mod$arma[7]
drift <- FALSE
if(sum(names(coef(mod)) == "drift") == 1){drift = TRUE}


# Probar con Arima y quitando coeficientes no significativos
mod <- forecast::Arima(Y, lambda = 0, order = c(1,0,0), seasonal = c(0,1,1), include.drift = drift)
mod
lmtest::coeftest(mod)
plot(mod)

LSTS::ts.diag(c(mod$res), lag = 24) # Se cumple blancura hasta lag 24


# Probar agregando coeficiente ma3
fixed <- c(NA, 0, 0, NA, NA, NA)
mod <- forecast::Arima(Y, lambda = 0, order = c(1,0,3), seasonal = c(0,1,1), include.drift = drift, fixed = fixed)
mod
lmtest::coeftest(mod)
plot(mod)
LSTS::ts.diag(c(mod$res), lag = 24)




# Comparar modelo con datos de 2026 hasta noviembre

mp25_2026 <- read.csv2("mp25(2026).csv")
names(mp25_2026) <- c("fecha", "hora", "validados", "preliminares", "no_validados", "X")
mp25_2026$X <- NULL
mp25_2026$dia <- ymd(sprintf("%06d", mp25_2026$fecha))

mp25_2026$valor <- coalesce(mp25_2026$validados, mp25_2026$preliminares, mp25_2026$no_validados)
mp25_2026$origen <- case_when(!is.na(mp25_2026$validados)    ~ "validado",
                              !is.na(mp25_2026$preliminares) ~ "preliminar",
                              !is.na(mp25_2026$no_validados) ~ "no validado",
                              TRUE                      ~ "sin dato")
table(mp25_2026$origen)

mensual <- mp25_2026 %>%
  group_by(mes = floor_date(dia, "month")) %>%
  summarise(dias_mes  = days_in_month(first(dia)),
            n_validos = sum(!is.na(valor)),
            mp25_2026_mes  = if_else(n_validos / dias_mes >= umbral, mean(valor, na.rm = TRUE), NA_real_),
            .groups = "drop")

Y_2026 <- ts(mensual$mp25_2026_mes, start = c(2026, 1), frequency = 12)

plot(Y, ylab = "mp2.5", xlab = "Año")
lines(Y_2026)



# Pronóstico a 17 meses
pre <- forecast::forecast(mod, h=17)
plot(pre, xlim=c(2025, 2028), xlab = "Año", ylab = "mp2.5")
lines(Y_2026) # Ver diferencia con los datos de este año


# Ajustar modelo anterior con información del 2026
Y_total <- ts(c(Y, Y_2026), start = start(Y), frequency = 12)
mod.adj <- forecast::Arima(Y_total,
                           order = c(1,0,3), seasonal = c(0,1,1),
                           include.drift = TRUE, lambda = 0,
                           fixed = mod$coef) # mismos parámetros

pre2 <- forecast::forecast(mod.adj, h=6) # pronóstico próximos 6 meses
plot(pre2, xlim=c(2025, 2028), xlab = "Año", ylab = "mp2.5")




