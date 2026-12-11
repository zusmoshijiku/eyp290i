library(dplyr)
library(lubridate)
library(ggplot2)
library(forecast)
library(lmtest)
library(LSTS)
library(latex2exp)
library(tseries)

###########
## Datos ##
###########

umbral <- 0.5 # proporcion minima de validos

mp25 <- read.csv2("mp25.csv")
names(mp25) <- c("fecha", "hora", "validados", "preliminares", "no_validados", "X")
mp25$X <- NULL

mp25$dia <- ymd(sprintf("%06d", mp25$fecha)) # convertir a fecha


# juntar los valores en una columna, con prioridad validados > pre > no validados
# indicar origen
mp25$valor <- coalesce(mp25$validados, mp25$preliminares, mp25$no_validados)
mp25$origen <- case_when(!is.na(mp25$validados) ~ "validado",
                         !is.na(mp25$preliminares) ~ "preliminar",
                         !is.na(mp25$no_validados) ~ "no validado",
                         TRUE ~ "sin dato")

# eliminar los que sean menores al minimo validado

minimo_validado <- min(mp25$validados, na.rm = TRUE)
sospechoso <- mp25$origen == "no validado" & mp25$valor < minimo_validado
mp25$valor[sospechoso] <- NA

# serie mensual
mensual <- mp25 %>%
  group_by(mes = floor_date(dia, "month")) %>%
  summarise(dias_mes = days_in_month(first(dia)),
            n_validos = sum(!is.na(valor)),
            mp25_mes = if_else(n_validos / dias_mes >= umbral,
                               mean(valor, na.rm = TRUE), NA_real_),
            .groups = "drop")

# verificar calendario 

stopifnot(identical(mensual$mes, seq(min(mensual$mes), max(mensual$mes), by = "month")))
x_na <- ts(mensual$mp25_mes, start = c(2000, 1), frequency = 12)

# separar train y test

fin_train <- c(2020, 12) # corte de los datos de entrenamiento: diciembre 2020, deja 5 años de test

x_train <- na.interp(window(x_na, end = fin_train))
x_test <- window(x_na, start = fin_train + c(0,1))
stopifnot(!anyNA(x_test))

x <- ts(c(x_train, x_test), start = c(2000, 1), frequency = 12)
n_train <- length(x_train)
n_test <- length(x_test)
c(n_train, n_test)

## grafico de la serie

plot(x, main = "MP2.5 mensual: entrenamiento y validación", ylab = TeX('$\\mu g/m^{3}$'), xlab = "Año")
abline(v = 2021, lty = 2, col = "red")
imp <- which(is.na(x_na))                                  # posiciones de los meses sin dato
points(time(x)[imp], x[imp], col = "blue", pch = 19, cex = 0.9)
legend("topright",
       legend = c("Inicio de la validación", "Valor imputado"),
       col = c("red", "blue"), lty = c(2, NA), pch = c(NA, 19), bty = "n")
abline(v = time(x)[imp], col = adjustcolor("blue", 0.25), lwd = 3)

# ACF y PACF
par(mfrow = c(1, 2))
acf(x_train, lag.max = 24, main = "ACF mp2.5 mensual")
pacf(x_train, lag.max = 24, main = "PACF mp2.5 mensual")

par(mfrow = c(1, 1))

LSTS::periodogram(x_train, plot = T)


mod <- forecast::auto.arima(x_train, lambda = 0, allowdrift = T, d = 0)
mod

####################
## Transformación ##
####################

# ya habíamos visto que hacía falta Box-Cox.
# sin embargo, son relativamente pocos años,
# asi que la estimacion podría cambiar si solo tomamos train

## lambda estimado con el entrenamiento

BoxCox.lambda(x_train)                     # Guerrero: -0.33
BoxCox.lambda(x_train, method = "loglik")  # máxima verosimilitud: -0.1

plot(log(x_train), main = "log(MP2.5) mensual, entrenamiento",
     ylab = TeX('$\\log(\\mu g/m^{3})$'), xlab = "Año")

## relación entre media y sd anual
# Guerrero supone que la sd es proporcional a media^(1 - lambda) i.e. log(sd) = c + (1 - lambda) log(media)
# con log (lambda = 0) la pendiente es 1

anio  <- floor(time(x_train))
anual <- data.frame(media = tapply(x_train, anio, mean),
                    de    = tapply(x_train, anio, sd))
reg <- lm(log(de) ~ log(media), data = anual)
summary(reg)
confint(reg)       # IC 95% pendiente: [0.963, 1.736]
1 - coef(reg)[2]   # lambda implícito

plot(log(de) ~ log(media), data = anual, pch = 19,
     xlab = "log(media anual)", ylab = "log(DE anual)")
abline(reg)
text(log(anual$media), log(anual$de), rownames(anual), pos = 3, cex = 0.7)

## sensibilidad de lambda al año de corte
# los cortes posteriores a 2020 usan datos de validación, pero queremos ver comportamiento

cortes <- 2012:2025
lambdas <- t(sapply(cortes, function(a) {
  y <- na.interp(window(x_na, end = c(a, 12)))
  c(corte    = a,
    guerrero = BoxCox.lambda(y),
    loglik   = BoxCox.lambda(y, method = "loglik"))
}))
round(lambdas, 3)

plot(lambdas[, "corte"], lambdas[, "guerrero"], type = "b", pch = 19,
     ylim = range(c(lambdas[, -1], 0)),
     xlab = "Último año usado", ylab = expression(hat(lambda)),
     main = "Lambda estimado según el año de corte")
lines(lambdas[, "corte"], lambdas[, "loglik"], type = "b", pch = 1, lty = 2)
abline(h = 0, col = "red", lty = 3)
legend("topleft", c("Guerrero", "Máx. verosimilitud", "log"),
       pch = c(19, 1, NA), lty = c(1, 2, 3), col = c(1, 1, 2), bty = "n")

## varianza de los residuos según lambda
# modelo provisional: AR(1)(0,1,1)[12] con drift
# si la transformación estabiliza la varianza, la DE de los residuos no depende
# del nivel: pendiente cercana a 0 y Box-Ljung sobre res^2 sin rechazar

diag_varianza <- function(lam) {
  fit <- Arima(x_train, order = c(1, 0, 0),
               seasonal = list(order = c(0, 1, 1), period = 12),
               include.drift = TRUE, lambda = lam)
  quitar <- 1:12                                   # primer año: sin rezago estacional
  res   <- as.numeric(residuals(fit))[-quitar]     # escala transformada
  nivel <- as.numeric(fitted(fit))[-quitar]        # µg/m³
  anio  <- floor(time(x_train))[-quitar]

  reg <- lm(log(tapply(res, anio, sd)) ~ log(tapply(nivel, anio, mean)))
  ic  <- confint(reg)[2, ]
  data.frame(lambda    = lam,
             pendiente = unname(coef(reg)[2]),
             IC_inf    = ic[1],
             IC_sup    = ic[2],
             ARCH12_p  = Box.test(res^2, lag = 12, type = "Ljung-Box")$p.value,
             ARCH24_p  = Box.test(res^2, lag = 24, type = "Ljung-Box")$p.value,
             row.names = NULL)
}

comp <- do.call(rbind, lapply(c(1, 0, -0.33), diag_varianza))
round(comp, 3)

## residuos del modelo provisional en log

fit_log <- Arima(x_train, order = c(1, 0, 0),
                 seasonal = list(order = c(0, 1, 1), period = 12),
                 include.drift = TRUE, lambda = 0)
res_log   <- as.numeric(residuals(fit_log))[-(1:12)]
nivel_log <- log(as.numeric(fitted(fit_log)))[-(1:12)]
t_res     <- time(x_train)[-(1:12)]

par(mfrow = c(1, 2))
plot(t_res, res_log, type = "l", xlab = "Año", ylab = "Residuo (escala log)",
     main = "Residuos en el tiempo")
abline(h = 0, lty = 2)
plot(nivel_log, abs(res_log), pch = 19, cex = 0.6,
     xlab = "log(nivel ajustado)", ylab = "|residuo|",
     main = "Tamaño del residuo vs nivel")
lines(lowess(nivel_log, abs(res_log)), col = "red", lwd = 2)
par(mfrow = c(1, 1))

# el modelo se porta mejor con lambda = 0 (log)


## tendencia / raíz unitaria


z  <- log(x_train)
zs <- diff(z, lag = 12)   # serie con diferencia estacional

nsdiffs(z)                    # prueba por defecto (fuerza de la estacionalidad)
nsdiffs(z, test = "ocsb")     # OCSB: H0 = hay raíz unitaria estacional
nsdiffs(z, test = "ch")       # Canova-Hansen: H0 = estacionalidad estable (determinística)

ndiffs(zs, test = "kpss", type = "level")
ndiffs(zs, test = "adf",  type = "level")
ndiffs(zs, test = "pp",   type = "level")

adf.test(zs)                  # H0: raíz unitaria
pp.test(zs)                   # H0: raíz unitaria
kpss.test(zs, null = "Level") # H0: estacionaria en torno a una constante


######################
## Comparar modelos ##
######################


# modelos competidores (numeración de la tabla del póster)
# todos con d = 0, D = 1, drift y log: el AICc es comparable entre todos
specs <- list(
  "M0: (2,0,0)(1,1,2)" = list(order = c(2, 0, 0), seasonal = c(1, 1, 2)),
  "M1: (0,0,3)(2,1,0)" = list(order = c(0, 0, 3), seasonal = c(2, 1, 0)),   # modelo del Hito 2
  "M2: (1,0,0)(0,1,1)" = list(order = c(1, 0, 0), seasonal = c(0, 1, 1)),
  "M3: (1,0,1)(0,1,1)" = list(order = c(1, 0, 1), seasonal = c(0, 1, 1)),
  "M4: (1,0,0)(1,1,0)" = list(order = c(1, 0, 0), seasonal = c(1, 1, 0)),
  "M5: (1,0,0)(2,1,0)" = list(order = c(1, 0, 0), seasonal = c(2, 1, 0)),
  "M6: (1,0,0)(0,1,3)" = list(order = c(1, 0, 0), seasonal = c(0, 1, 3))
)

ajustar <- function(s, y) {
  Arima(y, order = s$order, seasonal = list(order = s$seasonal, period = 12),
        include.drift = TRUE, lambda = 0, fixed = s$fixed)
}

fits <- lapply(specs, ajustar, y = x_train)

for (nm in names(fits)) {
  cat("\n=====", nm, "=====\n")
  print(coeftest(fits[[nm]]))
}

resumen <- function(fit, nombre) {
  res  <- as.numeric(residuals(fit))[-(1:12)]   # sin el primer año
  # fit$mask es TRUE para los coeficientes estimados y FALSE para los fijados en 0
  es_arma <- grepl("^(ar|ma|sar|sma)[0-9]", names(coef(fit)))
  npar <- sum(fit$mask[es_arma])                # parámetros ARMA estimados
  data.frame(modelo    = nombre,
             D         = fit$arma[7],
             k         = sum(fit$mask) + 1,       # estimados + sigma^2
             AIC       = fit$aic,
             AICc      = fit$aicc,
             BIC       = fit$bic,
             LB12_p    = Box.test(res, lag = 12, type = "Ljung-Box", fitdf = npar)$p.value,
             LB24_p    = Box.test(res, lag = 24, type = "Ljung-Box", fitdf = npar)$p.value,
             ARCH12_p  = Box.test(res^2, lag = 12, type = "Ljung-Box")$p.value,
             Shapiro_p = shapiro.test(res)$p.value)
}

tabla <- bind_rows(Map(resumen, fits, names(fits)))
tabla %>% mutate(across(AIC:Shapiro_p, ~ round(.x, 3))) %>% arrange(D, AICc)

mejor_sarima <- tabla %>% filter(D == 1) %>% slice_min(AICc) %>% pull(modelo)
mejor_sarima

# todos los modelos pasan a la validación; el de menor AICc va primero
# (es la referencia contra la que se compara en Diebold-Mariano)
candidatos <- c(mejor_sarima, setdiff(names(specs), mejor_sarima))

## diagnóstico

# cambiar el nombre para ver los otros modelos, p. ej. nm <- "M6: (1,0,0)(0,1,3)"
nm  <- mejor_sarima
fit <- fits[[nm]]
# raices
plot(fit)
# residuos
LSTS::ts.diag(c(residuals(fit)), lag = 24)
checkresiduals(fit, lag = 24)
# acf y pacf residuos
res <- residuals(fit)[-(1:12)]
par(mfrow = c(1, 2))
acf(res,  lag.max = 36, main = paste("ACF residuos:", nm),  ylim = c(-0.3, 0.3))
pacf(res, lag.max = 36, main = paste("PACF residuos:", nm), ylim = c(-0.3, 0.3))
par(mfrow = c(1, 1))

# normalidad residuos

par(mfrow = c(1, 2))
hist(res, breaks = 25, freq = FALSE, main = "Histograma de residuos", xlab = "Residuo (log)")
curve(dnorm(x, mean(res), sd(res)), add = TRUE, col = "red", lwd = 2)
qqnorm(res, main = "QQ-plot normal"); qqline(res, col = "red", lwd = 2)
par(mfrow = c(1, 1))
shapiro.test(res)

# varianza

par(mfrow = c(1, 2))
acf(res^2, lag.max = 36, main = "ACF residuos²")
plot(res^2, type = "h", main = "Residuos² en el tiempo", ylab = "")
par(mfrow = c(1, 1))
Box.test(res^2, lag = 12, type = "Ljung-Box")
Box.test(res^2, lag = 24, type = "Ljung-Box")

# meses atipicos

r_std <- as.numeric(residuals(fit)) / sqrt(fit$sigma2)
idx   <- which(abs(r_std) > 3)
data.frame(mes = format(mensual$mes[idx], "%Y-%m"),
           residuo_std = round(r_std[idx], 2),
           observado   = round(as.numeric(x_train)[idx], 1),
           ajustado    = round(as.numeric(fitted(fit))[idx], 1))
## enero 2017, incendios al sur de santiago (alhúe, pirque, curacaví). record de temperatura y polución

# estabilidad parámetros

fines  <- 2010:2020
camino <- bind_rows(lapply(fines, function(a) {
  f <- ajustar(specs[[nm]], window(x_train, end = c(a, 12)))
  ee <- setNames(rep(NA_real_, length(coef(f))), names(coef(f)))
  ee[colnames(f$var.coef)] <- sqrt(diag(f$var.coef))   # los fijos quedan con NA
  data.frame(fin = a, parametro = names(coef(f)), est = coef(f), ee = ee)
}))

camino %>%
  filter(parametro %in% c("ar1", "sma1", "drift", "intercept")) %>%
  ggplot(aes(x = fin, y = est)) +
  geom_ribbon(aes(ymin = est - 1.96 * ee, ymax = est + 1.96 * ee),
              fill = "lightblue", alpha = 0.6) +
  geom_line(colour = "darkblue") + geom_point(colour = "darkblue") +
  facet_wrap(~ parametro, scales = "free_y") +
  labs(title = paste("Estimación recursiva:", nm),
       x = "Último año usado en la estimación", y = "Estimación ± 1.96 EE") +
  theme_minimal()


# el drift indica disminución de 0.19% mensual en polución
# el sma está cerca de -1, esto podría ser evidencia de que 
# usar armónicos es más natural (estacionalidad estable).

# el lag acf(res)$acf[20] es alto para ambos modelos (0.17 y 0.15), apenas más alto que la banda
# no tiene interpretación clara, así que estimar el ma podría llevar a sobreajuste

# normalidad y estabilidad van bien.


## Drift -- esto tiene que ver más con la interpretación de la estimación que con la predicción

drift_pct <- function(fit) {
  b  <- unname(coef(fit)["drift"])
  se <- sqrt(fit$var.coef["drift", "drift"])
  data.frame(beta      = b,
             ee        = se,
             mensual   = 100 * (exp(b) - 1),
             anual     = 100 * (exp(12 * b) - 1),
             anual_inf = 100 * (exp(12 * (b - 1.96 * se)) - 1),
             anual_sup = 100 * (exp(12 * (b + 1.96 * se)) - 1),
             acumulado = 100 * (exp((n_train - 1) * b) - 1))
}

bind_rows(lapply(fits[candidatos], drift_pct), .id = "modelo") %>%
  mutate(across(mensual:acumulado, ~ round(.x, 2)))

b   <- coef(fits[["M2: (1,0,0)(0,1,1)"]])["drift"]
ini <- mean(log(window(x_train, end = c(2002, 12))))
fin <- mean(log(window(x_train, start = c(2018, 1))))
c(observado   = 100 * (exp(fin - ini) - 1),
  segun_drift = 100 * (exp(216 * b) - 1))


anual_log <- data.frame(anio      = 2000:2020,
                        media_log = as.numeric(tapply(log(x_train), floor(time(x_train)), mean)))
b  <- unname(coef(fits[["M2: (1,0,0)(0,1,1)"]])["drift"])
c0 <- mean(anual_log$media_log) - 12 * b * mean(anual_log$anio)

ggplot(anual_log, aes(x = anio)) +
  geom_point(aes(y = exp(media_log)), colour = "darkblue", size = 2) +
  geom_line(aes(y = exp(c0 + 12 * b * anio)), colour = "red", linewidth = 0.9) +
  labs(title = "MP2.5: media geométrica anual y tendencia estimada",
       subtitle = sprintf("Drift: %.1f%% anual", 100 * (exp(12 * b) - 1)),
       x = "Año", y = TeX('$\\mu g/m^{3}$')) +
  theme_minimal()

## el aporte de la tendencia es pequeño respecto al patrón estacional, 
## así que no tiene tanto peso en la predicción



## Predicción ##


pronosticar <- function(fit, h) {
  forecast(fit, h = h, level = c(80, 95))
}
fc_test <- lapply(candidatos, function(nm) pronosticar(fits[[nm]], n_test))
names(fc_test) <- candidatos
# comparación con repetir el 2020
fc_test[["Ingenuo estacional"]] <- snaive(x_train, h = n_test, level = c(80, 95))

metricas_test <- bind_rows(lapply(names(fc_test), function(nm) {
  fc   <- fc_test[[nm]]
  real <- as.numeric(x_test)
  pred <- as.numeric(fc$mean)
  data.frame(modelo = nm,
             RMSE   = sqrt(mean((real - pred)^2)),
             MAE    = mean(abs(real - pred)),
             MAPE   = 100 * mean(abs(real - pred) / real),
             cob80  = 100 * mean(real >= fc$lower[, 1] & real <= fc$upper[, 1]),
             cob95  = 100 * mean(real >= fc$lower[, 2] & real <= fc$upper[, 2]))
}))
metricas_test %>% mutate(across(RMSE:cob95, ~ round(.x, 2))) %>% arrange(RMSE)

accuracy(fc_test[["M2: (1,0,0)(0,1,1)"]], x_test)



# modelos que se muestran en los gráficos de predicción
modelos_graf <- c("M2: (1,0,0)(0,1,1)", "M3: (1,0,1)(0,1,1)", "M6: (1,0,0)(0,1,3)")

df_test <- bind_rows(lapply(names(fc_test), function(nm) {
  fc <- fc_test[[nm]]
  data.frame(modelo = nm,
             mes    = mensual$mes[n_train + 1:n_test],
             real   = as.numeric(x_test),
             pred   = as.numeric(fc$mean),
             lo80   = as.numeric(fc$lower[, 1]), hi80 = as.numeric(fc$upper[, 1]),
             lo95   = as.numeric(fc$lower[, 2]), hi95 = as.numeric(fc$upper[, 2]))
}))

g_test <- ggplot(filter(df_test, modelo %in% modelos_graf), aes(x = mes)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = "lightblue", alpha = 0.5) +
  geom_ribbon(aes(ymin = lo80, ymax = hi80), fill = "steelblue", alpha = 0.4) +
  geom_line(aes(y = real), colour = "black", linewidth = 0.6) +
  geom_line(aes(y = pred), colour = "darkblue", linewidth = 0.8, linetype = "dashed") +
  facet_wrap(~ modelo, ncol = 1) +
  labs(title = "Pronóstico de la validación (2021-2025) desde diciembre de 2020",
       subtitle = "Negro: observado; segmentado: pronóstico; bandas: IP 80% y 95%",
       x = "Mes", y = TeX('$\\mu g/m^{3}$')) +
  theme_minimal()
g_test
ggsave("img/validacion-un-origen.png", g_test, width = 8, height = 2 * length(modelos_graf), dpi = 300)


## Evaluación por horizonte (origen móvil) ##

H <- 6
reestimar <- TRUE   # FALSE: coeficientes del entrenamiento; TRUE: reestima en cada origen
origenes <- n_train:(length(x) - H)
length(origenes)     # 55

pronostico_movil <- function(nm) {
  out <- vector("list", length(origenes))
  for (i in seq_along(origenes)) {
    T0 <- origenes[i]
    y0 <- ts(x[1:T0], start = start(x), frequency = 12)

    if (nm == "Ingenuo estacional") {
      fc <- snaive(y0, h = H, level = c(80, 95))
    } else {
      if (reestimar) {
        m <- ajustar(specs[[nm]], y0)
      } else {
        m <- Arima(y0, model = fits[[nm]])
      }
      fc <- pronosticar(m, H)
    }

    out[[i]] <- data.frame(modelo = nm,
                           origen = mensual$mes[T0],
                           h      = 1:H,
                           fecha  = mensual$mes[T0 + 1:H],
                           real   = as.numeric(x[T0 + 1:H]),
                           pred   = as.numeric(fc$mean),
                           lo80   = as.numeric(fc$lower[, 1]), hi80 = as.numeric(fc$upper[, 1]),
                           lo95   = as.numeric(fc$lower[, 2]), hi95 = as.numeric(fc$upper[, 2]))
  }
  bind_rows(out)
}

pron <- bind_rows(lapply(c(candidatos, "Ingenuo estacional"), pronostico_movil))
nrow(pron)   # (métodos) x 55 orígenes x 6 horizontes

metricas <- pron %>%
  group_by(modelo, h) %>%
  summarise(n     = n(),
            RMSE  = sqrt(mean((real - pred)^2)),
            MAE   = mean(abs(real - pred)),
            MAPE  = 100 * mean(abs(real - pred) / real),
            cob80 = 100 * mean(real >= lo80 & real <= hi80),
            cob95 = 100 * mean(real >= lo95 & real <= hi95),
            .groups = "drop")

metricas %>% mutate(across(RMSE:cob95, ~ round(.x, 2))) %>% print(n = Inf)

# lo que pide el profesor: h = 6
metricas %>% filter(h == 6) %>% select(modelo, n, RMSE, MAE, MAPE, cob80, cob95)

# Diebold-Mariano: cada candidato contra el primero (menor AICc), por horizonte
errores <- function(nm, hh) {
  pron %>% filter(modelo == nm, h == hh) %>% arrange(origen) %>% with(real - pred)
}
dm_tabla <- expand.grid(h = 1:H, modelo = candidatos[-1], stringsAsFactors = FALSE)
dm_tabla$p_valor <- mapply(function(hh, nm) {
  dm.test(errores(candidatos[1], hh), errores(nm, hh), h = hh, power = 2)$p.value
}, dm_tabla$h, dm_tabla$modelo)
dm_tabla %>% mutate(p_valor = round(p_valor, 3))

# gráficos
g_rmse <- ggplot(metricas, aes(x = h, y = RMSE, colour = modelo)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  scale_x_continuous(breaks = 1:H) +
  labs(title = "RMSE por horizonte (origen móvil, 2021-2025)",
       x = "Horizonte h (meses)", y = TeX('RMSE ($\\mu g/m^{3}$)'), colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
g_rmse

g_cob <- ggplot(metricas, aes(x = h, colour = modelo)) +
  geom_hline(yintercept = c(80, 95), linetype = "dashed", colour = "grey50") +
  geom_line(aes(y = cob95), linewidth = 0.8) + geom_point(aes(y = cob95), size = 2) +
  geom_line(aes(y = cob80), linewidth = 0.8, linetype = "dotted") +
  geom_point(aes(y = cob80), size = 2, shape = 1) +
  scale_x_continuous(breaks = 1:H) +
  labs(title = "Cobertura empírica de los intervalos (sólido: 95%, punteado: 80%)",
       x = "Horizonte h (meses)", y = "Cobertura (%)", colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
g_cob

g_h6 <- pron %>% filter(modelo %in% modelos_graf, h == 6) %>%
  ggplot(aes(x = fecha)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = "lightblue", alpha = 0.5) +
  geom_ribbon(aes(ymin = lo80, ymax = hi80), fill = "steelblue", alpha = 0.4) +
  geom_line(aes(y = real), colour = "black", linewidth = 0.6) +
  geom_line(aes(y = pred), colour = "darkblue", linewidth = 0.8, linetype = "dashed") +
  facet_wrap(~ modelo, ncol = 1) +
  labs(title = "Pronósticos a 6 meses (cada punto, desde 6 meses antes)",
       subtitle = "Negro: observado; segmentado: pronóstico; bandas: IP 80% y 95%",
       x = "Mes pronosticado", y = TeX('$\\mu g/m^{3}$')) +
  theme_minimal()
g_h6

ggsave("img/rmse-por-horizonte.png",      g_rmse, width = 7, height = 4.5, dpi = 300)
ggsave("img/cobertura-por-horizonte.png", g_cob,  width = 7, height = 4.5, dpi = 300)
ggsave("img/pronostico-h6.png",           g_h6,   width = 8, height = 2 * length(modelos_graf), dpi = 300)





## predicción final

modelo_final <- "M2: (1,0,0)(0,1,1)"

fit_full <- ajustar(specs[[modelo_final]], x)
coeftest(fit_full)

# comparar con los coeficientes del entrenamiento
rbind(entrenamiento = coef(fits[[modelo_final]]),
      completa      = coef(fit_full))
drift_pct(fit_full)



fc_2026 <- pronosticar(fit_full, h = 6)

tabla_2026 <- data.frame(mes  = seq(as.Date("2026-01-01"), by = "month", length.out = 6),
                         pred = as.numeric(fc_2026$mean),
                         lo80 = as.numeric(fc_2026$lower[, 1]), hi80 = as.numeric(fc_2026$upper[, 1]),
                         lo95 = as.numeric(fc_2026$lower[, 2]), hi95 = as.numeric(fc_2026$upper[, 2]))
tabla_2026 %>% mutate(across(pred:hi95, ~ round(.x, 1)))

mp26 <- read.csv2("mp25(2026).csv")
names(mp26) <- c("fecha", "hora", "validados", "preliminares", "no_validados", "X")
mp26$X <- NULL
mp26$dia <- ymd(sprintf("%06d", mp26$fecha))

mp26$valor  <- coalesce(mp26$validados, mp26$preliminares, mp26$no_validados)
mp26$origen <- case_when(!is.na(mp26$validados)    ~ "validado",
                         !is.na(mp26$preliminares) ~ "preliminar",
                         !is.na(mp26$no_validados) ~ "no validado",
                         TRUE                      ~ "sin dato")
table(mp26$origen)

sosp26 <- mp26$origen == "no validado" & mp26$valor < minimo_validado
sum(sosp26, na.rm = TRUE)
mp26$valor[sosp26] <- NA

mensual26 <- mp26 %>%
  group_by(mes = floor_date(dia, "month")) %>%
  summarise(dias_mes  = days_in_month(first(dia)),
            n_validos = sum(!is.na(valor)),
            mp25_mes  = if_else(n_validos / dias_mes >= umbral,
                                mean(valor, na.rm = TRUE), NA_real_),
            .groups = "drop")
mensual26


h26   <- nrow(mensual26)                                   # 11 meses con dato
fc_26 <- pronosticar(fit_full, h = h26)   # mismo origen: diciembre 2025

comp26 <- data.frame(mes  = mensual26$mes,
                     h    = 1:h26,
                     real = mensual26$mp25_mes,
                     pred = as.numeric(fc_26$mean),
                     lo80 = as.numeric(fc_26$lower[, 1]), hi80 = as.numeric(fc_26$upper[, 1]),
                     lo95 = as.numeric(fc_26$lower[, 2]), hi95 = as.numeric(fc_26$upper[, 2])) %>%
  mutate(error    = real - pred,
         dentro80 = real >= lo80 & real <= hi80,
         dentro95 = real >= lo95 & real <= hi95)

comp26 %>% mutate(across(real:error, ~ round(.x, 1)))

# resumen en el horizonte de la pregunta (enero a junio)
comp26 %>% filter(h <= 6, !is.na(real)) %>%
  summarise(RMSE  = sqrt(mean(error^2)),
            MAE   = mean(abs(error)),
            MAPE  = 100 * mean(abs(error) / real),
            cob80 = 100 * mean(dentro80),
            cob95 = 100 * mean(dentro95))


hist_df <- data.frame(mes = mensual$mes, valor = as.numeric(x)) %>%
  filter(mes >= as.Date("2023-01-01"))

g_2026 <- ggplot() +
  geom_ribbon(data = comp26, aes(x = mes, ymin = lo95, ymax = hi95), fill = "lightblue", alpha = 0.5) +
  geom_ribbon(data = comp26, aes(x = mes, ymin = lo80, ymax = hi80), fill = "steelblue", alpha = 0.4) +
  geom_line(data = hist_df, aes(x = mes, y = valor), colour = "black", linewidth = 0.6) +
  geom_line(data = comp26, aes(x = mes, y = pred), colour = "darkblue",
            linewidth = 0.8, linetype = "dashed") +
  geom_point(data = comp26, aes(x = mes, y = real), colour = "red", size = 2) +
  geom_vline(xintercept = as.Date("2026-06-15"), linetype = "dotted", colour = "grey40") +
  labs(title = paste("Pronóstico 2026 desde diciembre de 2025:", modelo_final),
       subtitle = "Negro: 2023-2025; segmentado: pronóstico; rojo: observado 2026 (preliminar); bandas: IP 80% y 95%",
       x = "Mes", y = TeX('$\\mu g/m^{3}$')) +
  theme_minimal()
g_2026
ggsave("img/pronostico-2026.png", g_2026, width = 8, height = 4.5, dpi = 300)



comp26_todos <- bind_rows(
  lapply(candidatos, function(nm) {
    fc <- pronosticar(ajustar(specs[[nm]], x), h = 6)
    data.frame(modelo = nm, real = mensual26$mp25_mes[1:6], pred = as.numeric(fc$mean))
  }),
  data.frame(modelo = "Ingenuo estacional", real = mensual26$mp25_mes[1:6],
             pred = as.numeric(snaive(x, h = 6)$mean))
)
comp26_todos %>% filter(!is.na(real)) %>% group_by(modelo) %>%
  summarise(RMSE = sqrt(mean((real - pred)^2)), MAE = mean(abs(real - pred)))


## Pronóstico primer semestre 2027 (usando los datos observados de 2026) ##

# serie extendida: ene-2000 a nov-2026 (2026 mayoritariamente preliminar)
stopifnot(!anyNA(mensual26$mp25_mes))
x_ext <- ts(c(x, mensual26$mp25_mes), start = c(2000, 1), frequency = 12)
length(x_ext)   # 323: último dato nov-2026

# mismo criterio que el origen móvil:
# reestimar = TRUE  -> se reestiman los coeficientes con 2000 a nov-2026
# reestimar = FALSE -> coeficientes de fit_full (2000-2025); 2026 solo actualiza el estado
if (reestimar) {
  fit_ext <- ajustar(specs[[modelo_final]], x_ext)
} else {
  fit_ext <- Arima(x_ext, model = fit_full)
}
rbind(entrenamiento = coef(fits[[modelo_final]]),
      hasta_2025    = coef(fit_full),
      hasta_nov2026 = coef(fit_ext))

# origen nov-2026: h = 1 es dic-2026, h = 2 a 7 es ene a may 2027
h27 <- 7
fc_2027 <- pronosticar(fit_ext, h = h27)

tabla_2027 <- data.frame(mes  = seq(as.Date("2026-12-01"), by = "month", length.out = h27),
                         h    = 1:h27,
                         pred = as.numeric(fc_2027$mean),
                         lo80 = as.numeric(fc_2027$lower[, 1]), hi80 = as.numeric(fc_2027$upper[, 1]),
                         lo95 = as.numeric(fc_2027$lower[, 2]), hi95 = as.numeric(fc_2027$upper[, 2]))
tabla_2027 %>% mutate(across(pred:hi95, ~ round(.x, 1)))

# gráfico: observado 2023 a nov-2026 y pronóstico dic-2026 a may-2027
obs_df <- data.frame(mes   = seq(as.Date("2000-01-01"), by = "month", length.out = length(x_ext)),
                     valor = as.numeric(x_ext)) %>%
  filter(mes >= as.Date("2023-01-01"))

g_2027 <- ggplot() +
  geom_ribbon(data = tabla_2027, aes(x = mes, ymin = lo95, ymax = hi95), fill = "lightblue", alpha = 0.5) +
  geom_ribbon(data = tabla_2027, aes(x = mes, ymin = lo80, ymax = hi80), fill = "steelblue", alpha = 0.4) +
  geom_line(data = obs_df, aes(x = mes, y = valor), colour = "black", linewidth = 0.6) +
  geom_point(data = filter(obs_df, mes >= as.Date("2026-01-01")), aes(x = mes, y = valor),
             colour = "red", size = 2) +
  geom_line(data = tabla_2027, aes(x = mes, y = pred), colour = "darkblue",
            linewidth = 0.8, linetype = "dashed") +
  geom_vline(xintercept = as.Date("2026-11-15"), linetype = "dotted", colour = "grey40") +
  labs(title = paste("Pronóstico dic-2026 a may-2027 desde noviembre de 2026:", modelo_final),
       subtitle = "Negro: observado (rojo: 2026, preliminar); segmentado: pronóstico; bandas: IP 80% y 95%",
       x = "Mes", y = TeX('$\\mu g/m^{3}$')) +
  theme_minimal()
g_2027
ggsave("img/pronostico-2027.png", g_2027, width = 8, height = 4.5, dpi = 300)


## Figura: cambio de la banda de predicción al incorporar los datos de 2026 ##

banda_df <- function(fc, inicio, panel) {
  data.frame(panel = panel,
             mes   = seq(inicio, by = "month", length.out = length(fc$mean)),
             h     = seq_along(fc$mean),
             pred  = as.numeric(fc$mean),
             lo80  = as.numeric(fc$lower[, 1]), hi80 = as.numeric(fc$upper[, 1]),
             lo95  = as.numeric(fc$lower[, 2]), hi95 = as.numeric(fc$upper[, 2]))
}

pA <- "A. Datos hasta diciembre de 2025 (origen dic-2025)"
pB <- "B. Datos hasta noviembre de 2026 (origen nov-2026)"

# A: fit_full (2000-2025), ene-2026 a may-2027 (h = 1 a 17)
a_df <- banda_df(pronosticar(fit_full, h = 17), as.Date("2026-01-01"), pA)

# B: fit_ext (2000 a nov-2026), dic-2026 a may-2027 (h = 1 a 6); se muestra desde ene-2027
b_df <- banda_df(pronosticar(fit_ext, h = 6), as.Date("2026-12-01"), pB) %>%
  filter(mes >= as.Date("2027-01-01"))

bandas <- bind_rows(a_df, b_df) %>% mutate(panel = factor(panel, levels = c(pA, pB)))

# observado desde 2024 (el mismo en ambos paneles); 2026 en rojo
obs <- data.frame(mes   = seq(as.Date("2000-01-01"), by = "month", length.out = length(x_ext)),
                  valor = as.numeric(x_ext)) %>%
  filter(mes >= as.Date("2024-01-01"))
obs <- bind_rows(mutate(obs, panel = pA), mutate(obs, panel = pB)) %>%
  mutate(panel = factor(panel, levels = c(pA, pB)))

# en el panel B, límites del IP 95% del panel A para ene-may 2027 (referencia)
ref_A <- a_df %>% filter(mes >= as.Date("2027-01-01")) %>%
  mutate(panel = factor(pB, levels = c(pA, pB)))

origenes_fig <- data.frame(panel = factor(c(pA, pB), levels = c(pA, pB)),
                           origen = as.Date(c("2025-12-15", "2026-11-15")))

g_bandas <- ggplot() +
  geom_ribbon(data = bandas, aes(x = mes, ymin = lo95, ymax = hi95), fill = "lightblue", alpha = 0.5) +
  geom_ribbon(data = bandas, aes(x = mes, ymin = lo80, ymax = hi80), fill = "steelblue", alpha = 0.4) +
  geom_line(data = bandas, aes(x = mes, y = pred), colour = "darkblue",
            linewidth = 0.8, linetype = "dashed") +
  geom_line(data = ref_A, aes(x = mes, y = lo95), colour = "grey30", linetype = "dotted", linewidth = 0.7) +
  geom_line(data = ref_A, aes(x = mes, y = hi95), colour = "grey30", linetype = "dotted", linewidth = 0.7) +
  # línea negra = datos usados por el modelo de cada panel (A: hasta dic-2025; B: hasta nov-2026)
  geom_line(data = filter(obs, panel == pB | mes < as.Date("2026-01-01")), aes(x = mes, y = valor),
            colour = "black", linewidth = 0.6) +
  geom_point(data = filter(obs, mes >= as.Date("2026-01-01")), aes(x = mes, y = valor),
             colour = "red", size = 1.8) +
  geom_vline(data = origenes_fig, aes(xintercept = origen), linetype = "dotted", colour = "grey40") +
  facet_wrap(~ panel, ncol = 1) +
  labs(title = paste("Bandas de predicción según los datos disponibles:", modelo_final),
       subtitle = paste("Negro: datos usados en cada panel; rojo: 2026 observado (preliminar); segmentado: pronóstico;",
                        "bandas: IP 80% y 95%; punteado gris en B: IP 95% del panel A"),
       x = "Mes", y = TeX('$\\mu g/m^{3}$')) +
  theme_minimal()
g_bandas
ggsave("img/bandas-2026-2027.png", g_bandas, width = 9, height = 7, dpi = 300)

# comparación numérica para ene-may 2027
# razón hi95/lo95: en log es exp(2 * 1.96 * sd), no depende del nivel del pronóstico
comp_bandas <- a_df %>% filter(mes >= as.Date("2027-01-01")) %>%
  select(mes, h_A = h, lo95_A = lo95, hi95_A = hi95) %>%
  left_join(b_df %>% select(mes, h_B = h, lo95_B = lo95, hi95_B = hi95), by = "mes") %>%
  mutate(ancho95_A = hi95_A - lo95_A,
         ancho95_B = hi95_B - lo95_B,
         razon_A   = hi95_A / lo95_A,
         razon_B   = hi95_B / lo95_B)
comp_bandas %>% mutate(across(lo95_A:razon_B, ~ round(.x, 2)))
