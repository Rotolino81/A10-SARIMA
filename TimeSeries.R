#################### Tiem Series Project ####################

rm(list=ls())
cat('\014')
graphics.off()



#################### Caricamento Librerie ####################

#install.packages('fpp2')
#install.packages('forecast')
library(fpp2)
library(forecast)
library(astsa)





#################### Elaborazione dati #################### 

#Caricamento dati
data("a10")
summary(a10)
split<-floor(length(a10)*0.8) #Train-Test split value

#Vectorize & Split
a<-c(t(a10))
time<-seq(1991.500, 2008.417, by=1/12)

a_tr<-a[1:split]
a_te<-a[(split+1):length(a)]
t_tr<-time[1:split]
t_te<-time[(split+1):length(a)]

jpeg("Series.jpg", width = 1200, height = 900, quality = 90)
plot(time, a10, type='n')
title('Time Series')
lines(time, a)
lines(time[(split+1):length(a)], a[(split+1):length(a)], col=2)
dev.off()



#Decomposition

jpeg("STLDecomposition.jpg", width = 1200, height = 900, quality = 90)
plot(stl(ts(a10[1:split], start=c(1991, 7), frequency = 12), s.window='periodic'))
title('Scomposizione STL')
dev.off()


#################### Approx del Trend #################### 

#DeTrend Lineare
reg_lin<-lm(a_tr~t_tr) #linear model-regressione
res_lin=reg_lin$residuals #deTrend
plot(t_tr, a_tr, type="l")
title('Linear Regression')
lines(time, reg_lin$coeff[1]+reg_lin$coeff[2]*time, col=2)

jpeg("deTrend.jpg", width = 1200, height = 900, quality = 90)
plot(t_tr, res_lin, type="l")
title('DeTrend Lineare')
dev.off()



#DeTrend Quadratico
reg_quad<-lm(a_tr~t_tr+I(t_tr^2))
res_quad<-reg_quad$residuals
plot(t_tr, a_tr, type="l")
title('Quadratic Regression')
lines(time, reg_quad$coefficients[1]+reg_quad$coefficients[2]*time+reg_quad$coefficients[3]*time^2, col=2)
plot(t_tr, res_quad, type="l")
title('Residuals Quadratic DeTrend')

#Trasformazione Logaritmica->Stabilizza la Varianza
a_log<-log(a_tr)

jpeg("Log-Train.jpg", width = 1200, height = 900, quality = 90)
plot(t_tr, a_log, type='l')
dev.off()

#DeTrend Lineare con dati Trasformati
reg_log1<-lm(a_log~t_tr)
res_log1<-reg_log1$residuals

jpeg("Log-Regression.jpg", width = 1200, height = 900, quality = 90)
plot(t_tr,a_log, type="l")
title('Log-Lineare Regression')
lines(time, reg_log1$coefficients[1]+reg_log1$coefficients[2]*time, col=2)
dev.off()

jpeg("Log-Residuals.jpg", width = 1200, height = 900, quality = 90)
plot(res_log1, type="l")
title('Residuals Log-Linear DeTrend')
dev.off()

#distribuzione dei residui normalizzati rispetto a una gaussiana
residui_std_log1<-res_log1/sd(res_log1)
curve(dnorm, -3, +3)
title('Residual Distr vs Normal Distr')
lines(density(residui_std_log1), col=2)
#

#DeTrend Quadratica con dati Trasformati
reg_log2<-lm(a_log~t_tr+I(t_tr^2))
res_log2<-reg_log2$residuals
plot(t_tr,a_log, type="l")
title('Log-Quadratic Regression')
lines(time, reg_log2$coefficients[1]+reg_log2$coefficients[2]*time+reg_log2$coefficients[3]*time^2, col=2)
plot(res_log2, type="l")
title('Residuals Log-Quadratic DeTrend')

cat('Varianze:', 
    '\n   res_lin-', var(res_lin),
    '\n   res_quad-', var(res_quad),
    '\n   res_log1-', var(res_log1),  
    '\n   res_log2-', var(res_log1))

jpeg("Log-STLDecomposition.jpg", width = 1200, height = 900, quality = 90)
plot(stl(ts(log(a10[1:split]), start=c(1991, 7), frequency = 12), s.window='periodic'))
title('Scomposizione STL')
dev.off()



#################### Stationarity ####################

jpeg("ACF.jpg", width = 1200, height = 900, quality = 90)
acf(res_log1)
dev.off()

jpeg("PACF.jpg", width = 1200, height = 900, quality = 90)
pacf(res_log1)
dev.off()

#Osservo 
#in acf ho una periodicita ogni 6/12 mesi di lag 2->suggerisce un MA2
#in pacf ho una periodicita di un solo lag cje si ripete una sola volta ->suggerisce un AR1



#################### Models & Forecasts ####################

y<-res_log1
s<-12

########## Model MA 1 ##########
p<-0
d<-0
q<-1
P<-0
D<-0
Q<-1
model_MA1<-sarima(y, p, d, q, P, D, Q, s, details=T)
acf(residuals(model_MA1$fit), lag.max=24)
pacf(residuals(model_MA1$fit), lag.max=24)

fit_ma1<-y-residuals(model_MA1$fit)
plot(y, type="l")
title('Residuals Model MA 1')
lines(fit_ma1, col=2, lwd=2)
residui_std_ma1<-model_MA1$fit$residuals/sd(model_MA1$fit$residuals)
curve(dnorm, -3, +3)
title('Residual Distr vs Normal Distr')
lines(density(residui_std_ma1), col=2)

forecast_ma1<-sarima.for(ts(res_log1, start=c(1991, 7), frequency=s), length(a10)-split, p, d, q, P, D, Q, S=s)

for_ma<-forecast_ma1$pred
low_ma<-for_ma-qnorm(0.05/2,0,1, lower.tail=F)*forecast_ma1$se
up_ma<-for_ma+qnorm(0.05/2,0,1, lower.tail=F)*forecast_ma1$se
plot(for_ma, ylim=c(-0.5,0.5))
title('Prediction MA 1')
lines(low_ma, col=2)
lines(up_ma, col=2)



########## Model AR 1 ##########
p<-1
d<-0
q<-0
P<-1
D<-0
Q<-0
model_AR1<-sarima(y, p, d, q, P, D, Q, s, details=T)
acf(residuals(model_AR1$fit), lag.max=25)
pacf(residuals(model_AR1$fit), lag.max=25)

fit_ar1<-y-residuals(model_AR1$fit)
plot(y, type="l")
title('Residuals Model AR 1')
lines(fit_ar1, col=2, lwd=2)
residui_std_ar1<-model_AR1$fit$residuals/sd(model_AR1$fit$residuals)
curve(dnorm, -3, +3)
title('Residual Distr vs Normal Distr')
lines(density(residui_std_ar1), col=2)

forecast_ar1<-sarima.for(ts(res_log1, start=c(1991, 7), frequency=s), length(a10)-split, p, d, q, P, D, Q, S=s)

for_ar<-forecast_ar1$pred
low_ar<-for_ar-qnorm(0.05/2,0,1, lower.tail=F)*forecast_ar1$se
up_ar<-for_ar+qnorm(0.05/2,0,1, lower.tail=F)*forecast_ar1$se
plot(for_ar, ylim=c(-0.5,0.5))
title('Prediction AR 1')
lines(low_ar, col=2)
lines(up_ar, col=2)

for_ar<-forecast_ar1$pred
low_ar<-for_ar-qnorm(0.05/2,0,1, lower.tail=F)*forecast_ar1$se
up_ar<-for_ar+qnorm(0.05/2,0,1, lower.tail=F)*forecast_ar1$se
plot(for_ar, ylim=c(-0.5,0.5))
title('Prediction ARMA(1,0,1)(1,0,1)')
lines(low_ar, col=2)
lines(up_ar, col=2)

trend_lin<-reg_log1$coefficients[1]+reg_log1$coefficients[2]*t_te
trend_quad<-reg_log2$coefficients[1]+reg_log2$coefficients[2]*t_te+reg_log2$coefficients[3]*t_te^2
forecast_lin<-exp(for_ar+trend_lin)
forecast_quad<-exp(for_ar+trend_quad)

low_lin<-exp(low_ar+trend_lin)
up_lin<-exp(up_ar+trend_lin)

low_q<-exp(low_ar+trend_quad)
up_q<-exp(up_ar+trend_quad)

plot(time, a10, type='l', xlim=range(time), ylim=range(a10), main='Forecast')
lines(t_te, forecast_lin, col=2, lwd=2)
lines(t_te, low_lin, col=4, lty=2, lwd=1)
lines(t_te, up_lin, col=4, lty=2, lwd=1)
legend('topleft', legend=c('Series', 'Forecast', 'Bounds'), col=c(1, 2, 4), lwd=2, lty=c(1,1,2))

mae<-mean(abs(a_te-forecast_lin))
mse<-mean((a_te-forecast_lin)^2)
mape<-mean(abs((a_te-forecast_lin)/a_te))
cat('MAE:', mae, '\nMSE:', mse, '\nMAPE:', mape, '\n')

mae<-mean(abs(a_te-forecast_quad))
mse<-mean((a_te-forecast_quad)^2)
mape<-mean(abs((a_te-forecast_quad)/a_te))
cat('MAE:', mae, '\nMSE:', mse, '\nMAPE:', mape, '\n')



########## Model ARMA(1,1)(1,1) ##########
p<-1
d<-0
q<-1
P<-1
D<-0
Q<-1
jpeg("ARMA.jpg", width = 1200, height = 900, quality = 90)
model_ARMA1<-sarima(y, p, d, q, P, D, Q, s, details=T)
dev.off()

jpeg("acfARMA.jpg", width = 1200, height = 900, quality = 90)
acf(residuals(model_ARMA1$fit))
dev.off()
jpeg("pacfARMA.jpg", width = 1200, height = 900, quality = 90)
pacf(residuals(model_ARMA1$fit))
dev.off()

fit_arma1<-y-residuals(model_ARMA1$fit)
jpeg("ResARMA.jpg", width = 1200, height = 900, quality = 90)
plot(y, type="l")
title('Residuals Model ARMA(1,0,1)(1,0,1)')
lines(fit_arma1, col=2, lwd=2)
dev.off()

residui_std_arma1<-model_ARMA1$fit$residuals/sd(model_ARMA1$fit$residuals)
jpeg("DistrResARMA.jpg", width = 1200, height = 900, quality = 90)
curve(dnorm, -3, +3)
title('Residual Distr vs Normal Distr')
lines(density(residui_std_arma1), col=2)
dev.off()

jpeg("forecast deTrendSeries.jpg", width = 1200, height = 900, quality = 90)
forecast_arma11<-sarima.for(ts(res_log1, start=c(1991, 7), frequency=s), length(a10)-split, p, d, q, P, D, Q, S=s)
dev.off()

for_arma<-forecast_arma11$pred
low_arma<-for_arma-qnorm(0.05/2,0,1, lower.tail=F)*forecast_arma11$se
up_arma<-for_arma+qnorm(0.05/2,0,1, lower.tail=F)*forecast_arma11$se
plot(for_arma, ylim=c(-0.5,0.5))
title('Prediction ARMA(1,0,1)(1,0,1)')
lines(low_arma, col=2)
lines(up_arma, col=2)

trend_lin<-reg_log1$coefficients[1]+reg_log1$coefficients[2]*t_te
trend_quad<-reg_log2$coefficients[1]+reg_log2$coefficients[2]*t_te+reg_log2$coefficients[3]*t_te^2
forecast_lin<-exp(for_arma+trend_lin)
forecast_quad<-exp(for_arma+trend_quad)

low_lin<-exp(low_arma+trend_lin)
up_lin<-exp(up_arma+trend_lin)
low_q<-exp(low_arma+trend_quad)
up_q<-exp(up_arma+trend_quad)

jpeg("ForecastARMA.jpg", width = 1200, height = 900, quality = 90)
plot(time, a10, type='l', xlim=range(time), ylim=range(a10), main='Forecast')
lines(t_te, forecast_lin, col=2, lwd=2)
lines(t_te, low_lin, col=4, lty=2, lwd=1)
lines(t_te, up_lin, col=4, lty=2, lwd=1)
dev.off()
#legend('topleft', legend=c('Series', 'Forecast', 'Bounds'), col=c(1, 2, 4), lwd=2, lty=c(1,1,2))

mae<-mean(abs(a_te-forecast_lin))
mse<-mean((a_te-forecast_lin)^2)
mape<-mean(abs((a_te-forecast_lin)/a_te))
cat('MAE:', mae, '\nMSE:', mse, '\nMAPE:', mape, '\n')

mae<-mean(abs(a_te-forecast_quad))
mse<-mean((a_te-forecast_quad)^2)
mape<-mean(abs((a_te-forecast_quad)/a_te))
cat('MAE:', mae, '\nMSE:', mse, '\nMAPE:', mape, '\n')



########## Model ARMA(2,1)(1,1)12 ##########
p<-2
d<-0
q<-1
P<-1
D<-0
Q<-1
jpeg("ARMA2.jpg", width = 1200, height = 900, quality = 90)
model_ARMA2<-sarima(y, p, d, q, P, D, Q, s, details=T)
dev.off()
jpeg("acfARMA2.jpg", width = 1200, height = 900, quality = 90)
acf(residuals(model_ARMA2$fit))
dev.off()
jpeg("pacfARMA2.jpg", width = 1200, height = 900, quality = 90)
pacf(residuals(model_ARMA2$fit))
dev.off()

fit_arma2<-y-residuals(model_ARMA2$fit)
jpeg("ResARMA2.jpg", width = 1200, height = 900, quality = 90)
plot(y, type='l')
title('Residuals Model ARMA(2,0,1)(1,0,1)')
lines(fit_arma2, col=2, lwd=2)
dev.off()
residui_std_arma2<-model_ARMA2$fit$residuals/sd(model_ARMA2$fit$residuals)

jpeg("DistrResARMA2.jpg", width = 1200, height = 900, quality = 90)
curve(dnorm, -3, +3)
title('Residual Distr vs Normal Distr')
lines(density(residui_std_arma2), col=2)
dev.off()

forecast_arma21<-sarima.for(ts(res_log1, start=c(1991, 7), frequency=s), length(a10)-split, p, d, q, P, D, Q, S=s)

for_arma2<-forecast_arma21$pred
low_arma2<-for_arma2-qnorm(0.05/2,0,1, lower.tail=F)*forecast_arma21$se
up_arma2<-for_arma2+qnorm(0.05/2,0,1, lower.tail=F)*forecast_arma21$se
plot(for_arma2, ylim=c(-0.5,0.5))
title('Residuals Forecasted ARMA(2,0,1)(1,0,1)')
lines(low_arma2, col=2)
lines(up_arma2, col=2)

trend_lin<-reg_log1$coefficients[1]+reg_log1$coefficients[2]*t_te
trend_quad<-reg_log2$coefficients[1]+reg_log2$coefficients[2]*t_te+reg_log2$coefficients[3]*t_te^2
forecast_lin<-exp(for_arma2+trend_lin)
forecast_quad<-exp(for_arma2+trend_quad)

low_lin<-exp(low_arma2+trend_lin)
up_lin<-exp(up_arma2+trend_lin)
low_q<-exp(low_arma2+trend_quad)
up_q<-exp(up_arma2+trend_quad)

jpeg("ForecastARMA2.jpg", width = 1200, height = 900, quality = 90)
plot(time, a10, type='l', xlim=range(time), ylim=range(a10), main='Forecast')
lines(t_te, forecast_lin, col=2, lwd=2)
lines(t_te, low_lin, col=4, lty=2, lwd=1)
lines(t_te, up_lin, col=4, lty=2, lwd=1)
dev.off()
#legend("topleft", legend=c("Series", "Forecast", "Bounds"), col=c(1, 2, 4), lwd=2, lty=c(1,1,2))


mae<-mean(abs(a_te-forecast_lin))
mse<-mean((a_te-forecast_lin)^2)
mape<-mean(abs((a_te-forecast_lin)/a_te))
cat('MAE:', mae, '\nMSE:', mse, '\nMAPE:', mape, '\n')

mae<-mean(abs(a_te-forecast_quad))
mse<-mean((a_te-forecast_quad)^2)
mape<-mean(abs((a_te-forecast_quad)/a_te))
cat('MAE:', mae, '\nMSE:', mse, '\nMAPE:', mape, '\n')




#nella funzione model mi viene grafiato: mi da info sulla significatività
Box.test(residuals(model_AR1$fit), lag=24, type="Ljung-Box")
Box.test(residuals(model_ARMA1$fit), lag=24, type="Ljung-Box")
Box.test(residuals(model_ARMA2$fit), lag=24, type="Ljung-Box")

