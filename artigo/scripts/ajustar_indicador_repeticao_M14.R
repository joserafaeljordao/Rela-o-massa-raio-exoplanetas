# Carregado pelo diagnóstico com --indicador; conserva o M14 arquivado.
base <- fit
k_base <- ncol(X)
p_original <- append(base$par, 0, after = k_base)
X <- cbind(X, repeticao = as.numeric(multi[g]))
k <- ncol(X)
j_tau <- k + 1L
lo <- c(rep(-Inf, k), -10, -10, rep(-10, 4), -30, -10)
hi <- c(rep(Inf, k), 1, 4, rep(10, 4), 30, log(1e5 - 2))
motor <- st_engine(gh(161))
stopifnot(abs(motor$fn(p_original) + base$logLik) < 1e-5)
inicios <- list(p_original, replace(p_original, k, -.1))
controle <- list(iter.max = 400, eval.max = 1300, rel.tol = 1e-11, x.tol = 1e-8)
ajustes <- lapply(inicios, nlminb, objective = motor$fn, gradient = motor$gr,
                  lower = lo, upper = hi, control = controle)
objetivos <- vapply(ajustes, function(a) a$objective, numeric(1))
otimo <- ajustes[[which.min(objetivos)]]
if (otimo$convergence != 0L) {
  bfgs <- optim(otimo$par, motor$fn, motor$gr, method = "BFGS",
                control = list(reltol = 1e-12, maxit = 300L))
  if (bfgs$convergence == 0L && bfgs$value <= otimo$objective + 1e-8) {
    otimo$par <- bfgs$par
    otimo$objective <- bfgs$value
    otimo$convergence <- 0L
  }
}
motor_preciso <- st_engine(gh(321))
erro_quad <- abs(motor_preciso$fn(otimo$par) - motor$fn(otimo$par))
grad <- max(abs(motor_preciso$gr(otimo$par)))
H <- optimHess(otimo$par, motor_preciso$fn, gr = motor_preciso$gr,
               control = list(ndeps = rep(5e-5, length(otimo$par))))
lambda_min <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
aceitou_ajuste <- otimo$convergence == 0L || grepl("false convergence", otimo$message, fixed = TRUE)
print(c(convergencia_indicador = otimo$convergence, gradiente_indicador = grad,
        amplitude_indicador = diff(range(objetivos)), erro_quadratura = erro_quad))
stopifnot(aceitou_ajuste, diff(range(objetivos)) < 1e-5,
          erro_quad < 1e-6, grad < .01, lambda_min > 0,
          min(otimo$par - lo, hi - otimo$par) > 1e-3)
fit <- list(par = otimo$par, covariance = solve(H), logLik = -motor_preciso$fn(otimo$par),
            k = length(otimo$par), q = ncol(Z), numero_nos_media = base$numero_nos_media)
delta <- fit$par[k]
ic <- delta + c(-1, 1) * qnorm(.975) * sqrt(fit$covariance[k, k])
trv <- 2 * (fit$logLik - base$logLik)
stopifnot(fit$k == base$k + 1L, trv >= 0)
resumo_ajuste <- data.frame(
  coeficiente = delta, IC95_inf = ic[1], IC95_sup = ic[2],
  razao_massas = 10^delta, razao_IC95_inf = 10^ic[1], razao_IC95_sup = 10^ic[2],
  logLik_M14 = base$logLik, logLik_indicador = fit$logLik, TRV_indicador = trv,
  p_TRV_indicador = pchisq(trv, 1, lower.tail = FALSE),
  delta_AIC = -trv + 2, delta_BIC = -trv + log(nrow(d)),
  codigo_convergencia = otimo$convergence, grad_max = grad, menor_autovalor_hessiana = lambda_min,
  erro_quadratura = erro_quad, amplitude_logLik_inicios = diff(range(objetivos))
)
write.csv(resumo_ajuste, file.path(destino, "comparacao_ajustes.csv"), row.names = FALSE)
saveRDS(fit, file.path(destino, "modelo_com_indicador.rds"))
print(resumo_ajuste)

# Resíduos quantílicos com a mesma ordem de Rosenblatt usada no artigo.
componentes <- st_components(fit$par, X, Z)
owen <- gl(64)
angulo <- atan(componentes$alpha)
sec2 <- 1 / cos((owen$z + 1) * angulo / 2)^2
cdf_skewt <- function(z) {
  valor <- pt(z, df = componentes$nu) - angulo / (2 * pi) *
    drop(exp(-componentes$nu / 2 * log1p(outer(z^2 / componentes$nu, sec2))) %*% owen$w)
  pmax(0, pmin(1, valor))
}
residuos <- function(ordem_nodes) {
  nos <- gl(ordem_nodes)
  u <- 12 * nos$z
  b <- componentes$tau * u
  prior <- log(12 * nos$w) + dnorm(u, log = TRUE)
  R <- numeric(nrow(d))
  for (ix in grupos) {
    lw <- prior
    for (i in ix[order(d$planet_name[ix])]) {
      z <- (d$log_massa[i] - componentes$eta[i] - b) / componentes$omega[i] + componentes$m
      w <- exp(lw - max(lw))
      p <- sum(w * cdf_skewt(z)) / sum(w)
      R[i] <- qnorm(pmax(1e-12, pmin(1 - 1e-12, p)))
      lw <- lw + dst_raw_log(z, componentes$alpha, componentes$nu) - log(componentes$omega[i])
    }
  }
  R
}
r_novo <- residuos(256)
stopifnot(max(abs(r_novo - residuos(512))) < 1e-5)
antigo <- read.csv("resultados_selecionados/tabelas/residuos_modelo_final.csv", fileEncoding = "UTF-8")
stopifnot(identical(antigo$planet_name, d$planet_name))
regioes <- list(todos = seq_len(nrow(d)), uma = which(!multi[g]),
                repetidas = which(multi[g]), pequenos = which(d$raio_terra < 1.5))
resumo_residuo <- function(r, modelo) {
  do.call(rbind, lapply(names(regioes), function(regiao) {
    x <- r[regioes[[regiao]]]
    data.frame(modelo = modelo, grupo = regiao, n = length(x), media = mean(x),
               mediana = median(x), dp = sd(x), extremos = sum(abs(x) > 3))
  }))
}
write.csv(rbind(resumo_residuo(antigo$residuo, "M14"),
                resumo_residuo(r_novo, "M14 + indicador")),
          file.path(destino, "resumo_residuos.csv"), row.names = FALSE)
