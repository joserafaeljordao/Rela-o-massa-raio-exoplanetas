# Diagnostico do intercepto aleatorio para o ajuste congelado M14.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "Portuguese_Brazil.utf8"))
root <- normalizePath("../insumos", winslash = "/")
origem <- file.path(root, "modelos_skewt_media_quatro_nos_R")
argumentos <- commandArgs(trailingOnly = TRUE)
stopifnot(length(argumentos) == 0L || identical(argumentos, "--indicador"))
com_indicador <- identical(argumentos, "--indicador")
destino <- file.path("resultados_selecionados",
                     if (com_indicador) "sensibilidade_indicador_repeticao" else "diagnostico_efeito_estrela")
dir.create(destino, recursive = TRUE, showWarnings = FALSE)
source(file.path(origem, "funcoes.R"), encoding = "UTF-8")
d <- read.csv(file.path(origem, "tabelas", "dados_utilizados.csv"), fileEncoding = "UTF-8")
fit <- readRDS(file.path(origem, "objetos_R", "modelo_final.rds"))
spec <- readRDS(file.path(origem, "objetos_R", "especificacao.rds"))
X <- cbind(1, unname(spec$media))
Z <- spec$Z
g <- match(d$host_name, unique(d$host_name))
grupos <- split(seq_len(nrow(d)), g)
n <- lengths(grupos)
multi <- n > 1L
stopifnot(nrow(d) == 953L, length(g) == 953L, length(n) == 859L,
          sum(multi) == 70L, sum(n[multi]) == 164L, length(fit$par) == 14L)
if (com_indicador) {
  source("scripts/ajustar_indicador_repeticao_M14.R", encoding = "UTF-8")
}
cc <- st_components(fit$par, X, Z)

# H0: tau = 0, com reestimação dos parâmetros restantes.
k_media <- ncol(X)
i_tau <- k_media + 1L
p0 <- fit$par[-i_tau]
nll0 <- function(p) {
  c0 <- st_components(append(p, -Inf, after = k_media), X, Z)
  -sum(dst_centered_log(d$log_massa, c0$eta, c0$s, c0$alpha, c0$nu))
}
lo <- c(rep(-Inf, k_media), -10, rep(-10, 4), -30, -10)
hi <- c(rep(Inf, k_media), 4, rep(10, 4), 30, log(1e5 - 2))
i_forma <- tail(seq_along(p0), 2L)
inicios <- list(p0, replace(p0, i_forma[1], 0.4), replace(p0, i_forma, c(-1, log(14))))
ajustes <- lapply(inicios, nlminb, objective = nll0, lower = lo, upper = hi,
                  control = list(iter.max = 600, eval.max = 2000, rel.tol = 1e-11))
objetivos <- vapply(ajustes, function(a) a$objective, numeric(1))
h0 <- ajustes[[which.min(objetivos)]]
if (h0$convergence != 0L) {
  bfgs <- optim(h0$par, nll0, method = "BFGS",
                control = list(reltol = 1e-12, ndeps = rep(1e-5, length(p0))))
  if (bfgs$convergence == 0L && bfgs$value <= h0$objective + 1e-8) {
    h0$par <- bfgs$par
    h0$objective <- bfgs$value
    h0$convergence <- 0L
  }
}
H0 <- optimHess(h0$par, nll0)
passos <- diag(1e-5 * pmax(1, abs(h0$par)))
grad <- vapply(seq_along(h0$par), function(j)
  (nll0(h0$par + passos[, j]) - nll0(h0$par - passos[, j])) / (2 * passos[j, j]),
  numeric(1))
aceitou_nulo <- h0$convergence == 0L || grepl("false convergence", h0$message, fixed = TRUE)
print(c(convergencia_nulo = h0$convergence, gradiente_nulo = max(abs(grad)),
        amplitude_nulo = diff(range(objetivos))))
stopifnot(aceitou_nulo, max(abs(grad)) < 0.01, diff(range(objetivos)) < 1e-4,
          min(eigen(H0, symmetric = TRUE, only.values = TRUE)$values) > 0,
          min(h0$par - lo, hi - h0$par) > 1e-3)
trv <- 2 * (fit$logLik + h0$objective)
stopifnot(trv > 0)
p_trv <- 0.5 * pchisq(trv, df = 1, lower.tail = FALSE)
tau_ic <- exp(fit$par[i_tau] + c(-1, 1) * qnorm(.975) * sqrt(fit$covariance[i_tau, i_tau]))

# Integra a distribuição de b_j condicionada aos planetas daquela estrela.
# Quadratura de Gauss-Legendre em +/- 12 desvios padrão da distribuição de b.
momentos <- function(y, nos) {
  u <- 12 * nos$z
  b <- cc$tau * u
  z <- (outer(y - cc$eta, b, "-")) / cc$omega + cc$m
  ld <- dst_raw_log(z, cc$alpha, cc$nu) - log(cc$omega)
  logw <- sweep(rowsum(ld, g, reorder = TRUE), 2, log(12 * nos$w) + dnorm(u, log = TRUE), "+")
  ll <- lse_rows(logw)
  w <- exp(logw - ll)
  eb <- drop(w %*% b)
  list(eb = eb, dp = sqrt(pmax(0, drop(w %*% b^2) - eb^2)), ll = ll)
}
obs <- momentos(d$log_massa, gl(256))
checagem <- momentos(d$log_massa, gl(512))
stopifnot(max(abs(obs$eb - checagem$eb)) < 1e-6,
          max(abs(obs$dp - checagem$dp)) < 1e-6,
          abs(sum(checagem$ll) - fit$logLik) < 1e-5)

# Quantis condicionais para os 70 sistemas com repetição, na escala de log-massa.
intervalos <- function(n_pontos) {
  lim <- seq(-12, 12, length.out = n_pontos)
  b <- lim * cc$tau
  t(vapply(grupos[multi], function(ix) {
    z <- outer(d$log_massa[ix] - cc$eta[ix], b, "-") / cc$omega[ix] + cc$m
    logdens <- colSums(dst_raw_log(z, cc$alpha, cc$nu)) + dnorm(lim, log = TRUE)
    dens <- exp(logdens - max(logdens))
    CDF <- c(0, cumsum((head(dens, -1L) + tail(dens, -1L)) / 2))
    approx(CDF / tail(CDF, 1L), b, xout = c(.025, .975), ties = "ordered")$y
  }, numeric(2)))
}
ints <- intervalos(4001L)
stopifnot(max(abs(ints - intervalos(8001L))) < 1e-5)
efeitos <- data.frame(estrela = unique(d$host_name), n = n, media_condicional = obs$eb,
                      dp_condicional = obs$dp, ICcond_inf = NA_real_, ICcond_sup = NA_real_)
efeitos[multi, c("ICcond_inf", "ICcond_sup")] <- ints

# Dependência na log-massa depois de remover a curva fixa.
# Uma média por estrela, incluindo todos os pares daquela estrela.
dp_y <- sqrt(cc$tau^2 + cc$s^2)
dependencia <- function(y) {
  r <- (y - cc$eta) / dp_y
  media <- vapply(grupos[multi], function(ix) {
    z <- r[ix]
    (sum(z)^2 - sum(z^2)) / (length(z) * (length(z) - 1))
  }, numeric(1))
  mean(media)
}
stat_dep <- dependencia(d$log_massa)
rho_pair <- vapply(grupos[multi], function(ix) {
  v <- 1 / dp_y[ix]
  cc$tau^2 * (sum(v)^2 - sum(v^2)) / (length(v) * (length(v) - 1))
}, numeric(1))

# Réplicas do modelo avaliado com raios, agrupamentos e parâmetros fixos.
# A primeira parte calibra a referência, a segunda avalia a discrepância.
set.seed(14071)
Rref <- 199L
Rtest <- 399L
nsim <- Rref + Rtest
nos <- gl(128)
stopifnot(max(abs(momentos(d$log_massa, nos)$eb - obs$eb)) < 1e-5)
delta <- cc$alpha / sqrt(1 + cc$alpha^2)
sort_all <- matrix(NA_real_, length(n), nsim)
sort_multi <- matrix(NA_real_, sum(multi), nsim)
dep_sim <- numeric(nsim)
for (i in seq_len(nsim)) {
  raw <- (delta * abs(rnorm(nrow(d))) + sqrt(1 - delta^2) * rnorm(nrow(d))) /
    sqrt(rchisq(nrow(d), cc$nu) / cc$nu)
  y <- cc$eta + rnorm(length(n), sd = cc$tau)[g] + cc$omega * (raw - cc$m)
  eb <- momentos(y, nos)$eb
  sort_all[, i] <- sort(eb)
  sort_multi[, i] <- sort(eb[multi])
  dep_sim[i] <- dependencia(y)
  if (i %% 100L == 0L) { cat("Simulações:", i, "\n"); flush.console() }
}
comparar <- function(mat, observado, grupo, centrar = FALSE) {
  if (centrar) {
    mat <- sweep(mat, 2, colMeans(mat), "-")
    observado <- observado - mean(observado)
  }
  ref <- mat[, seq_len(Rref), drop = FALSE]
  teste <- mat[, Rref + seq_len(Rtest), drop = FALSE]
  centro <- rowMeans(ref)
  dp <- apply(ref, 1, sd)
  lim <- apply(ref, 1, quantile, probs = c(.025, .975))
  valores <- sort(observado)
  discrepancia <- function(v) mean(((v - centro) / dp)^2)
  Tobs <- discrepancia(valores)
  p <- (1 + sum(apply(teste, 2, discrepancia) >= Tobs)) / (Rtest + 1)
  list(p = p, Tobs = Tobs,
       grafico = data.frame(grupo = grupo, esperado = centro, observado = valores,
                            inf = lim[1, ], sup = lim[2, ]))
}
qa <- comparar(sort_all, obs$eb, "todas")
qm <- comparar(sort_multi, obs$eb[multi], "repetidas")
qm_centrado <- comparar(sort_multi, obs$eb[multi], "repetidas", centrar = TRUE)
media_multi <- mean(obs$eb[multi])
medias_sim <- colMeans(sort_multi)[Rref + seq_len(Rtest)]
p_media <- min(1, 2 * min((1 + sum(medias_sim >= media_multi)) / (Rtest + 1),
                          (1 + sum(medias_sim <= media_multi)) / (Rtest + 1)))
media_lim <- unname(quantile(colMeans(sort_multi)[seq_len(Rref)], c(.025, .975)))
dep_teste <- dep_sim[Rref + seq_len(Rtest)]
pdep <- min(1, 2 * min((1 + sum(dep_teste >= stat_dep)) / (Rtest + 1),
                      (1 + sum(dep_teste <= stat_dep)) / (Rtest + 1)))
dep_lim <- unname(quantile(dep_sim[seq_len(Rref)], c(.025, .975)))

curva <- read.csv(file.path(origem, "tabelas", "interpretacao_curvas_IC95.csv"))
stopifnot("DP_residual_log" %in% names(curva))
if (com_indicador) {
  ds <- spec$dispersao
  Lg <- cbind(1, curva$log_raio - ds$media$centro_variancia)
  Bg <- unname(splines::ns(curva$log_raio, knots = attr(ds$media$base, "knots"),
                           Boundary.knots = attr(ds$media$base, "Boundary.knots"),
                           intercept = attr(ds$media$base, "intercept")))
  Zg <- cbind(Lg, (Bg - Lg %*% ds$A) %*% ds$C)
  curva$DP_residual_log <- drop(exp(Zg %*% fit$par[i_tau + seq_len(ncol(Z))]))
}
rho <- data.frame(raio_terra = curva$raio_terra,
                  correlacao = cc$tau^2 / (cc$tau^2 + curva$DP_residual_log^2))
resumo <- data.frame(tau = cc$tau, tau_inf = tau_ic[1], tau_sup = tau_ic[2],
                     logLik_modelo = fit$logLik, logLik_sem_estrela = -h0$objective,
                     TRV = trv, p_TRV_fronteira = p_trv, p_QQ_todas = qa$p,
                     p_QQ_repetidas = qm$p, p_QQ_repetidas_centrado = qm_centrado$p,
                     media_efeitos_repetidas = media_multi, media_repetidas_sim_inf = media_lim[1],
                     media_repetidas_sim_sup = media_lim[2], p_media_repetidas = p_media,
                     estatistica_dependencia = stat_dep,
                     dependencia_esperada = mean(rho_pair), dependencia_inf = dep_lim[1],
                     dependencia_sup = dep_lim[2], p_dependencia = pdep,
                     mediana_dp_uma = median(obs$dp[!multi]), mediana_dp_repetidas = median(obs$dp[multi]),
                     ajuste_nulo_codigo = h0$convergence, ajuste_nulo_max_grad = max(abs(grad)),
                     ajuste_nulo_hess_min = min(eigen(H0, symmetric = TRUE, only.values = TRUE)$values),
                     ajuste_nulo_amplitude_logLik = diff(range(objetivos)), simulacoes = nsim)
if (!com_indicador) names(resumo)[names(resumo) == "logLik_modelo"] <- "logLik_M14"
write.csv(efeitos, file.path(destino, "efeitos_condicionais.csv"), row.names = FALSE)
write.csv(rbind(qa$grafico, qm$grafico), file.path(destino, "qq_simulado.csv"), row.names = FALSE)
write.csv(rho, file.path(destino, "correlacao_mesmo_raio.csv"), row.names = FALSE)
write.csv(resumo, file.path(destino, "resumo_testes.csv"), row.names = FALSE)
print(resumo)
