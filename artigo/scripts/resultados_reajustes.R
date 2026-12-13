# Entradas recalculadas para as tabelas, curvas e diagnósticos do artigo.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "Portuguese_Brazil.utf8"))
library(splines)
root <- normalizePath("../insumos", winslash = "/")
origem <- file.path(root, "modelos_skewt_media_quatro_nos_R")
td <- "resultados_selecionados/tabelas"
source(file.path(origem, "funcoes.R"), encoding = "UTF-8")
read_utf8 <- function(path) read.csv(path, fileEncoding = "UTF-8", check.names = FALSE)
wc <- function(x, name) write.csv(x, file.path(td, name), row.names = FALSE, fileEncoding = "UTF-8")
fmt <- function(x, n = 3) formatC(x, format = "f", digits = n, decimal.mark = ",")
d <- read_utf8(file.path(origem, "tabelas", "dados_utilizados.csv"))
groups <- split(seq_len(nrow(d)), d$host_name)

if (identical(commandArgs(trailingOnly = TRUE), "descritiva")) {
  correlations <- function(idx) with(d[idx, ], c(
    cor(massa_terra, raio_terra), cor(log_massa, log_raio),
    cor(massa_terra, raio_terra, method = "spearman")))
  set.seed(14004)
  sims <- replicate(1000, correlations(unlist(sample(groups, replace = TRUE), use.names = FALSE)))
  limits <- apply(sims, 1, quantile, probs = c(.025, .975))
  values <- correlations(seq_len(nrow(d)))
  tab <- data.frame("Método" = c("Pearson original", "Pearson log10", "Spearman"),
    n = nrow(d), Coeficiente = fmt(values),
    "IC 95%" = paste(fmt(limits[1, ]), fmt(limits[2, ]), sep = "–"), check.names = FALSE)
  wc(tab, "T04_apresentacao.csv")
  systems <- do.call(rbind, lapply(groups, function(idx) with(d[idx, ], data.frame(
    host_name = host_name[1], n_planetas = length(idx),
    massa_min = min(massa_terra), massa_max = max(massa_terra), massa_mediana = median(massa_terra),
    raio_min = min(raio_terra), raio_max = max(raio_terra), raio_mediana = median(raio_terra),
    sd_log_massa = sd(log_massa), sd_log_raio = sd(log_raio),
    media_log_massa = mean(log_massa), media_log_raio = mean(log_raio),
    razao_raio_max_min = max(raio_terra) / min(raio_terra),
    razao_massa_max_min = max(massa_terra) / min(massa_terra)))))
  write.csv(systems, file.path(root, "descritiva_PlanetS", "tabelas", "variacao_por_estrela.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
  multi <- systems[systems$n_planetas > 1, ]
  df <- multi$n_planetas - 1
  var <- colSums(multi[c("sd_log_raio", "sd_log_massa")]^2 * df) / sum(df)
  wc(data.frame("Variável" = c("log₁₀(raio)", "log₁₀(massa)"), GL = sum(df),
    "Variância intrassistema agrupada" = fmt(var, 4),
    "DP intrassistema agrupado" = fmt(sqrt(var), 4), check.names = FALSE), "T06_apresentacao.csv")
  quit(save = "no")
}

spec <- readRDS(file.path(origem, "objetos_R", "especificacao.rds"))
fit <- readRDS(file.path(origem, "objetos_R", "modelo_final.rds"))
fit3 <- readRDS("resultados_selecionados/reajustes/M13.rds")
X <- cbind(1, unname(spec$media)); Z <- spec$Z
cc <- st_components(fit$par, X, Z)
owen <- gl(64)
cdf_raw <- function(z, c) {
  a <- atan(c$alpha)
  sec2 <- 1 / cos((owen$z + 1) * a / 2)^2
  val <- pt(z, df = c$nu) - a / (2*pi) *
    drop(exp(-c$nu / 2 * log1p(outer(z^2 / c$nu, sec2))) %*% owen$w)
  pmax(0, pmin(1, val))
}
pit <- function(n, c) {
  nodes <- gl(n)
  u <- 12 * nodes$z; b <- c$tau * u
  prior <- log(12 * nodes$w) + dnorm(u, log = TRUE)
  result <- numeric(nrow(d))
  for (idx in groups) {
    lw <- prior
    for (i in idx[order(d$planet_name[idx])]) {
      w <- exp(lw - max(lw))
      z <- (d$log_massa[i] - c$eta[i] - b) / c$omega[i] + c$m
      result[i] <- sum(w * cdf_raw(z, c)) / sum(w)
      lw <- lw + dst_raw_log(z, c$alpha, c$nu) - log(c$omega[i])
    }
  }
  result
}
validated_residual <- function(c) {
  u <- pit(512, c)
  stopifnot(max(abs(u - pit(256, c))) < 1e-6, all(u > 0), all(u < 1))
  qnorm(u)
}
d$residuo_quantil_3nos <- validated_residual(
  st_components(fit3$par, cbind(1, unname(spec$dispersao$media$base)), Z))
d$residuo_quantil_4nos <- validated_residual(cc)
d$media_log <- cc$eta
d$DP_residual_log <- cc$s
d$residuo <- d$residuo_quantil_4nos
d$estrela_multiplanetaria <- d$n_planetas_estrela > 1
wc(d, "residuos_modelo_final.csv")
n <- nrow(d)
r <- d$residuo
z <- (r - mean(r)) / sd(r)
wc(data.frame(n = n, media = mean(r), mediana = median(r), dp = sd(r),
  assimetria = n * sum(z^3) / ((n - 1) * (n - 2)),
  excesso_curtose = n * (n + 1) * sum(z^4) / ((n - 1) * (n - 2) * (n - 3)) -
    3 * (n - 1)^2 / ((n - 2) * (n - 3)),
  menor = min(r), maior = max(r), n_absoluto_maior3 = sum(abs(r) > 3)), "diagnosticos_resumo.csv")
i <- seq_len(nrow(d))
wc(data.frame(teorico = qnorm(ppoints(nrow(d))), observado = sort(d$residuo),
  inferior = qnorm(qbeta(.025, i, nrow(d) + 1 - i)),
  superior = qnorm(qbeta(.975, i, nrow(d) + 1 - i))), "QQ_modelo_final.csv")
bands <- cut(d$log_raio, quantile(d$log_raio, seq(0, 1, by = 1/8)), include.lowest = TRUE)
byband <- split(seq_len(nrow(d)), bands)
wc(do.call(rbind, lapply(names(byband), function(label) {
  idx <- byband[[label]]; z <- d$residuo[idx]
  data.frame(faixa = label, n = length(idx), log_raio_mediano = median(d$log_raio[idx]),
             mediana = median(z), media = mean(z), dp = sd(z), q25 = quantile(z, .25), q75 = quantile(z, .75))
})), "residuos_faixas_final.csv")

curves <- read_utf8(file.path(origem, "tabelas", "interpretacao_curvas_IC95.csv"))
xx <- curves$log_raio
Xg <- cbind(1, unname(predict(spec$media, xx)))
Bg <- unname(predict(spec$dispersao$media$base, xx))
Lg <- cbind(1, xx - spec$dispersao$media$centro_variancia)
Zg <- cbind(Lg, (Bg - Lg %*% spec$dispersao$A) %*% spec$dispersao$C)
cg <- st_components(fit$par, Xg, Zg)
nodes <- gh(321)
for (p in c(.025, .25, .75, .975)) {
  key <- sub("^0\\.", "q", format(p))
  values <- vapply(seq_along(xx), function(i) {
    width <- 30 * sqrt(cg$s[i]^2 + cg$tau^2)
    fun <- function(v) sum(nodes$w * cdf_raw(
      (v - cg$eta[i] - cg$tau * nodes$z) / cg$omega[i] + cg$m, cg)) - p
    uniroot(fun, cg$eta[i] + c(-width, width), tol = 1e-11)$root
  }, numeric(1))
  curves[[paste0(key, "_log")]] <- values
  curves[[paste0(key, "_massa")]] <- 10^values
}
wc(curves, "curvas_resultados_modelo_final.csv")
se <- sqrt(diag(fit$covariance))
terms <- c("intercepto_media", paste0("ns_media", 1:5), "log_tau",
           paste0("log_DP_", colnames(spec$Z)), "alpha", "log_nu_menos2")
wc(data.frame(termo = terms, estimativa = fit$par, erro_padrao = se,
  inferior = fit$par - qnorm(.975) * se, superior = fit$par + qnorm(.975) * se),
  "coeficientes_modelo_final.csv")
