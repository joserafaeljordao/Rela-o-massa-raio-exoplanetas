# Sensibilidade das curvas ao indicador, usando os dois ajustes arquivados.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "Portuguese_Brazil.utf8"))
library(splines)
root <- normalizePath("../insumos", winslash = "/")
origem <- file.path(root, "modelos_skewt_media_quatro_nos_R")
dest <- "resultados_selecionados/sensibilidade_indicador_repeticao"
tab <- "resultados_selecionados/tabelas"
source(file.path(origem, "funcoes.R"), encoding = "UTF-8")
m14 <- readRDS(file.path(origem, "objetos_R", "modelo_final.rds"))
fit <- readRDS(file.path(dest, "modelo_com_indicador.rds"))
spec <- readRDS(file.path(origem, "objetos_R", "especificacao.rds"))
d <- read.csv(file.path(tab, "residuos_modelo_final.csv"), fileEncoding = "UTF-8")
original <- read.csv(file.path(tab, "curvas_quantis_marginais_M14.csv"))
original_F <- read.csv(file.path(tab, "curvas_IC95_razao_quantis_M14.csv"))
anterior <- read.csv(file.path(tab, "contrastes_razao_quantis_M14.csv"))
hosts <- d[!duplicated(d$host_name), ]
pesos <- c(uma = 0, repetidas = 1, padronizada = mean(hosts$n_planetas_estrela > 1))
stopifnot(nrow(hosts) == 859L, sum(hosts$n_planetas_estrela > 1) == 70L,
          nrow(d) == 953L, fit$k == 15L, m14$k == 14L,
          min(eigen(fit$covariance, symmetric = TRUE, only.values = TRUE)$values) > 0)
raios <- sort(unique(c(original$raio_terra, 1, 2, 5, 6, 10, 12, 15)))
# Preserva os raios exatos das comparações, evitando quase duplicatas da grade.
selecionados <- c(1, 2, 5, 6, 10, 12, 15)
raios <- sort(c(raios[!vapply(raios, function(r) any(abs(log10(r / selecionados)) < 1e-10),
                            logical(1))], selecionados))
x <- log10(raios)
X <- cbind(1, unname(predict(spec$media, x)))
ds <- spec$dispersao
L <- cbind(1, x - ds$media$centro_variancia)
B <- unname(predict(ds$media$base, x))
Z <- cbind(L, (B - L %*% ds$A) %*% ds$C)
nd <- gh(161)
nd2 <- gh(321)
ow <- gl(64)
prob <- c(.1, .5, .9)
theta <- (ow$z + 1) / 2
cdf_componente <- function(y, t, nos) {
  nu <- 2 + exp(t[4])
  a <- t[3]
  mom <- st_moments(a, nu)
  omega <- exp(t[1]) / sqrt(mom$v)
  z <- (y - exp(t[2]) * nos$z) / omega + mom$m
  ang <- atan(a)
  raw <- pt(z, df = nu) - ang / (2 * pi) *
    drop(exp(-nu / 2 * log1p(outer(z^2 / nu, 1 / cos(theta * ang)^2))) %*% ow$w)
  sum(nos$w * pmax(0, pmin(1, raw)))
}
dens_componente <- function(y, t) {
  sum(nd$w * exp(dst_centered_log(y, exp(t[2]) * nd$z, exp(t[1]), t[3], 2 + exp(t[4]))))
}
mistura <- function(y, t, peso, nos = nd) {
  (1 - peso) * cdf_componente(y, t, nos) + peso * cdf_componente(y - t[5], t, nos)
}
resolver <- function(p, t, peso, nos = nd) {
  faixa <- abs(t[5]) + 30 * sqrt(exp(2 * t[1]) + exp(2 * t[2]))
  uniroot(function(y) mistura(y, t, peso, nos) - p,
          c(-faixa, faixa), tol = 1e-11)$root
}
cdf_adaptativa <- function(y, t, peso) {
  nu <- 2 + exp(t[4])
  m <- st_moments(t[3], nu)
  omega <- exp(t[1]) / sqrt(m$v)
  integrando <- function(u) {
    z <- y - omega * (u - m$m)
    exp(dst_raw_log(u, t[3], nu)) *
      ((1 - peso) * pnorm(z / exp(t[2])) + peso * pnorm((z - t[5]) / exp(t[2])))
  }
  integrate(integrando, -Inf, Inf, abs.tol = 2e-10, rel.tol = 2e-10,
            subdivisions = 2000L)$value
}
calcular <- function(modelo, peso) {
  tem_ind <- length(modelo$par) == 15L
  k <- if (tem_ind) 7L else 6L
  j_tau <- k + 1L
  p <- modelo$par
  XM <- if (tem_ind) cbind(X, 0) else X
  cc <- st_components(p, XM, Z)
  matrizes <- array(0, c(length(raios), length(p), 3L))
  valores <- matrix(NA_real_, length(raios), 3L)
  erro <- ajuste_passo <- reinversao <- 0
  for (i in seq_along(raios)) {
    t <- c(log(cc$s[i]), log(cc$tau), cc$alpha, log(cc$nu - 2),
           if (tem_ind) p[7] else 0)
    for (j in seq_along(prob)) {
      q <- resolver(prob[j], t, peso)
      erro <- max(erro, abs(mistura(q, t, peso, nd2) - prob[j]))
      dens <- (1 - peso) * dens_componente(q, t) + peso * dens_componente(q - t[5], t)
      grad <- function(passo) vapply(seq_along(t), function(a) {
        h <- passo * max(1, abs(t[a]))
        hi <- lo <- t
        hi[a] <- hi[a] + h; lo[a] <- lo[a] - h
        -(mistura(q, hi, peso) - mistura(q, lo, peso)) / (2 * h * dens)
      }, numeric(1))
      gg <- grad(1e-4)
      gg2 <- grad(5e-5)
      ajuste_passo <- max(ajuste_passo, abs(gg - gg2) / (1 + abs(gg2)))
      if (raios[i] %in% c(1, 6, 12, 15)) {
        erro <- max(erro, abs(cdf_adaptativa(q, t, peso) - prob[j]))
        numerico <- vapply(seq_along(t), function(a) {
          h <- 2e-5 * max(1, abs(t[a]))
          hi <- lo <- t
          hi[a] <- hi[a] + h; lo[a] <- lo[a] - h
          (resolver(prob[j], hi, peso, nd2) - resolver(prob[j], lo, peso, nd2)) / (2 * h)
        }, numeric(1))
        reinversao <- max(reinversao, abs(gg - numerico) / (1 + abs(numerico)))
      }
      valores[i, j] <- cc$eta[i] + q
      matrizes[i, , j] <- c(X[i, ], if (tem_ind) gg[5], gg[2], gg[1] * Z[i, ], gg[3:4])
    }
  }
  stopifnot(erro < 1e-7, ajuste_passo < 1e-5, reinversao < 1e-5,
            all(valores[, 1] < valores[, 2]), all(valores[, 2] < valores[, 3]))
  delta <- valores[, 3] - valores[, 1]
  Jf <- matrizes[, , 3] - matrizes[, , 1]
  cov_f <- Jf %*% modelo$covariance %*% t(Jf)
  se_f <- sqrt(diag(cov_f))
  Jm <- matrizes[, , 2]
  cov_m <- Jm %*% modelo$covariance %*% t(Jm)
  se_m <- sqrt(diag(cov_m))
  z <- qnorm(.975)
  curva <- data.frame(raio_terra = raios, mediana = 10^valores[, 2],
                      mediana_inf = 10^(valores[, 2] - z * se_m),
                      mediana_sup = 10^(valores[, 2] + z * se_m),
                      q10 = 10^valores[, 1], q90 = 10^valores[, 3], F = 10^delta,
                      F_inf = 10^(delta - z * se_f), F_sup = 10^(delta + z * se_f))
  contraste <- function(de, para, valores_log, cov) {
    a <- match(de, raios); b <- match(para, raios)
    dif <- valores_log[b] - valores_log[a]
    se <- sqrt(cov[a, a] + cov[b, b] - 2 * cov[a, b])
    data.frame(de = de, para = para, razao = 10^dif, IC95_inf = 10^(dif - z * se),
               IC95_sup = 10^(dif + z * se), p = 2 * pnorm(-abs(dif / se)))
  }
  cf <- lapply(seq_len(nrow(anterior)), function(i)
    contraste(anterior$raio_inicial[i], anterior$raio_final[i], delta, cov_f))
  cf <- do.call(rbind, cf); cf$p_Holm <- p.adjust(cf$p, method = "holm")
  cm <- rbind(contraste(1, 2, valores[, 2], cov_m), contraste(5, 10, valores[, 2], cov_m))
  list(curva = curva, dispersao = cf, mediana = cm,
       validacao = data.frame(erro_CDF = erro, erro_passo = ajuste_passo,
                              erro_reinversao = reinversao))
}
resultados <- list(M14 = calcular(m14, 0))
for (nome in names(pesos)) resultados[[nome]] <- calcular(fit, pesos[nome])
base <- resultados$M14
ii <- vapply(original$raio_terra, function(r) which.min(abs(log10(r / raios))), integer(1))
jj <- vapply(original_F$raio_terra, function(r) which.min(abs(log10(r / raios))), integer(1))
stopifnot(max(abs(log10(base$curva$mediana[ii] / original$mediana_massa))) < 1e-7,
          max(abs(log10(base$curva$F[jj] / original_F$razao_Q90_Q10))) < 1e-7,
          max(abs(base$dispersao$razao - anterior$F_final_sobre_inicial)) < 1e-7,
          max(abs(base$dispersao$IC95_inf - anterior$IC95_inf)) < 1e-5,
          max(abs(resultados$uma$curva$F - resultados$repetidas$curva$F)) < 1e-7,
          max(abs(log10(resultados$repetidas$curva$mediana / resultados$uma$curva$mediana) -
                    fit$par[7])) < 1e-7)
juntar <- function(campo) do.call(rbind, lapply(names(resultados), function(nome)
  cbind(ajuste = nome, resultados[[nome]][[campo]])))
curvas <- juntar("curva")
curvas$no_intervalo_observado <- TRUE
for (nome in c("uma", "repetidas")) {
  dentro <- curvas$ajuste == nome
  suporte <- range(d$raio_terra[(d$n_planetas_estrela > 1) == (nome == "repetidas")])
  curvas$no_intervalo_observado[dentro] <- curvas$raio_terra[dentro] >= suporte[1] &
    curvas$raio_terra[dentro] <= suporte[2]
}
write.csv(curvas, file.path(dest, "curvas_sensibilidade.csv"), row.names = FALSE)
write.csv(curvas[curvas$raio_terra %in% selecionados, ],
          file.path(dest, "raios_sensibilidade.csv"), row.names = FALSE)
write.csv(juntar("dispersao"), file.path(dest, "contrastes_dispersao_sensibilidade.csv"), row.names = FALSE)
write.csv(juntar("mediana"), file.path(dest, "contrastes_mediana_sensibilidade.csv"), row.names = FALSE)
write.csv(juntar("validacao"), file.path(dest, "validacao_curvas_sensibilidade.csv"), row.names = FALSE)
print(juntar("validacao"))
print(juntar("dispersao"), digits = 4, row.names = FALSE)
print(juntar("mediana"), digits = 4, row.names = FALSE)
