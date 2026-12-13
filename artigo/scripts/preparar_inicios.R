# Extrai apenas parâmetros e matrizes de partida da análise anterior.
# Os ajustes publicados nesta versão são reestimados integralmente.
library(splines)
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "Portuguese_Brazil.utf8"))
historico <- normalizePath("../..", winslash = "/")
old <- file.path(historico, "entrega_git", "insumos", "modelos_skewt_media_quatro_nos_R")
d0 <- read.csv(file.path(old, "tabelas", "dados_utilizados.csv"), fileEncoding = "UTF-8")
d1 <- read.csv("../insumos/modelos_skewt_media_quatro_nos_R/tabelas/dados_utilizados.csv",
               fileEncoding = "UTF-8")
keep <- match(d1$planet_name, d0$planet_name)
stopifnot(!anyNA(keep))
spec <- readRDS(file.path(old, "objetos_R", "especificacao.rds"))
X3 <- cbind(1, unname(spec$dispersao$media$base))[keep, , drop = FALSE]
X4 <- cbind(1, unname(spec$media))[keep, , drop = FALSE]
Z <- spec$Z[keep, , drop = FALSE]
L <- cbind(1, d0$log_raio_c[keep])
early <- file.path(historico, "modelos_t_assimetrica_R", "objetos_R")
refs <- readRDS(file.path(early, "modelos_referencia.rds"))
seed <- list(
  M10 = list(X = X3, Z = L, p = refs$student$par),
  M11 = list(X = X3, Z = L, p = refs$assimetrica$par),
  M12 = list(X = X3, Z = L, p = readRDS(file.path(early, "modelo_final_skewt.rds"))$par),
  M13 = list(X = X3, Z = Z, p = readRDS(file.path(historico, "modelos_skewt_variancia_spline_R",
                                                "objetos_R", "modelo_final.rds"))$par),
  M14 = list(X = X4, Z = Z, p = readRDS(file.path(old, "objetos_R", "modelo_final.rds"))$par))
stopifnot(identical(lengths(lapply(seed, `[[`, "p")), c(M10 = 9L, M11 = 9L, M12 = 10L, M13 = 13L, M14 = 14L)))
saveRDS(seed, "../insumos/inicios_ajuste.rds")
