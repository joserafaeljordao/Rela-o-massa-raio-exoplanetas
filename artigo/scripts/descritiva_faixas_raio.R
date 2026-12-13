if (.Platform$OS.type == "windows") invisible(Sys.setlocale('LC_CTYPE', 'Portuguese_Brazil.utf8'))
# Apenas descritiva: seis intervalos de igual amplitude de log10(raio).
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[1], winslash = '/', mustWork = TRUE)
out <- file.path(root, 'resultados_selecionados', 'tabelas')
d <- read.csv(file.path(root, '..', 'insumos', 'modelos_skewt_media_quatro_nos_R',
                        'tabelas', 'dados_utilizados.csv'), fileEncoding = 'UTF-8')
stopifnot(nrow(d) == 953L, length(unique(d$host_name)) == 859L,
          !anyDuplicated(d$planet_name), all(is.finite(d$log_raio)),
          all(is.finite(d$log_massa)), all(d$raio_terra > 0), all(d$massa_terra > 0))

br <- seq(min(d$log_raio), max(d$log_raio), length.out = 7L)
d$faixa_raio <- cut(d$log_raio, breaks = br, include.lowest = TRUE,
                   right = TRUE, labels = FALSE)
stopifnot(!anyNA(d$faixa_raio), all(tabulate(d$faixa_raio, nbins = 6L) > 1))
s <- do.call(rbind, lapply(seq_len(6L), function(i) {
  z <- d[d$faixa_raio == i, ]
  q <- quantile(z$log_massa, probs = c(.25, .5, .75), type = 7, names = FALSE)
  data.frame(faixa = i, n_objetos = nrow(z), n_estrelas = length(unique(z$host_name)),
    log_raio_limite_inferior = br[i], log_raio_limite_superior = br[i+1L],
    raio_limite_inferior_terra = 10^br[i], raio_limite_superior_terra = 10^br[i+1L],
    log_raio_centro_faixa = mean(br[i:(i+1L)]),
    log_massa_media = mean(z$log_massa), log_massa_mediana = q[2],
    log_massa_dp_amostral = sd(z$log_massa), log_massa_q1 = q[1], log_massa_q3 = q[3])
}))
fmt <- function(x, digits) formatC(x, format = 'f', digits = digits, decimal.mark = ',')
s$faixa_rotulo <- paste0(fmt(s$raio_limite_inferior_terra, 2), '\u2013',
                         fmt(s$raio_limite_superior_terra, 2))
ap <- data.frame(Faixa = s$faixa, Raio = s$faixa_rotulo, Planetas = s$n_objetos,
                 Estrelas = s$n_estrelas, Mediana = fmt(s$log_massa_mediana, 3),
                 Quartis = paste0(fmt(s$log_massa_q1, 3), '\u2013', fmt(s$log_massa_q3, 3)),
                 DP = fmt(s$log_massa_dp_amostral, 3))
write.csv(s, file.path(out, 'T08_faixas_raio.csv'), row.names = FALSE, fileEncoding = 'UTF-8')
write.csv(ap, file.path(out, 'T08_apresentacao_faixas_raio.csv'), row.names = FALSE, fileEncoding = 'UTF-8')
write.csv(d[c('planet_name', 'host_name', 'raio_terra', 'massa_terra', 'log_raio', 'log_massa', 'faixa_raio')],
          file.path(out, 'T08_planetas_faixas_raio.csv'), row.names = FALSE, fileEncoding = 'UTF-8')
v <- data.frame(n_planetas = nrow(d), n_estrelas = length(unique(d$host_name)),
   n_faixas = nrow(s), soma_planetas = sum(s$n_objetos),
   amplitude_log_raio = diff(br)[1], erro_amplitudes = max(abs(diff(br)-diff(br)[1])),
   metodo_quartis = 'quantile type 7', DP = 'sd amostral; denominador n-1')
stopifnot(sum(s$n_objetos) == nrow(d), v$erro_amplitudes < 1e-12)
write.csv(v, file.path(out, 'validacao_faixas_raio.csv'), row.names = FALSE, fileEncoding = 'UTF-8')
print(ap, row.names = FALSE)
