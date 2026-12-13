# Calcula a mediana e os quantis marginais do M02 e reúne as curvas com o M14.
library(glmmTMB)

resultados <- "resultados_selecionados/tabelas"
origem_m02 <- "../insumos/modelos_variancia_log_R"
m02 <- readRDS(file.path(origem_m02, "objetos_R", "modelo_constante.rds"))
m14 <- read.csv(file.path(resultados, "curvas_quantis_marginais_M14.csv"))
modelos <- read.csv(file.path(resultados, "comparacao_completa_modelos.csv"))
referencia <- modelos[modelos$id == "M02", ]
dados_m02 <- read.csv(file.path(origem_m02, "tabelas", "dados_utilizados.csv"),
                      fileEncoding = "UTF-8")
dados_m14 <- read.csv(file.path(resultados, "T08_planetas_faixas_raio.csv"),
                      fileEncoding = "UTF-8")
ordem <- match(dados_m02$planet_name, dados_m14$planet_name)
amostra <- model.frame(m02)
stopifnot(
  nrow(dados_m02) == 953L, nrow(dados_m14) == 953L,
  !anyDuplicated(dados_m02$planet_name), !anyDuplicated(dados_m14$planet_name),
  !anyNA(ordem),
  identical(dados_m02$host_name, dados_m14$host_name[ordem]),
  length(unique(dados_m02$host_name)) == 859L,
  isTRUE(all.equal(dados_m02$log_massa, dados_m14$log_massa[ordem])),
  isTRUE(all.equal(dados_m02$log_raio, dados_m14$log_raio[ordem])),
  isTRUE(all.equal(amostra$log_massa, dados_m02$log_massa)),
  isTRUE(all.equal(amostra$log_raio, dados_m02$log_raio)),
  identical(as.character(amostra$host_name), dados_m02$host_name),
  nobs(m02) == referencia$n,
  attr(logLik(m02), "df") == referencia$k,
  abs(as.numeric(logLik(m02)) - referencia$logLik_nativa) < 1e-7,
  identical(unique(m14$modelo), "M14"),
  isTRUE(all.equal(range(m14$log_raio), range(dados_m02$log_raio))),
  isTRUE(all.equal(m14$log_raio, log10(m14$raio_terra)))
)

beta <- fixef(m02)$cond
cov_beta <- vcov(m02)$cond
stopifnot(identical(names(beta), c("(Intercept)", "log_raio")),
          identical(rownames(cov_beta), names(beta)),
          identical(colnames(cov_beta), names(beta)),
          all(eigen(cov_beta, symmetric = TRUE, only.values = TRUE)$values > 0))

desenho <- model.matrix(~ log_raio, m14)
media_log <- drop(desenho %*% beta)
ep_log <- sqrt(rowSums((desenho %*% cov_beta) * desenho))
dp_marginal <- sqrt(sigma(m02)^2 + as.numeric(VarCorr(m02)$cond$host_name[1, 1]))
ic_log <- qnorm(0.975) * ep_log
q10_log <- media_log + qnorm(0.1) * dp_marginal
q90_log <- media_log + qnorm(0.9) * dp_marginal

curva_m02 <- data.frame(
  modelo = "M02",
  log_raio = m14$log_raio,
  raio_terra = m14$raio_terra,
  q10_massa = 10^q10_log,
  mediana_massa = 10^media_log,
  q90_massa = 10^q90_log,
  mediana_IC95_inf = 10^(media_log - ic_log),
  mediana_IC95_sup = 10^(media_log + ic_log)
)
curvas <- rbind(curva_m02, m14[names(curva_m02)])

# Conferência com a curva arquivada e com a CDF normal marginal.
curva_anterior <- read.csv(file.path(origem_m02, "tabelas", "curvas_constante.csv"))
media_anterior <- beta[1] + beta[2] * curva_anterior$log_raio
stopifnot(
  isTRUE(all.equal(unname(10^media_anterior), curva_anterior$mediana_massa_b_zero)),
  max(abs(pnorm(q10_log, media_log, dp_marginal) - 0.1)) < 1e-12,
  max(abs(pnorm(q90_log, media_log, dp_marginal) - 0.9)) < 1e-12,
  diff(range(q90_log - q10_log)) < 1e-12,
  all(is.finite(as.matrix(curvas[-1]))),
  with(curvas, all(0 < q10_massa & q10_massa < mediana_massa &
                   mediana_massa < q90_massa)),
  with(curvas, all(0 < mediana_IC95_inf & mediana_IC95_inf < mediana_massa &
                   mediana_massa < mediana_IC95_sup))
)
write.csv(curvas, file.path(resultados, "comparacao_curvas_M02_M14.csv"), row.names = FALSE)
cat(sprintf("M02: DP marginal %.6f; Q90/Q10 constante %.4f; %d raios por modelo.\n",
            dp_marginal, 10^(2 * qnorm(0.9) * dp_marginal), nrow(curva_m02)))
