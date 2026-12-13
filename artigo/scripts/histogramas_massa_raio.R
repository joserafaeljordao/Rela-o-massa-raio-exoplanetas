# Contagens das quatro distribuições observadas, sem ajuste de modelo.
dados <- read.csv("resultados_selecionados/tabelas/T08_planetas_faixas_raio.csv")
variaveis <- c("massa_terra", "raio_terra", "log_massa", "log_raio")
stopifnot(
  nrow(dados) == 953L,
  length(unique(dados$planet_name)) == 953L,
  length(unique(dados$host_name)) == 859L,
  all(is.finite(as.matrix(dados[variaveis]))),
  all(dados$massa_terra > 0),
  all(dados$raio_terra > 0),
  isTRUE(all.equal(dados$log_massa, log10(dados$massa_terra))),
  isTRUE(all.equal(dados$log_raio, log10(dados$raio_terra)))
)

paineis <- lapply(variaveis, function(variavel) {
  valores <- dados[[variavel]]
  limites <- seq(min(valores), max(valores), length.out = 31L)
  faixas <- hist(valores, breaks = limites, include.lowest = TRUE, plot = FALSE)
  stopifnot(length(faixas$counts) == 30L, sum(faixas$counts) == nrow(dados))
  data.frame(
    variavel = variavel,
    inferior = head(faixas$breaks, -1),
    superior = tail(faixas$breaks, -1),
    planetas = faixas$counts
  )
})

write.csv(
  do.call(rbind, paineis),
  "resultados_selecionados/tabelas/histogramas_massa_raio.csv",
  row.names = FALSE
)
