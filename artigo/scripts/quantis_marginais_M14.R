if (.Platform$OS.type == "windows") invisible(Sys.setlocale('LC_CTYPE', 'Portuguese_Brazil.utf8'))
options(stringsAsFactors=FALSE, scipen=8, warn=1)
arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
out <- dirname(dirname(normalizePath(sub('^--file=', '', arg), winslash='/', mustWork=TRUE)))
root <- file.path(dirname(out), 'insumos')
modeldir <- file.path(root, 'modelos_skewt_media_quatro_nos_R')
dest <- file.path(out, 'resultados_selecionados')
td <- file.path(dest, 'tabelas')
source(file.path(modeldir, 'funcoes.R'), encoding='UTF-8')
library(splines)
wc <- function(x, name) write.csv(x, file.path(td, name), row.names=FALSE,
                                fileEncoding='UTF-8', na='')
fitfile <- file.path(modeldir, 'objetos_R', 'modelo_final.rds')
spfile <- file.path(modeldir, 'objetos_R', 'especificacao.rds')
snapfile <- file.path(dest, 'objetos_R', 'modelo_e_especificacao.rds')
initial_md5 <- tools::md5sum(c(fitfile, spfile, snapfile))
fit <- readRDS(fitfile); sp <- readRDS(spfile); snap <- readRDS(snapfile)
d <- read.csv(file.path(td, 'residuos_modelo_final.csv'), fileEncoding='UTF-8')
old <- read.csv(file.path(td, 'curvas_resultados_modelo_final.csv'), fileEncoding='UTF-8')
stopifnot(nrow(d)==953L, length(unique(d$host_name))==859L,
          length(fit$par)==14L, all(dim(fit$covariance)==14L),
          isTRUE(all.equal(fit$par, snap$modelo$par, tolerance=0)),
          isTRUE(all.equal(fit$covariance, snap$modelo$covariance, tolerance=0)),
          isTRUE(all.equal(sp, snap$especificacao, tolerance=0)))
xx <- old$log_raio
stopifnot(min(xx)>=min(d$log_raio)-1e-12, max(xx)<=max(d$log_raio)+1e-12)
X <- cbind(1, unname(predict(sp$media, xx)))
B0 <- unname(predict(sp$dispersao$media$base, xx))
L <- cbind(1, xx-sp$dispersao$media$centro_variancia)
Z <- cbind(L, (B0-L%*%sp$dispersao$A)%*%sp$dispersao$C)
cc <- st_components(fit$par, X, Z)
nd <- gh(161); nd2 <- gh(321); ow <- gl(64)
pst_raw <- function(z) {
  angle <- atan(cc$alpha); theta <- (ow$z+1)*angle/2
  val <- pt(z, df=cc$nu)-angle/(2*pi)*as.numeric(
    exp(-cc$nu/2*log1p(outer(z^2/cc$nu, 1/cos(theta)^2)))%*%ow$w)
  pmax(0, pmin(1, val))
}
raw_density <- function(u) 2*dt(u, df=cc$nu)*
  pt(cc$alpha*u*sqrt((cc$nu+1)/(cc$nu+u^2)), df=cc$nu+1)
# Independent CDF: integrate over the raw skew-t error, not over the normal effect.
reference_cdf <- function(q, i) {
  f <- function(u) raw_density(u)*pnorm((q-cc$eta[i]-cc$omega[i]*(u-cc$m))/cc$tau)
  r <- integrate(f, -Inf, Inf, rel.tol=2e-10, abs.tol=2e-10,
                 subdivisions=2000L, stop.on.error=TRUE)
  stopifnot(r$message=='OK', r$abs.error<1e-8)
  c(value=r$value, integration_error=r$abs.error)
}
probs <- c(.1, .5, .9)
Q <- matrix(NA_real_, length(xx), 3, dimnames=list(NULL, c('q10','q50','q90')))
audit <- vector('list', nrow(Q)*3L); a <- 0L
for(i in seq_along(xx)) {
  cdf <- function(q, nodes=nd) sum(nodes$w*pst_raw(
    (q-cc$eta[i]-cc$tau*nodes$z)/cc$omega[i]+cc$m))
  width <- 30*sqrt(cc$s[i]^2+cc$tau^2)
  for(j in seq_along(probs)) {
    p <- probs[j]
    q <- uniroot(function(v) cdf(v)-p,
                  interval=cc$eta[i]+c(-width,width), tol=1e-11)$root
    reference <- reference_cdf(q, i)
    a <- a+1L
    audit[[a]] <- data.frame(raio_terra=10^xx[i], probabilidade=p,
        quantil_log=q, erro_CDF_GH321=cdf(q, nd2)-p,
        erro_CDF_integracao_independente=reference['value']-p,
        erro_estimado_integracao=reference['integration_error'])
    Q[i,j] <- q
  }
  if(i%%40L==0L || i==length(xx)) {
    cat('Quantis e validacao independente:', i, '/', length(xx), '\n'); flush.console()
  }
}
audit <- do.call(rbind, audit)
stopifnot(all(Q[,1]<Q[,2]), all(Q[,2]<Q[,3]),
          max(abs(audit$erro_CDF_GH321))<1e-7,
          max(abs(audit$erro_CDF_integracao_independente))<1e-7,
          max(abs(Q[,2]-old$mediana_log))<1e-7)
cur <- data.frame(modelo='M14', log_raio=xx, raio_terra=10^xx,
     q10_log=Q[,1], q50_log=Q[,2], q90_log=Q[,3],
     q10_massa=10^Q[,1], mediana_massa=10^Q[,2], q90_massa=10^Q[,3],
     mediana_IC95_inf=old$mediana_IC95_inf,
     mediana_IC95_sup=old$mediana_IC95_sup,
     razao_Q90_Q10=10^(Q[,3]-Q[,1]), amplitude_Q90_Q10=10^Q[,3]-10^Q[,1])
stopifnot(all(cur$q10_massa>0), all(is.finite(as.matrix(cur[,-1]))),
          all(cur$mediana_IC95_inf<cur$mediana_massa),
          all(cur$mediana_massa<cur$mediana_IC95_sup))
radii <- c(1,1.5,2,3,5,10,12,15,20)
idx <- vapply(log10(radii), function(x) which.min(abs(xx-x)), integer(1))
stopifnot(max(abs(xx[idx]-log10(radii)))<1e-10)
tab <- cur[idx, ]
tab$n_vizinhanca_log01 <- vapply(log10(radii), function(x)
      sum(abs(d$log_raio-x)<=.1), integer(1))
tab$estrelas_vizinhanca_log01 <- vapply(log10(radii), function(x)
      length(unique(d$host_name[abs(d$log_raio-x)<=.1])), integer(1))
tab$distancia_log_observacao_mais_proxima <- vapply(log10(radii), function(x)
      min(abs(d$log_raio-x)), numeric(1))
# Tabulation emphasizes interior radii, without the sparse high-radius edge.
tab$incluir_tabela_principal <- radii<=15
stopifnot(all(tab$n_vizinhanca_log01[tab$incluir_tabela_principal]>=10L))
wc(cur, 'curvas_quantis_marginais_M14.csv')
wc(tab, 'interpretacao_quantis_M14.csv')
wc(audit, 'validacao_CDF_quantis_M14.csv')
final_md5 <- tools::md5sum(c(fitfile, spfile, snapfile))
stopifnot(identical(initial_md5, final_md5))
wc(data.frame(modelo='M14', planetas=953L, estrelas=859L, parametros=14L,
     curvas=nrow(cur), quantis_verificados=nrow(audit),
     erro_max_CDF_GH321=max(abs(audit$erro_CDF_GH321)),
     erro_max_CDF_independente=max(abs(audit$erro_CDF_integracao_independente)),
     erro_max_mediana_anterior=max(abs(Q[,2]-old$mediana_log)),
     metodo='Inversao da CDF marginal; GH161 e GL64; verificacao GH321 e integracao adaptativa sobre erro skew-t',
     IC_mediana='IC95 delta multivariado preexistente do proprio M14',
     IC_Q10_Q90='Nao calculados; limites descrevem a distribuicao de planetas'),
   'validacao_quantis_M14.csv')
names(final_md5) <- substring(names(final_md5), nchar(dirname(out)) + 2L)
wc(data.frame(arquivo=names(final_md5), md5=unname(final_md5)), 'fontes_quantis_M14.csv')
saveRDS(list(modelo='M14', probabilidades=probs, curvas=cur, tabela=tab,
             validacao=audit, fontes=final_md5),
         file.path(dest, 'objetos_R', 'quantis_marginais_M14.rds'))
print(tab[, c('raio_terra','mediana_massa','q10_massa','q90_massa','razao_Q90_Q10',
              'n_vizinhanca_log01','incluir_tabela_principal')], row.names=FALSE)
cat('Erro maximo da CDF independente:', max(abs(audit$erro_CDF_integracao_independente)), '\n')
