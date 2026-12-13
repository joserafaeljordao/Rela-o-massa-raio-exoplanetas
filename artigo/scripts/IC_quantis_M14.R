if (.Platform$OS.type == "windows") invisible(Sys.setlocale('LC_CTYPE','Portuguese_Brazil.utf8'))
options(stringsAsFactors=FALSE, scipen=8, warn=1)
arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
out <- dirname(dirname(normalizePath(sub('^--file=','',arg),winslash='/',mustWork=TRUE)))
root <- file.path(dirname(out), 'insumos')
md <- file.path(root,'modelos_skewt_media_quatro_nos_R')
td <- file.path(out,'resultados_selecionados','tabelas')
od <- file.path(out,'resultados_selecionados','objetos_R')
source(file.path(md,'funcoes.R'),encoding='UTF-8')
library(splines)
wc <- function(x,name) write.csv(x,file.path(td,name),row.names=FALSE,na='',fileEncoding='UTF-8')
files <- c(file.path(md,'objetos_R','modelo_final.rds'),
           file.path(md,'objetos_R','especificacao.rds'))
hashes <- tools::md5sum(files)
fit <- readRDS(files[1]); sp <- readRDS(files[2]); pp <- fit$par; V <- fit$covariance
cur <- read.csv(file.path(td,'curvas_quantis_marginais_M14.csv'),fileEncoding='UTF-8')
tab0 <- read.csv(file.path(td,'interpretacao_quantis_M14.csv'),fileEncoding='UTF-8')
d <- read.csv(file.path(td,'residuos_modelo_final.csv'),fileEncoding='UTF-8')
stopifnot(length(pp)==14L,all(dim(V)==14L),nrow(d)==953L,
          length(unique(d$host_name))==859L,all(cur$modelo=='M14'),
          min(eigen(V,symmetric=TRUE)$values)>0)
xx <- cur$log_raio
X <- cbind(1,unname(predict(sp$media,xx)))
B0 <- unname(predict(sp$dispersao$media$base,xx))
L <- cbind(1,xx-sp$dispersao$media$centro_variancia)
Z <- cbind(L,(B0-L%*%sp$dispersao$A)%*%sp$dispersao$C)
cc <- st_components(pp,X,Z)
nd <- gh(161); nd2 <- gh(321); ow <- gl(64)
pst_raw <- function(z,alpha,nu) {
  angle <- atan(alpha); theta <- (ow$z+1)*angle/2
  val <- pt(z,df=nu)-angle/(2*pi)*as.numeric(
     exp(-nu/2*log1p(outer(z^2/nu,1/cos(theta)^2)))%*%ow$w)
  pmax(0,pmin(1,val))
}
# t = (ln sigma, ln tau, alpha, ln(nu-2)); centered marginal CDF.
mcdf <- function(v,t,nodes=nd) {
  nu <- 2+exp(t[4]); mom <- st_moments(t[3],nu)
  omega <- exp(t[1])/sqrt(mom$v)
  sum(nodes$w*pst_raw((v-exp(t[2])*nodes$z)/omega+mom$m,t[3],nu))
}
mquantile <- function(t,prob,nodes=nd2) {
  width <- 30*sqrt(exp(2*t[1])+exp(2*t[2]))
  uniroot(function(v) mcdf(v,t,nodes)-prob,interval=c(-width,width),tol=1e-11)$root
}
probs <- c(.1,.5,.9); nms <- c('q10','q50','q90')
J <- array(0,dim=c(nrow(cur),14L,3L),dimnames=list(NULL,NULL,nms))
qcols <- c('q10_log','q50_log','q90_log')
rows <- vector('list',nrow(cur)*3L); rowid <- 0L
steps <- numeric(); cdferr <- numeric()
for(i in seq_len(nrow(cur))) {
  tt <- c(log(cc$s[i]),pp[7],pp[13],pp[14])
  for(j in seq_along(probs)) {
    q <- cur[[qcols[j]]][i]; v <- q-cc$eta[i]
    density <- sum(nd$w*exp(dst_centered_log(v,cc$tau*nd$z,cc$s[i],cc$alpha,cc$nu)))
    stopifnot(is.finite(density),density>0)
    getgrad <- function(mult) vapply(1:4,function(k) {
      h <- mult*max(1,abs(tt[k])); ta <- tb <- tt
      ta[k] <- ta[k]+h; tb[k] <- tb[k]-h
      -(mcdf(v,ta)-mcdf(v,tb))/(2*h*density)
    },numeric(1))
    grad <- getgrad(1e-4); grad2 <- getgrad(5e-5)
    steps <- c(steps,max(abs(grad-grad2)/(1+abs(grad2))))
    # Full Jacobian includes covariances among location, scale, star and shape.
    jj <- c(X[i,],grad[2],grad[1]*Z[i,],grad[3:4])
    J[i,,j] <- jj
    vv <- as.numeric(t(jj)%*%V%*%jj)
    stopifnot(is.finite(vv),vv>0)
    se <- sqrt(vv); zcrit <- qnorm(.975)
    rowid <- rowid+1L
    rows[[rowid]] <- data.frame(modelo='M14',log_raio=xx[i],raio_terra=cur$raio_terra[i],
       probabilidade=probs[j],quantil=nms[j],quantil_log=q,ep_quantil_log=se,
       massa=10^q,IC95_inf=10^(q-zcrit*se),IC95_sup=10^(q+zcrit*se))
    cdferr <- c(cdferr,mcdf(v,tt,nd2)-probs[j])
  }
  if(i%%40L==0L || i==nrow(cur)) {
    cat('Delta conjunto dos tres quantis:',i,'/',nrow(cur),'\n');flush.console()
  }
}
allci <- do.call(rbind,rows)
stopifnot(all(allci$IC95_inf>0),all(allci$IC95_inf<allci$massa),
          all(allci$massa<allci$IC95_sup),all(is.finite(allci$IC95_sup)))
# Independent derivative check: perturb each original parameter and invert again,
# using GH321 rather than the GH161 used for implicit differentiation.
checkidx <- vapply(log10(c(1,5,12,20)),function(x) which.min(abs(xx-x)),integer(1))
checks <- list(); ck <- 0L
for(i in checkidx) for(j in seq_along(probs)) for(k in seq_len(14L)) {
  h <- 2e-5*max(1,abs(pp[k])); pa <- pb <- pp
  pa[k] <- pa[k]+h; pb[k] <- pb[k]-h
  calc <- function(params) {
    cg <- st_components(params,X[i,,drop=FALSE],Z[i,,drop=FALSE])
    cg$eta+mquantile(c(log(cg$s),log(cg$tau),cg$alpha,log(cg$nu-2)),probs[j])
  }
  num <- (calc(pa)-calc(pb))/(2*h)
  ck <- ck+1L
  checks[[ck]] <- data.frame(raio_terra=10^xx[i],quantil=nms[j],parametro=k,
      derivada_implicita=J[i,k,j],derivada_reinversao=num,
      erro_relativo=abs(J[i,k,j]-num)/(1+abs(num)))
}
checks <- do.call(rbind,checks)
med <- allci[allci$quantil=='q50',]
median_error <- max(abs(c(log(med$IC95_inf/cur$mediana_IC95_inf),
                          log(med$IC95_sup/cur$mediana_IC95_sup))))
stopifnot(max(checks$erro_relativo)<1e-4,max(steps)<1e-5,
          max(abs(cdferr))<1e-7,median_error<1e-6)
# Compact table reuses the same eight interior radii as the interpretation table.
selected <- tab0[tab0$incluir_tabela_principal,]
tableci <- allci[vapply(allci$raio_terra,function(x)
    any(abs(log10(x/selected$raio_terra))<1e-10),logical(1)),]
wc(allci,'curvas_IC95_quantis_M14.csv')
wc(tableci,'tabela_IC95_quantis_M14.csv')
wc(checks,'validacao_gradiente_IC_quantis_M14.csv')
validation <- data.frame(modelo='M14',planetas=953L,estrelas=859L,parametros=14L,
   ICs=nrow(allci),derivadas_verificadas=nrow(checks),
   erro_max_rel_gradiente=max(checks$erro_relativo),
   erro_max_rel_passo=max(steps),erro_max_CDF_GH321=max(abs(cdferr)),
   erro_max_rel_IC_mediana_anterior=median_error,
   metodo='Delta multivariado; Jacobiano implicito da CDF marginal; covariancia conjunta dos 14 parametros; Wald no log10 e transformacao por 10^q',
   alcance='IC95 pontuais condicionados ao M14 selecionado; sem ajuste simultaneo ou incerteza da selecao',
   razao_Q90_Q10='IC nao calculado')
wc(validation,'validacao_IC95_quantis_M14.csv')
stopifnot(identical(hashes,tools::md5sum(files)))
names(hashes) <- substring(names(hashes), nchar(dirname(out)) + 2L)
saveRDS(list(modelo='M14',curvas=allci,tabela=tableci,jacobianos=J,covariance=V,
             validacao=validation,fontes=hashes),file.path(od,'IC95_quantis_M14.rds'))
print(validation)
print(tableci[abs(tableci$raio_terra-10)<1e-8,],row.names=FALSE)
