if (.Platform$OS.type == "windows") invisible(Sys.setlocale('LC_CTYPE','Portuguese_Brazil.utf8'))
options(stringsAsFactors=FALSE,scipen=8)
arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
out <- dirname(dirname(normalizePath(sub('^--file=','',arg),winslash='/',mustWork=TRUE)))
root <- file.path(dirname(out), 'insumos')
td <- file.path(out,'resultados_selecionados','tabelas')
od <- file.path(out,'resultados_selecionados','objetos_R')
wc <- function(x,n) write.csv(x,file.path(td,n),row.names=FALSE,na='',fileEncoding='UTF-8')
objfile <- file.path(od,'IC95_quantis_M14.rds')
fitfile <- file.path(root,'modelos_skewt_media_quatro_nos_R','objetos_R','modelo_final.rds')
hashes <- tools::md5sum(c(objfile,fitfile))
obj <- readRDS(objfile); fit <- readRDS(fitfile)
sp <- readRDS(file.path(root,'modelos_skewt_media_quatro_nos_R','objetos_R','especificacao.rds'))
source(file.path(root,'modelos_skewt_media_quatro_nos_R','funcoes.R'),encoding='UTF-8')
library(splines)
c <- read.csv(file.path(td,'curvas_quantis_marginais_M14.csv'),fileEncoding='UTF-8')
tab <- read.csv(file.path(td,'interpretacao_quantis_M14.csv'),fileEncoding='UTF-8')
stopifnot(obj$modelo=='M14',all(c$modelo=='M14'),length(fit$par)==14L,
          isTRUE(all.equal(obj$covariance,fit$covariance,tolerance=0)),
          all(dim(obj$jacobianos)==c(nrow(c),14L,3L)))
J <- obj$jacobianos[,, 'q90']-obj$jacobianos[,, 'q10']
V <- obj$covariance
c <- c[,c('modelo','log_raio','raio_terra','q10_log','q90_log','razao_Q90_Q10')]
# Evaluate new requested radii directly. Location cancels exactly in log(Q90/Q10).
nd <- gh(161);nd2 <- gh(321);ow <- gl(64)
mcdf <- function(v,tt,nodes=nd) {
  nu <- 2+exp(tt[4]);a <- tt[3];mom <- st_moments(a,nu)
  omega <- exp(tt[1])/sqrt(mom$v);z <- (v-exp(tt[2])*nodes$z)/omega+mom$m
  angle <- atan(a);theta <- (ow$z+1)*angle/2
  raw <- pt(z,df=nu)-angle/(2*pi)*as.numeric(
      exp(-nu/2*log1p(outer(z^2/nu,1/cos(theta)^2)))%*%ow$w)
  sum(nodes$w*pmax(0,pmin(1,raw)))
}
new_checks <- list()
for(radius in c(6)) if(min(abs(c$log_raio-log10(radius)))>1e-10) {
  xx <- log10(radius)
  X <- cbind(1,unname(predict(sp$media,xx)))
  B <- unname(predict(sp$dispersao$media$base,xx))
  L <- cbind(1,xx-sp$dispersao$media$centro_variancia)
  Z <- cbind(L,(B-L%*%sp$dispersao$A)%*%sp$dispersao$C)
  cc <- st_components(fit$par,X,Z)
  tt <- c(log(cc$s),log(cc$tau),cc$alpha,log(cc$nu-2))
  solveq <- function(prob,tt0=tt,nodes=nd) {
    width <- 30*sqrt(exp(2*tt0[1])+exp(2*tt0[2]))
    uniroot(function(v)mcdf(v,tt0,nodes)-prob,c(-width,width),tol=1e-11)$root
  }
  qq <- vapply(c(.1,.9),solveq,numeric(1))
  G <- matrix(0,2,4)
  for(j in 1:2) {
    v <- qq[j];density <- sum(nd$w*exp(dst_centered_log(v,cc$tau*nd$z,cc$s,cc$alpha,cc$nu)))
    for(k in 1:4) {
      h <- 1e-4*max(1,abs(tt[k]));ta <- tb <- tt;ta[k] <- ta[k]+h;tb[k] <- tb[k]-h
      G[j,k] <- -(mcdf(v,ta)-mcdf(v,tb))/(2*h*density)
    }
    # Independent marginal CDF integrated over the raw skew-t error.
    f <- function(u) 2*dt(u,cc$nu)*pt(cc$alpha*u*sqrt((cc$nu+1)/(cc$nu+u^2)),cc$nu+1)*
         pnorm((v-cc$omega*(u-cc$m))/cc$tau)
    ref <- integrate(f,-Inf,Inf,abs.tol=2e-10,rel.tol=2e-10,subdivisions=2000)
    err <- ref$value-c(.1,.9)[j]
    new_checks[[length(new_checks)+1L]] <- data.frame(raio_terra=radius,
       probabilidade=c(.1,.9)[j],quantil_log=cc$eta+v,
       erro_CDF_GH321=mcdf(v,tt,nd2)-c(.1,.9)[j],erro_CDF_independente=err)
    stopifnot(abs(err)<1e-7)
  }
  gd <- G[2,]-G[1,]
  gd_num <- vapply(1:4,function(k) {
    h <- 2e-5*max(1,abs(tt[k]));ta <- tb <- tt;ta[k] <- ta[k]+h;tb[k] <- tb[k]-h
    (solveq(.9,ta,nd2)-solveq(.1,ta,nd2)-solveq(.9,tb,nd2)+solveq(.1,tb,nd2))/(2*h)
  },numeric(1))
  stopifnot(max(abs(gd-gd_num)/(1+abs(gd_num)))<1e-4)
  jj <- c(rep(0,6),gd[2],gd[1]*Z,gd[3:4])
  J <- rbind(J,jj)
  c <- rbind(c,data.frame(modelo='M14',log_raio=xx,raio_terra=radius,
          q10_log=cc$eta+qq[1],q90_log=cc$eta+qq[2],razao_Q90_Q10=10^diff(qq)))
}
ord <- order(c$log_raio);c <- c[ord,];J <- J[ord,]
if(length(new_checks)) wc(do.call(rbind,new_checks),'validacao_novos_raios_razao_M14.csv') else
  wc(data.frame(raio_terra=6,origem='Raio ja presente na grade de quantis e Jacobianos validada; sem interpolacao'),
     'validacao_novos_raios_razao_M14.csv')
d <- c$q90_log-c$q10_log
stopifnot(max(abs(J[,1:6]))<1e-10,
          max(abs(10^d/c$razao_Q90_Q10-1))<1e-10)
Cd <- J%*%V%*%t(J)
se <- sqrt(diag(Cd)); crit <- qnorm(.975)
cur <- data.frame(modelo='M14',log_raio=c$log_raio,raio_terra=c$raio_terra,
    log10_razao=d,ep_log10_razao=se,razao_Q90_Q10=10^d,
    IC95_inf=10^(d-crit*se),IC95_sup=10^(d+crit*se))
stopifnot(all(is.finite(as.matrix(cur[,-1]))),all(se>0),all(cur$IC95_inf>1),
          all(cur$IC95_inf<cur$razao_Q90_Q10),all(cur$razao_Q90_Q10<cur$IC95_sup))
idx <- function(r) {
  i <- which.min(abs(log10(r)-c$log_raio));stopifnot(abs(c$log_raio[i]-log10(r))<1e-10);i
}
sel <- tab[tab$incluir_tabela_principal,]
tabci <- cur[vapply(c(1,6,12,15),idx,integer(1)),]
pairs <- data.frame(raio_inicial=c(1,6,6,12),raio_final=c(6,12,15,15))
contrasts <- lapply(seq_len(nrow(pairs)),function(k) {
  a <- idx(pairs$raio_inicial[k]);b <- idx(pairs$raio_final[k])
  dd <- d[b]-d[a];jj <- J[b,]-J[a,]
  variance <- as.numeric(t(jj)%*%V%*%jj)
  alt <- Cd[a,a]+Cd[b,b]-2*Cd[a,b]
  stopifnot(variance>0,abs(variance-alt)<1e-10)
  ss <- sqrt(variance);z <- dd/ss
  data.frame(pairs[k,],F_inicial=10^d[a],F_final=10^d[b],
     F_final_sobre_inicial=10^dd,IC95_inf=10^(dd-crit*ss),IC95_sup=10^(dd+crit*ss),
     variacao_percentual=100*(10^dd-1),variacao_IC95_inf=100*(10^(dd-crit*ss)-1),
     variacao_IC95_sup=100*(10^(dd+crit*ss)-1),
     log10_contraste=dd,ep_log10_contraste=ss,cov_log10_F=Cd[a,b],
     z=z,p_bilateral=2*pnorm(-abs(z)))
})
contrasts <- do.call(rbind,contrasts)
contrasts$p_Holm <- p.adjust(contrasts$p_bilateral,method='holm')
wc(cur,'curvas_IC95_razao_quantis_M14.csv')
wc(tabci,'tabela_IC95_razao_quantis_M14.csv')
wc(contrasts,'contrastes_razao_quantis_M14.csv')
validation <- data.frame(modelo='M14',planetas=953L,estrelas=859L,parametros=14L,
    raios=nrow(cur),contrastes=nrow(contrasts),
    erro_max_coeficientes_media=max(abs(J[,1:6])),
    erro_max_razao_anterior=max(abs(cur$razao_Q90_Q10/c$razao_Q90_Q10-1)),
    metodo='Delta multivariado no log10 de Q90/Q10; Jacobiano Q90 menos Q10; covariancia conjunta M14',
    contraste='Razao entre F(raio_final) e F(raio_inicial); covariancia entre raios preservada',
    alcance='ICs pontuais e quatro contrastes exploratorios condicionados ao modelo; p ajustado por Bonferroni-Holm entre esses contrastes; sem correcao pela selecao de modelos ou raios')
wc(validation,'validacao_IC95_razao_quantis_M14.csv')
stopifnot(identical(hashes,tools::md5sum(c(objfile,fitfile))))
names(hashes) <- substring(names(hashes), nchar(dirname(out)) + 2L)
saveRDS(list(modelo='M14',curvas=cur,tabela=tabci,contrastes=contrasts,
    jacobiano_log10_razao=J,covariance=V,covariance_log10_razoes=Cd,
    validacao=validation,fontes=hashes),file.path(od,'IC95_razao_quantis_M14.rds'))
print(tabci,row.names=FALSE)
print(contrasts,row.names=FALSE)
