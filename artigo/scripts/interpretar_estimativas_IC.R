options(stringsAsFactors=FALSE,scipen=8,warn=1)
invisible(Sys.setlocale('LC_CTYPE','Portuguese_Brazil.utf8'))
arg<-grep('^--file=',commandArgs(FALSE),value=TRUE)
root<-normalizePath('../insumos',winslash='/');out<-file.path(root,'modelos_skewt_media_quatro_nos_R')
library(splines);source(file.path(out,'funcoes.R'),encoding='UTF-8')
wc<-function(x,n)write.csv(x,file.path(out,'tabelas',n),row.names=FALSE,na='',fileEncoding='UTF-8')
sp<-readRDS(file.path(out,'objetos_R','especificacao.rds'))
fit<-readRDS(file.path(out,'objetos_R','modelo_final.rds'));p<-fit$par;V<-fit$covariance
d<-read.csv(file.path(out,'tabelas','dados_utilizados.csv'),fileEncoding='UTF-8')
stopifnot(length(p)==14,all(dim(V)==14),min(eigen(V,symmetric=TRUE)$values)>0)
radii<-c(1,1.5,2,3,5,10,12,15,20)
pairs<-data.frame(raio_inicial=c(1,1.5,2,3,5,10),raio_final=c(2,3,4,6,10,20))
xx<-sort(unique(c(seq(min(d$log_raio),max(d$log_raio),length.out=220),log10(radii),
 log10(pairs$raio_inicial),log10(pairs$raio_final))))
stopifnot(min(log10(radii))>=min(d$log_raio),max(log10(radii))<=max(d$log_raio))
X<-cbind(1,unname(predict(sp$media,xx)))
B0<-unname(predict(sp$dispersao$media$base,xx));L<-cbind(1,xx-sp$dispersao$media$centro_variancia)
Z<-cbind(L,(B0-L%*%sp$dispersao$A)%*%sp$dispersao$C)
cc<-st_components(p,X,Z);nd<-gh(161);nd2<-gh(321);owen<-gl(64)
pst_raw<-function(z,alpha,nu) {
 angle<-atan(alpha);theta<-(owen$z+1)*angle/2
 val<-pt(z,df=nu)-angle/(2*pi)*as.numeric(exp(-nu/2*log1p(outer(z^2/nu,1/cos(theta)^2)))%*%owen$w)
 pmax(0,pmin(1,val))
}
# t = (log SD residual, log SD entre estrelas, alpha, log(nu-2)).
mcdf<-function(v,t,nodes=nd) {
 nu<-2+exp(t[4]);mom<-st_moments(t[3],nu);omega<-exp(t[1])/sqrt(mom$v)
 sum(nodes$w*pst_raw((v-exp(t[2])*nodes$z)/omega+mom$m,t[3],nu))
}
mmedian<-function(t,nodes=nd) {
 width<-30*sqrt(exp(2*t[1])+exp(2*t[2]))
 uniroot(function(v)mcdf(v,t,nodes)-.5,interval=c(-width,width),tol=1e-11)$root
}
med<-numeric(length(xx));J<-matrix(0,length(xx),14);errcdf<-numeric(length(xx))
for(i in seq_along(xx)) {
 t<-c(log(cc$s[i]),p[7],p[13],p[14]);v<-mmedian(t)
 density<-sum(nd$w*exp(dst_centered_log(v,exp(t[2])*nd$z,exp(t[1]),t[3],2+exp(t[4]))))
 grad<-vapply(1:4,function(j){h<-1e-4*max(1,abs(t[j]));ta<-tb<-t;ta[j]<-t[j]+h;tb[j]<-t[j]-h
  -(mcdf(v,ta)-mcdf(v,tb))/(2*h*density)},numeric(1))
 med[i]<-cc$eta[i]+v
 J[i,]<-c(X[i,],grad[2],grad[1]*Z[i,],grad[3:4])
 errcdf[i]<-mcdf(v,t,nd2)-.5
}
se<-sqrt(pmax(0,rowSums((J%*%V)*J)))
se_mu<-sqrt(pmax(0,rowSums((X%*%V[1:6,1:6])*X)))
se_logs<-sqrt(pmax(0,rowSums((Z%*%V[8:12,8:12])*Z)))
zcrit<-qnorm(.975)
curves<-data.frame(log_raio=xx,raio_terra=10^xx,mediana_log=med,ep_mediana_log=se,
 mediana_massa=10^med,mediana_IC95_inf=10^(med-zcrit*se),mediana_IC95_sup=10^(med+zcrit*se),
 media_log=cc$eta,media_log_IC95_inf=cc$eta-zcrit*se_mu,media_log_IC95_sup=cc$eta+zcrit*se_mu,
 DP_residual_log=cc$s,DP_IC95_inf=exp(log(cc$s)-zcrit*se_logs),DP_IC95_sup=exp(log(cc$s)+zcrit*se_logs),
 variancia_residual_log=cc$s^2,variancia_IC95_inf=exp(2*(log(cc$s)-zcrit*se_logs)),
 variancia_IC95_sup=exp(2*(log(cc$s)+zcrit*se_logs)))
wc(curves,'interpretacao_curvas_IC95.csv')
idx<-match(log10(radii),xx);stopifnot(!anyNA(idx))
wc(curves[idx,],'interpretacao_raios_IC95.csv')
# Contrastes usam a covariancia conjunta: nao combinar ICs individuais.
contrasts<-list()
for(k in seq_len(nrow(pairs))) {
 a<-match(log10(pairs$raio_inicial[k]),xx);b<-match(log10(pairs$raio_final[k]),xx)
 difference<-med[b]-med[a];jj<-J[b,]-J[a,];s<-sqrt(as.numeric(t(jj)%*%V%*%jj))
 vdiff<-2*log(cc$s[b]/cc$s[a]);jv<-numeric(14);jv[8:12]<-2*(Z[b,]-Z[a,])
 sv<-sqrt(as.numeric(t(jv)%*%V%*%jv))
 contrasts[[k]]<-data.frame(pairs[k,],razao_medianas=10^difference,
  razao_IC95_inf=10^(difference-zcrit*s),razao_IC95_sup=10^(difference+zcrit*s),
  variacao_percentual=100*(10^difference-1),percentual_IC95_inf=100*(10^(difference-zcrit*s)-1),
  percentual_IC95_sup=100*(10^(difference+zcrit*s)-1),razao_variancias_log=exp(vdiff),
  razao_variancias_IC95_inf=exp(vdiff-zcrit*sv),razao_variancias_IC95_sup=exp(vdiff+zcrit*sv))
}
wc(do.call(rbind,contrasts),'interpretacao_contrastes_IC95.csv')
# Verifica gradiente da mediana por reinversao integral da CDF em parametros perturbados.
checkidx<-match(log10(c(1,5,15)),xx);checks<-list()
for(i in checkidx)for(j in 1:14) {
 h<-2e-5*max(1,abs(p[j]));pa<-pb<-p;pa[j]<-p[j]+h;pb[j]<-p[j]-h
 calc<-function(pp){cg<-st_components(pp,X[i,,drop=FALSE],Z[i,,drop=FALSE])
  cg$eta+mmedian(c(log(cg$s),log(cg$tau),cg$alpha,log(cg$nu-2)))}
 num<-(calc(pa)-calc(pb))/(2*h)
 checks[[length(checks)+1]]<-data.frame(raio_terra=10^xx[i],parametro=j,
  derivada_implicita=J[i,j],derivada_diferencas=num,erro=J[i,j]-num)
}
checks<-do.call(rbind,checks);wc(checks,'validacao_gradiente_mediana.csv')
maxerr<-max(abs(checks$erro)/(1+abs(checks$derivada_diferencas)))
stopifnot(maxerr<1e-4,max(abs(errcdf))<1e-6)
wc(data.frame(erro_max_CDF=max(abs(errcdf)),erro_rel_max_gradiente=maxerr,
 metodo='Delta multivariado, covariancia conjunta dos 14 parametros; IC pontual de Wald no log, transformado para massa'),
 'validacao_IC95.csv')
se_p<-sqrt(diag(V))
pars<-data.frame(parametro=c('DP entre estrelas no log','Variancia entre estrelas no log','Alpha (assimetria)','Nu (caudas)'),
 estimativa=c(exp(p[7]),exp(2*p[7]),p[13],2+exp(p[14])),
 IC95_inf=c(exp(p[7]-zcrit*se_p[7]),exp(2*(p[7]-zcrit*se_p[7])),p[13]-zcrit*se_p[13],2+exp(p[14]-zcrit*se_p[14])),
 IC95_sup=c(exp(p[7]+zcrit*se_p[7]),exp(2*(p[7]+zcrit*se_p[7])),p[13]+zcrit*se_p[13],2+exp(p[14]+zcrit*se_p[14])))
wc(pars,'interpretacao_forma_estrela_IC95.csv')
saveRDS(list(covariance=V,jacobiano_mediana=J,grid=xx,metodo='delta multivariado; mediana marginal'),
 file.path(out,'objetos_R','interpretacao_IC95.rds'))
print(curves[idx,c('raio_terra','mediana_massa','mediana_IC95_inf','mediana_IC95_sup')]);print(do.call(rbind,contrasts));print(pars)
cat('Validacao: erro CDF',max(abs(errcdf)),'erro relativo gradiente',maxerr,'\n')
