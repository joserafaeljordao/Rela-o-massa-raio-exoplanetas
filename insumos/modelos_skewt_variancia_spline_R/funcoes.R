# Extensao da mesma verossimilhanca skew-t; spline natural nao penalizada.
source(file.path(root,'modelos_t_assimetrica_R','funcoes_skewt.R'),encoding='UTF-8')
st_components<-function(p,Xmat,Zmat) {
 q<-ncol(Zmat);a<-p[7+q];nu<-2+exp(p[8+q]);mom<-st_moments(a,nu)
 s<-as.numeric(exp(Zmat%*%p[6+seq_len(q)]));omega<-s/sqrt(mom$v)
 list(eta=as.numeric(Xmat%*%p[1:5]),s=s,tau=exp(p[6]),alpha=a,nu=nu,
  m=mom$m,v=mom$v,omega=omega,shift=-omega*mom$m)
}
skewt_eval<-function(p,nd,score=FALSE,details=FALSE) {
 cc<-st_components(p,X,Z);b<-cc$tau*nd$z
 r<-outer(d$log_massa-cc$eta,rep(1,length(b)))-matrix(b,nrow(d),length(b),byrow=TRUE)
 z<-r/cc$omega+cc$m
 qa<-cc$alpha*z*sqrt((cc$nu+1)/(cc$nu+z^2));lp<-pt(qa,df=cc$nu+1,log.p=TRUE)
 ld<-log(2)+dt(z,df=cc$nu,log=TRUE)+lp-log(cc$omega)
 mat<-sweep(rowsum(ld,g,reorder=TRUE),2,log(nd$w),'+');per<-lse_rows(mat)
 if(details)return(per)
 if(!score)return(sum(per))
 W<-exp(mat-per)[g,,drop=FALSE]
 mills<-exp(dt(qa,df=cc$nu+1,log=TRUE)-lp)
 dz<--(cc$nu+1)*z/(cc$nu+z^2)+mills*cc$alpha*sqrt(cc$nu+1)*cc$nu/(cc$nu+z^2)^1.5
 geta<--rowSums(W*dz/cc$omega);gs<-rowSums(W*(-1-dz*(z-cc$m)))
 gtau<--sum(W*dz*matrix(b,nrow(d),length(b),byrow=TRUE)/cc$omega)
 bn<-sqrt(cc$nu/pi)*exp(lgamma((cc$nu-1)/2)-lgamma(cc$nu/2))
 dm<-bn/(1+cc$alpha^2)^1.5;h<-cc$m*dm/cc$v
 ga<-sum(W*(-h+dz*(dm-h*(z-cc$m))+mills*z*sqrt((cc$nu+1)/(cc$nu+z^2))))
 list(logLik=sum(per),gradient=c(as.numeric(crossprod(X,geta)),gtau,as.numeric(crossprod(Z,gs)),ga))
}
st_engine<-function(nd) {
 lastp<-NULL;lastresult<-NULL
 evaluate<-function(p){if(is.null(lastp)||!identical(p,lastp)){
  lastresult<<-skewt_eval(p,nd,score=TRUE);lastp<<-p};lastresult}
 fn<-function(p)-evaluate(p)$logLik
 gr<-function(p){j<-length(p);h<-1e-4*max(1,abs(p[j]));pa<-pb<-p;pa[j]<-p[j]+h;pb[j]<-p[j]-h
  -c(evaluate(p)$gradient,(skewt_eval(pa,nd)-skewt_eval(pb,nd))/(2*h))}
 list(fn=fn,gr=gr,nd=nd)
}
