# Skew-t univariada de Azzalini-Capitanio, centrada e com DP residual parametrizado.
# p = beta[1:5], log(tau), gamma_logDP[1:2], alpha, log(nu-2).
# nu>2 preserva media e variancia finitas; os graus de liberdade sao estimados.
gh<-function(n) {
 J<-matrix(0,n,n);i<-1:(n-1);J[cbind(i,i+1)]<-J[cbind(i+1,i)]<-sqrt(i)
 e<-eigen(J,symmetric=TRUE);w<-e$vectors[1,]^2;keep<-w>1e-300
 list(z=e$values[keep],w=w[keep]/sum(w[keep]),n=n)
}
gl<-function(n) {
 J<-matrix(0,n,n);i<-1:(n-1);J[cbind(i,i+1)]<-J[cbind(i+1,i)]<-i/sqrt(4*i^2-1)
 e<-eigen(J,symmetric=TRUE);list(z=e$values,w=2*e$vectors[1,]^2,n=n)
}
lse_rows<-function(x){m<-apply(x,1,max);m+log(rowSums(exp(x-m)))}
st_moments<-function(alpha,nu) {
 delta<-alpha/sqrt(1+alpha^2)
 bn<-sqrt(nu/pi)*exp(lgamma((nu-1)/2)-lgamma(nu/2))
 m<-delta*bn;v<-nu/(nu-2)-m^2
 list(m=m,v=v,delta=delta)
}
st_components<-function(p,Xmat,Zmat) {
 nu<-2+exp(p[10]);a<-p[9];mom<-st_moments(a,nu)
 s<-as.numeric(exp(Zmat%*%p[7:8]));omega<-s/sqrt(mom$v)
 list(eta=as.numeric(Xmat%*%p[1:5]),s=s,tau=exp(p[6]),alpha=a,nu=nu,
  m=mom$m,v=mom$v,omega=omega,shift=-omega*mom$m)
}
dst_raw_log<-function(z,alpha,nu) {
 q<-alpha*z*sqrt((nu+1)/(nu+z^2))
 log(2)+dt(z,df=nu,log=TRUE)+pt(q,df=nu+1,log.p=TRUE)
}
dst_centered_log<-function(y,mu,sd,alpha,nu) {
 mom<-st_moments(alpha,nu);omega<-sd/sqrt(mom$v)
 dst_raw_log((y-mu)/omega+mom$m,alpha,nu)-log(omega)
}
skewt_eval<-function(p,nd,score=FALSE,details=FALSE) {
 c<-st_components(p,X,Z);b<-c$tau*nd$z
 r<-outer(d$log_massa-c$eta,rep(1,length(b)))-matrix(b,nrow(d),length(b),byrow=TRUE)
 z<-r/c$omega+c$m
 q<-c$alpha*z*sqrt((c$nu+1)/(c$nu+z^2))
 lp<-pt(q,df=c$nu+1,log.p=TRUE)
 ld<-log(2)+dt(z,df=c$nu,log=TRUE)+lp-log(c$omega)
 mat<-sweep(rowsum(ld,g,reorder=TRUE),2,log(nd$w),'+')
 per<-lse_rows(mat);ll<-sum(per)
 if(details)return(per)
 if(!score)return(ll)
 W<-exp(mat-per)[g,,drop=FALSE]
 mills<-exp(dt(q,df=c$nu+1,log=TRUE)-lp)
 dz<--(c$nu+1)*z/(c$nu+z^2)+mills*c$alpha*sqrt(c$nu+1)*c$nu/(c$nu+z^2)^1.5
 geta<--rowSums(W*dz/c$omega)
 gs<-rowSums(W*(-1-dz*(z-c$m)))
 gtau<--sum(W*dz*matrix(b,nrow(d),length(b),byrow=TRUE)/c$omega)
 gradient<-c(as.numeric(crossprod(X,geta)),gtau,as.numeric(crossprod(Z,gs)))
 list(logLik=ll,gradient8=gradient)
}
st_engine<-function(nd) {
 lastp<-NULL;lastresult<-NULL
 evaluate<-function(p) {
  if(is.null(lastp)||!identical(p,lastp)){
   lastresult<<-skewt_eval(p,nd,score=TRUE);lastp<<-p
  }
  lastresult
 }
 fn<-function(p)-evaluate(p)$logLik
 gr<-function(p) {
  ans<-evaluate(p)$gradient8
  sh<-numeric(2)
  for(j in 9:10){h<-1e-4*max(1,abs(p[j]));pa<-pb<-p;pa[j]<-p[j]+h;pb[j]<-p[j]-h
   sh[j-8]<-(skewt_eval(pa,nd)-skewt_eval(pb,nd))/(2*h)}
  -c(ans,sh)
 }
 list(fn=fn,gr=gr,nd=nd)
}
st_independent<-function(p) {
 c<-st_components(p,X,Z);per<-numeric(length(groups));errs<-numeric(length(groups))
 for(j in seq_along(groups)) {
  ix<-groups[[j]]
  h<-function(u)vapply(u,function(uu)sum(dst_centered_log(d$log_massa[ix],c$eta[ix]+c$tau*uu,
   c$s[ix],c$alpha,c$nu))+dnorm(uu,log=TRUE),numeric(1))
  anchors<-(d$log_massa[ix]-c$eta[ix]-c$shift[ix])/c$tau
  check<-sort(unique(c(seq(-12,12,length.out=97),anchors[abs(anchors)<12])))
  hh<-h(check);im<-which.max(hh)
  mode<-optimize(function(u)-h(u),check[c(max(1,im-1),min(length(check),im+1))])$minimum
  hm<-h(mode);cuts<-sort(unique(c(-12,12,mode,anchors[abs(anchors)<12])))
  val<-lapply(seq_len(length(cuts)-1),function(k)integrate(function(u)exp(h(u)-hm),
   cuts[k],cuts[k+1],rel.tol=1e-9,abs.tol=1e-12,subdivisions=500L))
  v<-sum(vapply(val,`[[`,numeric(1),'value'))
  per[j]<-hm+log(v);errs[j]<-sum(vapply(val,`[[`,numeric(1),'abs.error'))/v
 }
 list(logLik=sum(per),per_group=per,max_relative_error=max(errs))
}
