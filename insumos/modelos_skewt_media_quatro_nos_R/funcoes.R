# Mesma familia e verossimilhanca; numero de coeficientes da media generalizado.
source(file.path(root,'modelos_skewt_variancia_spline_R','funcoes.R'),encoding='UTF-8')
st_components<-function(p,Xmat,Zmat) {
 k<-ncol(Xmat);q<-ncol(Zmat);a<-p[k+q+2];nu<-2+exp(p[k+q+3]);mom<-st_moments(a,nu)
 s<-as.numeric(exp(Zmat%*%p[k+1+seq_len(q)]));omega<-s/sqrt(mom$v)
 list(eta=as.numeric(Xmat%*%p[seq_len(k)]),s=s,tau=exp(p[k+1]),alpha=a,nu=nu,
  m=mom$m,v=mom$v,omega=omega,shift=-omega*mom$m)
}
