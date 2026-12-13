from pathlib import Path
import os, sys, shutil, json, base64, html
sys.stdout.reconfigure(encoding='utf-8')
OUT=Path(__file__).resolve().parent.parent
ROOT=OUT.parent;DEST=OUT/'resultados_selecionados';T=DEST/'tabelas';F=DEST/'figuras'
os.environ['MPLCONFIGDIR']=str(OUT/'.matplotlib')
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':190})
d=pd.read_csv(T/'residuos_modelo_final.csv');cur=pd.read_csv(T/'curvas_resultados_modelo_final.csv')
mod=pd.read_csv(T/'comparacao_completa_modelos.csv');qq=pd.read_csv(T/'QQ_modelo_final.csv')
bins=pd.read_csv(T/'residuos_faixas_final.csv');hist=pd.read_csv(T/'histograma_residuos_final.csv');normal=pd.read_csv(T/'referencia_normal.csv')
def save(fig,name):
 for ext in ('png','svg'):fig.savefig(F/f'{name}.{ext}',bbox_inches='tight',facecolor='white')
 plt.close(fig)
def points(ax,x,y,legend=False):
 for mask,color,label in [(d.n_planetas_estrela==1,'#8999a7','1 planeta na amostra'),(d.n_planetas_estrela>1,'#228b83','Vários planetas na amostra')]:
  ax.scatter(x[mask],y[mask],s=15,color=color,alpha=.43 if color=='#8999a7' else .67,edgecolors='none',label=label,zorder=2,rasterized=True)
 if legend:ax.legend(frameon=False,fontsize=9)
 ax.grid(alpha=.15);ax.set_axisbelow(True)
# F01 permanece descritiva: sem a curva exploratoria de log-raio antiga.
fig,axs=plt.subplots(1,2,figsize=(12.4,5.1))
for ax,title in zip(axs,['Escala original','Escalas logarítmicas']):
 points(ax,d.raio_terra,d.massa_terra)
 ax.set(xlabel='Raio planetário (raios terrestres)',ylabel='Massa planetária (massas terrestres)',title=title)
axs[1].set_xscale('log');axs[1].set_yscale('log');axs[1].legend(frameon=False,fontsize=9,loc='lower right')
fig.suptitle('Massa e raio — 953 planetas em 859 estrelas',fontweight='bold',y=1.01)
fig.tight_layout();save(fig,'F01_massa_raio_descritiva')
# Painel completo: exclusivamente o melhor modelo.
fig,axs=plt.subplots(3,2,figsize=(11.7,13.4))
ax=axs[0,0];ax.fill_between(qq.teorico.to_numpy(),qq.inferior.to_numpy(),qq.superior.to_numpy(),color='#c5cdd3',alpha=.45)
ax.scatter(qq.teorico,qq.observado,color='#ba602d',s=14,alpha=.8,edgecolors='none')
ax.plot([-3.5,3.5],[-3.5,3.5],color='#454545',lw=1.2)
ax.set(title='A. QQ normal',xlabel='Quantil normal teórico',ylabel='Resíduo quantílico',xlim=(-3.5,3.5),ylim=(-4.1,4.1));ax.grid(alpha=.15)
ax=axs[0,1];ax.bar(hist.inferior,hist.densidade,width=hist.superior-hist.inferior,align='edge',color='#cb936c',edgecolor='white',alpha=.85)
ax.plot(normal.z,normal.densidade,color='#3e5263',lw=2,label='Normal padrão')
ax.set(title='B. Distribuição dos resíduos',xlabel='Resíduo quantílico',ylabel='Densidade de probabilidade',xlim=(-4,4));ax.legend(frameon=False,fontsize=10);ax.grid(alpha=.15)
ax=axs[1,0];points(ax,d.media_log,d.residuo)
ax.axhline(0,color='#444444',ls='--');ax.set(title='C. Resíduos versus localização ajustada',xlabel='Média ajustada de log₁₀(massa)',ylabel='Resíduo quantílico',ylim=(-4.1,4.1))
ax=axs[1,1];points(ax,d.log_raio,d.residuo,legend=True)
ax.axhline(0,color='#444444',ls='--');ax.set(title='D. Resíduos versus raio',xlabel='log₁₀(raio / R⊕)',ylabel='Resíduo quantílico',ylim=(-4.1,4.1))
ax=axs[2,0];ax.plot(bins.log_raio_mediano,bins.mediana,'o-',color='#b15c2b',label='Mediana');ax.plot(bins.log_raio_mediano,bins.media,'s--',color='#397da0',label='Média')
ax.axhline(0,color='#444444',ls='--');ax.set(title='E. Localização dos resíduos por faixa',xlabel='log₁₀(raio / R⊕): mediana da faixa',ylabel='Localização dos resíduos');ax.legend(frameon=False,fontsize=10);ax.grid(alpha=.15)
ax=axs[2,1];ax.plot(bins.log_raio_mediano,bins.dp,'o-',color='#b15c2b')
ax.axhline(1,color='#444444',ls='--');ax.set(title='F. Dispersão dos resíduos por faixa',xlabel='log₁₀(raio / R⊕): mediana da faixa',ylabel='Desvio padrão dos resíduos');ax.grid(alpha=.15)
fig.suptitle('Diagnósticos do modelo final — t assimétrica',fontweight='bold',fontsize=17,y=.985)
fig.subplots_adjust(left=.09,right=.98,top=.94,bottom=.12,wspace=.24,hspace=.35)
fig.text(.09,.038,'Média: spline natural com 4 nós; dispersão: spline natural com 3 nós; intercepto aleatório por estrela.\nResíduos quantílicos sequenciais por estrela. E–F: oito faixas por quantis do log-raio.\nFaixa cinza no QQ: referência pontual aproximada de 95%, sem correção pela estimação dos parâmetros.',fontsize=10,color='#536371',linespacing=1.5)
save(fig,'D01_painel_residuos_modelo_final')
