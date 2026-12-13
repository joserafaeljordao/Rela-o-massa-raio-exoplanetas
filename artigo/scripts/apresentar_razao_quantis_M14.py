from pathlib import Path
import os,sys
sys.stdout.reconfigure(encoding='utf-8')
OUT=Path(__file__).resolve().parent.parent
T=OUT/'resultados_selecionados/tabelas';F=OUT/'resultados_selecionados/figuras'
os.environ['MPLCONFIGDIR']=str(OUT/'.matplotlib')
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
c=pd.read_csv(T/'curvas_IC95_razao_quantis_M14.csv')
t=pd.read_csv(T/'tabela_IC95_razao_quantis_M14.csv')
k=pd.read_csv(T/'contrastes_razao_quantis_M14.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(9,3.8))
ax.fill_between(c.raio_terra.to_numpy(),c.IC95_inf.to_numpy(),c.IC95_sup.to_numpy(),color='#ddaa7e',alpha=.4,label='IC pontual de 95%')
ax.plot(c.raio_terra,c.razao_Q90_Q10,color='#ae632d',lw=2,label='Q90/Q10 marginal')
ax.scatter(t.raio_terra,t.razao_Q90_Q10,color='#394f61',s=26,zorder=3,label='Raios de 1, 6, 12 e 15 R⊕')
ax.set_xscale('log');ax.set_xlabel('Raio (R⊕; escala logarítmica)');ax.set_ylabel('Q90/Q10 (fator adimensional)')
ax.set_ylim(bottom=1);ax.grid(alpha=.15);ax.legend(frameon=False,fontsize=9)
fig.tight_layout()
for ext in ('png','svg'):fig.savefig(F/f'A03_razao_quantis_M14.{ext}',dpi=220,bbox_inches='tight',facecolor='white')
plt.close(fig)
def fmt(v,n=2):return f'{v:.{n}f}'.replace('.',',')
ap=pd.DataFrame({'Raio (R⊕)':t.raio_terra.map(lambda x:fmt(x,0)),
 'Q90/Q10':t.razao_Q90_Q10.map(fmt),
 'IC 95%':[f'{fmt(a)}–{fmt(b)}' for a,b in zip(t.IC95_inf,t.IC95_sup)]})
cp=pd.DataFrame({'Raios (R⊕)':[f'{fmt(a,0)} → {fmt(b,0)}' for a,b in zip(k.raio_inicial,k.raio_final)],
 'F final / F inicial':k.F_final_sobre_inicial.map(fmt),
 'IC 95%':[f'{fmt(a)}–{fmt(b)}' for a,b in zip(k.IC95_inf,k.IC95_sup)],
 'p (Bonferroni–Holm)':k.p_Holm.map(lambda x:'<0,001' if x<.001 else fmt(x,3))})
ap.to_csv(T/'razao_quantis_M14_apresentacao.csv',index=False,encoding='utf-8-sig')
cp.to_csv(T/'contrastes_razao_M14_apresentacao.csv',index=False,encoding='utf-8-sig')
def rows(df):return '\n'.join(' & '.join(r).replace('→',r'$\to$')+r' \\' for r in df.itertuples(index=False,name=None))
(OUT/'tabelas/razao_quantis_M14.tex').write_text(r'''\begin{table}[H]
\centering\small
\caption{Razão marginal $F(R)=Q_{90}/Q_{10}$ e ICs pontuais de 95\%.}
\label{tab:razao_quant_M14}
\begin{tabular}{rrc}\toprule
Raio ($R_\oplus$) & $F(R)$ & IC 95\% \\
\midrule
'''+rows(ap)+r'''
\bottomrule\end{tabular}
\end{table}
\begin{table}[H]
\centering\small
\caption{Contrastes exploratórios entre razões $F(R)$ em diferentes raios.}
\label{tab:contrastes_razao_M14}
\begin{tabular}{lccc}\toprule
Raios ($R_\oplus$) & $F(R_b)/F(R_a)$ & IC 95\% & $p$ (Bonferroni--Holm) \\
\midrule
'''+rows(cp)+r'''
\bottomrule\end{tabular}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
A seta indica $R_a\to R_b$. Os ICs individuais consideram a covariância entre quantis e raios. Bonferroni--Holm ajusta os quatro testes de Wald.
\end{minipage}
\end{table}
''',encoding='utf-8')
print(ap.to_string(index=False));print(cp.to_string(index=False))
