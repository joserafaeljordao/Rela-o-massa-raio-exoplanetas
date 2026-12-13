"""Apresenta quantis já calculados em R; não ajusta modelos ou calcula ICs."""
from pathlib import Path
import os
import sys
import base64

sys.stdout.reconfigure(encoding='utf-8')
OUT = Path(__file__).resolve().parent.parent
DEST = OUT / 'resultados_selecionados'
T = DEST / 'tabelas'
F = DEST / 'figuras'
os.environ['MPLCONFIGDIR'] = str(OUT / '.matplotlib')
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

c = pd.read_csv(T / 'curvas_quantis_marginais_M14.csv')
t = pd.read_csv(T / 'interpretacao_quantis_M14.csv')
d = pd.read_csv(T / 'residuos_modelo_final.csv')
old = pd.read_csv(T / 'curvas_resultados_modelo_final.csv')
audit = pd.read_csv(T / 'validacao_quantis_M14.csv')
assert set(c.modelo) == {'M14'} and len(d) == 953 and d.host_name.nunique() == 859
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12,
                     'axes.spines.top': False, 'axes.spines.right': False})

def save(fig, name):
    for ext in ('png', 'svg'):
        fig.savefig(F / f'{name}.{ext}', dpi=220, bbox_inches='tight', facecolor='white')
    plt.close(fig)

x = c.raio_terra.to_numpy()
fig, ax = plt.subplots(figsize=(9.6, 5.7), layout='constrained')
p80 = ax.fill_between(x, c.q10_massa.to_numpy(), c.q90_massa.to_numpy(),
    color='#e9ae78', alpha=.55, label='80% centrais das massas (Q10–Q90)', zorder=1)
pts = ax.scatter(d.raio_terra, d.massa_terra, s=13, color='#77848d', alpha=.38,
    edgecolors='none', label='Planetas observados', zorder=2, rasterized=True)
ic = ax.fill_between(x, c.mediana_IC95_inf.to_numpy(), c.mediana_IC95_sup.to_numpy(),
    color='#4385b1', alpha=.65, label='IC pontual de 95% da mediana', zorder=3)
line, = ax.plot(x, c.mediana_massa, color='#193b56', lw=2,
    label='Mediana marginal (Q50)', zorder=4)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('Raio (R⊕; escala logarítmica)')
ax.set_ylabel('Massa (M⊕; escala logarítmica)')
ax.set_title('M12: mediana e faixa central de 80% das massas', loc='left',
             fontweight='bold', pad=14)
ax.legend([pts, line, p80, ic], [p.get_label() for p in (pts, line, p80, ic)],
          frameon=False, fontsize=10, loc='upper left')
ax.grid(alpha=.15)
save(fig, 'R01_quantis_marginais_M14')

fig, ax = plt.subplots(figsize=(9, 3.4))
ax.fill_between(old.raio_terra.to_numpy(), old.DP_IC95_inf.to_numpy(), old.DP_IC95_sup.to_numpy(),
                color='#8fb6ca', alpha=.5, label='IC pontual de 95%')
ax.plot(old.raio_terra, old.DP_residual_log, color='#32789e', lw=2,
        label='DP residual de log₁₀(massa / M⊕)')
ax.set(xlabel='Raio (R⊕; escala logarítmica)', ylabel='DP residual de log₁₀(massa / M⊕)')
ax.set_xscale('log'); ax.grid(alpha=.15); ax.legend(frameon=False, fontsize=10)
fig.tight_layout()
save(fig, 'A01_DP_log_M14')

def fmt(v, digits=2):
    return f'{v:,.{digits}f}'.replace(',', '_').replace('.', ',').replace('_', '.')

tab = t.loc[t.incluir_tabela_principal].copy()
ap = pd.DataFrame({
    'Raio (R⊕)': tab.raio_terra.map(lambda v: fmt(v, 1)),
    'Mediana (M⊕)': tab.mediana_massa.map(fmt),
    'IC 95% da mediana': [f'{fmt(a)}–{fmt(b)}' for a,b in zip(tab.mediana_IC95_inf, tab.mediana_IC95_sup)],
    'Q10 (M⊕)': tab.q10_massa.map(fmt),
    'Q90 (M⊕)': tab.q90_massa.map(fmt),
    'Q90/Q10': tab.razao_Q90_Q10.map(fmt)})
ap.to_csv(T / 'interpretacao_quantis_M14_apresentacao.csv', index=False, encoding='utf-8-sig')
rows = [' & '.join(row) + r' \\' for row in ap.itertuples(index=False, name=None)]
tex = r'''\begin{table}[htbp]
\centering\small
\caption{Mediana e percentis 10 e 90 da distribuição marginal ajustada da massa.}
\label{tab:quantis_M14}
\setlength{\tabcolsep}{4pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}rrrrrr@{}}
\toprule
Raio ($R_\oplus$) & Mediana ($M_\oplus$) & IC 95\% da mediana & $Q_{10}$ ($M_\oplus$) & $Q_{90}$ ($M_\oplus$) & $Q_{90}/Q_{10}$ \\
\midrule
''' + '\n'.join(rows) + r'''
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Quantis marginais do M12, integrando o intercepto aleatório por estrela. IC da mediana pelo método delta multivariado. $Q_{10}$ e $Q_{90}$ delimitam os 80\% centrais das massas com parâmetros fixos. $Q_{90}/Q_{10}$ é adimensional. Os raios tabulados têm de NMIN a NMAX observações em uma vizinhança de $\pm0{,}1$ em $\log_{10}R$.
\end{minipage}
\end{table}
'''
tex = tex.replace('NMIN', str(tab.n_vizinhanca_log01.min()))
tex = tex.replace('NMAX', str(tab.n_vizinhanca_log01.max()))
(OUT / 'tabelas/resultados_quantis_M14.tex').write_text(tex, encoding='utf-8')

coefs = pd.read_csv(T / 'coeficientes_modelo_final.csv')
names = [r'$\beta_0$', r'$\beta_1$', r'$\beta_2$', r'$\beta_3$', r'$\beta_4$', r'$\beta_5$',
         r'$\ln\tau$', r'$\gamma_0$', r'$\gamma_1$', r'$\delta_1$', r'$\delta_2$', r'$\delta_3$',
         r'$\alpha$', r'$\ln(\nu-2)$']
assert len(coefs) == len(names) == 14
rows = [f'{name} & {fmt(r.estimativa,4)} & {fmt(r.inferior,4)} & {fmt(r.superior,4)} ' + r'\\'
        for name, r in zip(names, coefs.itertuples())]
(OUT / 'tabelas/coeficientes_tecnicos_M14.tex').write_text(r'''\begin{table}[htbp]
\centering\small
\caption{Parâmetros do M12 nas escalas de estimação.}
\label{tab:coeficientes_tecnicos}
\begin{tabular}{lrrr}
\toprule
Parâmetro & Estimativa & Limite inferior (95\%) & Limite superior (95\%) \\
\midrule
''' + '\n'.join(rows) + r'''
\bottomrule
\end{tabular}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Intervalos já calculados para os coeficientes do M12. Os parâmetros $\beta_k$ descrevem conjuntamente a média de $\log_{10}(M/M_\oplus)$; $\gamma_0$, $\gamma_1$ e $\delta_r$ descrevem o logaritmo natural de seu DP residual. As bases e os nós são descritos neste apêndice. Os ICs nas escalas transformadas de $\tau$ e $\nu$ constam do texto.
\end{minipage}
\end{table}
''', encoding='utf-8')

def picture(name):
    return '<img src="data:image/png;base64,' + base64.b64encode((F / f'{name}.png').read_bytes()).decode() + '">'
page = '''<!doctype html><html lang="pt-BR"><meta charset="utf-8"><title>M12 — interpretação por quantis</title>
<style>body{font:16px/1.6 system-ui,sans-serif;max-width:1100px;margin:30px auto;padding:0 20px;color:#25394a}img{width:100%}table{border-collapse:collapse;width:100%}td,th{border-bottom:1px solid #ddd;padding:8px;text-align:right}th{background:#eef4f7}</style>
<h1>M12: mediana e quantis marginais da massa</h1>
<p>953 objetos, 859 estrelas, 14 parâmetros.
Faixa laranja: 80% centrais das massas; faixa azul: IC pontual de 95% da mediana.
Q10 e Q90 calculados por inversão da CDF marginal. ICs individuais dos quantis e ICs e contrastes de Q90/Q10 no material complementar.</p>'''
page += picture('R01_quantis_marginais_M14') + ap.to_html(index=False, border=0)
page += '<p>Erros máximos da CDF e rastreabilidade:</p>' + audit.to_html(index=False, border=0)
page += '<h2>Complemento técnico: DP do logaritmo</h2>' + picture('A01_DP_log_M14') + '</html>'
page = page.replace('</html>', '<p><a href="IC95_quantis_M14.html">Abrir os três quantis com seus ICs de 95% e tabela compacta.</a></p></html>')
(DEST / 'interpretacao_quantis_M14.html').write_text(page, encoding='utf-8')
print(ap.to_string(index=False))
print('Apresentação M12: faixa central de 80%, IC da mediana e complemento técnico preparados.')
