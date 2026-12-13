"""Três painéis de quantis com ICs e tabela compacta; estatística calculada em R."""
from pathlib import Path
import os
import sys
import base64
sys.stdout.reconfigure(encoding='utf-8')
OUT = Path(__file__).resolve().parent.parent
DEST = OUT / 'resultados_selecionados'
T, F = DEST / 'tabelas', DEST / 'figuras'
os.environ['MPLCONFIGDIR'] = str(OUT / '.matplotlib')
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

c = pd.read_csv(T / 'curvas_IC95_quantis_M14.csv')
t = pd.read_csv(T / 'tabela_IC95_quantis_M14.csv')
v = pd.read_csv(T / 'validacao_IC95_quantis_M14.csv')
assert set(c.modelo) == {'M14'} and len(c) == 693
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12,
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, axs = plt.subplots(3, 1, figsize=(10.3, 11.2), sharex=True, sharey=True)
for ax, q, title, color in zip(axs, ['q10','q50','q90'],
      ['A. Q10 — percentil 10', 'B. Q50 — mediana', 'C. Q90 — percentil 90'],
      ['#218b82','#286794','#b4662f']):
    z = c.loc[c.quantil == q].sort_values('raio_terra')
    ax.fill_between(z.raio_terra.to_numpy(), z.IC95_inf.to_numpy(), z.IC95_sup.to_numpy(),
                    color=color, alpha=.25, label='IC pontual de 95%')
    ax.plot(z.raio_terra, z.massa, color=color, lw=2, label='Quantil marginal estimado')
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_title(title, loc='left', fontweight='bold', fontsize=13)
    ax.set_ylabel('Massa (M⊕; escala log)')
    ax.grid(alpha=.15); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=10, loc='upper left')
axs[-1].set_xlabel('Raio (R⊕; escala logarítmica)')
fig.suptitle('Quantis marginais da massa e ICs de 95% — M12',
             fontweight='bold', fontsize=16, y=.99)
fig.subplots_adjust(left=.12, right=.98, top=.94, bottom=.15, hspace=.28)
fig.text(.12, .025, 'ICs pelo método delta multivariado, com a covariância conjunta dos 14 parâmetros.\n'
    'Faixas de incerteza dos quantis: não representam intervalos de massas individuais.\n'
    'Mesmas escalas nos três painéis; ICs pontuais, condicionados ao modelo selecionado.',
    fontsize=10, color='#536371', linespacing=1.4)
name = 'A02_IC95_quantis_marginais_M14'
for ext in ('png', 'svg'):
    fig.savefig(F / f'{name}.{ext}', dpi=220, bbox_inches='tight', facecolor='white')
plt.close(fig)

def fmt(x, digits=2):
    return f'{x:,.{digits}f}'.replace(',', '_').replace('.', ',').replace('_', '.')

rows = []
for radius, z in t.groupby('raio_terra', sort=True):
    row = {'Raio (R⊕)': fmt(radius, 1)}
    z = z.set_index('quantil')
    for q in ('q10','q50','q90'):
        r = z.loc[q]
        row[f'{q.upper()} (IC 95%)'] = f'{fmt(r.massa)} ({fmt(r.IC95_inf)}–{fmt(r.IC95_sup)})'
    rows.append(row)
ap = pd.DataFrame(rows)
ap.to_csv(T / 'IC95_quantis_M14_apresentacao.csv', index=False, encoding='utf-8-sig')
body = '\n'.join(' & '.join(r) + r' \\' for r in ap.itertuples(index=False, name=None))
tex = r'''\begin{table}[htbp]
\centering\footnotesize
\caption{Quantis marginais da massa e seus intervalos de confiança pontuais de 95\%.}
\label{tab:IC_quantis_M14}
\setlength{\tabcolsep}{3pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrr@{}}
\toprule
Raio ($R_\oplus$) & $Q_{10}$ (IC 95\%) & $Q_{50}$ (IC 95\%) & $Q_{90}$ (IC 95\%) \\
\midrule
''' + body + r'''
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Estimativas e limites de confiança em $M_\oplus$. ICs pelo método delta multivariado na escala de $\log_{10}M$, transformados para massas terrestres. Cada intervalo quantifica a incerteza de um quantil marginal em dado raio. ICs pontuais, condicionados ao M12, sem incorporar a seleção do modelo. Os resultados para $Q_{90}/Q_{10}$ estão na Seção~\ref{sec:largura_relativa}.
\end{minipage}
\end{table}
'''
(OUT / 'tabelas/IC95_quantis_M14.tex').write_text(tex, encoding='utf-8')
im = 'data:image/png;base64,' + base64.b64encode((F / f'{name}.png').read_bytes()).decode()
page = '''<!doctype html><html lang="pt-BR"><meta charset="utf-8"><title>ICs dos quantis — M12</title>
<style>body{font:16px/1.6 system-ui;max-width:1100px;margin:30px auto;padding:0 20px;color:#25394a}img{width:100%}table{border-collapse:collapse;font-size:14px;width:100%}td,th{padding:8px;border-bottom:1px solid #ddd;text-align:right}th{background:#edf3f6}</style>
<h1>Q10, Q50 e Q90 marginais com IC de 95%</h1><p>Modelo M12: 953 planetas, 859 estrelas, 14 parâmetros.
ICs pontuais pelo delta multivariado na escala log, transformados para M⊕. Nenhum reajuste.
Os ICs descrevem a incerteza dos quantis; não são intervalos de massas individuais.</p>'''
page += ap.to_html(index=False, border=0) + f'<img src="{im}">'
page += '<h2>Validação numérica</h2>' + v.to_html(index=False, border=0) + '</html>'
(DEST / 'IC95_quantis_M14.html').write_text(page, encoding='utf-8')
print(ap.to_string(index=False))
print('Painel triplo e tabela compacta de oito raios preparados.')
