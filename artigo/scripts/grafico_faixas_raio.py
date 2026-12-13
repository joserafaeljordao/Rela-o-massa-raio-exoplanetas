"""Figura descritiva: raio no eixo x, log-massa resumida por faixas de raio.
As estatísticas são lidas dos resultados calculados em R.
"""
from pathlib import Path
import os
import sys
sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(__file__).resolve().parent.parent
os.environ['MPLCONFIGDIR'] = str(ROOT / '.matplotlib')
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

T = ROOT / 'resultados_selecionados/tabelas'
F = ROOT / 'resultados_selecionados/figuras'
d = pd.read_csv(T / 'T08_planetas_faixas_raio.csv')
s = pd.read_csv(T / 'T08_faixas_raio.csv')
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12,
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, (ax, bx) = plt.subplots(2, 1, figsize=(11.5, 8.2), sharex=True,
                             gridspec_kw={'height_ratios': [2, 1], 'hspace': .24})
for a in (ax, bx):
    for row in s.itertuples():
        if row.faixa % 2 == 1:
            a.axvspan(row.log_raio_limite_inferior, row.log_raio_limite_superior,
                      color='#e7f0f7', alpha=.65, zorder=0)
        a.axvline(row.log_raio_limite_inferior, color='#cbd5df', ls=':', lw=.9)
    a.set_xlim(s.log_raio_limite_inferior.iloc[0], s.log_raio_limite_superior.iloc[-1])
    a.grid(alpha=.15)
    a.set_axisbelow(True)
ax.scatter(d.log_raio, d.log_massa, s=15, color='#8b9ba9', alpha=.27,
           edgecolors='none', zorder=2)
ax.errorbar(s.log_raio_centro_faixa, s.log_massa_mediana,
    yerr=[s.log_massa_mediana-s.log_massa_q1, s.log_massa_q3-s.log_massa_mediana],
    fmt='o', color='#2c68a4', markersize=8, capsize=5, lw=2,
    label='Mediana e intervalo Q1–Q3', zorder=3)
ax.set_ylim(-.7, 4.5)
for row in s.itertuples():
    ax.text(row.log_raio_centro_faixa, 4.36, f'Faixa {row.faixa}\nn = {row.n_objetos}',
            ha='center', va='top', color='#536b83', fontsize=11)
ax.set_ylabel('log₁₀(massa / M⊕)')
ax.set_title('A. Posição e dispersão da massa por faixa de raio', loc='left', fontweight='bold')
ax.legend(frameon=False, loc='lower right', fontsize=10)
bx.plot(s.log_raio_centro_faixa, s.log_massa_dp_amostral, 'o--',
        color='#128b83', markersize=7, lw=1.5)
for row in s.itertuples():
    bx.annotate(f'{row.log_massa_dp_amostral:.3f}'.replace('.', ','),
         (row.log_raio_centro_faixa, row.log_massa_dp_amostral),
         xytext=(0, 10), textcoords='offset points', ha='center', color='#128b83', fontsize=11)
bx.set_ylim(0, 1.22 * s.log_massa_dp_amostral.max())
bx.set_title('B. Variabilidade descritiva do logaritmo da massa', loc='left', fontweight='bold')
bx.set_ylabel('DP de log₁₀(massa / M⊕)')
bx.set_xticks(s.log_raio_centro_faixa, s.faixa_rotulo, fontsize=10)
bx.set_xlabel('Faixas de raio (R⊕); igual amplitude em log₁₀(raio / R⊕)', labelpad=10)
fig.suptitle('Massas planetárias em seis faixas de raio', fontweight='bold', fontsize=18, y=.99)
fig.text(.11, .025, 'Barras: primeiro e terceiro quartis, sem ajuste de regressão.\n'
    'O DP por faixa inclui a mudança da massa ao longo da faixa e a variação entre planetas.',
    color='#536b83', fontsize=10, linespacing=1.5)
fig.subplots_adjust(left=.11, right=.98, top=.88, bottom=.16)
for ext in ('png', 'svg'):
    fig.savefig(F / f'F06_massas_seis_faixas_raio.{ext}', dpi=220,
                bbox_inches='tight', facecolor='white')
plt.close(fig)
print('Figura F06 corrigida: massa por seis faixas de raio.')
