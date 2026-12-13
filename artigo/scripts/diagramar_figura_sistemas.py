"""Reorganiza F05 em duas colunas para leitura no artigo; mesmos planetas."""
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
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

d = pd.read_csv(ROOT / 'resultados_selecionados/tabelas/residuos_modelo_final.csv')
g = pd.read_csv(ROOT.parent / 'insumos/descritiva_PlanetS/tabelas/variacao_por_estrela.csv')
g = g.loc[g.n_planetas > 1].sort_values(['n_planetas', 'raio_mediana'], ascending=[False, True])
assert len(g) == 70 and g.n_planetas.sum() == 164
assert set(g.host_name) == set(d.loc[d.n_planetas_estrela > 1, 'host_name'])

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11,
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, axs = plt.subplots(1, 2, figsize=(10.7, 12.3), sharex=True)
norm = Normalize(vmin=d.log_massa.min(), vmax=d.log_massa.max())
for ax, groups in zip(axs, [g.iloc[:35], g.iloc[35:]]):
    labels = []
    for y, row in enumerate(groups.itertuples()):
        z = d.loc[d.host_name == row.host_name]
        assert len(z) == row.n_planetas
        ax.plot([row.raio_min, row.raio_max], [y, y], color='#9cabbc', lw=1.1, zorder=1)
        ax.scatter(z.raio_terra, [y] * len(z), c=z.log_massa, norm=norm,
                   cmap='viridis', s=29, edgecolors='none', zorder=2)
        labels.append(f'{row.host_name} ({row.n_planetas})')
    ax.set_yticks(range(35), labels)
    ax.set_ylim(34.8, -0.8)
    ax.set_xscale('log')
    ax.set_xlim(0.65, 23)
    ax.grid(axis='x', alpha=.15)
    ax.set_axisbelow(True)
    ax.tick_params(axis='y', labelsize=10)
    ax.set_xlabel('Raio (R⊕; escala log)')
fig.subplots_adjust(left=.18, right=.98, top=.97, bottom=.13, wspace=.98)
cax = fig.add_axes([.24, .052, .65, .014])
cb = fig.colorbar(ScalarMappable(norm=norm, cmap='viridis'), cax=cax, orientation='horizontal')
cb.set_label('log₁₀(massa / M⊕)', labelpad=3)
out = ROOT / 'resultados_selecionados/figuras/F05_raios_por_estrela_artigo'
for ext in ('png', 'svg'):
    fig.savefig(out.with_suffix('.' + ext), dpi=220, bbox_inches='tight', facecolor='white')
plt.close(fig)
print('F05 diagramada em duas colunas, com 70 estrelas e 164 planetas.')
