"""Mostra o tamanho dos sistemas da amostra e a amplitude interna dos raios."""
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent.parent
systems = pd.read_csv(ROOT.parent / "insumos/descritiva_PlanetS/tabelas/variacao_por_estrela.csv")
sizes = systems.n_planetas.value_counts().sort_index()
multi = systems.loc[systems.n_planetas > 1]
fig, (left, right) = plt.subplots(1, 2, figsize=(10.6, 3.9), layout="constrained")
left.bar(sizes.index, sizes, color="#356993", width=.7)
left.set(xlabel="Planetas registrados por estrela", ylabel="Estrelas (escala logarítmica)",
         yscale="log", title="A. Tamanho dos sistemas", ylim=(.8, 2400),
         xticks=range(1, int(sizes.index.max()) + 1))
for size, count in sizes.items():
    left.annotate(str(count), (size, count), (0, 4), textcoords="offset points", ha="center")
right.hist(np.log10(multi.razao_raio_max_min), bins=16, color="#228b83", edgecolor="white")
right.set(xlabel="log₁₀(maior raio / menor raio)", ylabel="Estrelas",
          title=f"B. Variação de raio nos {len(multi)} sistemas com repetição")
for ax in (left, right):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=.18)
    ax.set_axisbelow(True)
out = ROOT / "resultados_selecionados/figuras/F04_estrutura_e_variacao_interna"
for ext in (".png", ".svg"):
    fig.savefig(out.with_suffix(ext), dpi=220, facecolor="white")
plt.close(fig)
