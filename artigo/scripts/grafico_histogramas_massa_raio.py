"""Apresenta os quatro histogramas com as frequências calculadas em R."""
from pathlib import Path
import os

ARTIGO = Path(__file__).resolve().parent.parent
RESULTADOS = ARTIGO / "resultados_selecionados"
os.environ["MPLCONFIGDIR"] = str(ARTIGO / ".matplotlib")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
import pandas as pd

contagens = pd.read_csv(RESULTADOS / "tabelas" / "histogramas_massa_raio.csv")
paineis = [
    ("massa_terra", "A. Massa", r"Massa ($M_\oplus$)", "#326e9c"),
    ("raio_terra", "B. Raio", r"Raio ($R_\oplus$)", "#21877d"),
    ("log_massa", "C. Logaritmo da massa", r"$\log_{10}(M/M_\oplus)$", "#326e9c"),
    ("log_raio", "D. Logaritmo do raio", r"$\log_{10}(R/R_\oplus)$", "#21877d"),
]
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
})
fig, eixos = plt.subplots(2, 2, figsize=(9.3, 5.4), layout="constrained")
for eixo, (variavel, titulo, rotulo, cor) in zip(eixos.flat, paineis):
    faixas = contagens.loc[contagens.variavel.eq(variavel)]
    eixo.bar(
        faixas.inferior,
        faixas.planetas,
        width=faixas.superior - faixas.inferior,
        align="edge",
        color=cor,
        edgecolor="white",
        linewidth=0.6,
    )
    eixo.set_title(titulo, loc="left", fontweight="bold")
    eixo.set_xlabel(rotulo)
    eixo.set_ylabel("Planetas por classe")
    eixo.set_ylim(bottom=0)
    eixo.xaxis.set_major_locator(MaxNLocator(nbins=6))
    eixo.xaxis.set_major_formatter(FuncFormatter(lambda valor, _: f"{valor:.5g}".replace(".", ",")))
    eixo.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    eixo.grid(axis="y", color="#dbe2e8", linewidth=0.7)
    eixo.set_axisbelow(True)

for extensao in ("png", "svg"):
    fig.savefig(RESULTADOS / "figuras" / f"F07_histogramas_massa_raio.{extensao}",
                dpi=230, facecolor="white")
plt.close(fig)
