"""Compara as curvas dos modelos congelados a partir dos resultados de R."""
import os
from pathlib import Path

ARTIGO = Path(__file__).resolve().parent.parent
RESULTADOS = ARTIGO / "resultados_selecionados"
os.environ["MPLCONFIGDIR"] = str(ARTIGO / ".matplotlib")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import pandas as pd

curvas = pd.read_csv(RESULTADOS / "tabelas" / "comparacao_curvas_M02_M14.csv")
planetas = pd.read_csv(RESULTADOS / "tabelas" / "T08_planetas_faixas_raio.csv")
estilos = {
    "M02": ("#ae4e25", "M02 · Normal linear em log–log"),
    "M14": ("#175c91", "M12 · t assimétrica com splines"),
}
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
})
fig, eixos = plt.subplots(2, 2, figsize=(10.5, 7.7), sharex=True, sharey=True)
fig.subplots_adjust(left=.09, right=.98, top=.82, bottom=.145, hspace=.32, wspace=.09)
for coluna, (modelo, (cor, nome)) in enumerate(estilos.items()):
    mediana, distribuicao = eixos[:, coluna]
    curva = curvas.loc[curvas.modelo.eq(modelo)]
    raio = curva.raio_terra.to_numpy()
    mediana.set_title(nome, color=cor, fontweight="bold", pad=13)
    distribuicao.scatter(
        planetas.raio_terra, planetas.massa_terra, s=9, color="#677780",
        alpha=.26, linewidths=0, zorder=3,
    )
    mediana.fill_between(
        raio, curva.mediana_IC95_inf.to_numpy(), curva.mediana_IC95_sup.to_numpy(),
        facecolor=cor, alpha=.29, linewidth=0, zorder=2,
    )
    distribuicao.fill_between(
        raio, curva.q10_massa.to_numpy(), curva.q90_massa.to_numpy(),
        facecolor=cor, alpha=.18, linewidth=0, zorder=2,
    )
    for eixo in (mediana, distribuicao):
        eixo.plot(raio, curva.mediana_massa, color=cor, lw=1.55, zorder=5)
    for limite in ("q10_massa", "q90_massa"):
        distribuicao.plot(
            raio, curva[limite], color=cor, linestyle="--", lw=1, zorder=4,
        )

for eixo in eixos.flat:
    eixo.set(xscale="log", yscale="log", xlim=(.66, 23.5), ylim=(.2, 11000))
    eixo.xaxis.set_major_locator(FixedLocator([.7, 1, 2, 5, 10, 22]))
    eixo.yaxis.set_major_locator(FixedLocator([.3, 1, 10, 100, 1000, 10000]))
    eixo.xaxis.set_minor_locator(NullLocator())
    eixo.yaxis.set_minor_locator(NullLocator())
    eixo.xaxis.set_major_formatter(FuncFormatter(lambda valor, _: f"{valor:g}".replace(".", ",")))
    eixo.yaxis.set_major_formatter(FuncFormatter(lambda valor, _: f"{valor:g}".replace(".", ",")))
    eixo.grid(color="#e2e7eb", lw=.7)
    eixo.set_axisbelow(True)

for eixo in eixos[:, 0]:
    eixo.set_ylabel(r"Massa ($M_\oplus$)")
fig.supxlabel(r"Raio ($R_\oplus$)", x=.535, y=.085)
fig.text(.09, .94, "A. Massa mediana e IC pontual de 95%", fontweight="bold", fontsize=13)
fig.text(.09, .459, "B. Faixa central de 80% das massas", fontweight="bold", fontsize=13)
fig.text(
    .09, .024,
    "Linha contínua: mediana. Na linha inferior, os tracejados marcam Q10 e Q90 e os pontos são os planetas observados.\n"
    "Todos os gráficos usam as mesmas escalas logarítmicas. A faixa de 80% usa os parâmetros ajustados de cada modelo.",
    fontsize=9, color="#414d57", linespacing=1.4,
)
for extensao in ("png", "svg"):
    fig.savefig(
        RESULTADOS / "figuras" / f"comparacao_curvas_M02_M14.{extensao}",
        dpi=230, facecolor="white",
    )
plt.close(fig)
