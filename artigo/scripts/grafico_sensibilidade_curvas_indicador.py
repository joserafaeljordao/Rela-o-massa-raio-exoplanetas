"""Compara as curvas do M14 e da extensão padronizada por estrela."""
import os
from pathlib import Path

ARTIGO = Path(__file__).resolve().parent.parent
DEST = ARTIGO / "resultados_selecionados" / "sensibilidade_indicador_repeticao"
os.environ["MPLCONFIGDIR"] = str(ARTIGO / ".matplotlib")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import pandas as pd

dados = pd.read_csv(DEST / "curvas_sensibilidade.csv")
estilos = {
    "M14": ("#264d70", "-", "M12"),
    "padronizada": ("#a34d29", "--", "Com indicador, padronizado por estrela"),
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
})
fig, (ax, bx) = plt.subplots(2, 1, figsize=(8.7, 7), sharex=True)
fig.subplots_adjust(left=.13, right=.96, top=.88, bottom=.17, hspace=.28)
fig.legend(
    handles=[plt.Line2D([], [], color=cor, linestyle=ls, lw=2, label=nome)
             for cor, ls, nome in estilos.values()],
    loc="upper center", bbox_to_anchor=(.55, .973), ncols=2, frameon=False,
)
for ajuste, (cor, estilo, _) in estilos.items():
    c = dados.loc[dados.ajuste.eq(ajuste)]
    r = c.raio_terra.to_numpy()
    for eixo, campo, inf, sup in [
        (ax, "mediana", "mediana_inf", "mediana_sup"),
        (bx, "F", "F_inf", "F_sup"),
    ]:
        eixo.fill_between(r, c[inf].to_numpy(), c[sup].to_numpy(),
                          color=cor, alpha=.12, linewidth=0, zorder=1)
        eixo.plot(r, c[campo], color=cor, linestyle=estilo, lw=2, zorder=3)
    pontos = c.loc[c.raio_terra.isin([1, 6, 12, 15])]
    bx.scatter(pontos.raio_terra, pontos.F, color=cor, s=18, zorder=4)

ax.set(yscale="log", ylabel=r"Massa mediana ($M_\oplus$)")
ax.set_title("A. Massa mediana", loc="left", fontweight="bold")
bx.set(ylabel=r"Razão $Q_{90}/Q_{10}$", xlabel=r"Raio ($R_\oplus$), escala logarítmica")
bx.set_title("B. Dispersão relativa da massa", loc="left", fontweight="bold")
for eixo in (ax, bx):
    eixo.set(xscale="log", xlim=(.67, 23))
    eixo.xaxis.set_major_locator(FixedLocator([.7, 1, 2, 3, 6, 12, 15, 22]))
    eixo.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}".replace(".", ",")))
    eixo.xaxis.set_minor_locator(NullLocator())
    eixo.grid(color="#e0e7eb", linewidth=.7)
    eixo.set_axisbelow(True)
fig.text(.13, .045,
         "Bandas: ICs pontuais de 95%, calculados dentro de cada ajuste.\n"
         "A padronização usa a mesma proporção de estrelas com repetição em todos os raios (70 de 859).",
         color="#455969", fontsize=9, linespacing=1.4)

for extensao in ("png", "svg"):
    fig.savefig(DEST / f"curvas_sensibilidade_indicador.{extensao}", dpi=220, facecolor="white")
plt.close(fig)
