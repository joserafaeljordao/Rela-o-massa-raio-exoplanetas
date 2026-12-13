"""Compara os diagnósticos do M14 com a extensão exploratória."""
import os
from pathlib import Path

ARTIGO = Path(__file__).resolve().parent.parent
RESULTADOS = ARTIGO / "resultados_selecionados"
BASE = RESULTADOS / "diagnostico_efeito_estrela"
NOVO = RESULTADOS / "sensibilidade_indicador_repeticao"
os.environ["MPLCONFIGDIR"] = str(ARTIGO / ".matplotlib")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import pandas as pd

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "axes.spines.top": False, "axes.spines.right": False,
})
origens = [
    (BASE, "A. M12", "#246797"),
    (NOVO, "B. M12 com indicador", "#24766a"),
]
qq = [
    pd.read_csv(pasta / "qq_simulado.csv").query("grupo == 'repetidas'")
    for pasta, _, _ in origens
]
valores = pd.concat(qq)[["esperado", "observado", "inf", "sup"]].to_numpy()
limites = (valores.min() - .018, valores.max() + .018)
fig = plt.figure(figsize=(10.2, 7.5))
grade = fig.add_gridspec(2, 2, height_ratios=(1.45, 1), hspace=.54, wspace=.18,
                        left=.10, right=.97, top=.84, bottom=.14)
fig.suptitle("Efeito do indicador de repetição nos diagnósticos", x=.10, y=.965,
             ha="left", fontweight="bold", fontsize=16)
fig.text(.10, .91, "QQ dos efeitos estimados nas 70 estrelas com mais de um planeta na amostra",
         color="#405566", fontsize=11)
decimal = FuncFormatter(lambda x, _: f"{x:g}".replace(".", ","))

for coluna, ((pasta, titulo, cor), pontos) in enumerate(zip(origens, qq)):
    eixo = fig.add_subplot(grade[0, coluna])
    p = pd.read_csv(pasta / "resumo_testes.csv").p_QQ_repetidas.iloc[0]
    eixo.fill_between(pontos.esperado.to_numpy(), pontos.inf.to_numpy(),
                      pontos.sup.to_numpy(), color=cor, alpha=.21, linewidth=0)
    eixo.plot(limites, limites, linestyle="--", color="#616974", lw=1)
    eixo.scatter(pontos.esperado, pontos.observado, color=cor, s=12, zorder=3)
    eixo.set(xlim=limites, ylim=limites, xlabel="Quantis simulados")
    if coluna == 0:
        eixo.set_ylabel("Quantis observados")
    eixo.set_title(titulo, loc="left", fontweight="bold", color=cor)
    eixo.text(.05, .92, f"p simulado = {p:.4g}".replace(".", ","),
              transform=eixo.transAxes, fontsize=10, va="top")
    eixo.xaxis.set_major_formatter(decimal)
    eixo.yaxis.set_major_formatter(decimal)
    eixo.grid(color="#e0e7eb", lw=.7)
    eixo.set_axisbelow(True)

eixo = fig.add_subplot(grade[1, :])
posicao = eixo.get_position()
eixo.set_position([.23, posicao.y0, posicao.x1 - .23, posicao.height])
residuos = pd.read_csv(NOVO / "resumo_residuos.csv")
grupos = ["uma", "repetidas", "pequenos"]
eixo.axvline(0, color="#616974", linestyle="--", lw=1)
for grupo_i, grupo in enumerate(grupos):
    valores = residuos.loc[residuos.grupo.eq(grupo), "mediana"]
    eixo.plot(valores, [grupo_i, grupo_i], lw=1.35, color="#a2adb5")
for modelo, (_, titulo, cor) in zip(("M14", "M14 + indicador"), origens):
    valores = residuos.loc[residuos.modelo.eq(modelo)]
    medianas = valores.set_index("grupo").loc[grupos, "mediana"]
    eixo.scatter(medianas, range(len(grupos)), color=cor, s=60, zorder=3, label=titulo[3:])
eixo.set_yticks(range(len(grupos)), ["Um planeta por estrela", "Estrelas com repetição",
                                    "Raios abaixo de 1,5 R⊕"])
eixo.invert_yaxis()
eixo.set_ylim(2.45, -.45)
eixo.set_xlabel("Mediana do resíduo quantílico")
eixo.set_title("C. Resíduos dos planetas por grupo", loc="left", fontweight="bold")
eixo.xaxis.set_major_formatter(decimal)
eixo.grid(axis="x", color="#e0e7eb", lw=.7)
eixo.set_axisbelow(True)
eixo.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 1.02),
            ncols=2, fontsize=9, borderaxespad=0)
fig.text(.10, .04,
         "As bandas dos QQs são referências pontuais de 95% obtidas por simulação, com parâmetros fixos.\n"
         "No painel C, os segmentos ligam as duas medianas dentro de cada grupo.",
         fontsize=9, color="#405566")

for extensao in ("png", "svg"):
    fig.savefig(NOVO / f"comparacao_diagnosticos_indicador.{extensao}", dpi=220, facecolor="white")
plt.close(fig)
