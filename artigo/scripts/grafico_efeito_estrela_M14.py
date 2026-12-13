"""Apresenta em Python os diagnósticos calculados em R para o efeito de estrela."""
import os
from pathlib import Path

ARTIGO = Path(__file__).resolve().parent.parent
DESTINO = ARTIGO / "resultados_selecionados" / "diagnostico_efeito_estrela"
os.environ["MPLCONFIGDIR"] = str(ARTIGO / ".matplotlib")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, PercentFormatter
import pandas as pd

qq = pd.read_csv(DESTINO / "qq_simulado.csv")
efeitos = pd.read_csv(DESTINO / "efeitos_condicionais.csv")
correlacao = pd.read_csv(DESTINO / "correlacao_mesmo_raio.csv")
repetidas = efeitos.loc[efeitos.n.gt(1)].sort_values("media_condicional")
valores_qq = qq[["esperado", "observado", "inf", "sup"]].to_numpy()
limites_qq = (valores_qq.min() - .02, valores_qq.max() + .02)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
})
azul = "#20628c"
verde = "#277d76"
fig, eixos = plt.subplots(2, 2, figsize=(11, 7.5))
fig.subplots_adjust(left=.09, right=.97, bottom=.17, top=.88, wspace=.28, hspace=.52)
fig.suptitle("Diagnóstico do intercepto por estrela no M12", x=.09, y=.97,
             ha="left", fontsize=16, fontweight="bold")

for eixo, grupo, titulo, cor in [
    (eixos[0, 0], "todas", "A. QQ simulado · 859 estrelas", azul),
    (eixos[0, 1], "repetidas", "B. QQ simulado · 70 estrelas com repetição", verde),
]:
    pontos = qq.loc[qq.grupo.eq(grupo)]
    eixo.fill_between(pontos.esperado.to_numpy(), pontos.inf.to_numpy(),
                      pontos.sup.to_numpy(), facecolor=cor, alpha=.19, linewidth=0)
    eixo.plot(limites_qq, limites_qq, color="#5f666b", linewidth=1, linestyle="--")
    eixo.plot(pontos.esperado, pontos.observado, ".", markersize=3,
              color=cor, alpha=.9)
    eixo.set(xlim=limites_qq, ylim=limites_qq,
             xlabel="Quantis simulados sob o M12",
             ylabel="Quantis observados")
    eixo.set_title(titulo, loc="left", fontweight="bold")

eixo = eixos[1, 0]
ordem = range(1, len(repetidas) + 1)
eixo.vlines(ordem, repetidas.ICcond_inf, repetidas.ICcond_sup,
            color="#9db8bb", alpha=.85, linewidth=.9)
eixo.scatter(ordem, repetidas.media_condicional, s=11, color=verde, zorder=3)
eixo.axhline(0, color="#5f666b", linestyle="--", linewidth=1)
eixo.set(xlabel="Estrelas ordenadas pela estimativa",
         ylabel="Efeito em log₁₀ da massa", xlim=(0, len(repetidas) + 1))
eixo.set_title("C. Efeitos e intervalos condicionais de 95%", loc="left", fontweight="bold")

eixo = eixos[1, 1]
eixo.plot(correlacao.raio_terra, correlacao.correlacao, color=azul, lw=2)
eixo.set(xscale="log", ylim=(0, 1), xlabel=r"Raio comum aos dois planetas ($R_\oplus$)",
         ylabel="Correlação na log-massa")
eixo.set_xticks([.7, 1, 2, 5, 10, 15, 22])
eixo.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}".replace(".", ",")))
eixo.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
eixo.set_title("D. Correlação prevista para a mesma estrela", loc="left", fontweight="bold")

for eixo in eixos.flat:
    eixo.grid(color="#e0e7ec", lw=.7)
    eixo.set_axisbelow(True)
for eixo in [*eixos[0], eixos[1, 0]]:
    eixo.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.1f}".replace(".", ",")))
for eixo in eixos[0]:
    eixo.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.1f}".replace(".", ",")))

fig.text(.09, .036,
         "A–B. As bandas mostram os 95% centrais da referência simulada em cada posição do QQ.\n"
         "C. Os intervalos usam os planetas de cada estrela e mantêm fixos os parâmetros do M12.\n"
         "D. A curva representa a correlação do modelo para dois planetas de mesmo raio.",
         fontsize=9, color="#414e58", linespacing=1.4)
for extensao in ("png", "svg"):
    fig.savefig(DESTINO / f"painel_efeito_estrela_M14.{extensao}", dpi=220, facecolor="white")
plt.close(fig)
