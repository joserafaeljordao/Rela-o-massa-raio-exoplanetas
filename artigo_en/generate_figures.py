"""Re-render the article figures from the archived results with English labels."""

from pathlib import Path
import re
import runpy
import shutil
from uuid import uuid4


ENGLISH = Path(__file__).resolve().parent
ORIGINAL = ENGLISH.parent / "artigo"

# The three presentation scripts also generate Portuguese tables or HTML after
# their figures. Stop before that part of each script.
PLOTS = {
    "apresentar_quantis_M14": "\ndef fmt(",
    "apresentar_razao_quantis_M14": "\ndef fmt(",
    "apresentar_IC_quantis_M14": "\ndef fmt(",
    "diagramar_figura_sistemas": None,
    "grafico_comparacao_M02_M14": None,
    "grafico_dispersao_e_residuos": None,
    "grafico_efeito_estrela_M14": None,
    "grafico_estrutura_sistemas": None,
    "grafico_faixas_raio": None,
    "grafico_histogramas_massa_raio": None,
    "grafico_sensibilidade_curvas_indicador": None,
}

LABELS = {
    "Raio (R⊕; escala logarítmica)": "Radius (R⊕; log scale)",
    "Raio (R⊕; escala log)": "Radius (R⊕; log scale)",
    "Massa (M⊕; escala logarítmica)": "Mass (M⊕; log scale)",
    "Massa (M⊕; escala log)": "Mass (M⊕; log scale)",
    r"Raio ($R_\oplus$), escala logarítmica": r"Radius ($R_\oplus$; log scale)",
    r"Raio ($R_\oplus$)": r"Radius ($R_\oplus$)",
    r"Massa ($M_\oplus$)": r"Mass ($M_\oplus$)",
    "IC pontual de 95% da mediana": "Pointwise 95% CI for the median",
    "IC pontual de 95%": "Pointwise 95% CI",
    "80% centrais das massas (Q10–Q90)": "Central 80% of masses (Q10–Q90)",
    "Planetas observados": "Observed planets",
    "Mediana marginal (Q50)": "Marginal median (Q50)",
    "M12: mediana e faixa central de 80% das massas": "M12: median and central 80% mass range",
    "DP residual de log₁₀(massa / M⊕)": "Residual SD of log₁₀(mass / M⊕)",
    "Q90/Q10 marginal": "Marginal Q90/Q10",
    "Raios de 1, 6, 12 e 15 R⊕": "Radii of 1, 6, 12, and 15 R⊕",
    "Q90/Q10 (fator adimensional)": "Q90/Q10 (dimensionless)",
    "A. Q10 — percentil 10": "A. Q10 - 10th percentile",
    "B. Q50 — mediana": "B. Q50 - median",
    "C. Q90 — percentil 90": "C. Q90 - 90th percentile",
    "Quantil marginal estimado": "Estimated marginal quantile",
    "Quantis marginais da massa e ICs de 95% — M12": "Marginal mass quantiles and 95% CIs - M12",
    "ICs pelo método delta multivariado, com a covariância conjunta dos 14 parâmetros.": "CIs use the multivariate delta method with the joint covariance of all 14 parameters.",
    "Faixas de incerteza dos quantis: não representam intervalos de massas individuais.": "Bands show uncertainty in the estimated quantiles.",
    "Mesmas escalas nos três painéis; ICs pontuais, condicionados ao modelo selecionado.": "The three panels share axis scales. Pointwise CIs are conditional on the selected model.",
    "M02 · Normal linear em log–log": "M02 - Linear normal in log–log",
    "M12 · t assimétrica com splines": "M12 - Skew-t with splines",
    "A. Massa mediana e IC pontual de 95%": "A. Median mass and pointwise 95% CI",
    "B. Faixa central de 80% das massas": "B. Central 80% mass range",
    "Linha contínua: mediana. Na linha inferior, os tracejados marcam Q10 e Q90 e os pontos são os planetas observados.": "Solid lines show medians. Below, dashed lines mark Q10 and Q90, and points show observed planets.",
    "Todos os gráficos usam as mesmas escalas logarítmicas. A faixa de 80% usa os parâmetros ajustados de cada modelo.": "All panels share log scales. Each 80% range holds its model parameters fixed at their fitted values.",
    "1 planeta na amostra": "One planet in sample",
    "Vários planetas na amostra": "Multiple planets in sample",
    "Escala original": "Original scales",
    "Escalas logarítmicas": "Logarithmic scales",
    "Raio planetário (raios terrestres)": "Planetary radius (Earth radii)",
    "Massa planetária (massas terrestres)": "Planetary mass (Earth masses)",
    "Massa e raio — 953 planetas em 859 estrelas": "Mass and radius - 953 objects around 859 stars",
    "A. QQ normal": "A. Normal Q–Q plot",
    "Quantil normal teórico": "Theoretical normal quantile",
    "Resíduo quantílico": "Quantile residual",
    "Normal padrão": "Standard normal",
    "B. Distribuição dos resíduos": "B. Residual distribution",
    "Densidade de probabilidade": "Probability density",
    "C. Resíduos versus localização ajustada": "C. Residuals vs. fitted location",
    "Média ajustada de log₁₀(massa)": "Fitted mean of log₁₀(mass)",
    "D. Resíduos versus raio": "D. Residuals vs. radius",
    "log₁₀(raio / R⊕): mediana da faixa": "log₁₀(radius / R⊕): bin median",
    "log₁₀(raio / R⊕)": "log₁₀(radius / R⊕)",
    "E. Localização dos resíduos por faixa": "E. Residual location by radius bin",
    "Localização dos resíduos": "Residual location",
    "F. Dispersão dos resíduos por faixa": "F. Residual dispersion by radius bin",
    "Desvio padrão dos resíduos": "Residual standard deviation",
    "Diagnósticos do modelo final — t assimétrica": "Diagnostics for the final skew-t model",
    "Média: spline natural com 4 nós; dispersão: spline natural com 3 nós; intercepto aleatório por estrela.": "Natural splines with four mean knots and three dispersion knots, plus a star-level random intercept.",
    "Resíduos quantílicos sequenciais por estrela. E–F: oito faixas por quantis do log-raio.": "Quantile residuals calculated sequentially by star. E–F: eight bins defined by log-radius quantiles.",
    "Faixa cinza no QQ: referência pontual aproximada de 95%, sem correção pela estimação dos parâmetros.": "Gray Q–Q band: approximate pointwise 95% reference, without adjustment for parameter estimation.",
    "label='Mediana'": "label='Median'",
    "label='Média'": "label='Mean'",
    "Diagnóstico do intercepto por estrela no M12": "Star-level random-intercept diagnostics for M12",
    "A. QQ simulado · 859 estrelas": "A. Simulated Q–Q: 859 stars",
    "B. QQ simulado · 70 estrelas com repetição": "B. Simulated Q–Q: 70 multi-planet hosts",
    "Quantis simulados sob o M12": "Simulated quantiles under M12",
    "Quantis observados": "Observed quantiles",
    "Estrelas ordenadas pela estimativa": "Stars ordered by estimated effect",
    "Efeito em log₁₀ da massa": "Effect on log₁₀ mass",
    "C. Efeitos e intervalos condicionais de 95%": "C. Effects with conditional 95% intervals",
    r"Raio comum aos dois planetas ($R_\oplus$)": r"Radius of both planets ($R_\oplus$)",
    "Correlação na log-massa": "Log-mass correlation",
    "D. Correlação prevista para a mesma estrela": "D. Predicted within-star correlation",
    "A–B. As bandas mostram os 95% centrais da referência simulada em cada posição do QQ.": "A–B. Bands show the central 95% of the simulated reference at each Q–Q position.",
    "C. Os intervalos usam os planetas de cada estrela e mantêm fixos os parâmetros do M12.": "C. Intervals use each star’s planets and hold the M12 parameters fixed.",
    "D. A curva representa a correlação do modelo para dois planetas de mesmo raio.": "D. The curve shows the model-based correlation for two planets of the same radius.",
    "Planetas registrados por estrela": "Recorded planets per star",
    "Estrelas (escala logarítmica)": "Stars (log scale)",
    'ylabel="Estrelas"': 'ylabel="Stars"',
    "A. Tamanho dos sistemas": "A. System size",
    "log₁₀(maior raio / menor raio)": "log₁₀(largest radius / smallest radius)",
    "B. Variação de raio nos {len(multi)} sistemas com repetição": "B. Radius variation in {len(multi)} multi-planet systems",
    "Mediana e intervalo Q1–Q3": "Median and Q1–Q3 interval",
    "Faixa {row.faixa}": "Bin {row.faixa}",
    "DP de log₁₀(massa / M⊕)": "SD of log₁₀(mass / M⊕)",
    "log₁₀(massa / M⊕)": "log₁₀(mass / M⊕)",
    "A. Posição e dispersão da massa por faixa de raio": "A. Mass location and dispersion by radius bin",
    "B. Variabilidade descritiva do logaritmo da massa": "B. Descriptive variability in log mass",
    "Faixas de raio (R⊕); igual amplitude em log₁₀(raio / R⊕)": "Radius bins (R⊕), equal width in log₁₀(radius / R⊕)",
    "Massas planetárias em seis faixas de raio": "Planetary masses in six radius bins",
    "Barras: primeiro e terceiro quartis, sem ajuste de regressão.": "Bars span the first and third quartiles of the observed data.",
    "O DP por faixa inclui a mudança da massa ao longo da faixa e a variação entre planetas.": "Bin SDs reflect variation among planets and changes in typical mass across each bin.",
    's.faixa_rotulo,': 's.faixa_rotulo.str.replace(",", ".", regex=False),',
    "A. Massa": "A. Mass",
    "B. Raio": "B. Radius",
    "C. Logaritmo da massa": "C. Log mass",
    "D. Logaritmo do raio": "D. Log radius",
    "Planetas por classe": "Planets per bin",
    "Com indicador, padronizado por estrela": "With indicator, standardized by star",
    r"Massa mediana ($M_\oplus$)": r"Median mass ($M_\oplus$)",
    "A. Massa mediana": "A. Median mass",
    r"Razão $Q_{90}/Q_{10}$": r"$Q_{90}/Q_{10}$ ratio",
    "B. Dispersão relativa da massa": "B. Relative mass dispersion",
    "Bandas: ICs pontuais de 95%, calculados dentro de cada ajuste.": "Bands show pointwise 95% CIs from each fit.",
    "A padronização usa a mesma proporção de estrelas com repetição em todos os raios (70 de 859).": "Standardization uses the same share of multi-planet hosts at every radius (70 of 859).",
}


def main():
    out = ENGLISH / "figures"
    out.mkdir(exist_ok=True)
    stage = ENGLISH / f"figure_build_{uuid4().hex}"
    stage.mkdir()
    try:
        paper = stage / "artigo"
        scripts = paper / "scripts"
        scripts.mkdir(parents=True)
        original_results = ORIGINAL / "resultados_selecionados"
        for csv in original_results.rglob("*.csv"):
            dest = paper / "resultados_selecionados" / csv.relative_to(original_results)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(csv, dest)
        systems = Path("insumos/descritiva_PlanetS/tabelas/variacao_por_estrela.csv")
        table = stage / systems
        table.parent.mkdir(parents=True)
        shutil.copyfile(ORIGINAL.parent / systems, table)
        (paper / "resultados_selecionados" / "figuras").mkdir()

        pattern = re.compile("|".join(re.escape(s) for s in sorted(LABELS, key=len, reverse=True)))
        for name, stop in PLOTS.items():
            source = (ORIGINAL / "scripts" / f"{name}.py").read_text(encoding="utf-8")
            if stop is not None:
                assert stop in source, name
                source = source.split(stop, 1)[0]
            source = pattern.sub(lambda match: LABELS[match[0]], source)
            source = re.sub(r"\.replace\((['\"])\.\1,\s*(['\"]),\2\)", "", source)
            translated = scripts / f"{name}.py"
            translated.write_text(source, encoding="utf-8")
            runpy.run_path(str(translated), run_name="__main__")

        for png in paper.rglob("*.png"):
            shutil.copyfile(png, out / png.name)
    finally:
        if stage.resolve() != stage or stage.parent != ENGLISH:
            raise RuntimeError(f"Unexpected figure-build directory: {stage}")
        shutil.rmtree(stage)


if __name__ == "__main__":
    main()
