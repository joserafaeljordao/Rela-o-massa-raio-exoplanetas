"""Reproduz as etapas do artigo a partir de insumos locais."""
import argparse
import subprocess
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent
ARTIGO = RAIZ / "artigo"
ARTIGO_EN = RAIZ / "artigo_en"

MODELOS = (
    "M01", "M02", "M05", "M06", "M07", "M08", "M09", "M10", "M11", "M12", "M13", "M14"
)
ANALISE = (
    ("verificar_dados.R",),
    ("resultados_reajustes.R", "descritiva"),
    ("descritiva_faixas_raio.R", "."),
    ("histogramas_massa_raio.R",),
    ("reajustar_amostra.R", "criterios"),
    ("interpretar_estimativas_IC.R",),
    ("resultados_reajustes.R",),
    ("complementar_diagnosticos_finais.R",),
    ("quantis_marginais_M14.R",),
    ("IC_quantis_M14.R",),
    ("IC_razao_quantis_M14.R",),
    ("comparar_curvas_M02_M14.R",),
)
FIGURAS = (
    "montar_tabelas_resultados.py",
    "grafico_dispersao_e_residuos.py",
    "grafico_histogramas_massa_raio.py",
    "grafico_estrutura_sistemas.py",
    "diagramar_figura_sistemas.py",
    "grafico_faixas_raio.py",
    "apresentar_quantis_M14.py",
    "apresentar_IC_quantis_M14.py",
    "apresentar_razao_quantis_M14.py",
    "grafico_comparacao_M02_M14.py",
    "grafico_efeito_estrela_M14.py",
    "grafico_indicador_repeticao_M14.py",
    "grafico_sensibilidade_curvas_indicador.py",
)


def executar(*args, pasta=ARTIGO):
    print(" ".join(args), flush=True)
    subprocess.run(args, cwd=pasta, check=True)


def executar_r(executavel, script, *args):
    executar(executavel, "--vanilla", f"scripts/{script}", *args)


def compilar_pdf(pasta, documento):
    latex = ("pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{documento}.tex")
    executar(*latex, pasta=pasta)
    executar("bibtex", documento, pasta=pasta)
    executar(*latex, pasta=pasta)
    executar(*latex, pasta=pasta)
    log = (pasta / f"{documento}.log").read_bytes()
    if b"Rerun to get cross-references right" in log:
        executar(*latex, pasta=pasta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("etapa", choices=("ajustes", "analise", "figuras", "pdf"))
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--diagnosticos", action="store_true")
    parser.add_argument("--idioma", choices=("pt", "en"), default="pt",
                        help="Idioma para as etapas figuras e pdf (padrão: pt)")
    ops = parser.parse_args()
    if ops.diagnosticos and ops.etapa != "analise":
        parser.error("--diagnosticos se aplica à etapa analise")
    if ops.idioma == "en" and ops.etapa not in ("figuras", "pdf"):
        parser.error("--idioma en se aplica às etapas figuras e pdf")

    if ops.etapa == "ajustes":
        executar_r(ops.rscript, "reajustar_amostra.R", "dados")
        for modelo in MODELOS:
            executar_r(ops.rscript, "reajustar_amostra.R", modelo)
    elif ops.etapa == "analise":
        for script, *args in ANALISE:
            executar_r(ops.rscript, script, *args)
        if ops.diagnosticos:
            executar_r(ops.rscript, "diagnosticar_efeito_estrela_M14.R")
            executar_r(ops.rscript, "diagnosticar_efeito_estrela_M14.R", "--indicador")
        executar_r(ops.rscript, "sensibilidade_curvas_indicador.R")
    elif ops.etapa == "figuras":
        if ops.idioma == "en":
            executar(sys.executable, "-X", "utf8", "generate_figures.py", pasta=ARTIGO_EN)
        else:
            for script in FIGURAS:
                executar(sys.executable, "-X", "utf8", f"scripts/{script}")
    else:
        pasta, documento = (ARTIGO_EN, "main_en") if ops.idioma == "en" else (ARTIGO, "main")
        compilar_pdf(pasta, documento)


if __name__ == "__main__":
    main()
