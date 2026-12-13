# Relação massa–raio de exoplanetas

Trabalho de Modelos de Regressão de José Rafael Jordão. A análise usa uma amostra revisada de 953 objetos em 859 estrelas. O manuscrito está disponível em [português](artigo/main.pdf) e [inglês](artigo_en/main_en.pdf).

## Estrutura

- `artigo/` contém o LaTeX, as fontes das tabelas, as figuras e os scripts em R e Python.
- `artigo_en/` contém o manuscrito em inglês, suas tabelas LaTeX e o script que recria as figuras em inglês usando as mesmas saídas numéricas.
- `artigo/resultados_selecionados/` contém as entradas e saídas numéricas usadas no manuscrito.
- `insumos/PlanetS_DACE_atual.csv` é o extrato de origem. A amostra de análise está em `insumos/amostra_analitica.csv`.
- [Classificação dos objetos revisados](insumos/classificacao_objetos.csv) registra as cinco exclusões por classificação publicada como anã marrom e os dois casos mantidos devido à incerteza da classificação. O valor de 13 massas de Júpiter serviu para identificar os sete registros a revisar.
- `artigo/resultados_selecionados/reajustes/` contém os objetos dos 12 reajustes em R e os contrastes de verossimilhança. `PROVENIENCIA.json` registra a fonte e os hashes dos insumos.

Os identificadores arquivados dos 12 modelos, na ordem da tabela de comparação, são M01, M02, M06, M08, M05, M07, M09, M10, M11, M12, M13 e M14. O modelo final chamado **M12** no artigo corresponde aos arquivos com identificador **M14**. O ajuste com indicador de multiplicidade é a análise de sensibilidade.

## Reprodução

Execute os comandos abaixo a partir da raiz desta pasta. Use Python 3.11 ou mais recente. A compilação requer `pdflatex` e `bibtex`, disponíveis no TeX Live ou MiKTeX, com os pacotes indicados nos preâmbulos dos manuscritos.

```sh
python reproduzir.py pdf
python reproduzir.py pdf --idioma en
```

Para recalcular os resultados a partir dos ajustes arquivados, use R 4.4 ou mais recente com `glmmTMB` instalado e `Rscript` no PATH. O ambiente usado para os ajustes foi R 4.4.2. Se preferir indicar o caminho do executável, use `--rscript CAMINHO`.

```sh
python -m pip install -r requirements.txt
Rscript -e "install.packages(c('glmmTMB', 'numDeriv'), repos='https://cloud.r-project.org')"
python reproduzir.py analise
python reproduzir.py figuras
python reproduzir.py pdf
```

O comando `analise` usa os novos ajustes arquivados para calcular a descritiva, as correlações com bootstrap, os critérios de comparação, os resíduos, os quantis, os ICs e os contrastes. Para reproduzir também os 12 ajustes e a preparação da amostra, comece com `python reproduzir.py ajustes`. Os parâmetros da amostra anterior servem de valores iniciais para a otimização das famílias com caudas ou assimetria. A estimação, as bases das splines e as avaliações usam a amostra revisada.

Para também reproduzir o ajuste de sensibilidade e as simulações dos diagnósticos por estrela, execute `python reproduzir.py analise --diagnosticos`. O reajuste e as simulações levam alguns minutos. Use `figuras` para gerar os gráficos em Python e as tabelas LaTeX a partir dos resultados.

Use `python reproduzir.py figuras --idioma en` para regenerar os gráficos em inglês. A compilação lê as tabelas LaTeX traduzidas e versionadas em `artigo_en/tables/`. Se novas estimativas forem incorporadas ao manuscrito, atualize essas tabelas e o texto da versão em inglês.

Os valores iniciais dos reajustes já estão incluídos em `insumos/inicios_ajuste.rds`. O script `artigo/scripts/preparar_inicios.R` registra como eles foram extraídos da análise histórica. Essa extração usa os arquivos da análise anterior e fica fora dos comandos de reprodução acima.

A fonte dos dados é o catálogo PlanetS da plataforma DACE, citado no artigo. O repositório pode ser montado e compilado usando os insumos locais, sem consultar novamente o catálogo.
