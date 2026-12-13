"""Formata resultados existentes em LaTeX; não estima modelos nem intervalos."""
from pathlib import Path
import csv
import sys

sys.stdout.reconfigure(encoding='utf-8')
ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / 'resultados_selecionados' / 'tabelas'
OUT = ROOT / 'tabelas'

def read(name):
    with (SRC / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def save(name, body):
    (OUT / name).write_text(body + '\n', encoding='utf-8')

rows = []
for r in read('T04_apresentacao.csv'):
    label = {'Pearson original': 'Pearson: massa e raio',
             'Pearson log10': 'Pearson: logaritmos da massa e do raio',
             'Spearman': 'Spearman: massa e raio'}[r['Método']]
    rows.append(f"{label} & {r['Coeficiente']} & {r['IC 95%']} " + r'\\')
save('resultados_correlacoes.tex', r'''\begin{table}[htbp]
\centering
\caption{Associação entre massa e raio nos 953 planetas.}
\label{tab:correlacoes_resultados}
\begin{tabular}{lcc}
\toprule
Medida de associação & Coeficiente & IC de 95\% \\
\midrule
''' + '\n'.join(rows) + r'''
\bottomrule
\end{tabular}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Intervalos percentis obtidos por 1.000 reamostragens de estrelas, preservando os planetas da mesma hospedeira. Logaritmos na base dez.
\end{minipage}
\end{table}''')

rows = []
for r in read('T06_apresentacao.csv'):
    label = r'$\log_{10}(R/R_\oplus)$' if 'raio' in r['Variável'] else r'$\log_{10}(M/M_\oplus)$'
    rows.append(f"{label} & {r['GL']} & {r['Variância intrassistema agrupada']} & {r['DP intrassistema agrupado']} " + r'\\')
save('resultados_intraestrela.tex', r'''\begin{table}[htbp]
\centering
\caption{Variação observada dentro dos 70 sistemas com mais de um planeta na amostra.}
\label{tab:intraestrela_resultados}
\begin{tabular}{lccc}
\toprule
Variável & Graus de liberdade & Variância agrupada & Desvio padrão \\
\midrule
''' + '\n'.join(rows) + r'''
\bottomrule
\end{tabular}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
As somas de quadrados em torno da média de cada sistema foram agrupadas e divididas por $\sum_j(n_j-1)=94$. São medidas descritivas das variáveis observadas, sem ajuste pelo raio ou por outras covariáveis.
\end{minipage}
\end{table}''')

rows = []
for r in read('T08_apresentacao_faixas_raio.csv'):
    rows.append(' & '.join([r['Faixa'], r['Raio'], r['Planetas'], r['Estrelas'],
                           r['Mediana'], r['Quartis'], r['DP']]) + r' \\')
save('resultados_faixas.tex', r'''\begin{table}[htbp]
\centering\small
\caption{Descrição do logaritmo da massa em seis faixas de raio.}
\label{tab:faixas_resultados}
\setlength{\tabcolsep}{4pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}clrrccc@{}}
\toprule
Faixa & Raio ($R_\oplus$) & Planetas & Estrelas & Mediana & Q1--Q3 & DP \\
\midrule
''' + '\n'.join(rows) + r'''
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Faixas de igual amplitude em $\log_{10}(R/R_\oplus)$; limites apresentados com arredondamento. Mediana, quartis e DP referem-se a $\log_{10}(M/M_\oplus)$. Uma estrela pode contribuir para mais de uma faixa; as contagens de estrelas não devem ser somadas.
\end{minipage}
\end{table}''')

rows = []
media = {
    'Linear em R': r'\beta_0+\beta_1R',
    'Linear em X': r'\beta_0+\beta_1X',
    'Spline: 2 nós': r'\beta_0+s_2(X)',
    'Spline: 3 nós': r'\beta_0+s_3(X)',
    'Spline: 4 nós': r'\beta_0+s_4(X)',
}
dispersao = {
    'DP constante': r'$\sigma$ constante',
    'Log DP linear em X': r'$\ln\sigma=\gamma_0+\gamma_1X$',
    'Log escala linear em X': r'$\ln\lambda=\gamma_0+\gamma_1X$',
    'Log DP spline: 3 nós': r'$\ln\sigma=\gamma_0+h_3(X)$',
}
ids_constantes = ['M01', 'M02', 'M06', 'M08']
ids_variaveis = ['M05', 'M07', *(f'M{i:02d}' for i in range(9, 15))]
modelos_arquivados = {}
for r in read('comparacao_completa_modelos.csv'):
    modelos_arquivados[r['id']] = {
        'Modelo': r['id'],
        'Família': r['familia'].replace('assimetrica', 'assimétrica'),
        'Resposta': r['resposta'],
        'Estrutura da média': r['media'].replace('nos', 'nós'),
        'Ligação da média': r['ligacao_media'],
        'Estrutura da dispersão': r['dispersao'].replace('nos', 'nós'),
        'p': r['k'],
        **{label: f"{float(r[source]):.2f}".replace('.', ',')
           for label, source in [('logLik', 'logLik_massa'), ('AIC', 'AIC'), ('BIC', 'BIC')]},
    }
with (SRC / 'M_completa_apresentacao.csv').open('w', encoding='utf-8', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=list(next(iter(modelos_arquivados.values()))))
    writer.writeheader()
    writer.writerows(modelos_arquivados.values())
for numero, id_arquivado in enumerate(ids_constantes + ids_variaveis, start=1):
    if id_arquivado == ids_constantes[0]:
        rows.append(r'\multicolumn{9}{@{}l}{\textit{Dispersão constante}} \\[1pt]')
    if id_arquivado == ids_variaveis[0]:
        rows.append(r'\midrule\multicolumn{9}{@{}l}{\textit{Dispersão dependente do raio}} \\[1pt]')
    r = modelos_arquivados[id_arquivado]
    family = r['Família'].replace('t de Student', '$t$ de Student').replace('t assimétrica', '$t$ assimétrica')
    mean = rf"$\mu={media[r['Estrutura da média']]}$"
    vals = [f'M{numero:02d}', family, f"${r['Resposta']}$", mean,
            dispersao[r['Estrutura da dispersão']], r['p'], r['logLik'], r['AIC'], r['BIC']]
    if id_arquivado == 'M14':
        vals = [r'{\bfseries\boldmath ' + v + '}' for v in vals]
    rows.append(' & '.join(vals) + r' \\[1.5pt]')
save('resultados_modelos.tex', r'''\begin{table}[!htb]
\centering\small
\caption{Comparação dos 12 modelos por máxima verossimilhança marginal.}
\label{tab:modelos_resultados}
\begin{minipage}{\linewidth}\footnotesize
$M$ e $R$ são a massa e o raio em unidades terrestres. $Y=\log_{10}M$ e $X=\log_{10}R$.
\end{minipage}
\par\smallskip
\setlength{\tabcolsep}{1.9pt}
\renewcommand{\arraystretch}{1.06}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l>{\raggedright\arraybackslash}p{2.05cm}cllrrrr@{}}
\toprule
Modelo & Família & Resp. & Média & Dispersão residual & $p$ & $\widehat\ell$ & AIC & BIC \\
\midrule
''' + '\n'.join(rows) + r'''
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Todos os modelos somam $b_j\sim N(0,\tau^2)$ ao lado direito da equação da média.
$s_k$ e $h_k$ são splines cúbicas naturais na média e no logaritmo do desvio padrão residual, com $k$ nós internos em quantis de $X$.
$\sigma$ é o desvio padrão residual na escala da resposta e $\lambda$ é a escala da $t$ de Student.
$p$ é o número de parâmetros. $\widehat\ell$, AIC e BIC usam a escala da massa em unidades terrestres, com jacobiano nos ajustes de $Y$. O BIC usa $n=953$.
\end{minipage}
\end{table}''')
print('Quatro tabelas LaTeX preparadas a partir dos resultados selecionados.')
