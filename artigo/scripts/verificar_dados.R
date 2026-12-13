options(stringsAsFactors=FALSE,scipen=8)
if (.Platform$OS.type == "windows") invisible(Sys.setlocale('LC_CTYPE','Portuguese_Brazil.utf8'))
arg<-grep('^--file=',commandArgs(FALSE),value=TRUE)
script<-normalizePath(sub('^--file=','',arg),winslash='/',mustWork=TRUE)
out<-dirname(dirname(script));root <- file.path(dirname(out), 'insumos')
dir.create(file.path(out,'tabelas'),showWarnings=FALSE)
d<-read.csv(file.path(root,'amostra_analitica.csv'),fileEncoding='UTF-8-BOM',check.names=FALSE)
used<-read.csv(file.path(root,'modelos_skewt_media_quatro_nos_R','tabelas','dados_utilizados.csv'),fileEncoding='UTF-8')
stopifnot(nrow(d)==953,ncol(d)==166,!anyDuplicated(d$planet_name),
 all(is.finite(d$planet_mass)&d$planet_mass>0),all(is.finite(d$planet_radius)&d$planet_radius>0),
 !anyNA(d$host_name),all(nzchar(d$host_name)),identical(d$planet_name,used$planet_name),
 max(abs(d$planet_mass*317.828-used$massa_terra))<1e-8,
 max(abs(d$planet_radius*11.209-used$raio_terra))<1e-8)
sizes<-table(d$host_name);frequency<-table(as.integer(sizes))
groups<-data.frame(planetas_por_estrela=as.integer(names(frequency)),estrelas=as.integer(frequency))
groups$planetas<-groups$planetas_por_estrela*groups$estrelas
stopifnot(length(sizes)==859,sum(sizes==1)==789,sum(sizes>1)==70,sum(sizes[sizes>1])==164)
summary<-data.frame(indicador=c('planetas','estrelas','colunas','massa_ausente','raio_ausente',
 'estrelas_uma_observacao','estrelas_repetidas','planetas_em_estrelas_repetidas',
 'massa_acima13MJ','massa_acima30MJ','massa_erro_rel_preenchido','raio_erro_rel_preenchido',
 'massa_erro_rel_max','raio_erro_rel_max'),
 valor=c(nrow(d),length(sizes),ncol(d),sum(is.na(d$planet_mass)),sum(is.na(d$planet_radius)),
 sum(sizes==1),sum(sizes>1),sum(sizes[sizes>1]),sum(d$planet_mass>13),sum(d$planet_mass>30),
 sum(!is.na(d$planet_mass_rel_err)),sum(!is.na(d$planet_radius_rel_err)),
 max(d$planet_mass_rel_err,na.rm=TRUE),max(d$planet_radius_rel_err,na.rm=TRUE)))
write.csv(summary,file.path(out,'tabelas','auditoria_dados.csv'),row.names=FALSE,fileEncoding='UTF-8')
write.csv(groups,file.path(out,'tabelas','estrutura_estrelas.csv'),row.names=FALSE,fileEncoding='UTF-8')
write.csv(data.frame(metodo=names(table(d$discovery_method)),n=as.integer(table(d$discovery_method))),
 file.path(out,'tabelas','metodos_descoberta.csv'),row.names=FALSE,fileEncoding='UTF-8')
definitions<-c(paste0('\\newcommand{\\Nplanetas}{',nrow(d),'}'),paste0('\\newcommand{\\Nestrelas}{',length(sizes),'}'),
 paste0('\\newcommand{\\Ncolunas}{',ncol(d),'}'),paste0('\\newcommand{\\Nunicas}{',sum(sizes==1),'}'),
 paste0('\\newcommand{\\Nrepetidas}{',sum(sizes>1),'}'),paste0('\\newcommand{\\Nmulti}{',sum(sizes[sizes>1]),'}'),
 paste0('\\newcommand{\\Nmassivas}{',sum(d$planet_mass>13),'}'))
writeLines(definitions,file.path(out,'tabelas','numeros_amostra.tex'),useBytes=TRUE)
rows<-vapply(seq_len(nrow(groups)),function(i)sprintf('%d & %d & %d \\\\',groups$planetas_por_estrela[i],groups$estrelas[i],groups$planetas[i]),character(1))
tab<-c('\\begin{table}[!htbp]','\\centering','\\caption{Distribuição do número de planetas por estrela presentes na amostra.}',
 '\\label{tab:estrutura}','\\begin{tabular}{rrr}','\\toprule','Planetas por estrela & Estrelas & Planetas \\\\',
 '\\midrule',rows,'\\midrule',sprintf('Total & %d & %d \\\\',length(sizes),nrow(d)),
 '\\bottomrule','\\end{tabular}','\\end{table}')
writeLines(tab,file.path(out,'tabelas','estrutura_estrelas.tex'),useBytes=TRUE)
print(summary);print(groups)
