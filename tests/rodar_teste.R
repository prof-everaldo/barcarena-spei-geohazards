###############################################################################
# tests/rodar_teste.R — Teste de ponta a ponta com dados sintéticos
#
# Uso (na raiz do repositório):  Rscript tests/rodar_teste.R
# Gera os dados sintéticos e roda os módulos 01-06 e 08-11, gravando as saídas em
# tests/saidas_teste/. Os resultados não têm significado físico: o teste
# verifica apenas a instalação e o funcionamento do pipeline.
###############################################################################
source("tests/gerar_dados_sinteticos.R")
dd <- "tests/dados_sinteticos"
Sys.setenv(BSA_PR = file.path(dd, "pr_sint.nc"), BSA_ETO = file.path(dd, "ETo_sint.nc"),
           BSA_TMAX = "", BSA_TMIN = "", BSA_SHP = file.path(dd, "municipios_sint.shp"),
           BSA_ESTACAO = file.path(dd, "estacao_sint.xlsx"), BSA_INDICES = file.path(dd, "indices_sint.xlsx"),
           BSA_ONI = file.path(dd, "oni_sint.data"), BSA_TNA = file.path(dd, "tna_sint.data"),
           BSA_SAIDA = "tests/saidas_teste", BSA_NMC = "100")
st <- system2(file.path(R.home("bin"), "Rscript"), "run_pipeline.R")
esperadas <- c(sprintf("Tabela%02d", 1:13), sprintf("TabelaV%02d", 1:4), "TabelaS1", "TabelaC1", "TabelaC2")
achadas <- sub("_.*", "", list.files("tests/saidas_teste/tabelas", pattern = "^Tabela"))
faltam <- setdiff(esperadas, achadas)
if (st != 0 || length(faltam)) stop("Teste falhou. Tabelas ausentes: ", paste(faltam, collapse = ", "))
art <- c(sprintf("Figure%d_", 2:9), "FigureS1_")
faltam_art <- art[!vapply(art, function(a) any(startsWith(list.files("tests/saidas_teste/artigo/figuras"), a)), logical(1))]
if (length(faltam_art) || !file.exists("tests/saidas_teste/artigo/relatorio_artigo.txt")) stop("Saídas do artigo ausentes: ", paste(faltam_art, collapse = ", "))
cat("\nTeste concluído: ", length(achadas), " tabelas e ",
    length(list.files("tests/saidas_teste/figuras")), " figuras geradas em tests/saidas_teste/.\n", sep = "")
