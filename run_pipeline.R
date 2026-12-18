###############################################################################
# run_pipeline.R — Pipeline completo
#
# Versão do artigo (GeoHazards): ameaças hidroclimáticas e calendário
# preventivo condicionado ao ENSO no polo industrial de Barcarena (PA)
#
# Uso (na raiz do repositório):
#   Rscript run_pipeline.R            # roda todos os módulos
#   Rscript run_pipeline.R 4 5 8      # roda só os módulos indicados
#
# Os módulos 02 a 08 leem os produtos gravados pelos anteriores em saidas/,
# de modo que podem ser rodados separadamente depois do módulo 01.
###############################################################################

t_ini <- Sys.time()
# Os scripts estão em UTF-8: garante uma localidade UTF-8 para lê-los
if (!isTRUE(l10n_info()[["UTF-8"]]))
  for (lc in c("C.UTF-8", "en_US.UTF-8", "pt_BR.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", lc)))) break
source("config.R", encoding = "UTF-8")

MODULOS <- c(
  "01" = "R/01_dados_spei.R",          # recorte, máscara, balanço hídrico, SPEI
  "02" = "R/02_ameacas.R",             # ameaças, limiares, tendências, eventos
  "03" = "R/03_moduladores.R",         # ENSO e Atlântico tropical
  "04" = "R/04_espacial_campo.R",      # células, significância de campo, mapas
  "05" = "R/05_calendario.R",          # calendário operacional de ameaças
  "06" = "R/06_validacao_estacao.R",   # comparação com a estação pluviométrica
  "08" = "R/08_relatorio.R",           # relatório de resultados-chave (dissertação)
  "09" = "R/09_calendario_condicional.R", # calendário condicionado ao ENSO (regra sazonal; leads 0 e 3)
  "10" = "R/10_figuras_tabelas_artigo.R", # figuras e tabelas do artigo (inglês)
  "11" = "R/11_relatorio_artigo.R"     # relatorio_artigo.txt: confere todos os números do manuscrito
)

args <- commandArgs(trailingOnly = TRUE)
sel  <- if (length(args)) sprintf("%02d", as.integer(args)) else names(MODULOS)

source("R/00_utils.R", encoding = "UTF-8")
if ("01" %in% sel) { cat("", file = ARQ$log); REG <- list(tab = list(), fig = list()); grava_reg() }
logm("=== barcarena-spei-ameacas | início ", format(t_ini), " | módulos: ", paste(sel, collapse = ", "), " ===")

for (m in sel) {
  t0 <- Sys.time()
  source(MODULOS[[m]], encoding = "UTF-8", local = new.env(parent = globalenv()))
  logm(sprintf("  módulo %s concluído em %.1f min", m, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
logm("=== Concluído em ", format(Sys.time()), sprintf(" (%.1f min) ===", as.numeric(difftime(Sys.time(), t_ini, units = "mins"))))
