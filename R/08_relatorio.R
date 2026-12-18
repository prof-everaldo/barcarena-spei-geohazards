###############################################################################
# 08_relatorio.R — Relatório de resultados-chave (markdown) com remissão às
#                  tabelas e figuras numeradas, e registro da sessão do R
###############################################################################

logm("\n=== MÓDULO 08 — Relatório | ", format(Sys.time()), " ===")
R <- character(); add <- function(...) R <<- c(R, paste0(...))
tem <- function(ch) !is.null(REG$tab[[ch]]) || !is.null(REG$fig[[ch]])
top <- function(df, col, n = 3, dec = TRUE) df[order(df[[col]], decreasing = dec), ][seq_len(min(n, nrow(df))), ]
alfa <- CFG$alfa; P1 <- CFG$P1; P2 <- CFG$P2

add("# Ameaças climáticas no polo industrial de Barcarena (PA): resultados do pipeline")
add(""); add("Gerado em ", format(Sys.time(), "%Y-%m-%d %H:%M"), " por `run_pipeline.R` (barcarena-spei-ameacas).")
add("")
add("## Configuração")
add("")
area <- ler_area()
n_cel <- length(unique(read.csv(ARQ$pixels)$id))
add("- Base: BR-DWGD mensal, 0,1°; área continental de Barcarena (IBGE 2022, CD_MUN ", CFG$cod_mun, "), **", n_cel, " células**.")
add("- Período de análise e de calibração do SPEI: **", CFG$ano_ini, "-", CFG$ano_fim, "**; subperíodos P1 = ", per_lab(P1), " e P2 = ", per_lab(P2), ".")
add("- Ameaça úmida: SPEI-1 >= ", fmt(CFG$lim_umido, 1), "; ameaça seca: SPEI-3 <= ", fmt(CFG$lim_seco, 1), ".")
add("")

clim <- ler_tab("climatologia_mensal")
add("## Regime hidroclimático (", TN("climatologia_mensal"), "; ", FN("climatologia"), ")")
add("")
add("- Precipitação anual: **", fmt(sum(clim$pr_media), 0), " mm**; ETo anual: **", fmt(sum(clim$ETo_media), 0),
    " mm**; balanço anual: ", fmt(sum(clim$pr_media) - sum(clim$ETo_media), 0), " mm.")
add("- Meses com balanço mediano negativo: ", paste(clim$mes[clim$D_mediana < 0], collapse = ", "), ".")
d <- ler_tab("diagnostico_ajuste")
add("- Ajuste do SPEI (", TN("diagnostico_ajuste"), "): Shapiro-Wilk rejeita a normalidade em ", sum(d$shapiro_p < alfa, na.rm = TRUE),
    " de 24 combinações; frequência de SPEI >= +1 entre ", fmt(min(d$freq_maior1_pct), 1), "% e ", fmt(max(d$freq_maior1_pct), 1),
    "%, e de SPEI <= -1 entre ", fmt(min(d$freq_menor_m1_pct), 1), "% e ", fmt(max(d$freq_menor_m1_pct), 1), "% (teórico 15,9%).")
add("")

for (tipo in c("umida", "seca")) {
  ch <- if (tipo == "umida") "ameaca_umida_mensal" else "ameaca_seca_mensal"; tb <- ler_tab(ch)
  add("## Ameaça ", if (tipo == "umida") "úmida (SPEI-1 >= +1)" else "seca (SPEI-3 <= -1)", " (", TN(ch), ")")
  add("")
  add("- Meses com ameaça: ", sum(tb$n_eventos), " (moderados ", sum(tb$n_moderado), ", severos ", sum(tb$n_severo), ", extremos ", sum(tb$n_extremo), ").")
  if (tipo == "umida") {
    tm <- top(tb, "pr_equiv_1.0", 4)
    add("- Maiores limiares (chuva mensal em SPEI-1 = +1): ", paste(sprintf("%s (%s mm)", tm$mes, fmt(tm$pr_equiv_1.0, 0)), collapse = ", "), ".")
    cols <- c("mes", "n_eventos", "prob_pct", "prob_P1_pct", "prob_P2_pct", "fisher_p", "pr_mediana", "pr_equiv_1.0", "pr_equiv_2.0")
  } else {
    add("- Meses com déficit absoluto no limiar (D3 < 0 em SPEI-3 = -1): ", paste(tb$mes[which(as.logical(tb$deficit_absoluto))], collapse = ", "), ".")
    cols <- c("mes", "n_eventos", "prob_pct", "prob_P1_pct", "prob_P2_pct", "fisher_p", "D3_mediana", "D3_lim_m1.0", "D3_lim_m2.0")
  }
  sg <- subset(tb, fisher_p < alfa)
  add("- Diferenças entre P1 e P2 com Fisher p < 0,05: ", if (nrow(sg)) paste(sprintf("%s (p = %s; q = %s)", sg$mes, fmt(sg$fisher_p, 3), fmt(sg$fisher_q, 3)), collapse = ", ") else "nenhuma", ".")
  add(""); R <- c(R, md_tab(tb[, cols], 1)); add("")
}

tend <- ler_tab("tendencias_mensais"); anual <- ler_tab("tendencias_contagens_anuais")
add("## Tendências (", TN("tendencias_mensais"), "; ", TN("tendencias_contagens_anuais"), ")")
add("")
for (ix in c("SPEI1", "SPEI3")) {
  t0 <- subset(tend, indice == ix & p_MK_HR < alfa)
  add("- ", ix, ": MK-HR p < 0,05 em ", if (nrow(t0)) paste(sprintf("%s (Sen = %s/década; q = %s)", t0$mes, fmt(t0$sen_por_decada, 2), fmt(t0$q_FDR, 3)), collapse = "; ") else "nenhum mês", ".")
}
add(""); R <- c(R, md_tab(anual, 3)); add("")

add("## Eventos (", TN("eventos_secos"), "; ", TN("eventos_umidos"), ")")
add("")
add("Secas mais severas:"); add(""); R <- c(R, md_tab(head(ler_tab("eventos_secos"), 6), 2)); add("")
add("Excedentes mais severos:"); add(""); R <- c(R, md_tab(head(ler_tab("eventos_umidos"), 6), 2)); add("")

if (tem("probabilidade_condicional_fases")) {
  add("## Modos de variabilidade (", TN("correlacao_indices_climaticos"), "; ", TN("probabilidade_condicional_fases"), ")")
  add("")
  cm <- ler_tab("correlacao_indices_climaticos")
  for (ix in unique(cm$indice)) for (sp in c("SPEI1", "SPEI3")) {
    a <- subset(cm, indice == ix & spei == sp & p < alfa)
    add("- ", ix, " x ", sp, ": ", if (nrow(a)) paste(sprintf("%s (%s%s)", a$mes, fmt(a$rho, 2), ifelse(a$q_FDR < alfa, "**", "")), collapse = ", ") else "nenhuma correlação com p < 0,05", ".")
  }
  add(""); R <- c(R, md_tab(ler_tab("probabilidade_condicional_fases"), 1)); add("")
}

cp <- ler_tab("significancia_campo")
add("## Significância de campo (", TN("significancia_campo"), ")")
add("")
for (ix in c("SPEI1", "SPEI3")) {
  cc <- subset(cp, indice == ix & mes != "Ano (12 meses)")
  s <- as.logical(cc$mc_campo_sig_pos)
  add("- ", ix, ", declive positivo: Monte Carlo p < 0,05 em ", if (any(s)) paste(sprintf("%s (%d células; p = %s)", cc$mes[s], cc$n_sig_pos[s], fmt(cc$mc_p_pos[s], 3)), collapse = "; ") else "nenhum mês", ".")
  s <- as.logical(cc$mc_campo_sig_neg)
  add("- ", ix, ", declive negativo: Monte Carlo p < 0,05 em ", if (any(s)) paste(cc$mes[s], collapse = ", ") else "nenhum mês", ".")
}
add("")

cal <- ler_tab("calendario_ameacas")
add("## Calendário operacional (", TN("calendario_ameacas"), "; ", FN("calendario_operacional"), ")")
add("")
for (h in unique(cal$ameaca)) for (nv in c("Muito alto", "Alto")) {
  mm <- cal$mes[cal$ameaca == h & cal$nivel == nv]
  if (length(mm)) add("- Ameaça ", h, ", nível ", nv, ": ", paste(mm, collapse = ", "), ".")
}
add("")

if (tem("metricas_precipitacao")) {
  add("## Validação com a estação (", TN("metricas_precipitacao"), "; ", TN("homogeneidade"), ")")
  add("")
  mg <- ler_tab("metricas_precipitacao")
  R <- c(R, md_tab(mg[, c("fonte", "escala", "n", "r_pearson", "pbias_pct", "nse", "kge")], 2)); add("")
  if (tem("metricas_subperiodos")) { add("Por subperíodo (", TN("metricas_subperiodos"), "):"); add("")
    ms <- ler_tab("metricas_subperiodos"); R <- c(R, md_tab(ms[, c("periodo", "escala", "n", "r_pearson", "pbias_pct", "nse", "kge")], 2)); add("") }
}

add("## Lista de tabelas"); add("")
for (k in names(REG$tab)) add("- **Tabela ", REG$tab[[k]]$n, "** (`", REG$tab[[k]]$arq, "`): ", REG$tab[[k]]$leg)
add(""); add("## Lista de figuras"); add("")
for (k in names(REG$fig)) add("- **Figura ", REG$fig[[k]]$n, "** (`", REG$fig[[k]]$arq, "`): ", REG$fig[[k]]$leg)
add("")
writeLines(R, file.path(DIR$rel, "relatorio_resultados.md"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(DIR$rel, "sessionInfo.txt"))
logm("  gravado: ", file.path(DIR$rel, "relatorio_resultados.md"))
