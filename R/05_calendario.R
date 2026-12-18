###############################################################################
# 05_calendario.R — Calendário operacional de ameaças (Tabela 12; Figura 14)
#
# Nível = tercil da probabilidade em P2 (1-3) + tercil da magnitude física no
# limiar (1-3) + 1 ponto se houver tendência de intensificação significativa
# após o FDR. Classes: <= 3 Baixo; 4 Moderado; 5 Alto; >= 6 Muito alto.
###############################################################################

logm("\n=== MÓDULO 05 — Calendário operacional de ameaças | ", format(Sys.time()), " ===")
tab_u <- ler_tab("ameaca_umida_mensal"); tab_s <- ler_tab("ameaca_seca_mensal"); tend <- ler_tab("tendencias_mensais")
P2 <- CFG$P2
tercil <- function(x) { r <- rank(x, ties.method = "average", na.last = "keep")
  as.integer(cut(r, c(-Inf, 12 / 3 + 0.5, 2 * 12 / 3 + 0.5, Inf))) }
tu <- subset(tend, indice == "SPEI1"); ts <- subset(tend, indice == "SPEI3")
cal <- rbind(
  data.frame(ameaca = "úmida (SPEI-1 >= +1)", mes = meses_pt, prob_P2_pct = tab_u$prob_P2_pct, prob_total_pct = tab_u$prob_pct,
             magnitude = tab_u$pr_equiv_1.0, magnitude_desc = "chuva mensal no limiar (mm)",
             tendencia_intensifica = as.logical(tu$ameaca_intensifica) & tu$q_FDR < CFG$q_fdr,
             cls_prob = tercil(tab_u$prob_P2_pct), cls_mag = tercil(tab_u$pr_equiv_1.0)),
  data.frame(ameaca = "seca (SPEI-3 <= -1)", mes = meses_pt, prob_P2_pct = tab_s$prob_P2_pct, prob_total_pct = tab_s$prob_pct,
             magnitude = tab_s$D3_lim_m1.0, magnitude_desc = "D3 no limiar (mm/3 meses)",
             tendencia_intensifica = as.logical(ts$ameaca_intensifica) & ts$q_FDR < CFG$q_fdr,
             cls_prob = tercil(tab_s$prob_P2_pct), cls_mag = tercil(-tab_s$D3_lim_m1.0)))
cal$tendencia_intensifica[is.na(cal$tendencia_intensifica)] <- FALSE
cal$cls_mag[is.na(cal$cls_mag)] <- 1L
cal$pontos <- cal$cls_prob + cal$cls_mag + as.integer(cal$tendencia_intensifica)
cal$nivel <- as.character(cut(cal$pontos, c(-Inf, 3, 4, 5, Inf), labels = c("Baixo", "Moderado", "Alto", "Muito alto")))
salvar_tab(cal, 13, "calendario_ameacas", sprintf(
  "Calendário operacional de ameaças no clima presente: probabilidade em %s (P2) e em %d-%d, magnitude física no limiar, tercis de probabilidade e magnitude (1-3), acréscimo por tendência significativa (q-FDR < %s) e nível (<= 3 Baixo; 4 Moderado; 5 Alto; >= 6 Muito alto).",
  per_lab(P2), CFG$ano_ini, CFG$ano_fim, fmt(CFG$q_fdr, 2)))

cal$mes_f <- factor(cal$mes, levels = meses_pt)
cal$ameaca_f <- factor(cal$ameaca, levels = rev(unique(cal$ameaca)))
cal$nivel <- factor(cal$nivel, levels = c("Baixo", "Moderado", "Alto", "Muito alto"))
cal$rot <- sprintf("%s%%\n%s%s", fmt(cal$prob_P2_pct, 0), ifelse(is.na(cal$magnitude), "-", fmt(cal$magnitude, 0)),
                   ifelse(cal$tendencia_intensifica, "\n(tend.+)", ""))
p <- ggplot(cal, aes(mes_f, ameaca_f, fill = nivel)) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = rot), size = 2.5, lineheight = 0.85) +
  scale_fill_manual(values = c(Baixo = "#ffffcc", Moderado = "#fed976", Alto = "#fd8d3c", "Muito alto" = "#bd0026"), drop = FALSE, name = "Nível") +
  labs(x = NULL, y = NULL, title = "Calendário operacional de ameaças climáticas - clima presente",
       subtitle = sprintf("Rótulos: probabilidade em %s (%%) | magnitude no limiar (mm)", per_lab(P2))) +
  tema + theme(panel.grid = element_blank())
salvar_fig(p, 14, "calendario_operacional", sprintf(
  "Calendário operacional de ameaças climáticas no clima presente. O nível combina o tercil da probabilidade de ocorrência em %s, o tercil da magnitude física no limiar (chuva mensal equivalente a SPEI-1 = +1; déficit D3 equivalente a SPEI-3 = -1) e a tendência significativa de intensificação.", per_lab(P2)), w = 20, h = 7)
