###############################################################################
# 02_ameacas.R — Caracterização das ameaças na série regional
#   * climatologia (Tabela 1, Figura 1)
#   * diagnóstico do ajuste do SPEI (Tabela 2, Figura S1)
#   * séries e calendário histórico (Figuras 2 e 3)
#   * ameaça úmida e seca por mês: probabilidade, IC bootstrap, classes,
#     subperíodos (Fisher + FDR) e limiares físicos (Tabelas 3 e 4; Figuras 4 e 5)
#   * tendências (Mann-Kendall Hamed-Rao + Sen + FDR), contagens anuais,
#     permutação e Pettitt (Tabelas 5 e 6; Figuras 6 e 7)
#   * eventos pela teoria de sequências e tempo de retorno (Tabelas 7 e 8; Figura 8)
###############################################################################

logm("\n=== MÓDULO 02 — Ameaças na série regional | ", format(Sys.time()), " ===")
set.seed(CFG$semente)
area <- ler_area()
P1 <- CFG$P1; P2 <- CFG$P2
area$periodo <- ifelse(area$ano <= P1[2], per_lab(P1), per_lab(P2))
anos <- CFG$ano_ini:CFG$ano_fim; n_anos <- length(anos)
lim_u <- CFG$lim_umido; lim_s <- CFG$lim_seco; alfa <- CFG$alfa
nm_u <- "Ameaça úmida (SPEI-1 >= +1)"; nm_s <- "Ameaça seca (SPEI-3 <= -1)"
p_teor <- 1 - stats::pnorm(1)

# --- Climatologia ------------------------------------------------------------
clim <- do.call(rbind, lapply(1:12, function(m) {
  a <- subset(area, mes == m)
  data.frame(mes = meses_pt[m], pr_media = mean(a$pr_mm), pr_p10 = q(a$pr_mm, .1), pr_mediana = q(a$pr_mm, .5),
             pr_p90 = q(a$pr_mm, .9), ETo_media = mean(a$ETo_mm), D_mediana = q(a$D_mm, .5),
             D_p10 = q(a$D_mm, .1), D_p90 = q(a$D_mm, .9), D3_mediana = q(a$D3_mm, .5),
             pct_anos_D_negativo = 100 * mean(a$D_mm < 0))
}))
salvar_tab(clim, 1, "climatologia_mensal", sprintf(
  "Climatologia mensal da área continental de Barcarena (BR-DWGD, %d-%d): precipitação (pr), evapotranspiração de referência (ETo), balanço hídrico D = pr - ETo e D acumulado em 3 meses (D3), em mm.", CFG$ano_ini, CFG$ano_fim))

lc <- rbind(data.frame(var = "Precipitação (mm/mês)", mes_f = area$mes_f, v = area$pr_mm),
            data.frame(var = "ETo (mm/mês)",          mes_f = area$mes_f, v = area$ETo_mm),
            data.frame(var = "D = pr - ETo (mm/mês)", mes_f = area$mes_f, v = area$D_mm))
lc$var <- factor(lc$var, levels = unique(lc$var))
p <- ggplot(lc, aes(mes_f, v)) +
  geom_hline(data = data.frame(var = factor("D = pr - ETo (mm/mês)", levels = levels(lc$var)), y = 0),
             aes(yintercept = y), linetype = 2, colour = "grey40") +
  geom_boxplot(fill = "#9ecae1", outlier.size = 0.8, width = 0.7) +
  facet_wrap(~var, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = NULL, title = sprintf("Regime hídrico mensal - Barcarena continental (%d-%d)", CFG$ano_ini, CFG$ano_fim)) + tema
salvar_fig(p, 1, "climatologia", sprintf(
  "Distribuição mensal (boxplots, %d-%d) da precipitação, da ETo e do balanço hídrico climático D na área continental de Barcarena. Caixas: quartis; hastes: 1,5 vez a amplitude interquartil.", CFG$ano_ini, CFG$ano_fim), h = 16)

# --- Diagnóstico do ajuste ---------------------------------------------------
diag_aj <- do.call(rbind, lapply(c("spei1", "spei3"), function(v) do.call(rbind, lapply(1:12, function(m) {
  z <- area[[v]][area$mes == m]; z <- z[is.finite(z)]
  data.frame(indice = toupper(v), mes = meses_pt[m], n = length(z), media = mean(z), dp = sd(z),
             shapiro_p = if (length(z) >= 3) stats::shapiro.test(z)$p.value else NA,
             freq_maior1_pct = 100 * mean(z >= 1), freq_menor_m1_pct = 100 * mean(z <= -1))
}))))
salvar_tab(diag_aj, 2, "diagnostico_ajuste", sprintf(
  "Diagnóstico do ajuste log-logístico do SPEI por mês (série regional, calibração %d-%d): média, desvio-padrão, p-valor de Shapiro-Wilk (H0: normalidade do SPEI) e frequências empíricas de SPEI >= +1 e <= -1 (valor teórico = 15,9%%).", CFG$ano_ini, CFG$ano_fim))

qq <- do.call(rbind, lapply(c("spei1", "spei3"), function(v) do.call(rbind, lapply(1:12, function(m) {
  z <- sort(area[[v]][area$mes == m]); z <- z[is.finite(z)]
  data.frame(indice = toupper(v), mes_f = fmes(m), teor = stats::qnorm(stats::ppoints(length(z))), obs = z)
}))))
p <- ggplot(qq, aes(teor, obs, colour = indice)) + geom_abline(slope = 1, intercept = 0, colour = "grey50") +
  geom_point(size = 0.8, alpha = 0.8) + facet_wrap(~mes_f, ncol = 4) +
  scale_colour_manual(values = c(SPEI1 = "#2166ac", SPEI3 = "#b35806"), name = NULL) +
  labs(x = "Quantil teórico N(0,1)", y = "SPEI observado", title = "Diagnóstico do ajuste: gráficos quantil-quantil por mês") + tema
salvar_fig(p, "S1", "qqplot_ajuste", "Gráficos quantil-quantil do SPEI-1 e do SPEI-3 (série regional) contra a normal padrão, por mês.", h = 14)

# --- Séries e calendário histórico ------------------------------------------
st <- rbind(
  data.frame(indice = "SPEI-1 (ameaça úmida: SPEI-1 >= +1)", data = area$data, z = area$spei1,
             ev = ifelse(area$spei1 >= lim_u, "evento úmido", ifelse(area$spei1 <= -1, "seco", "normal"))),
  data.frame(indice = "SPEI-3 (ameaça seca: SPEI-3 <= -1)", data = area$data, z = area$spei3,
             ev = ifelse(area$spei3 <= lim_s, "evento seco", ifelse(area$spei3 >= 1, "úmido", "normal"))))
p <- ggplot(st, aes(data, z, fill = ev)) + geom_col(width = 28) +
  geom_hline(yintercept = c(-1, 1), linetype = 2, linewidth = 0.3) + facet_wrap(~indice, ncol = 1) +
  scale_fill_manual(values = c("evento úmido" = "#08519c", "úmido" = "#9ecae1", "evento seco" = "#8c510a",
                               "seco" = "#dfc27d", normal = "grey75"), name = NULL) +
  scale_x_date(date_breaks = "5 years", date_labels = "%Y", expand = c(0.01, 0)) +
  labs(x = NULL, y = "SPEI", title = sprintf("Evolução do SPEI-1 e do SPEI-3 - Barcarena continental (%d-%d)", CFG$ano_ini, CFG$ano_fim)) + tema
salvar_fig(p, 2, "series_spei", sprintf(
  "Séries mensais do SPEI-1 e do SPEI-3 da área continental de Barcarena (%d-%d). Linhas tracejadas: limiares de ±1. Cores escuras: meses de ameaça úmida (SPEI-1 >= +1) e de ameaça seca (SPEI-3 <= -1).", CFG$ano_ini, CFG$ano_fim), h = 13)

hm <- rbind(data.frame(indice = "SPEI-1 (ameaça úmida)", ano = area$ano, mes_f = area$mes_f, z = area$spei1, ev = area$spei1 >= lim_u),
            data.frame(indice = "SPEI-3 (ameaça seca)",  ano = area$ano, mes_f = area$mes_f, z = area$spei3, ev = area$spei3 <= lim_s))
p <- ggplot(hm, aes(mes_f, ano, fill = pmax(pmin(z, 2.5), -2.5))) + geom_tile(colour = "white", linewidth = 0.2) +
  geom_tile(data = subset(hm, ev), colour = "black", linewidth = 0.45, fill = NA) + facet_wrap(~indice, nrow = 1) +
  scale_fill_distiller(palette = "BrBG", direction = 1, limits = c(-2.5, 2.5), name = "SPEI") +
  scale_y_reverse(breaks = seq(CFG$ano_ini, CFG$ano_fim, 5), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "Calendário histórico das ameaças (contorno preto = evento)") + tema + theme(legend.position = "right")
salvar_fig(p, 3, "calendario_historico", sprintf(
  "Calendário histórico ano × mês do SPEI-1 e do SPEI-3 (%d-%d). Células contornadas indicam eventos de ameaça úmida (SPEI-1 >= +1) ou seca (SPEI-3 <= -1).", CFG$ano_ini, CFG$ano_fim), w = 18, h = 16)

# --- Análise mensal de cada ameaça ------------------------------------------
analisa <- function(tipo) {
  v <- if (tipo == "umida") "spei1" else "spei3"; vd <- if (tipo == "umida") "D_mm" else "D3_mm"
  sg <- if (tipo == "umida") 1 else -1
  do.call(rbind, lapply(1:12, function(m) {
    a <- subset(area, mes == m); z <- a[[v]]; zs <- sg * z; e <- zs >= 1
    cl <- table(classe_z(zs[e])); i1 <- a$ano <= P1[2]; i2 <- a$ano >= P2[1]
    ft <- stats::fisher.test(matrix(c(sum(e[i1], na.rm = TRUE), sum(!e[i1], na.rm = TRUE),
                                      sum(e[i2], na.rm = TRUE), sum(!e[i2], na.rm = TRUE)), 2))
    ic <- boot_prop(e)
    thr <- sapply(CFG$niveis_z, function(k) lim_fisico(z, a[[vd]], sg * k))
    out <- data.frame(mes = meses_pt[m], n_anos = sum(is.finite(z)), n_eventos = sum(e, na.rm = TRUE),
                      prob_pct = 100 * mean(e, na.rm = TRUE), ic95_inf = 100 * ic[1], ic95_sup = 100 * ic[2],
                      n_moderado = as.integer(cl["moderado"]), n_severo = as.integer(cl["severo"]),
                      n_extremo = as.integer(cl["extremo"]),
                      prob_P1_pct = 100 * mean(e[i1], na.rm = TRUE), prob_P2_pct = 100 * mean(e[i2], na.rm = TRUE),
                      fisher_p = ft$p.value)
    if (tipo == "umida") {
      eto_med <- stats::median(a$ETo_mm)
      out$D_lim_1.0 <- thr[1]; out$D_lim_1.5 <- thr[2]; out$D_lim_2.0 <- thr[3]
      out$pr_equiv_1.0 <- thr[1] + eto_med; out$pr_equiv_1.5 <- thr[2] + eto_med; out$pr_equiv_2.0 <- thr[3] + eto_med
      out$pr_mediana <- stats::median(a$pr_mm)
      k <- which.max(z); out$spei_max <- z[k]; out$ano_max <- a$ano[k]; out$pr_no_max <- a$pr_mm[k]
    } else {
      out$D3_lim_m1.0 <- thr[1]; out$D3_lim_m1.5 <- thr[2]; out$D3_lim_m2.0 <- thr[3]
      out$D3_mediana <- stats::median(a$D3_mm, na.rm = TRUE)
      out$deficit_absoluto <- ifelse(is.na(thr[1]), NA, thr[1] < 0)
      k <- which.min(z); out$spei_min <- z[k]; out$ano_min <- a$ano[k]; out$D3_no_min <- a$D3_mm[k]
    }
    out
  }))
}
tab_u <- analisa("umida"); tab_s <- analisa("seca")
tab_u$fisher_q <- stats::p.adjust(tab_u$fisher_p, "BH"); tab_s$fisher_q <- stats::p.adjust(tab_s$fisher_p, "BH")
for (cc in c("n_moderado", "n_severo", "n_extremo")) {
  tab_u[[cc]][is.na(tab_u[[cc]])] <- 0L; tab_s[[cc]][is.na(tab_s[[cc]])] <- 0L }
salvar_tab(tab_u, 3, "ameaca_umida_mensal", sprintf(
  "Ameaça úmida (SPEI-1 >= +1) por mês, %d-%d: eventos, probabilidade (%%) com IC 95%% bootstrap, classes, probabilidade em P1 (%s) e P2 (%s) com teste exato de Fisher (p e q-FDR), limiares físicos de D e chuva mensal equivalente para SPEI-1 = +1, +1,5 e +2, e mês de maior SPEI-1.",
  CFG$ano_ini, CFG$ano_fim, per_lab(P1), per_lab(P2)))
salvar_tab(tab_s, 5, "ameaca_seca_mensal", sprintf(
  "Ameaça seca (SPEI-3 <= -1) por mês, %d-%d: eventos, probabilidade (%%) com IC 95%% bootstrap, classes, probabilidade em P1 (%s) e P2 (%s) com teste exato de Fisher (p e q-FDR), limiares físicos do balanço acumulado D3 para SPEI-3 = -1, -1,5 e -2, déficit absoluto no limiar e mês de menor SPEI-3.",
  CFG$ano_ini, CFG$ano_fim, per_lab(P1), per_lab(P2)))

mk_long <- function(tab, nome) {
  cl <- rbind(data.frame(mes_f = fmes(1:12), classe = "moderado", v = 100 * tab$n_moderado / tab$n_anos),
              data.frame(mes_f = fmes(1:12), classe = "severo",   v = 100 * tab$n_severo   / tab$n_anos),
              data.frame(mes_f = fmes(1:12), classe = "extremo",  v = 100 * tab$n_extremo  / tab$n_anos))
  cl$ameaca <- nome; cl
}
fl <- rbind(mk_long(tab_u, nm_u), mk_long(tab_s, nm_s))
fl$classe <- factor(fl$classe, levels = c("extremo", "severo", "moderado")); fl$ameaca <- factor(fl$ameaca, levels = c(nm_u, nm_s))
ic <- rbind(data.frame(ameaca = nm_u, mes_f = fmes(1:12), lo = tab_u$ic95_inf, hi = tab_u$ic95_sup,
                       P1 = tab_u$prob_P1_pct, P2 = tab_u$prob_P2_pct, sig = tab_u$fisher_p < alfa),
            data.frame(ameaca = nm_s, mes_f = fmes(1:12), lo = tab_s$ic95_inf, hi = tab_s$ic95_sup,
                       P1 = tab_s$prob_P1_pct, P2 = tab_s$prob_P2_pct, sig = tab_s$fisher_p < alfa))
ic$ameaca <- factor(ic$ameaca, levels = levels(fl$ameaca))
icp <- rbind(data.frame(ic[, c("ameaca", "mes_f")], per = per_lab(P1), v = ic$P1),
             data.frame(ic[, c("ameaca", "mes_f")], per = per_lab(P2), v = ic$P2))
p <- ggplot(fl, aes(mes_f, v)) + geom_col(aes(fill = classe), width = 0.7) +
  geom_errorbar(data = ic, aes(x = mes_f, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.25, colour = "grey30") +
  geom_point(data = icp, aes(x = mes_f, y = v, shape = per), position = position_dodge(width = 0.6), size = 1.8) +
  geom_text(data = subset(ic, sig), aes(x = mes_f, y = hi + 4, label = "*"), inherit.aes = FALSE, size = 5) +
  geom_hline(yintercept = 100 * p_teor, linetype = 2, colour = "grey40") + facet_wrap(~ameaca, ncol = 1) +
  scale_fill_manual(values = c(moderado = "#fdd49e", severo = "#fc8d59", extremo = "#b30000"), name = "Classe") +
  scale_shape_manual(values = c(17, 16), name = "Subperíodo") +
  labs(x = NULL, y = "Probabilidade de ocorrência (%)", title = "Probabilidade mensal de ocorrência das ameaças climáticas") + tema
salvar_fig(p, 4, "probabilidade_mensal", sprintf(
  "Probabilidade mensal de ocorrência (%%) das ameaças úmida e seca, %d-%d, por classe de intensidade (barras), com IC 95%% bootstrap e probabilidade em %s e %s (símbolos). Linha tracejada: 15,9%%. *: Fisher p < 0,05.",
  CFG$ano_ini, CFG$ano_fim, per_lab(P1), per_lab(P2)), h = 15)

nmu2 <- "Ameaça úmida: chuva mensal equivalente (mm)"; nms2 <- "Ameaça seca: balanço acumulado D3 (mm/3 meses)"
lu <- rbind(data.frame(ameaca = nmu2, mes_f = fmes(1:12), nivel = "SPEI-1 = +1,0", v = tab_u$pr_equiv_1.0),
            data.frame(ameaca = nmu2, mes_f = fmes(1:12), nivel = "SPEI-1 = +1,5", v = tab_u$pr_equiv_1.5),
            data.frame(ameaca = nmu2, mes_f = fmes(1:12), nivel = "SPEI-1 = +2,0", v = tab_u$pr_equiv_2.0),
            data.frame(ameaca = nms2, mes_f = fmes(1:12), nivel = "SPEI-3 = -1,0", v = tab_s$D3_lim_m1.0),
            data.frame(ameaca = nms2, mes_f = fmes(1:12), nivel = "SPEI-3 = -1,5", v = tab_s$D3_lim_m1.5),
            data.frame(ameaca = nms2, mes_f = fmes(1:12), nivel = "SPEI-3 = -2,0", v = tab_s$D3_lim_m2.0))
lu$ameaca <- factor(lu$ameaca, levels = c(nmu2, nms2))
rib <- rbind(data.frame(ameaca = nmu2, mes_f = fmes(1:12), lo = clim$pr_p10, md = clim$pr_mediana, hi = clim$pr_p90),
             do.call(rbind, lapply(1:12, function(m) { d3 <- area$D3_mm[area$mes == m]
               data.frame(ameaca = nms2, mes_f = fmes(m), lo = q(d3, .1), md = q(d3, .5), hi = q(d3, .9)) })))
rib$ameaca <- factor(rib$ameaca, levels = levels(lu$ameaca))
p <- ggplot() + geom_ribbon(data = rib, aes(mes_f, ymin = lo, ymax = hi, group = 1), fill = "grey85") +
  geom_line(data = rib, aes(mes_f, md, group = 1), colour = "grey40", linetype = 2) +
  geom_hline(data = data.frame(ameaca = factor(nms2, levels = levels(lu$ameaca)), y = 0), aes(yintercept = y), colour = "red", linewidth = 0.3) +
  geom_line(data = lu, aes(mes_f, v, colour = nivel, group = nivel), linewidth = 0.8, na.rm = TRUE) +
  geom_point(data = lu, aes(mes_f, v, colour = nivel), size = 1.6, na.rm = TRUE) +
  facet_wrap(~ameaca, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("#9ecae1", "#3182bd", "#08306b", "#fdae6b", "#e6550d", "#7f2704"), name = NULL) +
  labs(x = NULL, y = "mm", title = "Limiares físicos das ameaças por mês") + tema + guides(colour = guide_legend(nrow = 2))
salvar_fig(p, 5, "limiares_fisicos", "Limiares físicos mensais das ameaças: chuva mensal equivalente a SPEI-1 = +1,0, +1,5 e +2,0 (painel da ameaça úmida) e balanço hídrico acumulado em três meses (D3) correspondente a SPEI-3 = -1,0, -1,5 e -2,0 (painel da ameaça seca). Faixa cinza: percentis 10-90 da climatologia; linha tracejada: mediana; linha vermelha: D3 = 0. Pontos ausentes indicam níveis não atingidos no período.", h = 15)

# --- Tendências e contagens anuais -------------------------------------------
tend <- do.call(rbind, lapply(c("spei1", "spei3"), function(v) do.call(rbind, lapply(1:12, function(m) {
  a <- subset(area, mes == m); r <- mk_hr(a[[v]], a$ano)
  data.frame(indice = toupper(v), mes = meses_pt[m], n = r[["n"]], tau = r[["tau"]], p_MK = r[["p"]],
             p_MK_HR = r[["p_mod"]], sen_por_decada = 10 * r[["sen"]])
}))))
tend$q_FDR <- ave(tend$p_MK_HR, tend$indice, FUN = function(p) stats::p.adjust(p, "BH"))
tend$ameaca_intensifica <- with(tend, ifelse(is.na(sen_por_decada), NA,
                               ifelse(indice == "SPEI1", sen_por_decada > 0, sen_por_decada < 0)))
cont <- data.frame(ano = anos,
  umida = sapply(anos, function(y) sum(area$spei1[area$ano == y] >= lim_u, na.rm = TRUE)),
  seca  = sapply(anos, function(y) sum(area$spei3[area$ano == y] <= lim_s, na.rm = TRUE)))
anual <- do.call(rbind, lapply(c("umida", "seca"), function(h) {
  r <- mk_hr(cont[[h]], cont$ano); pt <- pettitt(cont[[h]], cont$ano)
  pm <- perm_test(cont[[h]][cont$ano <= P1[2]], cont[[h]][cont$ano >= P2[1]])
  data.frame(serie = paste0("meses com ameaça ", ifelse(h == "umida", "úmida", "seca"), " por ano"),
             media_P1 = mean(cont[[h]][cont$ano <= P1[2]]), media_P2 = mean(cont[[h]][cont$ano >= P2[1]]),
             permut_p = pm[["p"]], tau = r[["tau"]], p_MK_HR = r[["p_mod"]], sen_por_decada = 10 * r[["sen"]],
             pettitt_ano = pt[["ano_mudanca"]], pettitt_p = pt[["p"]])
}))
salvar_tab(tend, 8, "tendencias_mensais", sprintf(
  "Tendências mensais do SPEI-1 e do SPEI-3 (%d-%d): tau de Kendall, p do Mann-Kendall original e modificado (Hamed & Rao), declive de Sen por década, q-FDR (Benjamini-Hochberg, 12 meses) e sentido do declive em relação à ameaça.", CFG$ano_ini, CFG$ano_fim))
salvar_tab(anual, 7, "tendencias_contagens_anuais", sprintf(
  "Número anual de meses com ameaça úmida e seca: médias em %s e %s com teste de permutação (%d), tendência MK-HR com declive de Sen (meses por década) e ponto de mudança de Pettitt.",
  per_lab(P1), per_lab(P2), CFG$N_perm))
write.csv(cont, file.path(DIR$tab, "apoio_contagens_anuais.csv"), row.names = FALSE)

td <- tend; td$mes_f <- factor(td$mes, levels = meses_pt)
td$ameaca <- factor(ifelse(td$indice == "SPEI1", nm_u, nm_s), levels = c(nm_u, nm_s))
td$efeito <- ifelse(td$ameaca_intensifica, "intensificação da ameaça", "atenuação da ameaça")
td$rot <- ifelse(td$p_MK_HR < alfa, ifelse(td$q_FDR < CFG$q_fdr, "**", "*"), "")
p <- ggplot(td, aes(mes_f, sen_por_decada, fill = efeito)) + geom_col(width = 0.7) + geom_hline(yintercept = 0) +
  geom_text(aes(label = rot, vjust = ifelse(sen_por_decada >= 0, -0.2, 1.2)), size = 5) + facet_wrap(~ameaca, ncol = 1) +
  scale_fill_manual(values = c("intensificação da ameaça" = "#d7301f", "atenuação da ameaça" = "#74a9cf"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  labs(x = NULL, y = "Declive de Sen (SPEI por década)", title = "Tendências mensais das ameaças climáticas") + tema
salvar_fig(p, 8, "tendencias_mensais", sprintf(
  "Declive de Sen (SPEI por década) por mês, %d-%d, para o SPEI-1 (ameaça úmida) e o SPEI-3 (ameaça seca). Vermelho: sentido de intensificação da ameaça; azul: atenuação. *: p < 0,05 no Mann-Kendall modificado (Hamed & Rao, 1998); **: também q-FDR < %s.",
  CFG$ano_ini, CFG$ano_fim, fmt(CFG$q_fdr, 2)), h = 14)

cl2 <- rbind(data.frame(ameaca = nm_u, ano = cont$ano, n = cont$umida), data.frame(ameaca = nm_s, ano = cont$ano, n = cont$seca))
cl2$ameaca <- factor(cl2$ameaca, levels = c(nm_u, nm_s))
linhas <- do.call(rbind, lapply(c("umida", "seca"), function(h) {
  y <- cont[[h]]; s <- mk_hr(y, cont$ano)[["sen"]]; b <- stats::median(y - s * cont$ano)
  data.frame(ameaca = ifelse(h == "umida", nm_u, nm_s), ano = cont$ano, fit = b + s * cont$ano) }))
linhas$ameaca <- factor(linhas$ameaca, levels = levels(cl2$ameaca))
pet <- data.frame(ameaca = factor(c(nm_u, nm_s), levels = levels(cl2$ameaca)), ano = anual$pettitt_ano, p = anual$pettitt_p)
p <- ggplot(cl2, aes(ano, n)) + geom_col(aes(fill = ameaca), width = 0.8, show.legend = FALSE) +
  geom_line(data = linhas, aes(ano, fit), linewidth = 0.8) +
  geom_vline(data = subset(pet, p < alfa), aes(xintercept = ano + 0.5), linetype = 2, colour = "red") +
  facet_wrap(~ameaca, ncol = 1) + scale_fill_manual(values = setNames(c("#3182bd", "#a6611a"), c(nm_u, nm_s))) +
  labs(x = NULL, y = "Meses com ameaça no ano", title = "Frequência anual das ameaças e tendência") + tema
salvar_fig(p, 7, "contagens_anuais", sprintf(
  "Número de meses por ano com ameaça úmida e seca, %d-%d. Linha preta: tendência de Sen; linha vermelha tracejada: ponto de mudança de Pettitt (exibido se p < 0,05).", CFG$ano_ini, CFG$ano_fim), h = 13)

# --- Eventos -----------------------------------------------------------------
ret_emp <- function(sev) round((n_anos + 1) / rank(-sev, ties.method = "first"), 1)
ev_s <- eventos_runs(area$data, area$spei3, lim_s, "seca")
ev_u <- eventos_runs(area$data, area$spei1, lim_u, "umida")
if (!is.null(ev_s)) { ev_s <- ev_s[order(-ev_s$severidade), ]; ev_s$T_retorno_anos <- ret_emp(ev_s$severidade) }
if (!is.null(ev_u)) { ev_u <- ev_u[order(-ev_u$severidade), ]; ev_u$T_retorno_anos <- ret_emp(ev_u$severidade) }
salvar_tab(ev_s, 6, "eventos_secos", sprintf(
  "Eventos de seca sazonal (sequências de meses com SPEI-3 <= -1), %d-%d, por severidade decrescente, com tempo de retorno empírico (Weibull).", CFG$ano_ini, CFG$ano_fim))
salvar_tab(ev_u, 4, "eventos_umidos", sprintf(
  "Eventos de excedente hídrico (sequências de meses com SPEI-1 >= +1), %d-%d, por severidade decrescente, com tempo de retorno empírico (Weibull).", CFG$ano_ini, CFG$ano_fim))
evb <- rbind(if (!is.null(ev_u)) data.frame(ameaca = nm_u, ev_u), if (!is.null(ev_s)) data.frame(ameaca = nm_s, ev_s))
evb$ameaca <- factor(evb$ameaca, levels = c(nm_u, nm_s))
evb$rot <- ifelse(ave(evb$severidade, evb$ameaca, FUN = function(s) rank(-s, ties.method = "first")) <= 6, evb$inicio, "")
p <- ggplot(evb, aes(duracao_meses, severidade)) + geom_point(aes(size = abs(pico_spei), colour = ano_pico), alpha = 0.8) +
  geom_text(aes(label = rot), size = 2.6, vjust = -1.1) + facet_wrap(~ameaca, ncol = 2, scales = "free") +
  scale_colour_viridis_c(name = "Ano do pico") + scale_size_continuous(name = "|pico SPEI|", range = c(1.5, 6)) +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(x = "Duração (meses)", y = "Severidade (soma de |SPEI|)", title = "Características dos eventos (teoria de sequências)") +
  tema + theme(legend.position = "right")
salvar_fig(p, 6, "eventos_duracao_severidade", sprintf(
  "Duração × severidade dos eventos úmidos (SPEI-1 >= +1) e secos (SPEI-3 <= -1), %d-%d. Tamanho: magnitude do pico; cor: ano do pico; rótulos: início dos seis eventos mais severos de cada ameaça.", CFG$ano_ini, CFG$ano_fim), w = 20, h = 11)
