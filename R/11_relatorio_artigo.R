###############################################################################
# 11_relatorio_artigo.R — relatorio_artigo.txt: confere, um a um, os números do
#                         manuscrito (GeoHazards) contra as tabelas do pipeline
#
# Para cada afirmação numérica do manuscrito, grava o valor escrito no texto,
# o valor recalculado agora e o estado (OK / VERIFICAR). Em seguida, despeja
# as tabelas principais em texto. Saídas em saidas/artigo/:
#   relatorio_artigo.txt   (completo, para colar e conferir)
#   checagem_manuscrito.csv
###############################################################################

logm("\n=== MÓDULO 11 — Relatório de conferência do manuscrito | ", format(Sys.time()), " ===")
`%||%` <- function(a, b) if (is.null(a)) b else a
DA <- file.path(DIR$base, "artigo"); dir.create(DA, showWarnings = FALSE, recursive = TRUE)
TXT <- character(); out <- function(...) TXT <<- c(TXT, paste0(...))
CK <- data.frame(secao = character(), item = character(), manuscrito = character(), calculado = character(), estado = character())
sec <- ""
secao <- function(t) { sec <<- t; out(""); out(strrep("=", 100)); out(t); out(strrep("=", 100)) }
ck <- function(item, manus, calc) {
  calc <- tryCatch(force(calc), error = function(e) paste0("(erro: ", conditionMessage(e), ")"))
  calc <- tryCatch(as.character(calc), error = function(e) "(erro)")
  if (!length(calc)) calc <- "(vazio)"; calc <- paste(ifelse(is.na(calc), "NA", calc), collapse = " / "); est <- if (identical(trimws(manus), trimws(calc))) "OK" else "VERIFICAR"
  CK[nrow(CK) + 1, ] <<- list(sec, item, manus, calc, est)
  out(sprintf("[%-9s] %s\n             manuscrito: %s | pipeline: %s", est, item, manus, calc))
}
nota <- function(...) out("             nota: ", ...)
f0 <- function(x) formatC(round(x), format = "d", big.mark = "")
f1 <- function(x) formatC(x, format = "f", digits = 1); f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)
m0 <- function(x) gsub("-", "−", f0(x))
fp <- function(p) if (p < 0.001) "< 0.001" else if (p < 0.01) f3(p) else f2(p)
fp3 <- function(p) f3(p)
MON <- c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"); en <- setNames(MON, meses_pt)
lista <- function(x) paste(x, collapse = ", ")
NIV <- c("Baixo", "Moderado", "Alto", "Muito alto"); NIV_EN <- setNames(c("Low", "Moderate", "High", "Very high"), NIV)
tem <- function(ch) !is.null(REG$tab[[ch]])

clim <- ler_tab("climatologia_mensal"); tu <- ler_tab("ameaca_umida_mensal"); ts <- ler_tab("ameaca_seca_mensal")
for (nm in c("pr_equiv_1.0", "pr_equiv_2.0")) if (!nm %in% names(tu)) names(tu)[names(tu) == make.names(nm)] <- nm
for (nm in c("D3_lim_m1.0", "D3_lim_m2.0")) if (!nm %in% names(ts)) names(ts)[names(ts) == make.names(nm)] <- nm
for (nm in c("pr_equiv_1.0", "pr_equiv_2.0")) tu[[nm]] <- as.numeric(tu[[nm]]); for (nm in c("D3_lim_m1.0", "D3_lim_m2.0")) ts[[nm]] <- as.numeric(ts[[nm]])
tend <- ler_tab("tendencias_mensais"); an <- ler_tab("tendencias_contagens_anuais"); campo <- ler_tab("significancia_campo")
ev_s <- ler_tab("eventos_secos"); ev_u <- ler_tab("eventos_umidos"); cal <- ler_tab("calendario_ameacas")
cal$haz <- ifelse(grepl("^ú|^u", cal$ameaca), "umida", "seca")
W1 <- tu[["pr_equiv_1.0"]]; W2 <- tu[["pr_equiv_2.0"]]; S1 <- ts[["D3_lim_m1.0"]]; S2 <- ts[["D3_lim_m2.0"]]
names(W1) <- names(W2) <- names(S1) <- names(S2) <- MON

out("RELATÓRIO DE CONFERÊNCIA DO MANUSCRITO — GeoHazards (draft)")
out("From Drought and Excess-Water Indices to a Preventive Calendar: ENSO-Conditioned Hydroclimatic Hazards")
out("for an Industrial Hub in the Eastern Amazon")
out("Gerado em ", format(Sys.time(), "%Y-%m-%d %H:%M"), " | R ", R.version$major, ".", R.version$minor,
    " | período ", CFG$ano_ini, "-", CFG$ano_fim, " | N_mc = ", CFG$N_mc, " | B_boot = ", CFG$B_boot, " | semente = ", CFG$semente)
out("Estados: OK = valor do pipeline igual ao do texto, no mesmo arredondamento; VERIFICAR = diferente (ler a nota).")

# ------------------------------------------------------------------------------
secao("1. CLIMATOLOGIA E BALANÇO HÍDRICO (Seções 2.1 e 3.1; Figura 3a)")
ck("Precipitação média anual (mm)", "2848", f0(sum(clim$pr_media)))
ck("ETo média anual (mm)", "1433", f0(sum(clim$ETo_media)))
ck("Meses com P > ETo (D mediano > 0)", "Dec, Jan, Feb, Mar, Apr, May, Jun, Jul",
   { o <- c(12, 1:11); lista(MON[o][clim$D_mediana[o] > 0]) })
ck("Meses com P média > 400 mm", "Mar, Apr", lista(en[clim$mes[clim$pr_media > 400]]))
ck("Meses com D mediano < 0", "Aug, Sep, Oct, Nov", lista(en[clim$mes[clim$D_mediana < 0]]))
ck("D mediano de outubro (mm)", "−60", m0(clim$D_mediana[clim$mes == "Out"]))
ck("% de anos com D < 0 em setembro e outubro", "80, 80", paste(f0(clim$pct_anos_D_negativo[clim$mes %in% c("Set", "Out")]), collapse = ", "))
ck("Meses com D3 mediano < 0", "Sep, Oct, Nov, Dec", lista(en[clim$mes[clim$D3_mediana < 0]]))

# ------------------------------------------------------------------------------
secao("2. VALIDAÇÃO (Seção 3.1; Figura S1)")
if (tem("metricas_precipitacao")) {
  v <- ler_tab("metricas_precipitacao"); g <- v[grepl("pixel|c[eé]lula", v$fonte, ignore.case = TRUE) & v$escala == "mensal", ][1, ]
  ck("Pearson r mensal (célula da estação)", "0.82", f2(g$r_pearson)); ck("n meses", "492", as.character(g$n))
  ck("KGE", "0.60", f2(g$kge)); ck("NSE", "0.59", f2(g$nse)); ck("PBIAS (%; grade mais úmida)", "+23", paste0("+", f0(g$pbias_pct)))
  ga <- v[grepl("[aá]rea", v$fonte, ignore.case = TRUE) & v$escala == "mensal", ]
  if (nrow(ga)) { ck("Pearson r mensal (média da área, Figura S1a)", "0.83", f2(ga$r_pearson[1])); nota("o texto cita 0.82 (célula); a Figura S1a mostra a média da área.") }
}
if (tem("metricas_subperiodos")) {
  v5 <- ler_tab("metricas_subperiodos"); v5 <- v5[grepl("pixel|c[eé]lula", v5$fonte, ignore.case = TRUE) & v5$escala == "mensal", ]
  ck("PBIAS antes/depois da quebra (%)", "+43 (1985-2007), +6 (2008-2025)", paste(sprintf("+%s (%s)", f0(v5$pbias_pct), v5$periodo), collapse = ", "))
}
if (tem("homogeneidade")) {
  h <- ler_tab("homogeneidade"); h <- h[grepl("^esta.*total anual", h$serie), ]
  ck("Ano de quebra (SNHT, Buishand, Pettitt)", "2007, 2007, 2007", lista(h$ano_quebra))
  ck("p dos três testes < 0.001", "TRUE", as.character(all(h$p_valor < 0.001)))
  nota("p-valores: ", lista(paste0(h$teste, " = ", signif(h$p_valor, 2))), " (piso do teste de permutação, B = ", CFG$estacao$B_perm, ").")
  ck("Total anual médio da estação antes/depois (mm)", "1879, 2797", paste(f0(h$media_antes[1]), f0(h$media_depois[1]), sep = ", "))
}

# ------------------------------------------------------------------------------
secao("3. LIMIARES FÍSICOS E PROBABILIDADE MENSAL (Seção 3.2; Tabela 2; Figuras 3b-c e 4a)")
ck("Limiar úmido mínimo (SPEI-1 = +1; mm, mês)", "136 (Oct)", sprintf("%s (%s)", f0(min(W1)), names(which.min(W1))))
ck("Limiar úmido máximo (mm, mês)", "500 (Mar)", sprintf("%s (%s)", f0(max(W1)), names(which.max(W1))))
ck("Meses com limiar +1 > 400 mm", "Jan, Feb, Mar, Apr, May", lista(MON[W1 > 400]))
ck("Meses com limiar +2 definido em Feb-May e faixa (mm)", "Feb, Mar, May: 528-611",
   sprintf("%s: %s-%s", lista(MON[2:5][is.finite(W2[2:5])]), f0(min(W2[2:5], na.rm = TRUE)), f0(max(W2[2:5], na.rm = TRUE))))
ck("D3 no limiar seco > 0 (meses)", "Jan, Feb, Mar, Apr, May, Jun, Jul", lista(MON[S1 > 0]))
ck("D3 no limiar seco < 0 (meses)", "Aug, Sep, Oct, Nov, Dec", lista(MON[S1 < 0]))
ck("D3 no limiar seco: set, out, nov (mm)", "−154, −218, −246", lista(m0(S1[c("Sep", "Oct", "Nov")])))
ck("D3 a SPEI-3 = -2, set-nov (faixa, mm)", "−258 to −335", sprintf("%s to %s", m0(max(S2[9:11], na.rm = TRUE)), m0(min(S2[9:11], na.rm = TRUE))))
ck("Meses com ameaça úmida, 1985-2025", "89", as.character(sum(tu$n_eventos)))
ck("Meses com ameaça seca, 1985-2025", "91", as.character(sum(ts$n_eventos)))
ck("Faixa da probabilidade mensal úmida (%)", "14.6-22.0", sprintf("%s-%s", f1(min(tu$prob_pct)), f1(max(tu$prob_pct))))
ck("Faixa da probabilidade mensal seca (%)", "14.6-22.0", sprintf("%s-%s", f1(min(ts$prob_pct)), f1(max(ts$prob_pct))))
ck("Prob. úmida 2005-2025 em Mar e Apr (%)", "28.6, 28.6", lista(f1(tu$prob_P2_pct[3:4])))
ck("Prob. úmida 2005-2025 em May, Jul, Sep, Oct, Nov (%)", "23.8, 23.8, 23.8, 23.8, 23.8", lista(f1(tu$prob_P2_pct[c(5, 7, 9:11)])))
ck("Prob. seca 2005-2025 em May e Jun (%)", "9.5, 4.8", lista(f1(ts$prob_P2_pct[5:6])))
ck("Prob. seca 2005-2025 em Sep e Oct (%)", "23.8, 23.8", lista(f1(ts$prob_P2_pct[9:10])))
ck("Diferença P1 x P2 significativa após FDR (algum mês)", "FALSE", as.character(any(c(tu$fisher_q, ts$fisher_q) < CFG$alfa, na.rm = TRUE)))
nota("menor q-FDR: úmida ", f3(min(tu$fisher_q, na.rm = TRUE)), "; seca ", f3(min(ts$fisher_q, na.rm = TRUE)), ".")
if (tem("robustez_espacial_pixels")) {
  rb <- ler_tab("robustez_espacial_pixels"); amp <- rb$pr_equiv_lim1_max - rb$pr_equiv_lim1_min
  ck("Células: amplitude do limiar +1 <= 30 mm (±15) na maioria dos meses", "TRUE", as.character(sum(amp <= 30) >= 7))
  nota("amplitude (máx - mín) entre células, mm: ", lista(paste0(MON, " ", f0(amp))))
}
ck("Analógico S1: março de máximo SPEI-1 (ano; mm; SPEI)", "2020; 614; +2.03",
   sprintf("%d; %s; +%s", tu$ano_max[3], f0(tu$pr_no_max[3]), f2(tu$spei_max[3])))
ck("Analógico S1: maio de máximo SPEI-1 (ano; mm; SPEI)", "2009; 539; +2.18",
   sprintf("%d; %s; +%s", tu$ano_max[5], f0(tu$pr_no_max[5]), f2(tu$spei_max[5])))
ck("S2: faixa do limiar +1 em Jun-Nov (mm)", "136-254", sprintf("%s-%s", f0(min(W1[6:11])), f0(max(W1[6:11]))))

# ------------------------------------------------------------------------------
secao("4. EVENTOS (Seção 3.3; Figura 4b; Tabelas S1-S2)")
ck("Número de eventos úmidos", "61", as.character(nrow(ev_u))); ck("Número de eventos secos", "32", as.character(nrow(ev_s)))
ck("Duração máxima dos eventos secos (meses)", "7", as.character(max(ev_s$duracao_meses)))
nota("eventos úmidos com 1-2 meses: ", f0(100 * mean(ev_u$duracao_meses <= 2)), "% (texto: 'mostly one or two months').")
es <- ev_s[order(-ev_s$severidade), ]; eu <- ev_u[order(-ev_u$severidade), ]
ck("3 eventos secos mais severos (início-fim: severidade; T)", "2015-09/2016-02: 10.64; 42 | 2009-10/2010-04: 10.13; 21 | 2024-08/2024-11: 7.91",
   paste(sprintf("%s/%s: %s%s", es$inicio[1:3], es$fim[1:3], f2(es$severidade[1:3]), c(paste0("; ", es$T_retorno_anos[1:2]), "")), collapse = " | "))
ck("Pico SPEI-3 do evento 2024-08 e se é o menor entre os eventos", "−2.40; TRUE",
   sprintf("%s; %s", gsub("-", "−", f2(es$pico_spei[es$inicio == "2024-08"])), es$pico_spei[es$inicio == "2024-08"] == min(ev_s$pico_spei)))
ck("3 eventos úmidos mais severos (início-fim: severidade)", "2021-07/2021-11: 8.66 | 2022-03/2022-06: 5.99 | 2020-02/2020-04: 5.33",
   paste(sprintf("%s/%s: %s", eu$inicio[1:3], eu$fim[1:3], f2(eu$severidade[1:3])), collapse = " | "))
ck("Pico SPEI-1 do evento 2021-07", "+2.10", paste0("+", f2(eu$pico_spei[eu$inicio == "2021-07"])))
a6 <- as.integer(substr(eu$inicio[1:6], 1, 4)); m6 <- as.integer(substr(eu$inicio[1:6], 6, 7))
ck("Entre os 6 úmidos mais severos: quantos em 2020-2022", "5", as.character(sum(a6 >= 2020 & a6 <= 2022)))
ck("... e quantos iniciados na estação menos chuvosa (Jun-Nov)", "3", as.character(sum(a6 >= 2020 & a6 <= 2022 & m6 %in% CFG$meses_secos)))
nota("6 mais severos: ", lista(paste0(eu$inicio[1:6], "/", eu$fim[1:6])))

# ------------------------------------------------------------------------------
secao("5. TENDÊNCIAS E SIGNIFICÂNCIA DE CAMPO (Seção 3.4; Figura 5; Tabela S3)")
t1 <- tend[tend$indice == "SPEI1", ]; t3 <- tend[tend$indice == "SPEI3", ]
ca <- campo[!campo$mes %in% meses_pt, ]; campo <- campo[campo$mes %in% meses_pt, ]
c1 <- campo[campo$indice == "SPEI1", ]; c3 <- campo[campo$indice == "SPEI3", ]
ck("SPEI-1: meses com MK-HR local p < 0.05", "May", lista(en[t1$mes[t1$p_MK_HR < CFG$alfa]]))
ck("SPEI-1 maio: Sen (/década); p MK-HR", "+0.29; 0.049", sprintf("+%s; %s", f2(t1$sen_por_decada[t1$mes == "Mai"]), f3(t1$p_MK_HR[t1$mes == "Mai"])))
mc <- function(cc, m) f3(cc$mc_p_pos[cc$mes == m])
ck("SPEI-1: meses com campo significativo (Monte Carlo, positivo)", "Apr (0.020), May (0.015)",
   lista(sprintf("%s (%s)", en[c1$mes[c1$mc_p_pos < CFG$alfa]], sapply(c1$mes[c1$mc_p_pos < CFG$alfa], function(m) mc(c1, m)))))
ck("SPEI-3: meses com campo significativo (Monte Carlo, positivo)", "Feb (0.040), Apr (0.043), May (0.014), Jun (0.018), Jul (0.023)",
   lista(sprintf("%s (%s)", en[c3$mes[c3$mc_p_pos < CFG$alfa]], sapply(c3$mes[c3$mc_p_pos < CFG$alfa], function(m) mc(c3, m)))))
nota("Monte Carlo com N_mc = ", CFG$N_mc, "; p-valores podem variar na 3a casa se N_mc ou a semente mudarem.")
ck("Maior Sen do SPEI-3 (mês; /década)", "May; +0.34", sprintf("%s; +%s", en[t3$mes[which.max(t3$sen_por_decada)]], f2(max(t3$sen_por_decada))))
ck("SPEI-3: meses com MK-HR local p < 0.05 (p)", "May (0.038)", lista(sprintf("%s (%s)", en[t3$mes[t3$p_MK_HR < CFG$alfa]], f3(t3$p_MK_HR[t3$p_MK_HR < CFG$alfa]))))
nota("o texto revisado cita o p local do SPEI-3 em maio; confira o valor exato aqui.")
if (nrow(ca)) nota("campo para o ano inteiro (", lista(unique(ca$mes)), "): ", lista(sprintf("%s mc_p_pos = %s", ca$indice, f3(ca$mc_p_pos))))
ck("Algum mês com q-FDR < 0.05 (série regional)", "FALSE", as.character(any(tend$q_FDR < CFG$alfa)))
ck("Algum mês com campo significativo de secamento (mc_p_neg < 0.05)", "FALSE", as.character(any(campo$mc_p_neg < CFG$alfa)))
ck("Algum mês com tendência local negativa significativa", "FALSE", as.character(any(tend$p_MK_HR < CFG$alfa & tend$sen_por_decada < 0)))
nenh <- function(x) if (length(x)) lista(x) else "nenhum"
nota("Walker campo significativo em: ", nenh(paste(campo$indice, en[campo$mes])[campo$walker_campo_sig %in% TRUE]),
     " | Wilks-FDR em: ", { w <- paste(campo$indice, en[campo$mes])[campo$wilks_campo_sig %in% TRUE]; if (length(w)) lista(w) else "nenhum" })
au <- an[grepl("mida", an$serie), ]; as_ <- an[grepl("seca", an$serie), ]
ck("Meses úmidos por ano: P1; P2", "1.65; 2.67", sprintf("%s; %s", f2(au$media_P1), f2(au$media_P2)))
ck("Permutação P1 x P2 (úmida)", "0.15", f2(au$permut_p))
ck("Pettitt (úmida): ano; p", "2016; 0.045", sprintf("%d; %s", au$pettitt_ano, f3(au$pettitt_p)))
ck("Meses secos por ano: P1; P2; permutação p", "2.45; 2.00; 0.59", sprintf("%s; %s; %s", f2(as_$media_P1), f2(as_$media_P2), f2(as_$permut_p)))

# ------------------------------------------------------------------------------
if (tem("correlacao_indices_climaticos")) {
  secao("6. CORRELAÇÕES COM ÍNDICES (Seção 3.5; Figura 6)")
  t9 <- ler_tab("correlacao_indices_climaticos")
  ck("Combinações mês x índice com q < 0.10: SPEI-1; SPEI-3", "20 of 84; 34 of 84",
     sprintf("%d of %d; %d of %d", sum(t9$q_FDR[t9$spei == "SPEI1"] < 0.10, na.rm = TRUE), sum(t9$spei == "SPEI1"),
             sum(t9$q_FDR[t9$spei == "SPEI3"] < 0.10, na.rm = TRUE), sum(t9$spei == "SPEI3")))
  r <- function(ix, sp, m) t9$rho[t9$indice == ix & t9$spei == sp & t9$mes == m]
  ck("SPEI-3 x MEI.v2 em junho (rho)", "−0.56", gsub("-", "−", f2(r("MEIv2", "SPEI3", "Jun"))))
  enso <- t9[t9$spei == "SPEI3" & t9$indice %in% c("MEIv2", "RONI", "Nino4", "Nino12", "ONI"), ]
  ck("Correlação ENSO mais negativa com SPEI-3 (índice, mês)", "MEIv2, Jun", sprintf("%s, %s", enso$indice[which.min(enso$rho)], en[enso$mes[which.min(enso$rho)]]))
  ck("SPEI-3 x TSA em junho (rho)", "+0.54", paste0("+", f2(r("TSA", "SPEI3", "Jun"))))
  ck("TNA isolado: alguma correlação com q < 0.10", "FALSE", as.character(any(t9$q_FDR[t9$indice == "TNA"] < 0.10, na.rm = TRUE)))
}

# ------------------------------------------------------------------------------
if (tem("probabilidade_condicional_fases")) {
  secao("7. PROBABILIDADE CONDICIONAL (Seção 3.5; Tabela 3; Figura 7)")
  t10 <- ler_tab("probabilidade_condicional_fases")
  g <- function(modo, est) t10[grepl(modo, t10$modo) & t10$estacao == est, ]
  E0 <- g("ENSO", "ano todo"); Er <- g("ENSO", "chuvosa (dez-mai)"); El <- g("ENSO", "menos chuvosa (jun-nov)")
  Gr <- g("Grad", "chuvosa (dez-mai)"); Gl <- g("Grad", "menos chuvosa (jun-nov)")
  ck("Seca, chuvosa: El Niño; neutro; La Niña (%)", "37.9; 18.8; 2.4", sprintf("%s; %s; %s", f1(Er$seca_pos_pct), f1(Er$seca_neutro_pct), f1(Er$seca_neg_pct)))
  ck("Seca, chuvosa: Fisher p", "3.5e-08", formatC(Er$seca_fisher_p, format = "e", digits = 1))
  ck("Seca, menos chuvosa: El Niño; neutro (%); p", "31.8; 11.0; 0.003", sprintf("%s; %s; %s", f1(El$seca_pos_pct), f1(El$seca_neutro_pct), f3(El$seca_fisher_p)))
  ck("Úmida, menos chuvosa: La Niña; El Niño (%); p", "23.9; 7.6; 0.020", sprintf("%s; %s; %s", f1(El$umida_neg_pct), f1(El$umida_pos_pct), f3(El$umida_fisher_p)))
  ck("Úmida, chuvosa: La Niña; El Niño (%); p", "23.8; 10.6; 0.11", sprintf("%s; %s; %s", f1(Er$umida_neg_pct), f1(Er$umida_pos_pct), f2(Er$umida_fisher_p)))
  ck("Seca, ano todo: El Niño; La Niña (%)", "34.8; 9.7", sprintf("%s; %s", f1(E0$seca_pos_pct), f1(E0$seca_neg_pct)))
  ck("Seca, gradiente: sul chuvosa; sul menos chuvosa; norte chuvosa; norte menos chuvosa (%)", "9.6; 6.5; 25.9; 26.3",
     sprintf("%s; %s; %s; %s", f1(Gr$seca_neg_pct), f1(Gl$seca_neg_pct), f1(Gr$seca_pos_pct), f1(Gl$seca_pos_pct)))
  ck("Seca, gradiente: Fisher p chuvosa; menos chuvosa", "0.007; 0.015", sprintf("%s; %s", f3(Gr$seca_fisher_p), f3(Gl$seca_fisher_p)))
  ck("Razão El Niño / La Niña (seca, chuvosa) ~ 'about sixteen times'", "16", f0(Er$seca_pos_pct / Er$seca_neg_pct))
  ck("Razão El Niño / neutro (seca, chuvosa) ~ 'doubled'", "2.0", f1(Er$seca_pos_pct / Er$seca_neutro_pct))
}

# ------------------------------------------------------------------------------
secao("8. CALENDÁRIO CLIMATOLÓGICO (Seções 2.6 e 3.6; Tabela 2; Figura 8a)")
lev <- function(hz, nv) lista(en[cal$mes[cal$haz == hz & cal$nivel == nv]])
ck("Úmida - Muito alto", "Mar, Apr", lev("umida", "Muito alto")); ck("Úmida - Alto", "Jan", lev("umida", "Alto"))
ck("Úmida - Moderado", "Feb, May, Jul", lev("umida", "Moderado")); ck("Úmida - Baixo", "Jun, Aug, Sep, Oct, Nov, Dec", lev("umida", "Baixo"))
nota("o texto diz 'Low from August to December'; junho também é Low (ver linha acima).")
ck("Seca - Muito alto", "Sep, Oct", lev("seca", "Muito alto")); ck("Seca - Alto", "Nov", lev("seca", "Alto"))
ck("Seca - Moderado", "Jan, Feb, Aug, Dec", lev("seca", "Moderado")); ck("Seca - Baixo", "Mar, Apr, May, Jun, Jul", lev("seca", "Baixo"))
ck("Pontos de tendência somados ao nível (tendência com q-FDR < q)", "0", as.character(sum(as.logical(cal$tendencia_intensifica))))
nota("o módulo 05 soma 1 ponto quando há tendência de intensificação com q-FDR < ", CFG$q_fdr,
     "; o manuscrito (2.6) não descreve esse ponto extra. Como nenhum mês o recebe, o calendário não muda, mas convém citar a regra.")
nota("classes de probabilidade e magnitude = tercis dos 12 meses (1-3); níveis: <= 3 Low, 4 Moderate, 5 High, >= 6 Very high.")

# ------------------------------------------------------------------------------
if (tem("condicional_sazonal_leads")) {
  secao("9. REGRA CONDICIONAL E CALENDÁRIO CONDICIONADO (Seção 3.6; Tabela 4; Figura 8b)")
  C1 <- ler_tab("condicional_sazonal_leads"); C2 <- ler_tab("calendario_condicionado")
  if (tem("probabilidade_condicional_fases")) {
    a <- C1[C1$lead == 0, ]; dif <- 0
    for (i in seq_len(nrow(a))) {
      b <- t10[startsWith(t10$modo, a$modo[i]) & t10$estacao == a$estacao[i], ][1, ]
      col <- c("La Niña" = "neg", "Gradiente sul" = "neg", "Neutro" = "neutro", "El Niño" = "pos", "Gradiente norte" = "pos")[a$fase[i]]
      dif <- max(dif, abs(a$umida_pct[i] - b[[paste0("umida_", col, "_pct")]]), abs(a$seca_pct[i] - b[[paste0("seca_", col, "_pct")]]))
    }
    ck("Módulo 09 (lead 0) reproduz a Tabela 10 (diferença máxima, p.p.)", "0.0", f1(dif))
  }
  s0 <- C1[C1$lead == 0 & C1$fase != "Neutro" & C1$estacao != "ano todo", ]
  regra <- function(d) { r <- d[d$umida_ajuste != 0 | d$seca_ajuste != 0, ]
    if (!nrow(r)) return("nenhuma")
    paste(sort(c(sprintf("%s|úmida|%s|%+d", r$fase, r$estacao, r$umida_ajuste)[r$umida_ajuste != 0],
            sprintf("%s|seca|%s|%+d", r$fase, r$estacao, r$seca_ajuste)[r$seca_ajuste != 0]), method = "radix"), collapse = "; ") }
  ck("Ajustes ENSO (lead 0)", "El Niño|seca|chuvosa (dez-mai)|+1; El Niño|seca|menos chuvosa (jun-nov)|+1; El Niño|úmida|menos chuvosa (jun-nov)|-1; La Niña|seca|chuvosa (dez-mai)|-1",
     regra(s0[s0$modo == "ENSO", ]))
  ck("Ajustes gradiente do Atlântico (lead 0)", "Gradiente sul|seca|chuvosa (dez-mai)|-1; Gradiente sul|seca|menos chuvosa (jun-nov)|-1",
     regra(s0[s0$modo != "ENSO", ]))
  gn <- s0[s0$modo != "ENSO" & s0$fase == "Gradiente norte", ]
  ck("Razões do gradiente norte (seca): chuvosa; menos chuvosa", "1.42; 1.41", paste(f2(gn$seca_razao[order(gn$estacao)]), collapse = "; "))
  ln <- s0[s0$modo == "ENSO" & s0$fase == "La Niña" & s0$estacao == "menos chuvosa (jun-nov)", ]
  ck("La Niña, úmida, menos chuvosa: razão < 1.5 (nível mantido)", "TRUE", as.character(ln$umida_razao < 1.5))
  nota("razão = ", f2(ln$umida_razao), "; p = ", f3(ln$umida_fisher_p))
  out(""); out("  Razões e p-valores (lead 0) usados na regra:")
  for (i in seq_len(nrow(s0))) out(sprintf("    %-24s %-15s %-24s úmida %5.1f%% (clim %5.1f) razão %4.2f p %.4f -> %+d | seca %5.1f%% (clim %5.1f) razão %4.2f p %.2e -> %+d",
    s0$modo[i], s0$fase[i], s0$estacao[i], s0$umida_pct[i], s0$umida_clim_pct[i], s0$umida_razao[i], s0$umida_fisher_p[i], s0$umida_ajuste[i],
    s0$seca_pct[i], s0$seca_clim_pct[i], s0$seca_razao[i], s0$seca_fisher_p[i], s0$seca_ajuste[i]))
  z <- C2[C2$lead == 0 & C2$modo == "ENSO", ]
  niv <- function(f, hz, nv) lista(en[z$mes[z$fase == f & z$ameaca == hz & z$nivel_cond == nv]])
  ck("El Niño, seca: Muito alto", "Sep, Oct, Nov", niv("El Niño", "seca", "Muito alto"))
  ck("El Niño, seca: Alto", "Jan, Feb, Aug, Dec", niv("El Niño", "seca", "Alto"))
  ck("El Niño, seca: algum mês abaixo de Moderado", "FALSE", as.character(any(z$nivel_cond[z$fase == "El Niño" & z$ameaca == "seca"] == "Baixo")))
  ck("El Niño, úmida: meses que mudam", "Jul", lista(en[z$mes[z$fase == "El Niño" & z$ameaca == "umida" & z$mudou]]))
  ck("La Niña, seca: meses que mudam", "Jan, Feb, Dec", lista(en[z$mes[z$fase == "La Niña" & z$ameaca == "seca" & z$mudou]]))
  ck("La Niña, úmida: meses que mudam", "", lista(en[z$mes[z$fase == "La Niña" & z$ameaca == "umida" & z$mudou]]))
  if (3 %in% C1$lead) {
    s3 <- C1[C1$lead == 3 & C1$fase != "Neutro" & C1$estacao != "ano todo", ]
    out(""); out("  Antecedência de 3 meses (lead 3) — o manuscrito só diz que o pipeline avalia o lead 3; confira aqui se a regra se mantém:")
    ck("Ajustes ENSO (lead 3) iguais aos do lead 0", "TRUE", as.character(identical(regra(s3[s3$modo == "ENSO", ]), regra(s0[s0$modo == "ENSO", ]))))
    nota("lead 3, ENSO: ", regra(s3[s3$modo == "ENSO", ]))
    nota("lead 3, gradiente: ", regra(s3[s3$modo != "ENSO", ]))
    for (i in seq_len(nrow(s3))) out(sprintf("    %-24s %-15s %-24s úmida %5.1f%% razão %4.2f p %.4f -> %+d | seca %5.1f%% razão %4.2f p %.2e -> %+d",
      s3$modo[i], s3$fase[i], s3$estacao[i], s3$umida_pct[i], s3$umida_razao[i], s3$umida_fisher_p[i], s3$umida_ajuste[i],
      s3$seca_pct[i], s3$seca_razao[i], s3$seca_fisher_p[i], s3$seca_ajuste[i]))
  }
}

# ------------------------------------------------------------------------------
secao("10. RESUMO DA CONFERÊNCIA")
out(sprintf("Itens conferidos: %d | OK: %d | VERIFICAR: %d", nrow(CK), sum(CK$estado == "OK"), sum(CK$estado != "OK")))
if (any(CK$estado != "OK")) { out("Itens a verificar:"); for (i in which(CK$estado != "OK")) out(sprintf("  - [%s] %s: texto %s | pipeline %s", CK$secao[i], CK$item[i], CK$manuscrito[i], CK$calculado[i])) }

# ------------------------------------------------------------------------------
secao("11. TABELAS COMPLETAS (para colar e conferir)")
despeja <- function(titulo, df, dig = 2) {
  out(""); out("--- ", titulo, " ---")
  num <- vapply(df, is.numeric, logical(1)); df[num] <- lapply(df[num], function(x) round(x, dig))
  out(utils::capture.output(print(df, row.names = FALSE, right = TRUE)))
}
despeja("Climatologia mensal", clim, 1)
despeja("Ameaça úmida mensal (limiares, probabilidades)", tu[, c("mes", "n_eventos", "prob_pct", "ic95_inf", "ic95_sup", "prob_P1_pct", "prob_P2_pct", "fisher_q", "pr_equiv_1.0", "pr_equiv_1.5", "pr_equiv_2.0", "pr_mediana")], 1)
despeja("Ameaça seca mensal (limiares, probabilidades)", ts[, c("mes", "n_eventos", "prob_pct", "ic95_inf", "ic95_sup", "prob_P1_pct", "prob_P2_pct", "fisher_q", "D3_lim_m1.0", "D3_lim_m1.5", "D3_lim_m2.0", "D3_mediana")], 1)
despeja("Tendências mensais", tend, 3); despeja("Significância de campo", campo[, c("indice", "mes", "n_sig_pos", "n_sig_neg", "walker_p_campo", "wilks_campo_sig", "mc_p_pos", "mc_p_neg")], 3)
despeja("Contagens anuais", an, 3)
despeja("Eventos úmidos (6 mais severos)", eu[1:min(6, nrow(eu)), ], 2); despeja("Eventos secos (6 mais severos)", es[1:min(6, nrow(es)), ], 2)
if (tem("probabilidade_condicional_fases")) despeja("Probabilidade condicional (lead 0)", t10, 3)
despeja("Calendário climatológico", cal[, c("ameaca", "mes", "prob_P2_pct", "magnitude", "cls_prob", "cls_mag", "pontos", "nivel")], 1)
if (tem("calendario_condicionado")) despeja("Calendário condicionado (ENSO, lead 0; só meses alterados)", subset(C2, lead == 0 & mudou), 2)
if (tem("metricas_precipitacao")) despeja("Validação: métricas", ler_tab("metricas_precipitacao"), 3)
if (tem("homogeneidade")) despeja("Validação: homogeneidade", ler_tab("homogeneidade"), 4)
out(""); out("--- Sessão do R ---"); out(utils::capture.output(print(utils::sessionInfo())))

writeLines(TXT, file.path(DA, "relatorio_artigo.txt"), useBytes = TRUE)
write.csv(CK, file.path(DA, "checagem_manuscrito.csv"), row.names = FALSE, fileEncoding = "UTF-8")
logm(sprintf("  relatorio_artigo.txt: %d itens conferidos, %d OK, %d a verificar", nrow(CK), sum(CK$estado == "OK"), sum(CK$estado != "OK")))
