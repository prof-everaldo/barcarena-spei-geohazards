###############################################################################
# 09_calendario_condicional.R — Calendário preventivo condicionado ao ENSO
#                               (regra sazonal do artigo; Tabelas C1 e C2)
#
# Para cada modo (ENSO pelo índice CFG$indice_enso; gradiente do Atlântico
# padronizado), antecedência L (CFG$leads_cond: 0 = fase do mesmo mês;
# 3 = fase observada três meses antes) e estação (ano todo; chuvosa, dez-mai;
# menos chuvosa, jun-nov):
#   * probabilidade (%) de ameaça úmida (SPEI-1 >= +1) e seca (SPEI-3 <= -1)
#     em cada fase, climatologia da estação (todas as fases) e razão
#     fase/climatologia;
#   * teste exato de Fisher (fase x ocorrência, 3 x 2).
# Regra (Seção 2.6 do artigo): o nível climatológico do mês (módulo 05) sobe
# uma classe quando razão >= CFG$razao_ativa e p < CFG$p_cond, e desce uma
# classe quando razão <= 1/CFG$razao_ativa e p < CFG$p_cond. Classes limitadas
# a Baixo e Muito alto. Com L = 0 as probabilidades reproduzem a Tabela 10
# (módulo 03); o módulo 11 confere essa igualdade.
###############################################################################

logm("\n=== MÓDULO 09 — Calendário condicionado (regra sazonal) | ", format(Sys.time()), " ===")
`%||%` <- function(a, b) if (is.null(a)) b else a
leads <- CFG$leads_cond %||% c(0L, 3L)
razao <- CFG$razao_ativa %||% 1.5
pcut  <- CFG$p_cond %||% 0.05
NIV   <- c("Baixo", "Moderado", "Alto", "Muito alto")

arq_ind <- file.path(DIR$dados, "indices_climaticos.csv")
if (!file.exists(arq_ind)) {
  logm("  Índices climáticos não encontrados (rode o módulo 03): módulo pulado.")
} else {

area <- ler_area()
ind  <- read.csv(arq_ind)
nomes <- setdiff(names(ind), c("ano", "mes"))
i_enso <- if (CFG$indice_enso %in% nomes) CFG$indice_enso else if ("ONI" %in% nomes) "ONI" else NA
i_grad <- if (!is.null(CFG$indice_gradiente) && CFG$indice_gradiente %in% nomes) CFG$indice_gradiente else NA
ind$t  <- ind$ano * 12L + ind$mes - 1L
area$t <- area$ano * 12L + area$mes - 1L

modos <- list()
if (!is.na(i_enso)) modos[["ENSO"]] <- list(ix = i_enso, lim = CFG$limiar_enso, padroniza = FALSE,
                                             rot = c("La Niña", "Neutro", "El Niño"))
if (!is.na(i_grad)) modos[["Gradiente do Atlântico"]] <- list(ix = i_grad, lim = CFG$limiar_grad_dp, padroniza = TRUE,
                                             rot = c("Gradiente sul", "Neutro", "Gradiente norte"))
estacoes <- list("ano todo" = 1:12, "chuvosa (dez-mai)" = CFG$meses_chuvosos, "menos chuvosa (jun-nov)" = CFG$meses_secos)

C1 <- do.call(rbind, lapply(names(modos), function(mn) {
  M <- modos[[mn]]
  v0 <- ind[[M$ix]][match(area$t, ind$t)]                       # mesmo mês (define média e DP do gradiente)
  mu <- mean(v0, na.rm = TRUE); dp <- sd(v0, na.rm = TRUE)
  do.call(rbind, lapply(leads, function(L) {
    v <- ind[[M$ix]][match(area$t - L, ind$t)]
    if (M$padroniza) v <- (v - mu) / dp
    fase <- cut(v, c(-Inf, -M$lim, M$lim, Inf), labels = M$rot, right = FALSE)
    fase[!is.na(v) & v >= M$lim] <- M$rot[3]
    do.call(rbind, lapply(names(estacoes), function(en) {
      k <- area$mes %in% estacoes[[en]] & !is.na(fase)
      fk <- droplevels(fase[k]); eu <- area$spei1[k] >= CFG$lim_umido; es <- area$spei3[k] <= CFG$lim_seco
      pu <- tapply(eu, fase[k], mean, na.rm = TRUE); ps <- tapply(es, fase[k], mean, na.rm = TRUE)
      nn <- table(fase[k])
      fu <- tryCatch(stats::fisher.test(table(fk, eu))$p.value, error = function(e) NA)
      fs <- tryCatch(stats::fisher.test(table(fk, es))$p.value, error = function(e) NA)
      cu <- 100 * mean(eu, na.rm = TRUE); cs <- 100 * mean(es, na.rm = TRUE)
      data.frame(modo = mn, indice = M$ix, lead = L, estacao = en, fase = M$rot, n_meses = as.integer(nn[M$rot]),
                 umida_pct = 100 * as.numeric(pu[M$rot]), umida_clim_pct = cu, umida_razao = 100 * as.numeric(pu[M$rot]) / cu, umida_fisher_p = fu,
                 seca_pct = 100 * as.numeric(ps[M$rot]), seca_clim_pct = cs, seca_razao = 100 * as.numeric(ps[M$rot]) / cs, seca_fisher_p = fs)
    }))
  }))
}))
ajuste <- function(r, p) ifelse(is.finite(r) & is.finite(p) & p < pcut & r >= razao, 1L,
                         ifelse(is.finite(r) & is.finite(p) & p < pcut & r <= 1 / razao, -1L, 0L))
C1$umida_ajuste <- ajuste(C1$umida_razao, C1$umida_fisher_p)
C1$seca_ajuste  <- ajuste(C1$seca_razao,  C1$seca_fisher_p)
C1$umida_ajuste[C1$fase == "Neutro"] <- 0L; C1$seca_ajuste[C1$fase == "Neutro"] <- 0L
salvar_tab(C1, "C1", "condicional_sazonal_leads", sprintf(
  "Probabilidade (%%) das ameaças por fase, estação e antecedência da fase (L = %s meses), climatologia da estação, razão fase/climatologia, teste exato de Fisher e ajuste de classe do calendário (+1 se razão >= %s e p < %s; -1 se razão <= %s e p < %s).",
  paste(leads, collapse = ", "), fmt(razao, 2), fmt(pcut, 2), fmt(1 / razao, 2), fmt(pcut, 2)))

# --- calendário condicionado (por mês) ----------------------------------------------
cal <- ler_tab("calendario_ameacas")
cal$haz <- ifelse(grepl("^ú|^u", cal$ameaca), "umida", "seca")
sazon <- function(m) if (m %in% CFG$meses_chuvosos) "chuvosa (dez-mai)" else "menos chuvosa (jun-nov)"
C2 <- do.call(rbind, lapply(split(C1[C1$estacao != "ano todo" & C1$fase != "Neutro", ], ~ modo + lead + fase, drop = TRUE), function(s) {
  do.call(rbind, lapply(seq_len(nrow(cal)), function(i) {
    m <- match(cal$mes[i], meses_pt); r <- s[s$estacao == sazon(m), ]
    aj <- if (cal$haz[i] == "umida") r$umida_ajuste else r$seca_ajuste
    n0 <- match(cal$nivel[i], NIV); n1 <- max(1L, min(4L, n0 + aj))
    data.frame(modo = r$modo, lead = r$lead, fase = r$fase, ameaca = cal$haz[i], mes = cal$mes[i],
               nivel_clim = NIV[n0], ajuste_regra = aj, nivel_cond = NIV[n1], mudou = n1 != n0)
  }))
}))
rownames(C2) <- NULL
salvar_tab(C2, "C2", "calendario_condicionado", sprintf(
  "Calendário preventivo condicionado por modo, fase e antecedência: nível climatológico (Tabela do módulo 05), ajuste da regra sazonal (Tabela C1) e nível resultante (limitado a Baixo e Muito alto)."))

ch <- subset(C2, mudou)
for (L in leads) for (mn in unique(C2$modo)) {
  s <- subset(ch, lead == L & modo == mn)
  logm(sprintf("  %s, lead %d: %d mês(es)-ameaça alterados%s", mn, L, nrow(s),
               if (nrow(s)) paste0(" (", paste(unique(paste(s$fase, s$ameaca)), collapse = "; "), ")") else ""))
}
}
