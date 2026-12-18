###############################################################################
# 03_moduladores.R — Modulação das ameaças pelos modos de variabilidade
#                    oceânica (Tabelas 9 e 10; Figura 9)
#
# Entrada preferencial: planilha CFG$arq_indices (data + um índice por coluna;
# na dissertação: MEIv2, RONI, Niño 4, Niño 1+2, TNA, TSA e Grad = TNA - TSA).
# Alternativa: ONI e TNA do NOAA PSL.
#
#  * Correlação de Spearman por mês: índice do mês x SPEI-1; média trimestral
#    do índice (mesmos 3 meses do acúmulo) x SPEI-3. Índices que já são médias
#    trimestrais (RONI, ONI) não são suavizados de novo. FDR (BH) por índice e
#    escala, entre os 12 meses.
#  * Probabilidade condicional das ameaças por fase do ENSO (CFG$indice_enso,
#    limiar ±CFG$limiar_enso) e por fase do gradiente do Atlântico
#    (CFG$indice_gradiente padronizado, limiar ±CFG$limiar_grad_dp), com teste
#    exato de Fisher (tabela 3 x 2).
###############################################################################

logm("\n=== MÓDULO 03 — Moduladores oceânicos | ", format(Sys.time()), " ===")
area <- ler_area(); alfa <- CFG$alfa

ler_psl <- function(src, nome) {
  l <- tryCatch(suppressWarnings(readLines(src, warn = FALSE)), error = function(e) NULL)
  if (is.null(l)) return(NULL)
  rr <- strsplit(trimws(l), "\\s+")
  ok <- vapply(rr, function(x) length(x) == 13 && grepl("^[12][0-9]{3}$", x[1]), logical(1))
  if (!any(ok)) return(NULL)
  m <- do.call(rbind, lapply(rr[ok], as.numeric))
  out <- data.frame(ano = rep(m[, 1], each = 12), mes = rep(1:12, nrow(m)), v = as.vector(t(m[, -1])))
  out$v[out$v <= -99] <- NA
  names(out)[3] <- nome
  out
}

ler_planilha_indices <- function(arq) {
  suppressPackageStartupMessages(library(readxl))
  d <- as.data.frame(read_excel(arq, sheet = 1))
  nm <- norm(names(d))
  cd <- which(nm %in% c("date", "data", "mes", "month"))[1]
  if (is.na(cd)) cd <- 1
  dt <- para_data(d[[cd]])
  if (all(is.na(dt))) stop("Não foi possível interpretar a coluna de datas de ", arq)
  out <- data.frame(ano = as.integer(format(dt, "%Y")), mes = as.integer(format(dt, "%m")))
  for (j in setdiff(seq_along(d), cd)) {
    v <- num(d[[j]]); if (mean(is.finite(v)) < 0.5) next
    out[[make.names(trimws(names(d)[j]))]] <- v
  }
  out[!is.na(out$ano), ]
}

# --- leitura dos índices -----------------------------------------------------
ind <- NULL
if (nzchar(CFG$arq_indices) && file.exists(CFG$arq_indices)) {
  ind <- ler_planilha_indices(CFG$arq_indices)
  logm("  planilha de índices: ", basename(CFG$arq_indices), " | ", paste(setdiff(names(ind), c("ano", "mes")), collapse = ", "),
       " | ", min(ind$ano), "-", max(ind$ano))
} else if (CFG$usar_indices) {
  oni <- ler_psl(CFG$fonte_oni, "ONI"); tna <- ler_psl(CFG$fonte_tna, "TNA")
  if (!is.null(oni) && !is.null(tna)) { ind <- merge(oni, tna, all = TRUE); logm("  índices do NOAA PSL: ONI e TNA") }
}
if (is.null(ind)) {
  logm("  Índices climáticos indisponíveis: módulo pulado.")
} else {
nomes <- setdiff(names(ind), c("ano", "mes"))
i_enso <- if (CFG$indice_enso %in% nomes) CFG$indice_enso else if ("ONI" %in% nomes) "ONI" else NA
i_grad <- if (CFG$indice_gradiente %in% nomes) CFG$indice_gradiente else NA
write.csv(ind, file.path(DIR$dados, "indices_climaticos.csv"), row.names = FALSE)

ai <- merge(area[, c("data", "ano", "mes", "spei1", "spei3")], ind, all.x = TRUE)
ai <- ai[order(ai$data), ]
tri <- function(v, nome) if (nome %in% CFG$indices_trimestrais) v else as.numeric(stats::filter(v, rep(1 / 3, 3), sides = 1))

# --- correlações -------------------------------------------------------------
f_cor <- function(x, y) { ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(c(NA, NA))
  ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman")); c(unname(ct$estimate), ct$p.value) }
cor_m <- do.call(rbind, lapply(nomes, function(ix) {
  v1 <- ai[[ix]]; v3 <- tri(ai[[ix]], ix)
  do.call(rbind, lapply(c("SPEI1", "SPEI3"), function(sp) {
    vv <- if (sp == "SPEI1") v1 else v3; z <- if (sp == "SPEI1") ai$spei1 else ai$spei3
    r <- do.call(rbind, lapply(1:12, function(m) { k <- ai$mes == m; f_cor(vv[k], z[k]) }))
    data.frame(indice = ix, spei = sp, agregacao = if (sp == "SPEI1" || ix %in% CFG$indices_trimestrais) "mensal" else "média de 3 meses",
               mes = meses_pt, rho = r[, 1], p = r[, 2], q_FDR = stats::p.adjust(r[, 2], "BH"))
  }))
}))
salvar_tab(cor_m, 9, "correlacao_indices_climaticos", sprintf(
  "Correlação de Spearman por mês entre os índices climáticos (%s) e o SPEI regional, %d-%d: índice do mês com o SPEI-1 e média trimestral do índice com o SPEI-3; p e q-FDR (Benjamini-Hochberg entre os 12 meses de cada índice e escala).",
  paste(nomes, collapse = ", "), CFG$ano_ini, CFG$ano_fim))

# --- probabilidade condicional por fase ------------------------------------------
fases <- list()
if (!is.na(i_enso)) fases[[paste0("ENSO (", i_enso, ")")]] <- list(
  v = ai[[i_enso]], lim = CFG$limiar_enso, rot = c("La Niña", "Neutro", "El Niño"))
if (!is.na(i_grad)) { g <- ai[[i_grad]]; gz <- (g - mean(g, na.rm = TRUE)) / sd(g, na.rm = TRUE)
  fases[[paste0("Gradiente do Atlântico (", i_grad, ")")]] <- list(
    v = gz, lim = CFG$limiar_grad_dp, rot = c("Gradiente sul", "Neutro", "Gradiente norte")) }
comp <- do.call(rbind, lapply(names(fases), function(fn) {
  F <- fases[[fn]]
  fase <- cut(F$v, c(-Inf, -F$lim, F$lim, Inf), labels = F$rot, right = FALSE)
  fase[!is.na(F$v) & F$v >= F$lim] <- F$rot[3]
  do.call(rbind, lapply(list("ano todo" = 1:12, "chuvosa (dez-mai)" = CFG$meses_chuvosos, "menos chuvosa (jun-nov)" = CFG$meses_secos),
    function(ms) {
      k <- ai$mes %in% ms & !is.na(fase); fk <- droplevels(fase[k])
      eu <- ai$spei1[k] >= CFG$lim_umido; es <- ai$spei3[k] <= CFG$lim_seco
      pu <- tapply(eu, fase[k], mean, na.rm = TRUE); ps <- tapply(es, fase[k], mean, na.rm = TRUE)
      nn <- table(fase[k])
      fu <- tryCatch(stats::fisher.test(table(fk, eu))$p.value, error = function(e) NA)
      fs <- tryCatch(stats::fisher.test(table(fk, es))$p.value, error = function(e) NA)
      data.frame(modo = fn, n_meses = sum(k), n_neg = nn[[1]], n_neutro = nn[[2]], n_pos = nn[[3]],
                 umida_neg_pct = 100 * pu[[1]], umida_neutro_pct = 100 * pu[[2]], umida_pos_pct = 100 * pu[[3]], umida_fisher_p = fu,
                 seca_neg_pct = 100 * ps[[1]], seca_neutro_pct = 100 * ps[[2]], seca_pos_pct = 100 * ps[[3]], seca_fisher_p = fs)
    }))
}))
comp <- data.frame(modo = comp$modo, estacao = rep(c("ano todo", "chuvosa (dez-mai)", "menos chuvosa (jun-nov)"), length(fases)), comp[, -1])
rownames(comp) <- NULL
salvar_tab(comp, 10, "probabilidade_condicional_fases", sprintf(
  "Probabilidade (%%) de ameaça úmida (SPEI-1 >= +1) e seca (SPEI-3 <= -1) por fase dos modos de variabilidade, no ano e por estação, com teste exato de Fisher. ENSO (%s): negativa = La Niña (<= -%s), positiva = El Niño (>= +%s). Gradiente do Atlântico (%s padronizado): negativa = gradiente sul (<= -%s DP), positiva = gradiente norte (>= +%s DP).",
  i_enso, fmt(CFG$limiar_enso, 1), fmt(CFG$limiar_enso, 1), i_grad, fmt(CFG$limiar_grad_dp, 1), fmt(CFG$limiar_grad_dp, 1)))

# --- figura ------------------------------------------------------------------
cm <- cor_m; cm$mes_f <- factor(cm$mes, levels = meses_pt)
cm$painel <- factor(ifelse(cm$spei == "SPEI1", "SPEI-1 (índice do mês)", "SPEI-3 (índice trimestral)"),
                    levels = c("SPEI-1 (índice do mês)", "SPEI-3 (índice trimestral)"))
cm$indice <- factor(cm$indice, levels = rev(nomes))
cm$rot <- ifelse(is.na(cm$rho), "", paste0(sprintf("%.2f", cm$rho), ifelse(cm$q_FDR < alfa, "**", ifelse(cm$p < alfa, "*", ""))))
p <- ggplot(cm, aes(mes_f, indice, fill = rho)) + geom_tile(colour = "white") + geom_text(aes(label = rot), size = 2.4) +
  facet_wrap(~painel, ncol = 1) +
  scale_fill_distiller(palette = "RdBu", direction = 1, name = "rho", limits = c(-1, 1) * max(0.4, max(abs(cm$rho), na.rm = TRUE))) +
  labs(x = NULL, y = NULL, title = "Moduladores oceânicos das ameaças (Spearman)") + tema + theme(legend.position = "right")
salvar_fig(p, 9, "correlacao_indices", sprintf(
  "Correlação de Spearman por mês entre os índices climáticos e o SPEI-1 e o SPEI-3 regionais (%d-%d). *: p < 0,05; **: também q-FDR < 0,05. Correlação negativa indica que a fase positiva do índice favorece condições mais secas.", CFG$ano_ini, CFG$ano_fim),
  h = 4 + 1.1 * length(nomes))
}
