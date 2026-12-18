###############################################################################
# 04_espacial_campo.R — Métricas por célula, robustez espacial, significância
#                       de campo das tendências e mapas mensais
#                       (Tabelas 11, 13 e S1; Figuras 10 a 13)
#
# Significância de campo (células correlacionadas):
#  (1) Walker: campo significativo se p_min <= 1 - (1 - alfa)^(1/K);
#  (2) FDR de Wilks (2016), alfa_FDR = 2 x alfa_global: células localmente
#      significativas com controle da taxa de falsas descobertas;
#  (3) Monte Carlo (Livezey & Chen, 1983): permutação conjunta dos anos
#      (mesma ordem em todas as células), que preserva a correlação espacial.
###############################################################################

logm("\n=== MÓDULO 04 — Análise espacial e significância de campo | ", format(Sys.time()), " ===")
set.seed(CFG$semente)
alfa <- CFG$alfa; P2 <- CFG$P2
px <- read.csv(ARQ$pixels); px$data <- as.Date(px$data)
px$ano <- as.integer(format(px$data, "%Y")); px$mes <- as.integer(format(px$data, "%m"))
px <- subset(px, ano >= CFG$ano_ini & ano <= CFG$ano_fim)
ids_px <- sort(unique(px$id)); anos_px <- CFG$ano_ini:CFG$ano_fim
logm("  células: ", length(ids_px))

pix_stats <- do.call(rbind, lapply(split(px, px$id), function(d) do.call(rbind, lapply(1:12, function(m) {
  a <- subset(d, mes == m); i2 <- a$ano >= P2[1]
  t1 <- mk_hr(a$spei1, a$ano); t3 <- mk_hr(a$spei3, a$ano)
  data.frame(id = d$id[1], lon = d$lon[1], lat = d$lat[1], mes = m,
             pr_equiv_lim1 = lim_fisico(a$spei1, a$D_mm, CFG$lim_umido) + stats::median(a$ETo_mm),
             D3_lim_m1 = lim_fisico(a$spei3, a$D3_mm, CFG$lim_seco),
             probP2_umida = 100 * mean(a$spei1[i2] >= CFG$lim_umido, na.rm = TRUE),
             probP2_seca  = 100 * mean(a$spei3[i2] <= CFG$lim_seco,  na.rm = TRUE),
             sen1 = 10 * t1[["sen"]], p1 = t1[["p_mod"]], sen3 = 10 * t3[["sen"]], p3 = t3[["p_mod"]])
}))))
rownames(pix_stats) <- NULL
pix_res <- do.call(rbind, lapply(1:12, function(m) {
  a <- subset(pix_stats, mes == m)
  data.frame(mes = meses_pt[m], n_pixels = nrow(a),
             pr_equiv_lim1_min = min(a$pr_equiv_lim1, na.rm = TRUE), pr_equiv_lim1_max = max(a$pr_equiv_lim1, na.rm = TRUE),
             D3_lim_m1_min = min(a$D3_lim_m1, na.rm = TRUE), D3_lim_m1_max = max(a$D3_lim_m1, na.rm = TRUE),
             probP2_umida_min = min(a$probP2_umida), probP2_umida_max = max(a$probP2_umida),
             probP2_seca_min = min(a$probP2_seca), probP2_seca_max = max(a$probP2_seca),
             n_pix_tend_sig_umida_intensif = sum(a$p1 < alfa & a$sen1 > 0, na.rm = TRUE),
             n_pix_tend_sig_seca_intensif  = sum(a$p3 < alfa & a$sen3 < 0, na.rm = TRUE))
}))
salvar_tab(pix_res, 11, "robustez_espacial_pixels", sprintf(
  "Robustez espacial das métricas mensais entre as %d células continentais (0,1°): amplitude (mín-máx) da chuva equivalente a SPEI-1 = +1, do D3 equivalente a SPEI-3 = -1, das probabilidades em %s e número de células com tendência significativa (MK-HR, p < 0,05) no sentido de intensificação.",
  length(ids_px), per_lab(P2)))

# --- significância de campo --------------------------------------------------
logm("  significância de campo: ", CFG$N_mc, " permutações Monte Carlo")
Y <- lapply(c(spei1 = "spei1", spei3 = "spei3"), function(v) lapply(1:12, function(m)
  sapply(ids_px, function(i) { d <- px[px$id == i & px$mes == m, ]; d[[v]][match(anos_px, d$ano)] })))
conta_sig <- function(M, ord) {
  r <- apply(M[ord, , drop = FALSE], 2, function(x) mk_hr(x, anos_px)[c("p_mod", "sen")])
  c(pos = sum(r[1, ] < alfa & r[2, ] > 0, na.rm = TRUE), neg = sum(r[1, ] < alfa & r[2, ] < 0, na.rm = TRUE))
}
wilks <- function(p, a = CFG$alfa_fdr_campo) {
  ok <- !is.na(p); N <- sum(ok); s <- sort(p[ok])
  k <- if (N) max(c(0, which(s <= (seq_len(N) / N) * a))) else 0
  thr <- if (k > 0) s[k] else -Inf
  list(pass = ok & p <= thr, thr = ifelse(k > 0, thr, NA))
}
walker <- function(p, a = alfa) {
  p <- p[!is.na(p)]; N <- length(p)
  c(p_min = min(p), limiar = 1 - (1 - a)^(1 / N), p_campo = 1 - (1 - min(p))^N)
}
obs <- array(0, c(2, 12, 2), dimnames = list(c("spei1", "spei3"), meses_pt, c("pos", "neg")))
for (v in c("spei1", "spei3")) for (m in 1:12) obs[v, m, ] <- conta_sig(Y[[v]][[m]], seq_along(anos_px))
nulo <- array(0, c(CFG$N_mc, 2, 12, 2), dimnames = list(NULL, c("spei1", "spei3"), meses_pt, c("pos", "neg")))
t0 <- Sys.time()
for (b in seq_len(CFG$N_mc)) {
  ord <- sample(seq_along(anos_px))
  for (iv in 1:2) for (m in 1:12) nulo[b, iv, m, ] <- conta_sig(Y[[iv]][[m]], ord)
  if (b == 20) logm(sprintf("  tempo estimado: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")) * CFG$N_mc / 20))
}
p_mc <- function(nul, ob) (sum(nul >= ob) + 1) / (length(nul) + 1)
pix_stats$fdr1 <- FALSE; pix_stats$fdr3 <- FALSE
campo <- list()
for (iv in 1:2) {
  v <- c("spei1", "spei3")[iv]; pc <- c("p1", "p3")[iv]; sc <- c("sen1", "sen3")[iv]; fc <- c("fdr1", "fdr3")[iv]
  for (m in 1:12) {
    a <- pix_stats$mes == m
    w <- wilks(pix_stats[[pc]][a]); pix_stats[[fc]][a] <- w$pass
    wk <- walker(pix_stats[[pc]][a])
    campo[[length(campo) + 1]] <- data.frame(
      indice = toupper(v), mes = meses_pt[m], n_pixels = sum(a), n_sig_pos = obs[v, m, "pos"], n_sig_neg = obs[v, m, "neg"],
      walker_p_min = wk[["p_min"]], walker_limiar = wk[["limiar"]], walker_p_campo = wk[["p_campo"]],
      wilks_n_pass_pos = sum(w$pass & pix_stats[[sc]][a] > 0), wilks_n_pass_neg = sum(w$pass & pix_stats[[sc]][a] < 0),
      mc_p_pos = p_mc(nulo[, iv, m, "pos"], obs[v, m, "pos"]), mc_p_neg = p_mc(nulo[, iv, m, "neg"], obs[v, m, "neg"]))
  }
  w <- wilks(pix_stats[[pc]]); wk <- walker(pix_stats[[pc]])
  campo[[length(campo) + 1]] <- data.frame(
    indice = toupper(v), mes = "Ano (12 meses)", n_pixels = nrow(pix_stats),
    n_sig_pos = sum(obs[v, , "pos"]), n_sig_neg = sum(obs[v, , "neg"]),
    walker_p_min = wk[["p_min"]], walker_limiar = wk[["limiar"]], walker_p_campo = wk[["p_campo"]],
    wilks_n_pass_pos = sum(w$pass & pix_stats[[sc]] > 0), wilks_n_pass_neg = sum(w$pass & pix_stats[[sc]] < 0),
    mc_p_pos = p_mc(rowSums(nulo[, iv, , "pos"]), sum(obs[v, , "pos"])),
    mc_p_neg = p_mc(rowSums(nulo[, iv, , "neg"]), sum(obs[v, , "neg"])))
}
campo <- do.call(rbind, campo)
campo$walker_campo_sig <- campo$walker_p_campo < alfa
campo$wilks_campo_sig  <- (campo$wilks_n_pass_pos + campo$wilks_n_pass_neg) > 0
campo$mc_campo_sig_pos <- campo$mc_p_pos < alfa
campo$mc_campo_sig_neg <- campo$mc_p_neg < alfa
campo$sentido_pos <- ifelse(campo$indice == "SPEI1", "intensifica ameaça úmida", "atenua ameaça seca")
salvar_tab(campo, 12, "significancia_campo", sprintf(
  "Significância de campo das tendências por célula (MK-HR) do SPEI-1 e do SPEI-3, por mês e no ano: células com tendência positiva e negativa significativa (p < 0,05); teste de Walker; células aprovadas no FDR de Wilks (alfa_FDR = %s); p Monte Carlo (%d permutações conjuntas dos anos).",
  fmt(CFG$alfa_fdr_campo, 2), CFG$N_mc))
salvar_tab(pix_stats, "S1", "metricas_por_celula",
  "Métricas mensais das ameaças por célula continental da BR-DWGD: chuva equivalente a SPEI-1 = +1, D3 equivalente a SPEI-3 = -1, probabilidades em P2, declive de Sen (por década) e p do MK-HR, e aprovação no FDR de Wilks.")

# --- mapas -------------------------------------------------------------------
contorno <- tryCatch({
  pol <- crop(ler_poligono(), ext(min(pix_stats$lon) - 0.05, max(pix_stats$lon) + 0.05,
                                  min(pix_stats$lat) - 0.05, max(pix_stats$lat) + 0.05))
  g <- as.data.frame(geom(pol)); data.frame(lon = g$x, lat = g$y, grp = paste(g$geom, g$part, g$hole))
}, error = function(e) NULL)
pix_stats$mes_f <- fmes(pix_stats$mes)
asp_map <- (diff(range(pix_stats$lat)) + 0.1) / (diff(range(pix_stats$lon)) + 0.1)
h_map <- min(24, max(9, 3 * ((18 - 3.5) / 4) * asp_map + 4))
mapa <- function(var, titulo, leg, pal = "seq", sigvar = NULL, fdrvar = NULL) {
  d <- pix_stats; d$v <- d[[var]]
  g <- ggplot(d, aes(lon, lat)) + geom_tile(aes(fill = v), colour = "grey70", linewidth = 0.2)
  if (!is.null(sigvar)) g <- g + geom_point(data = d[!is.na(d[[sigvar]]) & d[[sigvar]] < alfa, ], shape = 4, size = 1.6)
  if (!is.null(fdrvar)) g <- g + geom_point(data = d[d[[fdrvar]], ], shape = 1, size = 3.2, stroke = 0.6)
  if (!is.null(contorno)) g <- g + geom_path(data = contorno, aes(lon, lat, group = grp), linewidth = 0.4)
  g <- g + facet_wrap(~mes_f, ncol = 4) + coord_equal(expand = FALSE) + labs(x = NULL, y = NULL, title = titulo) + tema +
    theme(axis.text = element_text(size = 6), legend.position = "right")
  if (pal == "seq") return(g + scale_fill_distiller(palette = "Blues", direction = 1, name = leg))
  lim <- max(abs(d$v), na.rm = TRUE)
  g + scale_fill_distiller(palette = "BrBG", direction = 1, limits = c(-lim, lim), name = leg)
}
salvar_fig(mapa("pr_equiv_lim1", "Chuva mensal que caracteriza a ameaça úmida (SPEI-1 = +1)", "mm"), 10, "mapa_limiar_umido",
  "Mapas mensais da chuva mensal equivalente ao limiar da ameaça úmida (SPEI-1 = +1), por célula de 0,1° da área continental de Barcarena (contorno).", h = h_map)
salvar_fig(mapa("D3_lim_m1", "Balanço acumulado em 3 meses no limiar da ameaça seca (SPEI-3 = -1)", "mm", pal = "div"), 11, "mapa_limiar_seco",
  "Mapas mensais do balanço hídrico acumulado em três meses (D3) equivalente ao limiar da ameaça seca (SPEI-3 = -1), por célula. Tons marrons: déficit absoluto no limiar.", h = h_map)
salvar_fig(mapa("sen1", "Tendência do SPEI-1 (por década)", "SPEI/déc.", pal = "div", sigvar = "p1", fdrvar = "fdr1"), 12, "mapa_tendencia_umida",
  sprintf("Mapas mensais do declive de Sen do SPEI-1 (por década, %d-%d). Verde: tendência úmida; marrom: tendência seca. ×: p < 0,05 (MK-HR); círculo: célula significativa após o FDR de Wilks (alfa_FDR = %s).", CFG$ano_ini, CFG$ano_fim, fmt(CFG$alfa_fdr_campo, 2)), h = h_map)
salvar_fig(mapa("sen3", "Tendência do SPEI-3 (por década)", "SPEI/déc.", pal = "div", sigvar = "p3", fdrvar = "fdr3"), 13, "mapa_tendencia_seca",
  sprintf("Mapas mensais do declive de Sen do SPEI-3 (por década, %d-%d). Marrom: tendência seca; verde: tendência úmida. ×: p < 0,05 (MK-HR); círculo: célula significativa após o FDR de Wilks (alfa_FDR = %s).", CFG$ano_ini, CFG$ano_fim, fmt(CFG$alfa_fdr_campo, 2)), h = h_map)
