###############################################################################
# 10_figuras_tabelas_artigo.R — Figuras e tabelas do artigo (GeoHazards), em
#                               inglês, a partir das tabelas dos módulos 01-09
#
# Saídas em saidas/artigo/:
#   figuras/  Figure2_workflow.png ... Figure9_storylines.png, FigureS1_validation.png
#   tabelas/  Table1 ... Table5, TableS1 ... TableS5 (CSV, inglês)
# A Figura 1 (mapa) é gerada à parte com study_area_map_EN.R (shapefiles locais).
###############################################################################

logm("\n=== MÓDULO 10 — Figuras e tabelas do artigo | ", format(Sys.time()), " ===")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
`%||%` <- function(a, b) if (is.null(a)) b else a

DA <- list(base = file.path(DIR$base, "artigo"))
DA$fig <- file.path(DA$base, "figuras"); DA$tab <- file.path(DA$base, "tabelas")
for (d in DA) dir.create(d, recursive = TRUE, showWarnings = FALSE)
W_IN <- CFG$larg_artigo %||% 7.0; DPI <- CFG$dpi_artigo %||% 600

MON  <- c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec")
MINI <- substr(MON, 1, 1)
pt2en <- setNames(MON, meses_pt)
WET <- "#2166AC"; DRY <- "#B35806"; PUR <- "#5E3C99"; GREY <- "#7F7F7F"
LVL_COL <- c("#FFFFCC", "#FECC5C", "#FD8D3C", "#BD0026"); LVL_EN <- c("Low", "Moderate", "High", "Very high"); LVL_AB <- c("L", "M", "H", "VH")
NIV <- c("Baixo", "Moderado", "Alto", "Muito alto")
um  <- "−"                                    # sinal de menos tipográfico
mfmt <- function(x, d = 0) gsub("-", um, formatC(x, format = "f", digits = d))

tema <- theme_classic(base_size = 8) +
  theme(plot.title = element_text(size = 9, face = "plain", hjust = 0), axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 8), legend.text = element_text(size = 7), legend.title = element_blank(),
        legend.background = element_blank(), legend.key = element_blank(), legend.key.size = unit(3.2, "mm"),
        plot.tag = element_text(size = 10, face = "bold"), axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35))
sx_mes <- scale_x_continuous(breaks = 1:12, labels = MINI, expand = expansion(add = 0.5))
grava <- function(p, nome, h, w = W_IN) {
  arq <- file.path(DA$fig, nome)
  if (requireNamespace("ragg", quietly = TRUE)) ggsave(arq, p, width = w, height = h, units = "in", dpi = DPI, device = ragg::agg_png, bg = "white")
  else ggsave(arq, p, width = w, height = h, units = "in", dpi = DPI, bg = "white")
  logm("  ", nome)
}
grava_csv <- function(df, nome) { write.csv(df, file.path(DA$tab, nome), row.names = FALSE, na = "", fileEncoding = "UTF-8"); logm("  ", nome) }

# ------------------------------------------------------------------------------
clim <- ler_tab("climatologia_mensal"); tu <- ler_tab("ameaca_umida_mensal"); ts <- ler_tab("ameaca_seca_mensal")
tend <- ler_tab("tendencias_mensais"); cnt_t <- ler_tab("tendencias_contagens_anuais")
ev_s <- ler_tab("eventos_secos"); ev_u <- ler_tab("eventos_umidos")
cal  <- ler_tab("calendario_ameacas"); campo <- ler_tab("significancia_campo")
cont <- read.csv(file.path(DIR$tab, "apoio_contagens_anuais.csv"))
tem_cor <- !is.null(REG$tab[["correlacao_indices_climaticos"]]); tem_cond <- !is.null(REG$tab[["probabilidade_condicional_fases"]])
tem_C <- !is.null(REG$tab[["condicional_sazonal_leads"]]); tem_val <- file.exists(file.path(DIR$tab, "apoio_series_pareadas_estacao.csv"))
for (nm in c("pr_equiv_1.0", "pr_equiv_2.0")) if (!nm %in% names(tu)) names(tu)[names(tu) == make.names(nm)] <- nm
for (nm in c("D3_lim_m1.0", "D3_lim_m2.0")) if (!nm %in% names(ts)) names(ts)[names(ts) == make.names(nm)] <- nm
for (nm in c("pr_equiv_1.0", "pr_equiv_2.0", "pr_mediana")) tu[[nm]] <- as.numeric(tu[[nm]])
for (nm in c("D3_lim_m1.0", "D3_lim_m2.0", "D3_mediana")) ts[[nm]] <- as.numeric(ts[[nm]])
cal$haz <- ifelse(grepl("^ú|^u", cal$ameaca), "wet", "dry")
lv_w <- match(cal$nivel[cal$haz == "wet"], NIV); lv_d <- match(cal$nivel[cal$haz == "dry"], NIV)

# ==============================================================================
# Figure 3 — climatology and physical thresholds
# ==============================================================================
c3 <- data.frame(m = 1:12, P = clim$pr_media, p10 = clim$pr_p10, p90 = clim$pr_p90, ETo = clim$ETo_media, D = clim$D_mediana,
                 Pmed = tu$pr_mediana, W1 = tu[["pr_equiv_1.0"]], W2 = tu[["pr_equiv_2.0"]],
                 D3med = ts$D3_mediana, S1 = ts[["D3_lim_m1.0"]], S2 = ts[["D3_lim_m2.0"]])
pa <- ggplot(c3, aes(m)) +
  geom_col(aes(y = P, fill = "P (mean, P10–P90)"), width = 0.7) +
  geom_errorbar(aes(ymin = p10, ymax = p90), width = 0.25, linewidth = 0.3, colour = "#4D4D4D") +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_line(aes(y = ETo, colour = "ETo (mean)"), linewidth = 0.6) + geom_point(aes(y = ETo, colour = "ETo (mean)"), size = 1) +
  geom_line(aes(y = D, colour = "D = P − ETo (median)"), linewidth = 0.6, linetype = "22") + geom_point(aes(y = D, colour = "D = P − ETo (median)"), size = 1) +
  scale_fill_manual(values = "#9ECAE1") + scale_colour_manual(values = c("ETo (mean)" = DRY, "D = P − ETo (median)" = "black"), breaks = c("ETo (mean)", "D = P − ETo (median)")) +
  sx_mes + scale_y_continuous(limits = c(-100, 850), breaks = seq(-100, 800, 100), labels = function(b) mfmt(b)) +
  labs(x = NULL, y = "mm month\u207b\u00b9", title = "Water balance") + tema +
  theme(legend.position = c(0.02, 1.02), legend.justification = c(0, 1), legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0)) +
  guides(fill = guide_legend(order = 3), colour = guide_legend(order = 1))
pb <- ggplot(c3, aes(m)) +
  geom_line(aes(y = Pmed, colour = "median P"), linewidth = 0.6) +
  geom_line(aes(y = W1, colour = "SPEI-1 = +1"), linewidth = 0.7) + geom_point(aes(y = W1, colour = "SPEI-1 = +1"), size = 1.2) +
  geom_point(aes(y = W2, colour = "SPEI-1 = +2"), shape = 2, size = 1.6, stroke = 0.5, na.rm = TRUE) +
  scale_colour_manual(values = c("median P" = GREY, "SPEI-1 = +1" = WET, "SPEI-1 = +2" = WET), breaks = c("median P", "SPEI-1 = +1", "SPEI-1 = +2")) +
  guides(colour = guide_legend(override.aes = list(linetype = c(1, 1, 0), shape = c(NA, 16, 2)))) +
  sx_mes + scale_y_continuous(limits = c(50, 760)) + labs(x = NULL, y = "Monthly rainfall (mm)", title = "Wet-hazard threshold") + tema +
  theme(legend.position = c(0.98, 1.02), legend.justification = c(1, 1))
ymin_c <- min(-400, floor(min(c3$S2, c3$S1, na.rm = TRUE) / 100) * 100)
pc <- ggplot(c3, aes(m)) +
  annotate("rect", xmin = 0.5, xmax = 12.5, ymin = ymin_c, ymax = 0, fill = "#FEF2E2") +
  annotate("text", x = 0.8, y = ymin_c + 35, label = "absolute deficit", hjust = 0, size = 2.5, colour = DRY) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_line(aes(y = D3med, colour = "median D3"), linewidth = 0.6) +
  geom_line(aes(y = S1, colour = "SPEI-3 = −1"), linewidth = 0.7) + geom_point(aes(y = S1, colour = "SPEI-3 = −1"), size = 1.2) +
  geom_point(aes(y = S2, colour = "SPEI-3 = −2"), shape = 6, size = 1.6, stroke = 0.5, na.rm = TRUE) +
  scale_colour_manual(values = c("median D3" = GREY, "SPEI-3 = −1" = DRY, "SPEI-3 = −2" = DRY), breaks = c("median D3", "SPEI-3 = −1", "SPEI-3 = −2")) +
  guides(colour = guide_legend(override.aes = list(linetype = c(1, 1, 0), shape = c(NA, 16, 6)))) +
  sx_mes + scale_y_continuous(limits = c(ymin_c, 1050), breaks = seq(-400, 1000, 200), labels = function(b) mfmt(b)) +
  labs(x = NULL, y = "D3 (mm per 3 months)", title = "Dry-hazard threshold") + tema +
  theme(legend.position = c(0.98, 1.02), legend.justification = c(1, 1))
grava((pa | pb | pc) + plot_annotation(tag_levels = "a"), "Figure3_climatology_thresholds.png", 2.65)

# ==============================================================================
# Figure 4 — monthly probability and events
# ==============================================================================
p4 <- rbind(data.frame(m = 1:12 - 0.17, hz = "Wet, SPEI-1 ≥ +1", p = tu$prob_pct, lo = tu$ic95_inf, hi = tu$ic95_sup, p2 = tu$prob_P2_pct),
            data.frame(m = 1:12 + 0.17, hz = "Dry, SPEI-3 ≤ −1", p = ts$prob_pct, lo = ts$ic95_inf, hi = ts$ic95_sup, p2 = ts$prob_P2_pct))
p4$hz <- factor(p4$hz, levels = unique(p4$hz))
pa <- ggplot(p4, aes(m, colour = hz, shape = hz)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.4, show.legend = FALSE) +
  geom_point(aes(y = p, fill = hz), size = 1.6) +
  geom_point(aes(y = p2, alpha = "2005–2025"), fill = "white", size = 1.6, stroke = 0.6) +
  scale_colour_manual(values = c(WET, DRY)) + scale_fill_manual(values = c(WET, DRY)) + scale_shape_manual(values = c(21, 22)) +
  scale_alpha_manual(values = 1, guide = guide_legend(override.aes = list(shape = 21, colour = "black", fill = "white"))) +
  sx_mes + scale_y_continuous(limits = c(0, 50)) + labs(x = NULL, y = "Probability (% of years)", title = "Monthly hazard probability") + tema +
  theme(legend.position = c(0.01, 1.03), legend.justification = c(0, 1), legend.box = "horizontal") +
  guides(colour = guide_legend(order = 1, override.aes = list(fill = c(WET, DRY))), shape = guide_legend(order = 1), fill = guide_legend(order = 1))
lab_ev <- function(i, f) {
  y0 <- substr(i, 1, 4); y1 <- substr(f, 1, 4); m0 <- MON[as.integer(substr(i, 6, 7))]; m1 <- MON[as.integer(substr(f, 6, 7))]
  if (y0 == y1) sprintf("%s–%s %s", m0, m1, y1) else sprintf("%s %s–%s %s", m0, y0, m1, y1)
}
ev <- rbind(data.frame(ev_u[, c("inicio", "fim", "duracao_meses", "severidade")], tipo = sprintf("Wet events (n = %d)", nrow(ev_u)), dx = -0.1),
            data.frame(ev_s[, c("inicio", "fim", "duracao_meses", "severidade")], tipo = sprintf("Dry events (n = %d)", nrow(ev_s)), dx = 0.1))
ev$tipo <- factor(ev$tipo, levels = unique(ev$tipo)); ev$x <- ev$duracao_meses + ev$dx
top <- do.call(rbind, lapply(split(ev, ev$tipo), function(s) s[order(-s$severidade), ][1:min(3, nrow(s)), ]))
pos <- list("2021-07" = c(5.5, 8.3), "2022-03" = c(4.35, 5.3), "2020-02" = c(1.4, 6.2), "2015-09" = c(3.0, 11.2), "2009-10" = c(5.0, 9.3), "2024-08" = c(1.6, 8.6))
top$lx <- sapply(seq_len(nrow(top)), function(i) (pos[[top$inicio[i]]] %||% c(top$x[i] + 0.8, top$severidade[i] + 0.8))[1])
top$ly <- sapply(seq_len(nrow(top)), function(i) (pos[[top$inicio[i]]] %||% c(top$x[i] + 0.8, top$severidade[i] + 0.8))[2])
top$lab <- mapply(lab_ev, top$inicio, top$fim)
ymax4 <- max(12.2, ceiling(max(ev$severidade, top$ly) + 0.6))
pb <- ggplot(ev, aes(x, severidade)) +
  geom_segment(data = top, aes(x = x, y = severidade, xend = lx, yend = ly, colour = tipo), linewidth = 0.3) +
  geom_point(aes(fill = tipo, shape = tipo), colour = "white", size = 1.8, stroke = 0.3) +
  geom_label(data = top, aes(lx, ly, label = lab, colour = tipo), size = 2.4, hjust = 0, vjust = 0, fill = "white", label.size = 0,
             label.padding = unit(0.5, "mm"), show.legend = FALSE) +
  scale_fill_manual(values = c(WET, DRY)) + scale_colour_manual(values = c(WET, DRY), guide = "none") + scale_shape_manual(values = c(21, 22)) +
  scale_x_continuous(breaks = 1:7, limits = c(0.4, 7.6)) + scale_y_continuous(limits = c(0, ymax4)) +
  labs(x = "Duration (months)", y = "Severity (Σ|SPEI|)", title = "Hazard events (run theory)") + tema +
  theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0))
grava((pa | pb) + plot_annotation(tag_levels = "a"), "Figure4_probability_events.png", 2.8)

# ==============================================================================
# Figure 5 — trends and annual counts
# ==============================================================================
f5 <- do.call(rbind, lapply(c("SPEI1", "SPEI3"), function(ix) {
  s <- tend[tend$indice == ix, ]; cp <- campo[campo$indice == ix, ]
  data.frame(ix = ifelse(ix == "SPEI1", "SPEI-1", "SPEI-3"), m = 1:12 + ifelse(ix == "SPEI1", -0.17, 0.17), sen = s$sen_por_decada,
             campo = cp$mc_p_pos[match(s$mes, cp$mes)] < CFG$alfa, local = s$p_MK_HR < CFG$alfa)
}))
f5$fsig <- ifelse(f5$campo, "field p < 0.05", "field n.s.")
pa <- ggplot(f5, aes(m, sen, colour = ix)) + geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_segment(aes(xend = m, y = 0, yend = sen), linewidth = 0.6) +
  geom_point(aes(shape = ix, fill = interaction(ix, fsig)), size = 1.8, stroke = 0.6) +
  geom_point(data = subset(f5, local), aes(y = sen + 0.06), shape = 25, fill = "black", colour = "black", size = 1.1) +
  scale_colour_manual(values = c("SPEI-1" = WET, "SPEI-3" = PUR)) + scale_shape_manual(values = c("SPEI-1" = 21, "SPEI-3" = 23)) +
  scale_fill_manual(values = c("SPEI-1.field p < 0.05" = WET, "SPEI-3.field p < 0.05" = PUR, "SPEI-1.field n.s." = "white", "SPEI-3.field n.s." = "white"), guide = "none") +
  sx_mes + scale_y_continuous(limits = c(-0.25, 0.72)) +
  labs(x = NULL, y = "Sen's slope (SPEI per decade)", title = "Wetting trend concentrated in Apr–Jul") + tema +
  theme(legend.position = c(0.01, 1.03), legend.justification = c(0, 1), legend.direction = "horizontal") +
  annotate("point", x = 6.9, y = 0.66, shape = 25, fill = "black", size = 1.1) + annotate("text", x = 7.2, y = 0.66, label = "local p < 0.05", size = 2.4, hjust = 0) +
  annotate("point", x = 6.9, y = 0.58, shape = 21, fill = "grey40", size = 1.5) + annotate("text", x = 7.2, y = 0.58, label = "field p < 0.05", size = 2.4, hjust = 0) +
  annotate("point", x = 10.4, y = 0.58, shape = 21, fill = "white", size = 1.5) + annotate("text", x = 10.7, y = 0.58, label = "field n.s.", size = 2.4, hjust = 0)
mp <- function(y0, y1, v) mean(cont[[v]][cont$ano >= y0 & cont$ano <= y1])
seg <- data.frame(x0 = c(CFG$P1[1], CFG$P2[1]), x1 = c(CFG$P1[2], CFG$P2[2]))
seg$u <- mapply(mp, seg$x0, seg$x1, "umida"); seg$s <- -mapply(mp, seg$x0, seg$x1, "seca")
c5 <- rbind(data.frame(ano = cont$ano, v = cont$umida, s = "Wet months (SPEI-1 ≥ +1)"),
            data.frame(ano = cont$ano, v = -cont$seca, s = "Dry months (SPEI-3 ≤ −1, plotted below 0)"))
c5$s <- factor(c5$s, levels = unique(c5$s))
pb <- ggplot(c5, aes(ano, v, colour = s, shape = s)) + geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_segment(data = seg, aes(x = x0, xend = x1, y = u, yend = u), inherit.aes = FALSE, colour = WET, alpha = 0.6, linewidth = 1.1) +
  geom_segment(data = seg, aes(x = x0, xend = x1, y = s, yend = s), inherit.aes = FALSE, colour = DRY, alpha = 0.6, linewidth = 1.1) +
  geom_line(linewidth = 0.45) + geom_point(size = 0.9) +
  scale_colour_manual(values = c(WET, DRY)) + scale_shape_manual(values = c(16, 15)) +
  scale_y_continuous(limits = c(-8.6, 12.5), breaks = seq(-8, 12, 2), labels = abs(seq(-8, 12, 2))) +
  labs(x = "Year", y = "Hazard months per year", title = sprintf("Annual hazard counts, %d–%d", CFG$ano_ini, CFG$ano_fim)) + tema +
  theme(legend.position = c(0.01, 1.03), legend.justification = c(0, 1))
grava((pa | pb) + plot_layout(widths = c(1, 1.15)) + plot_annotation(tag_levels = "a"), "Figure5_trends_counts.png", 2.9)

# ==============================================================================
# Figure 6 — correlations
# ==============================================================================
if (tem_cor) {
  t9 <- ler_tab("correlacao_indices_climaticos")
  ilab <- c(MEIv2 = "MEI.v2", RONI = "RONI", ONI = "ONI", Nino4 = "Niño 4", Nino12 = "Niño 1+2", Nino34 = "Niño 3.4", TNA = "TNA", TSA = "TSA", Grad = "TNA − TSA")
  ordem <- intersect(names(ilab), unique(t9$indice)); ordem <- c(ordem, setdiff(unique(t9$indice), ordem))
  t9$lab_i <- factor(ifelse(t9$indice %in% names(ilab), ilab[t9$indice], t9$indice), levels = rev(ifelse(ordem %in% names(ilab), ilab[ordem], ordem)))
  t9$m <- match(t9$mes, meses_pt)
  t9$txt <- paste0(gsub("-", um, sprintf("%+.2f", t9$rho)), ifelse(t9$q_FDR < 0.10, "*", ""))
  hm <- function(sp, ttl) {
    s <- t9[t9$spei == sp, ]
    ggplot(s, aes(m, lab_i, fill = rho)) + geom_tile(colour = "white", linewidth = 0.4) +
      geom_text(aes(label = txt, colour = abs(rho) > 0.38), size = 2.4, show.legend = FALSE) +
      scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
      scale_fill_distiller(palette = "RdBu", direction = 1, limits = c(-0.6, 0.6), oob = scales::squish, breaks = c(-0.6, -0.3, 0, 0.3, 0.6),
                           labels = function(b) mfmt(b, 1), name = "Spearman ρ\n(* q < 0.10)") +
      scale_x_continuous(breaks = 1:12, labels = MON, expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
      labs(x = NULL, y = NULL, title = ttl) + tema + theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.title = element_text(size = 7),
                                                          legend.key.height = unit(9, "mm"), legend.key.width = unit(3, "mm"))
  }
  p6 <- (hm("SPEI1", "SPEI-1 vs index of the same month") / hm("SPEI3", "SPEI-3 vs three-month mean index")) +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "a")
  grava(p6, "Figure6_correlations.png", 4.6)
}

# ==============================================================================
# Figure 7 — conditional probability (lead 0, Tabela 10)
# ==============================================================================
fmtp <- function(p) ifelse(p < 0.001, "p < 0.001", ifelse(p < 0.01, sprintf("p = %.3f", p), sprintf("p = %.2f", p)))
if (tem_cond) {
  t10 <- ler_tab("probabilidade_condicional_fases")
  modos10 <- unique(t10$modo)
  painel7 <- function(modo, nomes, ttl) {
    s <- t10[t10$modo == modo & t10$estacao != "ano todo", ]
    g <- do.call(rbind, lapply(c("seca", "umida"), function(hz) do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
      r <- s[i, ]; v <- c(r[[paste0(hz, "_neg_pct")]], r[[paste0(hz, "_neutro_pct")]], r[[paste0(hz, "_pos_pct")]])
      data.frame(hz = hz, est = r$estacao, fase = factor(nomes, levels = nomes), v = v,
                 clim = sum(c(r$n_neg, r$n_neutro, r$n_pos) * v) / r$n_meses, p = r[[paste0(hz, "_fisher_p")]])
    }))))
    g$grp <- as.integer(factor(paste(g$hz, g$est), levels = unique(paste(g$hz, g$est))))
    g$x <- g$grp + c(-0.27, 0, 0.27)[as.integer(g$fase)]
    xl <- unique(g[, c("grp", "hz", "est")])
    xl$lab <- paste0(ifelse(xl$hz == "seca", "Dry", "Wet"), "\n", ifelse(grepl("^chuv", xl$est), "Rainy\n(Dec–May)", "Less rainy\n(Jun–Nov)"))
    hatch <- do.call(rbind, lapply(which(as.integer(g$fase) == 1), function(i) {     # listras horizontais na fase negativa
      if (!is.finite(g$v[i]) || g$v[i] < 1.5) return(NULL); yy <- seq(1.5, g$v[i], by = 2)
      data.frame(x0 = g$x[i] - 0.12, x1 = g$x[i] + 0.12, y = yy) }))
    dots <- do.call(rbind, lapply(which(as.integer(g$fase) == 3), function(i) {      # pontos na fase positiva
      if (!is.finite(g$v[i]) || g$v[i] < 2) return(NULL); yy <- seq(1.5, g$v[i] - 0.5, by = 2.5)
      expand.grid(x = g$x[i] + c(-0.07, 0.07), y = yy) }))
    lab <- aggregate(v ~ grp + p, data = g, FUN = max)
    ggplot(g) + geom_col(aes(x, v, fill = fase), width = 0.26, colour = "#333333", linewidth = 0.25) +
      { if (!is.null(hatch)) geom_segment(data = hatch, aes(x = x0, xend = x1, y = y, yend = y), colour = "#08306B", linewidth = 0.25) } +
      { if (!is.null(dots)) geom_point(data = dots, aes(x, y), colour = "#67000D", size = 0.35) } +
      geom_segment(data = unique(g[, c("grp", "clim")]), aes(x = grp - 0.42, xend = grp + 0.42, y = clim, yend = clim), linetype = "22", linewidth = 0.4) +
      geom_text(data = lab, aes(grp, v + 2.2, label = fmtp(p)), size = 2.4) +
      scale_fill_manual(values = c("#4393C3", "#BDBDBD", "#D6604D")) +
      scale_x_continuous(breaks = xl$grp, labels = xl$lab) + scale_y_continuous(limits = c(0, 47), expand = c(0, 0)) +
      labs(x = NULL, y = "Months with hazard (%)", title = ttl) + tema + theme(legend.position = c(0.99, 0.99), legend.justification = c(1, 1))
  }
  pa <- painel7(modos10[grepl("^ENSO", modos10)][1], c("La Niña", "Neutral", "El Niño"), sprintf("ENSO (%s)", CFG$indice_enso))
  pl <- list(pa)
  if (any(grepl("^Grad", modos10))) pl[[2]] <- painel7(modos10[grepl("^Grad", modos10)][1], c("South gradient", "Neutral", "North gradient"), "Atlantic meridional gradient (TNA − TSA)") + labs(y = NULL)
  grava(wrap_plots(pl, nrow = 1) + plot_annotation(tag_levels = "a"), "Figure7_conditional_probability.png", 2.9)
}

# ==============================================================================
# Figure 8 — preventive calendar (climatological and ENSO-conditioned, lead 0)
# ==============================================================================
grade <- function(df, ttl) {
  ggplot(df, aes(m, linha, fill = factor(nivel, levels = 1:4))) + geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(aes(label = txt, colour = nivel == 4), size = 2.4, lineheight = 0.9, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
    scale_fill_manual(values = setNames(LVL_COL, 1:4), labels = paste0(LVL_EN, " (", LVL_AB, ")"), drop = FALSE, name = NULL) +
    scale_x_continuous(breaks = 1:12, labels = MON, expand = c(0, 0)) + scale_y_discrete(limits = rev(unique(df$linha)), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = ttl) + tema + theme(axis.line = element_blank(), axis.ticks = element_blank())
}
g8a <- rbind(data.frame(m = 1:12, linha = "Wet (P at +1, mm)", nivel = lv_w, txt = paste0(LVL_AB[lv_w], "\n", mfmt(tu[["pr_equiv_1.0"]]))),
             data.frame(m = 1:12, linha = "Dry (D3 at −1, mm)", nivel = lv_d,
                        txt = paste0(LVL_AB[lv_d], "\n", ifelse(ts[["D3_lim_m1.0"]] > 0, "+", ""), mfmt(ts[["D3_lim_m1.0"]]))))
p8a <- grade(g8a, "Climatological calendar")
if (tem_C) {
  C2 <- ler_tab("calendario_condicionado")
  s <- C2[C2$lead == 0 & C2$modo == "ENSO", ]
  rot <- c("El Niño" = "El Niño", "La Niña" = "La Niña")
  g8b <- do.call(rbind, lapply(list(c("umida", "El Niño"), c("umida", "La Niña"), c("seca", "El Niño"), c("seca", "La Niña")), function(k) {
    r <- s[s$ameaca == k[1] & s$fase == k[2], ]; r <- r[match(meses_pt, r$mes), ]
    n0 <- match(r$nivel_clim, NIV); n1 <- match(r$nivel_cond, NIV)
    data.frame(m = 1:12, linha = paste0(ifelse(k[1] == "umida", "Wet", "Dry"), " · ", rot[[k[2]]]), nivel = n1,
               txt = paste0(LVL_AB[n1], ifelse(n1 > n0, " ▲", ifelse(n1 < n0, " ▼", ""))))
  }))
  p8 <- (p8a / grade(g8b, "ENSO-conditioned calendar (▲/▼: one class up/down)")) + plot_layout(heights = c(2, 4), guides = "collect") +
    plot_annotation(tag_levels = "a") & theme(legend.position = "bottom")
  grava(p8, "Figure8_hazard_calendar.png", 3.7)
} else grava(p8a + theme(legend.position = "bottom"), "Figure8_hazard_calendar.png", 1.8)

# ==============================================================================
# Figure S1 — validation
# ==============================================================================
if (tem_val) {
  sp <- read.csv(file.path(DIR$tab, "apoio_series_pareadas_estacao.csv"))
  k <- is.finite(sp$pr_est) & is.finite(sp$pr_area); sp <- sp[k, ]
  r_area <- cor(sp$pr_est, sp$pr_area); lim <- c(0, max(sp$pr_area, sp$pr_est) * 1.05)
  hom <- if (!is.null(REG$tab[["homogeneidade"]])) ler_tab("homogeneidade") else NULL
  aq <- if (!is.null(hom) && any(hom$quebra_sig %in% TRUE)) as.integer(names(which.max(table(hom$ano_quebra[hom$quebra_sig %in% TRUE])))) else 2007L
  pa <- ggplot(sp, aes(pr_area, pr_est)) + geom_point(colour = WET, alpha = 0.5, size = 0.6, stroke = 0) +
    geom_abline(linetype = "22", linewidth = 0.4) + coord_equal(xlim = lim, ylim = lim) +
    annotate("text", x = lim[2] * 0.04, y = lim[2] * 0.95, hjust = 0, vjust = 1, size = 2.5, label = sprintf("n = %d months\nPearson r = %.2f", nrow(sp), r_area)) +
    labs(x = "BR-DWGD area mean (mm month\u207b\u00b9)", y = "Rain gauge (mm month\u207b\u00b9)", title = "Monthly totals") + tema
  cy <- rbind(data.frame(m = 1:12, v = tapply(sp$pr_area, sp$mes, mean), s = sprintf("BR-DWGD, %d–%d", CFG$ano_ini, CFG$ano_fim)),
              data.frame(m = 1:12, v = tapply(sp$pr_est[sp$ano < aq], sp$mes[sp$ano < aq], mean), s = sprintf("Rain gauge, %d–%d", CFG$ano_ini, aq - 1)),
              data.frame(m = 1:12, v = tapply(sp$pr_est[sp$ano >= aq], sp$mes[sp$ano >= aq], mean), s = sprintf("Rain gauge, %d–%d", aq, CFG$ano_fim)))
  cy$s <- factor(cy$s, levels = unique(cy$s))
  pb <- ggplot(cy, aes(m, v, colour = s, linetype = s, shape = s)) + geom_line(linewidth = 0.5) + geom_point(size = 1.2, fill = "white") +
    scale_colour_manual(values = c(WET, GREY, "black")) + scale_linetype_manual(values = c(1, 2, 1)) + scale_shape_manual(values = c(16, 22, 15)) +
    sx_mes + scale_y_continuous(limits = c(0, 620)) + labs(x = NULL, y = "Mean precipitation (mm month\u207b\u00b9)", title = "Seasonal cycle") + tema +
    theme(legend.position = c(0.99, 0.99), legend.justification = c(1, 1))
  grava((pa | pb) + plot_annotation(tag_levels = "a"), "FigureS1_validation.png", 2.8)
}

# ==============================================================================
# Figures 2 and 9 — diagrams (Graphviz)
# ==============================================================================
render_dot <- function(dotfile, png) {
  if (!file.exists(dotfile)) return(logm("  ", basename(dotfile), " ausente: diagrama pulado."))
  txt <- readLines(dotfile, encoding = "UTF-8", warn = FALSE)
  txt <- gsub("DejaVu Sans Condensed", CFG$fonte_diagramas %||% "Helvetica", txt, fixed = TRUE)
  tmp <- tempfile(fileext = ".dot"); writeLines(txt, tmp, useBytes = TRUE)
  out <- file.path(DA$fig, png)
  if (nzchar(Sys.which("dot"))) {
    system2("dot", c("-Tpng", sprintf("-Gdpi=%d", DPI), shQuote(tmp), "-o", shQuote(out)))
  } else if (requireNamespace("DiagrammeR", quietly = TRUE) && requireNamespace("DiagrammeRsvg", quietly = TRUE) && requireNamespace("rsvg", quietly = TRUE)) {
    svg <- DiagrammeRsvg::export_svg(DiagrammeR::grViz(paste(txt, collapse = "\n")))
    rsvg::rsvg_png(charToRaw(svg), out, width = round(W_IN * DPI))
  } else return(logm("  Graphviz ('dot') e DiagrammeR ausentes: ", png, " não gerada (instale: brew install graphviz)."))
  logm("  ", png)
}
render_dot("artigo/fig2_workflow.dot", "Figure2_workflow.png")
render_dot("artigo/fig9_storylines.dot", "Figure9_storylines.png")

# ==============================================================================
# Tables (English)
# ==============================================================================
grava_csv(data.frame(
  Variable = c("P, ETo", "Precipitation", "MEI.v2", "RONI, Niño 4, Niño 1+2", "TNA, TSA"),
  Source = c("BR-DWGD v3.2.4", "ANA rain gauge", "NOAA PSL", "NOAA CPC", "NOAA PSL"),
  Resolution = c("0.1°, daily", "Point, daily", "Monthly", "Monthly", "Monthly"),
  Period = sprintf("%d–%d", CFG$ano_ini, CFG$ano_fim),
  Use = c("Water balance, SPEI, thresholds", "Validation of gridded P", "Correlation", "ENSO phases, correlation", "Atlantic gradient, correlation")),
  "Table1_data.csv")
r1 <- function(x) ifelse(is.na(x), "—", mfmt(x))
grava_csv(data.frame(Month = MON, P_at_plus1_mm = r1(tu[["pr_equiv_1.0"]]), P_at_plus2_mm = r1(tu[["pr_equiv_2.0"]]),
                     Wet_prob_1985_2025_pct = round(tu$prob_pct, 1), Wet_prob_2005_2025_pct = round(tu$prob_P2_pct, 1), Wet_level = LVL_AB[lv_w],
                     D3_at_minus1_mm = r1(ts[["D3_lim_m1.0"]]), D3_at_minus2_mm = r1(ts[["D3_lim_m2.0"]]),
                     Dry_prob_1985_2025_pct = round(ts$prob_pct, 1), Dry_prob_2005_2025_pct = round(ts$prob_P2_pct, 1), Dry_level = LVL_AB[lv_d]),
          "Table2_thresholds_probability_levels.csv")
if (tem_cond) {
  est_en <- c("ano todo" = "all year", "chuvosa (dez-mai)" = "rainy (Dec-May)", "menos chuvosa (jun-nov)" = "less rainy (Jun-Nov)")
  pf <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
  grava_csv(data.frame(Mode = ifelse(grepl("^ENSO", t10$modo), "ENSO", "Atlantic gradient"), Season = est_en[t10$estacao],
                       n_months_neg_neutral_pos = paste(t10$n_neg, t10$n_neutro, t10$n_pos, sep = "/"),
                       Wet_neg_neutral_pos_pct = sprintf("%.1f / %.1f / %.1f", t10$umida_neg_pct, t10$umida_neutro_pct, t10$umida_pos_pct), Fisher_p_wet = pf(t10$umida_fisher_p),
                       Dry_neg_neutral_pos_pct = sprintf("%.1f / %.1f / %.1f", t10$seca_neg_pct, t10$seca_neutro_pct, t10$seca_pos_pct), Fisher_p_dry = pf(t10$seca_fisher_p)),
            "Table3_conditional_probability.csv")
}
if (tem_C) {
  C1 <- ler_tab("condicional_sazonal_leads")
  en <- function(x) c("La Niña" = "La Niña", "El Niño" = "El Niño", "Neutro" = "Neutral", "Gradiente sul" = "South phase", "Gradiente norte" = "North phase")[x]
  est2 <- c("ano todo" = "all year", "chuvosa (dez-mai)" = "Dec-May", "menos chuvosa (jun-nov)" = "Jun-Nov")
  long <- function(L) {
    s <- C1[C1$lead == L & C1$fase != "Neutro" & C1$estacao != "ano todo", ]
    do.call(rbind, lapply(c("umida", "seca"), function(hz) data.frame(
      Condition = en(s$fase), Hazard = ifelse(hz == "umida", "Wet", "Dry"), Season = est2[s$estacao],
      Prob_phase_pct = round(s[[paste0(hz, "_pct")]], 1), Prob_season_pct = round(s[[paste0(hz, "_clim_pct")]], 1),
      Ratio = round(s[[paste0(hz, "_razao")]], 2), Fisher_p = signif(s[[paste0(hz, "_fisher_p")]], 2),
      Adjustment = c("-1" = "−1 class", "0" = "keep", "1" = "+1 class")[as.character(s[[paste0(hz, "_ajuste")]])],
      Lead_months = L)))
  }
  grava_csv(long(0), "Table4_conditional_rules_lead0.csv")
  if (3 %in% C1$lead) grava_csv(long(3), "TableS5_conditional_rules_lead3.csv")
}
grava_csv(data.frame(
  Archetype = c("SA1 Residue disposal areas and containment dams", "SA2 Drainage and effluents", "SA3 Bulk solids", "SA4 Hazardous products",
                "SA5 Water", "SA6 Utilities", "SA7 Slopes, access and outdoor works"),
  Typical_components = c("Storage areas, dams, spillways", "Stormwater networks, ponds, treatment plants, outfalls", "Stockpiles, conveyors, ship loaders",
                         "Tank farms, secondary containment", "Intakes, raw-water reservoirs", "Substations, pumping, power supply", "Embankments, roads, construction sites"),
  Wet_hazard = c("Reduced freeboard; spillway and pumping demand", "Overflow; treatment overload", "Loading stoppages; runoff of fines",
                 "Rainwater reduces useful containment volume", "Turbidity at intakes", "Flooding of equipment; peak pumping demand", "Erosion; loss of access; work stoppage"),
  Dry_hazard = c("Dust from exposed surfaces", "Lower dilution in receiving waters", "Wind-blown dust", "—", "Lower flows and levels",
                 "Cooling and process-water constraints", "Window for works and maintenance")), "Table5_system_archetypes.csv")
ev_en <- function(e) data.frame(Start = e$inicio, End = e$fim, Duration_months = e$duracao_meses, Severity = e$severidade, Intensity = e$intensidade,
                                Peak_SPEI = e$pico_spei, Peak_month = pt2en[e$mes_pico], Peak_year = e$ano_pico, Return_period_years = e$T_retorno_anos)
grava_csv(ev_en(ev_u), "TableS1_wet_events.csv"); grava_csv(ev_en(ev_s), "TableS2_dry_events.csv")
s3 <- merge(tend, campo[, c("indice", "mes", "walker_p_campo", "wilks_campo_sig", "mc_p_pos", "mc_p_neg")], all.x = TRUE)
s3 <- s3[order(s3$indice, match(s3$mes, meses_pt)), ]
grava_csv(data.frame(Index = sub("SPEI", "SPEI-", s3$indice), Month = pt2en[s3$mes], Kendall_tau = round(s3$tau, 3), p_MK_HamedRao = signif(s3$p_MK_HR, 3),
                     Sen_slope_per_decade = round(s3$sen_por_decada, 3), q_FDR = signif(s3$q_FDR, 3), Walker_field_p = signif(s3$walker_p_campo, 3),
                     Wilks_FDR_field_sig = s3$wilks_campo_sig, MonteCarlo_field_p_positive = s3$mc_p_pos, MonteCarlo_field_p_negative = s3$mc_p_neg),
          "TableS3_trends_field_significance.csv")
if (!is.null(REG$tab[["robustez_espacial_pixels"]])) {
  rb <- ler_tab("robustez_espacial_pixels")
  grava_csv(data.frame(Month = pt2en[rb$mes], n_cells = rb$n_pixels, P_at_plus1_min = round(rb$pr_equiv_lim1_min), P_at_plus1_max = round(rb$pr_equiv_lim1_max),
                       D3_at_minus1_min = round(rb$D3_lim_m1_min), D3_at_minus1_max = round(rb$D3_lim_m1_max),
                       Wet_prob_2005_2025_min = round(rb$probP2_umida_min, 1), Wet_prob_2005_2025_max = round(rb$probP2_umida_max, 1),
                       Dry_prob_2005_2025_min = round(rb$probP2_seca_min, 1), Dry_prob_2005_2025_max = round(rb$probP2_seca_max, 1)),
            "TableS4_spatial_robustness.csv")
}
logm("  Saídas do artigo em ", DA$base)
