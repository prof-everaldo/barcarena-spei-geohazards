###############################################################################
# 06_validacao_estacao.R — Representatividade local da precipitação da BR-DWGD
#   frente à estação pluviométrica (usada apenas para comparação de chuva)
#   * concordância mensal, anual e de anomalias (r, rho, viés, PBIAS, REQM,
#     EAM, NSE, KGE'), na célula da estação, por interpolação bilinear e na
#     média da área continental (Tabelas V1 a V3; Figuras V1 a V3)
#   * homogeneidade da série pontual (SNHT, Buishand, Pettitt; p por
#     permutação) e métricas por subperíodo (Tabelas V4 e V5; Figura V4)
###############################################################################

logm("\n=== MÓDULO 06 — Validação com a estação | ", format(Sys.time()), " ===")
E <- CFG$estacao
if (!nzchar(E$arq) || !file.exists(E$arq)) {
  logm("  Planilha da estação não informada ou ausente: módulo pulado.")
} else {
suppressPackageStartupMessages(library(readxl))
set.seed(CFG$semente)
alfa <- CFG$alfa; ano_ini <- CFG$ano_ini; ano_fim <- CFG$ano_fim
cores <- c("Estação" = "grey25", "BR-DWGD" = "#3182bd")

ler_estacao <- function(arq) {
  bruto <- read_excel(arq, sheet = E$aba, col_names = FALSE, .name_repair = "minimal")
  lh <- which(apply(bruto, 1, function(r) any(norm(r) %in% c("data", "date", "ano", "year"))))[1]
  if (is.na(lh)) stop("Cabeçalho com 'Data' ou 'Ano' não encontrado na planilha da estação.")
  d <- as.data.frame(read_excel(arq, sheet = E$aba, skip = lh - 1, .name_repair = "unique")); nm <- norm(names(d))
  i_mes <- vapply(mes_alias, function(a) { k <- which(nm %in% a); if (length(k)) k[1] else NA_integer_ }, 1L)
  fmt_det <- E$formato
  if (fmt_det == "auto") fmt_det <- if ("total" %in% nm && any(nm %in% c("data", "date"))) "hidroweb"
                                    else if (any(nm %in% c("ano", "year")) && sum(!is.na(i_mes)) == 12) "largo" else "longo"
  logm("  planilha: ", basename(arq), " | formato: ", fmt_det, " | colunas: ", paste(names(d), collapse = ", "))
  if (fmt_det == "largo") {
    ca <- names(d)[which(nm %in% c("ano", "year"))[1]]
    out <- do.call(rbind, lapply(1:12, function(m) data.frame(ano = as.integer(num(d[[ca]])), mes = m, pr = num(d[[i_mes[m]]]))))
  } else {
    cd <- names(d)[which(nm %in% c("data", "date"))[1]]
    pref <- c("total", "precipitacao", "precipitation", "chuva", "prec", "pr", "valor", "value", "mm")
    k <- unlist(lapply(pref, function(p) which(nm == p)))
    if (!length(k)) k <- unlist(lapply(pref, function(p) grep(p, nm)))
    if (!length(k)) k <- setdiff(which(vapply(d, function(x) mean(!is.na(num(x))) > 0.5, TRUE)), which(names(d) == cd))
    cv <- names(d)[k[1]]
    dt <- para_data(d[[cd]])
    out <- data.frame(ano = as.integer(format(dt, "%Y")), mes = as.integer(format(dt, "%m")), pr = num(d[[cv]]))
    kc <- which(nm %in% c("nivelconsistencia", "consistencia"))
    if (length(kc)) {
      out$cons <- num(d[[kc[1]]]); out <- out[order(out$ano, out$mes, -out$cons), ]
      out <- out[!duplicated(out[, c("ano", "mes")]), c("ano", "mes", "pr")]
    }
  }
  out <- out[!is.na(out$ano) & !is.na(out$mes), ]
  out$pr[out$pr %in% E$cod_ausente | out$pr < 0] <- NA
  out <- aggregate(pr ~ ano + mes, data = out, FUN = function(x) x[1], na.action = na.pass)
  out[order(out$ano, out$mes), ]
}
est <- ler_estacao(E$arq)
logm("  estação ", E$nome, ": ", sum(!is.na(est$pr)), " meses com dado (", min(est$ano), "-", max(est$ano), ")")

# --- BR-DWGD no ponto --------------------------------------------------------
dias_mes <- function(d) as.integer(format(as.Date(format(d + 32, "%Y-%m-01")) - 1, "%d"))
r <- rast(CFG$arq_pr); tt <- as.Date(format(as.Date(time(r)), "%Y-%m-01")); time(r) <- tt
r <- r[[which(as.integer(format(tt, "%Y")) >= ano_ini & as.integer(format(tt, "%Y")) <= ano_fim)]]
pt <- cbind(E$lon, E$lat); cel <- cellFromXY(r, pt)
if (is.na(cel)) stop("A estação está fora da grade da BR-DWGD.")
v_px <- as.numeric(r[cel])
v_bi <- as.numeric(terra::extract(r, pt, method = "bilinear")[1, ]); if (length(v_bi) == nlyr(r) + 1) v_bi <- v_bi[-1]
if (mean(v_px, na.rm = TRUE) < 30) { v_px <- v_px * dias_mes(time(r)); v_bi <- v_bi * dias_mes(time(r)) }
xy <- xyFromCell(r, cel)
logm("  célula da estação: centro ", fmt(xy[2], 2), "; ", fmt(xy[1], 2), " (", fmt(terra::distance(pt, xy, lonlat = TRUE)[1] / 1000, 1), " km)")
g <- data.frame(ano = as.integer(format(time(r), "%Y")), mes = as.integer(format(time(r), "%m")), pr_px = v_px, pr_bi = v_bi)
ar <- read.csv(ARQ$area); g <- merge(g, ar[, c("ano", "mes", "pr_mm")], all.x = TRUE); names(g)[names(g) == "pr_mm"] <- "pr_area"
an <- merge(g, est, all.x = TRUE); names(an)[names(an) == "pr"] <- "pr_est"
an <- an[order(an$ano, an$mes), ]; an$data <- as.Date(sprintf("%d-%02d-01", an$ano, an$mes))
FONTES <- c("BR-DWGD (pixel)" = "pr_px", "BR-DWGD (bilinear)" = "pr_bi", "BR-DWGD (média área continental)" = "pr_area")

disp <- aggregate(cbind(n_meses = !is.na(pr_est)) ~ ano, data = an, FUN = sum)
write.csv(disp, file.path(DIR$tab, "apoio_disponibilidade_estacao.csv"), row.names = FALSE)

metricas <- function(o, s) {
  ok <- is.finite(o) & is.finite(s); o <- o[ok]; s <- s[ok]; n <- length(o)
  if (n < 10) return(data.frame(n = n))
  r <- cor(o, s); b <- mean(s) / mean(o); gm <- (sd(s) / mean(s)) / (sd(o) / mean(o))
  data.frame(n = n, media_est = mean(o), media_grade = mean(s), r_pearson = r, rho_spearman = cor(o, s, method = "spearman"),
             vies_mm = mean(s - o), pbias_pct = 100 * sum(s - o) / sum(o), rmse_mm = sqrt(mean((s - o)^2)),
             mae_mm = mean(abs(s - o)), nse = 1 - sum((s - o)^2) / sum((o - mean(o))^2),
             kge = 1 - sqrt((r - 1)^2 + (b - 1)^2 + (gm - 1)^2), razao_dp = sd(s) / sd(o))
}
anom <- function(x, m) x - ave(x, m, FUN = function(v) mean(v, na.rm = TRUE))
anos_ok <- disp$ano[disp$n_meses == 12]
tot <- subset(aggregate(an[, c("pr_est", FONTES)], by = list(ano = an$ano), FUN = sum), ano %in% anos_ok)
bloco_metricas <- function(d, td, rot) do.call(rbind, lapply(names(FONTES), function(f) { cc <- FONTES[[f]]
  pair <- is.finite(d$pr_est) & is.finite(d[[cc]])
  out <- rbind(data.frame(periodo = rot, fonte = f, escala = "mensal", metricas(d$pr_est, d[[cc]])),
               if (nrow(td) >= 10) data.frame(periodo = rot, fonte = f, escala = "total anual", metricas(td$pr_est, td[[cc]])),
               data.frame(periodo = rot, fonte = f, escala = "anomalia mensal",
                          metricas(anom(ifelse(pair, d$pr_est, NA), d$mes), anom(ifelse(pair, d[[cc]], NA), d$mes))))
  ia <- out$escala == "anomalia mensal"; out[ia, intersect(c("media_est", "media_grade", "vies_mm", "pbias_pct", "kge"), names(out))] <- NA
  out }))
mt_geral <- bloco_metricas(an, tot, sprintf("%d-%d", ano_ini, ano_fim)); rownames(mt_geral) <- NULL
salvar_tab(mt_geral, "V1", "metricas_precipitacao", sprintf(
  "Concordância entre a precipitação da BR-DWGD (célula da estação, bilinear e média da área continental) e a estação %s, %d-%d, nas escalas mensal, total anual e anomalia mensal.", E$nome, ano_ini, ano_fim))
mt_mes <- do.call(rbind, lapply(1:12, function(m) { a <- subset(an, mes == m); data.frame(mes = meses_pt[m], metricas(a$pr_est, a$pr_px)) }))
salvar_tab(mt_mes, "V2", "metricas_por_mes", sprintf("Concordância mês a mês entre a estação %s e a BR-DWGD (célula da estação), %d-%d.", E$nome, ano_ini, ano_fim))

p <- ggplot(an, aes(data)) + geom_line(aes(y = pr_px, colour = "BR-DWGD"), linewidth = 0.35) +
  geom_line(aes(y = pr_est, colour = "Estação"), linewidth = 0.35, na.rm = TRUE) + scale_colour_manual(values = cores, name = NULL) +
  scale_x_date(date_breaks = "5 years", date_labels = "%Y", expand = c(0.01, 0)) +
  labs(x = NULL, y = "Precipitação (mm/mês)", title = sprintf("Precipitação mensal: estação %s × BR-DWGD", E$nome)) + tema
salvar_fig(p, "V1", "serie_precipitacao", sprintf("Precipitação mensal na estação %s e na BR-DWGD (célula da estação), %d-%d.", E$nome, ano_ini, ano_fim), h = 9)

sc <- rbind(data.frame(serie = "BR-DWGD (célula da estação)", o = an$pr_est, s = an$pr_px, mes = an$mes),
            data.frame(serie = "BR-DWGD (média área continental)", o = an$pr_est, s = an$pr_area, mes = an$mes))
sc <- sc[is.finite(sc$o) & is.finite(sc$s), ]
sc$estacao <- ifelse(sc$mes %in% CFG$meses_chuvosos, "chuvosa (dez-mai)", "menos chuvosa (jun-nov)")
rot <- do.call(rbind, lapply(split(sc, sc$serie), function(x) { mm <- metricas(x$o, x$s)
  data.frame(serie = x$serie[1], lab = sprintf("n = %d\nr = %s\nPBIAS = %s%%\nKGE = %s", mm$n, fmt(mm$r_pearson, 2), fmt(mm$pbias_pct, 1), fmt(mm$kge, 2))) }))
lim <- c(0, max(c(sc$o, sc$s)) * 1.03)
p <- ggplot(sc, aes(o, s)) + geom_abline(slope = 1, intercept = 0, linetype = 2) +
  geom_point(aes(colour = estacao), size = 1, alpha = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.5) +
  geom_text(data = rot, aes(x = lim[2] * 0.02, y = lim[2] * 0.98, label = lab), hjust = 0, vjust = 1, size = 2.8, inherit.aes = FALSE) +
  facet_wrap(~serie) + coord_equal(xlim = lim, ylim = lim) + scale_colour_manual(values = c("#2166ac", "#b35806"), name = NULL) +
  labs(x = "Estação (mm/mês)", y = "BR-DWGD (mm/mês)", title = "Dispersão estação × BR-DWGD") + tema
salvar_fig(p, "V2", "dispersao", sprintf("Dispersão entre a precipitação mensal da estação %s e a da BR-DWGD (célula da estação e média da área continental), %d-%d. Linha tracejada: 1:1; linha contínua: regressão linear.", E$nome, ano_ini, ano_fim), h = 11)

cl <- do.call(rbind, lapply(1:12, function(m) { a <- subset(an, mes == m & is.finite(pr_est))
  rbind(data.frame(mes_f = fmes(m), fonte = "Estação", med = mean(a$pr_est), lo = q(a$pr_est, .25), hi = q(a$pr_est, .75)),
        data.frame(mes_f = fmes(m), fonte = "BR-DWGD", med = mean(a$pr_px), lo = q(a$pr_px, .25), hi = q(a$pr_px, .75))) }))
cl$fonte <- factor(cl$fonte, levels = names(cores))
p <- ggplot(cl, aes(mes_f, med, fill = fonte)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.8), width = 0.25) + scale_fill_manual(values = cores, name = NULL) +
  labs(x = NULL, y = "mm/mês", title = "Ciclo sazonal da precipitação") + tema
salvar_fig(p, "V3", "ciclo_sazonal", sprintf("Ciclo sazonal da precipitação na estação %s e na BR-DWGD (célula), %d-%d. Barras: média; barras de erro: intervalo interquartil.", E$nome, ano_ini, ano_fim), h = 9)

# --- homogeneidade -----------------------------------------------------------
snht  <- function(x) { z <- (x - mean(x)) / sd(x); n <- length(z)
  Tk <- sapply(1:(n - 1), function(k) k * mean(z[1:k])^2 + (n - k) * mean(z[(k + 1):n])^2); c(max(Tk), which.max(Tk)) }
buish <- function(x) { S <- cumsum(x - mean(x)); c((max(S) - min(S)) / sd(x), which.max(abs(S))) }
pett  <- function(x) { n <- length(x); U <- sapply(1:(n - 1), function(k) sum(sign(outer(x[1:k], x[(k + 1):n], "-")))); c(max(abs(U)), which.max(abs(U))) }
testa_homog <- function(x, anos, rotulo) {
  ok <- is.finite(x); x <- x[ok]; anos <- anos[ok]; n <- length(x)
  fs <- list(snht, buish, pett); o <- sapply(fs, function(f) f(x)[1]); ks <- sapply(fs, function(f) f(x)[2])
  nul <- replicate(E$B_perm, { y <- sample(x); sapply(fs, function(f) f(y)[1]) })
  data.frame(serie = rotulo, n_anos = n, teste = c("SNHT", "Buishand (R)", "Pettitt"), estatistica = o,
             p_valor = (rowSums(nul >= o) + 1) / (E$B_perm + 1), ano_quebra = anos[ks],
             media_antes = sapply(ks, function(k) mean(x[1:k])), media_depois = sapply(ks, function(k) mean(x[(k + 1):n])))
}
hom <- rbind(testa_homog(tot$pr_est, tot$ano, "estação: total anual (mm)"),
             testa_homog(log(tot$pr_est / tot$pr_px), tot$ano, "log(estação / BR-DWGD pixel), anual"))
hom$quebra_sig <- hom$p_valor < alfa
salvar_tab(hom, "V3", "homogeneidade", sprintf(
  "Homogeneidade da série da estação %s (%d-%d): SNHT, Buishand e Pettitt no total anual e no log da razão anual estação/BR-DWGD; p por permutação (%d), ano da quebra e médias antes e depois.", E$nome, ano_ini, ano_fim, E$B_perm))
hr <- subset(hom, grepl("log", serie) & teste == "SNHT"); tem_quebra <- hr$quebra_sig
if (tem_quebra) {
  aq <- hr$ano_quebra
  logm("  quebra na razão estação/grade após ", aq, " (SNHT p = ", fmt(hr$p_valor, 3), ")")
  mt_sub <- rbind(bloco_metricas(subset(an, ano <= aq), subset(tot, ano <= aq), sprintf("%d-%d", ano_ini, aq)),
                  bloco_metricas(subset(an, ano > aq),  subset(tot, ano > aq),  sprintf("%d-%d", aq + 1, ano_fim)))
  mt_sub <- subset(mt_sub, fonte == "BR-DWGD (pixel)"); rownames(mt_sub) <- NULL
  salvar_tab(mt_sub, "V4", "metricas_subperiodos", sprintf(
    "Concordância entre a estação %s e a BR-DWGD (célula) antes e depois da quebra detectada na série da estação (%d).", E$nome, aq))
}
hl <- data.frame(ano = tot$ano, dif = 100 * (tot$pr_est / tot$pr_px - 1))
p <- ggplot(hl, aes(ano, dif)) + geom_hline(yintercept = 0, colour = "grey50") +
  geom_col(fill = ifelse(hl$dif >= 0, "#3182bd", "#b35806"), width = 0.8) +
  labs(x = NULL, y = "Estação em relação à BR-DWGD (%)", title = "Diferença anual estação × BR-DWGD") + tema
if (tem_quebra) {
  seg <- data.frame(x0 = c(ano_ini - 0.5, aq + 0.5), x1 = c(aq + 0.5, ano_fim + 0.5), y = 100 * (exp(c(hr$media_antes, hr$media_depois)) - 1))
  p <- p + geom_vline(xintercept = aq + 0.5, linetype = 2, colour = "red") +
    geom_segment(data = seg, aes(x = x0, xend = x1, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.8)
}
salvar_fig(p, "V3", "homogeneidade", sprintf("Diferença percentual anual entre o total de chuva da estação %s e o da BR-DWGD (célula), %d-%d.%s", E$nome, ano_ini, ano_fim,
  if (tem_quebra) sprintf(" Linha tracejada: quebra detectada pelo SNHT após %d; segmentos: diferença média em cada subperíodo.", aq) else ""), h = 9)
write.csv(an, file.path(DIR$tab, "apoio_series_pareadas_estacao.csv"), row.names = FALSE)
}
