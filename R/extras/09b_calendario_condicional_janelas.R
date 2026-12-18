###############################################################################
# 09_calendario_condicional.R — Calendário condicional às fases do ENSO e do
#                               gradiente do Atlântico, com antecedência
#                               (Tabelas C1 e C2; Figura C1)
#
# Para cada mês-alvo m, ameaça (úmida: SPEI-1 >= +1; seca: SPEI-3 <= -1) e
# modo de variabilidade (ENSO pelo índice CFG$indice_enso; gradiente do
# Atlântico padronizado), calcula a probabilidade da ameaça condicionada à fase
# do modo observada L meses antes (L = CFG$leads_cond; L = 0: mesmo mês;
# L = 3: fase conhecida com três meses de antecedência, como em uma previsão
# sazonal por persistência).
#
# Para estabilizar as frequências, cada mês-alvo usa a janela móvel de três
# meses centrada em m (m-1, m, m+1), com n ~ 123 meses por janela em 41 anos.
#  * IC 95% bootstrap por reamostragem de anos (blocos anuais), B = CFG$B_cond.
#  * Teste exato de Fisher (fase x ocorrência, 3 x 2) e FDR (BH) entre os 12
#    meses de cada ameaça, modo e antecedência.
#  * Razão de probabilidades fase/climatologia da janela.
#
# Nível condicional (Tabela C2): o nível do calendário (módulo 05) sobe uma
# classe quando a fase eleva a probabilidade a >= CFG$razao_ativa vezes a
# climatologia com q-FDR < CFG$q_fdr, e desce uma classe quando a reduz a
# <= 1/CFG$razao_ativa vezes com q-FDR < CFG$q_fdr. Sem significância, o
# nível climatológico é mantido.
#
# Entradas: série regional (módulo 01), índices (módulo 03) e calendário
# (módulo 05). Não altera as tabelas anteriores.
###############################################################################

logm("\n=== MÓDULO 09 — Calendário condicional (ENSO e Atlântico) | ", format(Sys.time()), " ===")

`%||%` <- function(a, b) if (is.null(a)) b else a
leads  <- CFG$leads_cond %||% c(0L, 3L)
B      <- CFG$B_cond %||% 2000L
razao  <- CFG$razao_ativa %||% 1.5
qlim   <- CFG$q_fdr %||% 0.10
set.seed(CFG$semente %||% 20251215)

arq_ind <- file.path(DIR$dados, "indices_climaticos.csv")
if (!file.exists(arq_ind)) {
  logm("  Índices climáticos não encontrados (rode o módulo 03): módulo pulado.")
} else {

area <- ler_area()
ind  <- read.csv(arq_ind)
nomes <- setdiff(names(ind), c("ano", "mes"))
i_enso <- if (CFG$indice_enso %in% nomes) CFG$indice_enso else if ("ONI" %in% nomes) "ONI" else NA
i_grad <- if (!is.null(CFG$indice_gradiente) && CFG$indice_gradiente %in% nomes) CFG$indice_gradiente else NA

# índice mensal contínuo (inclui meses anteriores a ano_ini, para as antecedências)
ind$t <- ind$ano * 12L + ind$mes - 1L
area$t <- area$ano * 12L + area$mes - 1L

fase_de <- function(v, lim, rot) {
  f <- rep(NA_character_, length(v))
  f[is.finite(v) & v <= -lim] <- rot[1]
  f[is.finite(v) & v > -lim & v < lim] <- rot[2]
  f[is.finite(v) & v >= lim] <- rot[3]
  factor(f, levels = rot)
}

modos <- list()
if (!is.na(i_enso)) modos[[paste0("ENSO (", i_enso, ")")]] <- list(
  v = ind[[i_enso]], lim = CFG$limiar_enso, rot = c("La Niña", "Neutro", "El Niño"))
if (!is.na(i_grad)) {
  g <- ind[[i_grad]]; k <- ind$ano >= CFG$ano_ini & ind$ano <= CFG$ano_fim
  gz <- (g - mean(g[k], na.rm = TRUE)) / sd(g[k], na.rm = TRUE)
  modos[[paste0("Gradiente do Atlântico (", i_grad, ")")]] <- list(
    v = gz, lim = CFG$limiar_grad_dp, rot = c("Gradiente sul", "Neutro", "Gradiente norte"))
}

ameacas <- list(
  "úmida (SPEI-1 >= +1)" = function(a) a$spei1 >= CFG$lim_umido,
  "seca (SPEI-3 <= -1)"  = function(a) a$spei3 <= CFG$lim_seco)

janela <- function(m) ((c(m - 1L, m, m + 1L) - 1L) %% 12L) + 1L

boot_ic <- function(ev, ano, ok) {
  # IC 95% da proporção por reamostragem de anos (blocos)
  anos <- unique(ano[ok]); if (length(anos) < 5) return(c(NA, NA))
  por_ano <- split(ev[ok], ano[ok])
  s <- vapply(seq_len(B), function(b) {
    x <- unlist(por_ano[as.character(sample(anos, replace = TRUE))], use.names = FALSE)
    if (length(x)) mean(x) else NA_real_ }, 0)
  100 * stats::quantile(s, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
}

linhas <- list()
for (mn in names(modos)) {
  M <- modos[[mn]]
  fz <- fase_de(M$v, M$lim, M$rot)
  tab_f <- data.frame(t = ind$t, fase = fz)
  for (L in leads) {
    a <- area
    a$fase <- tab_f$fase[match(a$t - L, tab_f$t)]
    for (hn in names(ameacas)) {
      a$ev <- ameacas[[hn]](a)
      for (m in 1:12) {
        k <- a$mes %in% janela(m) & !is.na(a$ev)
        kf <- k & !is.na(a$fase)
        p_clim <- 100 * mean(a$ev[k])
        nn <- table(a$fase[kf])
        pf <- 100 * tapply(a$ev[kf], a$fase[kf], mean)
        fp <- tryCatch(stats::fisher.test(table(droplevels(a$fase[kf]), a$ev[kf]))$p.value, error = function(e) NA_real_)
        ic_neg <- boot_ic(a$ev, a$ano, kf & a$fase == M$rot[1])
        ic_pos <- boot_ic(a$ev, a$ano, kf & a$fase == M$rot[3])
        linhas[[length(linhas) + 1]] <- data.frame(
          modo = mn, antecedencia_meses = L, ameaca = hn, mes = meses_pt[m],
          janela = paste(meses_pt[janela(m)], collapse = "-"),
          n_neg = as.integer(nn[[1]]), n_neutro = as.integer(nn[[2]]), n_pos = as.integer(nn[[3]]),
          p_clim_pct = p_clim,
          p_neg_pct = unname(pf[M$rot[1]]), p_neg_ic_inf = ic_neg[1], p_neg_ic_sup = ic_neg[2],
          p_neutro_pct = unname(pf[M$rot[2]]),
          p_pos_pct = unname(pf[M$rot[3]]), p_pos_ic_inf = ic_pos[1], p_pos_ic_sup = ic_pos[2],
          razao_neg = unname(pf[M$rot[1]]) / p_clim, razao_pos = unname(pf[M$rot[3]]) / p_clim,
          fisher_p = fp, stringsAsFactors = FALSE)
      }
    }
  }
}
C1 <- do.call(rbind, linhas)
C1$q_FDR <- ave(C1$fisher_p, C1$modo, C1$antecedencia_meses, C1$ameaca, FUN = function(p) stats::p.adjust(p, "BH"))
rownames(C1) <- NULL
salvar_tab(C1, "C1", "calendario_condicional_fases", sprintf(
  "Probabilidade (%%) das ameaças úmida (SPEI-1 >= +1) e seca (SPEI-3 <= -1) por mês-alvo (janela móvel de três meses), condicionada à fase do ENSO (%s, +-%s) e do gradiente do Atlântico (%s padronizado, +-%s DP) observada %s meses antes, %d-%d. IC 95%%: bootstrap por anos (B = %d). Fisher 3 x 2 e FDR (BH) entre os 12 meses de cada ameaça, modo e antecedência.",
  i_enso, fmt(CFG$limiar_enso, 1), i_grad, fmt(CFG$limiar_grad_dp, 1), paste(leads, collapse = " ou "),
  CFG$ano_ini, CFG$ano_fim, B))

# --- nível condicional ---------------------------------------------------------
cal <- tryCatch(ler_tab("calendario_ameacas"), error = function(e) NULL)
if (!is.null(cal)) {
  niv <- c("Baixo", "Moderado", "Alto", "Muito alto")
  base_idx <- match(cal$nivel, niv)
  C2 <- do.call(rbind, lapply(split(C1, list(C1$modo, C1$antecedencia_meses), drop = TRUE), function(d) {
    do.call(rbind, lapply(split(d, d$ameaca), function(h) {
      cb <- cal[cal$ameaca == h$ameaca[1], ]; bi <- base_idx[cal$ameaca == h$ameaca[1]]
      rot <- modos[[h$modo[1]]]$rot
      do.call(rbind, lapply(c(1, 3), function(j) {
        r <- if (j == 1) h$razao_neg else h$razao_pos
        sig <- is.finite(h$q_FDR) & h$q_FDR < qlim & is.finite(r)
        aj <- ifelse(sig & r >= razao, 1L, ifelse(sig & r <= 1 / razao, -1L, 0L))
        ni <- pmin(4L, pmax(1L, bi + aj))
        data.frame(modo = h$modo, antecedencia_meses = h$antecedencia_meses, ameaca = h$ameaca, fase = rot[j],
                   mes = h$mes, nivel_climatologico = cb$nivel, razao = r, q_FDR = h$q_FDR,
                   ajuste = aj, nivel_condicional = niv[ni], stringsAsFactors = FALSE)
      }))
    }))
  }))
  rownames(C2) <- NULL
  salvar_tab(C2, "C2", "calendario_condicional_niveis", sprintf(
    "Nível condicional do calendário por fase: +1 classe quando a fase eleva a probabilidade a >= %s vezes a climatologia da janela com q-FDR < %s; -1 classe quando a reduz a <= %s vezes com q-FDR < %s; nível climatológico mantido nos demais casos.",
    fmt(razao, 1), fmt(qlim, 2), fmt(1 / razao, 2), fmt(qlim, 2)))
}

# --- figura ----------------------------------------------------------------------
fd <- rbind(
  data.frame(C1[, c("modo", "antecedencia_meses", "ameaca", "mes", "q_FDR")], fase = "negativa",
             p = C1$p_neg_pct, clim = C1$p_clim_pct),
  data.frame(C1[, c("modo", "antecedencia_meses", "ameaca", "mes", "q_FDR")], fase = "positiva",
             p = C1$p_pos_pct, clim = C1$p_clim_pct))
fd$rot_fase <- ifelse(grepl("^ENSO", fd$modo), ifelse(fd$fase == "negativa", "La Niña", "El Niño"),
                      ifelse(fd$fase == "negativa", "Gradiente sul", "Gradiente norte"))
fd$anom <- fd$p - fd$clim
fd$mes_f <- factor(fd$mes, levels = meses_pt)
fd$lin <- factor(paste0(sub(" \\(.*", "", fd$modo), ": ", fd$rot_fase))
fd$painel <- paste0(sub(" \\(.*", "", fd$ameaca), " | antecedência ", fd$antecedencia_meses, " meses")
fd$rot <- ifelse(is.finite(fd$p), paste0(sprintf("%.0f", fd$p), ifelse(is.finite(fd$q_FDR) & fd$q_FDR < qlim, "*", "")), "")
lim <- max(10, ceiling(max(abs(fd$anom), na.rm = TRUE) / 5) * 5)
p <- ggplot(fd, aes(mes_f, lin, fill = anom)) + geom_tile(colour = "white") +
  geom_text(aes(label = rot), size = 2.2) + facet_wrap(~painel, ncol = 2) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-lim, lim),
                       name = "Diferença em relação\nà climatologia (p.p.)") +
  labs(x = NULL, y = NULL, title = "Calendário condicional das ameaças às fases do ENSO e do Atlântico") +
  tema + theme(legend.position = "right")
salvar_fig(p, "C1", "calendario_condicional", sprintf(
  "Probabilidade (%%) das ameaças por mês-alvo (janela de três meses) condicionada à fase do ENSO e do gradiente do Atlântico observada com 0 e 3 meses de antecedência, %d-%d. Cores: diferença em relação à probabilidade climatológica da janela. *: q-FDR < %s.",
  CFG$ano_ini, CFG$ano_fim, fmt(qlim, 2)), w = 24, h = 16)
}
