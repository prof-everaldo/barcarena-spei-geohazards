###############################################################################
# 00_utils.R — Funções comuns: diretórios, registro de tabelas e figuras,
#              formatação e funções estatísticas
###############################################################################

suppressPackageStartupMessages({
  library(terra); library(ncdf4); library(ggplot2)
})

# ----------------------------------------------------------------------------
# Diretórios de saída
# ----------------------------------------------------------------------------
DIR <- list(
  base   = CFG$dir_saida,
  dados  = file.path(CFG$dir_saida, "01_dados"),
  tab    = file.path(CFG$dir_saida, "tabelas"),
  fig    = file.path(CFG$dir_saida, "figuras"),
  rel    = file.path(CFG$dir_saida, "relatorios")
)
for (d in DIR) dir.create(d, recursive = TRUE, showWarnings = FALSE)

PER  <- sprintf("%d01-%d12", CFG$ano_ini, CFG$ano_fim)
ARQ  <- list(
  nc_spei  = file.path(DIR$dados, sprintf("BR-DWGD_Barcarena_SPEI_%s.nc", PER)),
  area     = file.path(DIR$dados, sprintf("serie_media_area_Barcarena_%s.csv", PER)),
  pixels   = file.path(DIR$dados, sprintf("series_por_pixel_Barcarena_%s.csv", PER)),
  mascara  = file.path(DIR$dados, "mascara_continente_Barcarena.tif"),
  registro = file.path(DIR$rel, "registro_tabelas_figuras.rds"),
  log      = file.path(DIR$rel, "log_pipeline.txt")
)

meses_pt <- c("Jan","Fev","Mar","Abr","Mai","Jun","Jul","Ago","Set","Out","Nov","Dez")
fmes     <- function(m) factor(meses_pt[m], levels = meses_pt)
per_lab  <- function(p) sprintf("%d-%d", p[1], p[2])

# ----------------------------------------------------------------------------
# Registro (log) e numeração fixa de tabelas e figuras
# ----------------------------------------------------------------------------
logm <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(txt, "\n", file = ARQ$log, append = TRUE, sep = "")
}

REG <- if (file.exists(ARQ$registro)) readRDS(ARQ$registro) else list(tab = list(), fig = list())
grava_reg <- function() saveRDS(REG, ARQ$registro)

# Identificador: 1 -> "01"; "V2" -> "V02"; "I1" -> "I01"; "S1" -> "S1"
fmt_id <- function(id) {
  if (is.numeric(id)) return(sprintf("%02d", as.integer(id)))
  if (grepl("^[VI][0-9]+$", id)) return(sprintf("%s%02d", substr(id, 1, 1), as.integer(substring(id, 2))))
  id
}

salvar_tab <- function(df, id, chave, legenda) {
  arq <- sprintf("Tabela%s_%s.csv", fmt_id(id), chave)
  write.csv(df, file.path(DIR$tab, arq), row.names = FALSE, na = "")
  REG$tab[[chave]] <<- list(n = as.character(id), arq = arq, leg = legenda)
  grava_reg()
  logm("  Tabela ", id, ": ", arq)
  invisible(arq)
}

salvar_fig <- function(p, id, chave, legenda, w = 18, h = 12) {
  arq <- sprintf("Figura%s_%s.png", fmt_id(id), chave)
  ggsave(file.path(DIR$fig, arq), p, width = w, height = h, units = "cm", dpi = CFG$dpi)
  REG$fig[[chave]] <<- list(n = as.character(id), arq = arq, leg = legenda)
  grava_reg()
  logm("  Figura ", id, ": ", arq)
  invisible(arq)
}

TN <- function(ch) paste("Tabela", REG$tab[[ch]]$n)
FN <- function(ch) paste("Figura", REG$fig[[ch]]$n)

tema <- theme_bw(base_size = 10) +
  theme(strip.background = element_rect(fill = "grey92", colour = NA),
        panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 11))

fmt <- function(x, d = 1) formatC(x, format = "f", digits = d, decimal.mark = ",")
q   <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)

# Tabela em markdown (relatórios)
md_tab <- function(df, dig = 2) {
  df <- as.data.frame(df)
  for (j in seq_along(df)) if (is.numeric(df[[j]]) || is.logical(df[[j]])) {
    x <- df[[j]]
    if (is.logical(x)) { df[[j]] <- ifelse(is.na(x), "-", ifelse(x, "sim", "não")); next }
    dj <- if (grepl("(^p_|_p$|_p_|^q_|_q$|q_FDR|p_MK|p_valor)", names(df)[j])) 3
          else if (all(is.na(x) | abs(x - round(x)) < 1e-9)) 0 else dig
    df[[j]] <- ifelse(is.na(x), "-", formatC(x, format = "f", digits = dj, decimal.mark = ","))
  }
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

# ----------------------------------------------------------------------------
# Leitura do contorno continental de Barcarena (malha IBGE)
# ----------------------------------------------------------------------------
ler_poligono <- function(crs_alvo = "EPSG:4326") {
  shp <- CFG$arq_shp
  if (!grepl("\\.shp$", shp, ignore.case = TRUE)) shp <- paste0(shp, ".shp")
  if (!file.exists(shp)) stop("Shapefile não encontrado: ", shp)
  mun <- vect(shp)
  col <- names(mun)[vapply(as.data.frame(mun),
                           function(x) any(as.character(x) == CFG$cod_mun), logical(1))]
  if (!length(col)) stop("Código ", CFG$cod_mun, " não encontrado no shapefile.")
  pol <- aggregate(mun[as.character(mun[[col[1]]][, 1]) == CFG$cod_mun])
  pol <- project(pol, crs_alvo)
  if (CFG$so_continente) {
    pp <- disagg(pol)
    if (nrow(pp) > 1) pol <- pp[which.max(expanse(pp, unit = "km"))]
  }
  pol
}

# ----------------------------------------------------------------------------
# Funções estatísticas
# ----------------------------------------------------------------------------

# Mann-Kendall com correção de Hamed & Rao (1998) e declive de Sen.
# O fator de correção é limitado a >= 1: a correção apenas infla a variância
# (autocorrelação positiva dos postos); com n ~ 40, fatores < 1 tornariam o
# teste mais liberal que o Mann-Kendall original.
mk_hr <- function(x, t = seq_along(x), alfa = CFG$alfa) {
  ok <- is.finite(x); x <- x[ok]; t <- t[ok]; n <- length(x)
  out <- c(n = n, tau = NA, S = NA, p = NA, p_mod = NA, sen = NA, z_mod = NA)
  if (n < 10 || length(unique(x)) < 3) return(out)
  lt  <- lower.tri(diag(n))
  dx  <- outer(x, x, "-")[lt]; dt <- outer(t, t, "-")[lt]
  S   <- sum(sign(dx))
  varS <- n * (n - 1) * (2 * n + 5)
  if (anyDuplicated(x)) { tb <- table(x); tb <- tb[tb > 1]; varS <- varS - sum(tb * (tb - 1) * (2 * tb + 5)) }
  varS <- varS / 18
  sen <- stats::median(dx / dt)
  z   <- if (S > 0) (S - 1) / sqrt(varS) else if (S < 0) (S + 1) / sqrt(varS) else 0
  r   <- rank(x - sen * t)
  rc  <- r - mean(r); ff <- stats::fft(c(rc, rep(0, n)))
  ac  <- Re(stats::fft(Mod(ff)^2, inverse = TRUE))[2:n] / (2 * n) / sum(rc^2)
  sig <- abs(ac) > stats::qnorm(1 - alfa / 2) / sqrt(n)
  i   <- 1:(n - 1)
  fat <- 1 + 2 / (n * (n - 1) * (n - 2)) * sum(((n - i) * (n - i - 1) * (n - i - 2) * ac)[sig])
  fat <- max(fat, 1)
  zm  <- if (S > 0) (S - 1) / sqrt(varS * fat) else if (S < 0) (S + 1) / sqrt(varS * fat) else 0
  c(n = n, tau = S / (n * (n - 1) / 2), S = S,
    p = 2 * stats::pnorm(-abs(z)), p_mod = 2 * stats::pnorm(-abs(zm)), sen = sen, z_mod = zm)
}

# Teste de Pettitt (ponto de mudança), p aproximado (Pettitt, 1979)
pettitt <- function(x, anos) {
  ok <- is.finite(x); x <- x[ok]; anos <- anos[ok]; n <- length(x)
  U <- sapply(1:(n - 1), function(k) sum(sign(outer(x[1:k], x[(k + 1):n], "-"))))
  K <- max(abs(U)); k <- which.max(abs(U))
  p <- min(1, 2 * exp(-6 * K^2 / (n^3 + n^2)))
  c(ano_mudanca = anos[k], K = K, p = p, media_antes = mean(x[1:k]), media_depois = mean(x[(k + 1):n]))
}

# IC 95% bootstrap de uma proporção (reamostragem de anos)
boot_prop <- function(e, B = CFG$B_boot) {
  e <- e[!is.na(e)]
  if (!length(e)) return(c(NA, NA))
  b <- replicate(B, mean(sample(e, replace = TRUE)))
  stats::quantile(b, c(0.025, 0.975), names = FALSE)
}

# Teste de permutação da diferença de médias (P2 - P1)
perm_test <- function(x1, x2, N = CFG$N_perm) {
  obs <- mean(x2) - mean(x1); xx <- c(x1, x2); n1 <- length(x1)
  d <- replicate(N, { s <- sample(xx); mean(s[-(1:n1)]) - mean(s[1:n1]) })
  c(dif = obs, p = (sum(abs(d) >= abs(obs)) + 1) / (N + 1))
}

# Inversão empírica SPEI -> balanço físico (D ou D3) para um nível do índice
lim_fisico <- function(z, d, alvo) {
  ok <- is.finite(z) & is.finite(d)
  if (sum(ok) < 10) return(NA_real_)
  z <- z[ok]; d <- d[ok]
  if (alvo > max(z) || alvo < min(z)) return(NA_real_)   # nível não observado
  o <- order(z)
  stats::approx(z[o], d[o], xout = alvo, ties = mean)$y
}

# Eventos pela teoria de sequências (runs; Yevjevich, 1967)
eventos_runs <- function(datas, z, lim, tipo) {
  ev <- if (tipo == "seca") z <= lim else z >= lim
  ev[is.na(ev)] <- FALSE
  r  <- rle(ev); fim <- cumsum(r$lengths); ini <- fim - r$lengths + 1
  sel <- which(r$values)
  if (!length(sel)) return(NULL)
  do.call(rbind, lapply(sel, function(s) {
    ii <- ini[s]:fim[s]; zz <- z[ii]
    pk <- if (tipo == "seca") which.min(zz) else which.max(zz)
    data.frame(inicio = format(datas[ini[s]], "%Y-%m"), fim = format(datas[fim[s]], "%Y-%m"),
               duracao_meses = length(ii), severidade = round(sum(abs(zz)), 2),
               intensidade = round(mean(abs(zz)), 2), pico_spei = round(zz[pk], 2),
               mes_pico = meses_pt[as.integer(format(datas[ii[pk]], "%m"))],
               ano_pico = as.integer(format(datas[ii[pk]], "%Y")))
  }))
}

classe_z <- function(a) cut(a, c(-Inf, CFG$niveis_z, Inf), right = FALSE,
                            labels = c("normal", "moderado", "severo", "extremo"))

# Série regional (lida pelos módulos 02 a 07)
ler_area <- function() {
  if (!file.exists(ARQ$area)) stop("Rode antes o módulo 01 (", ARQ$area, " não encontrado).")
  a <- read.csv(ARQ$area)
  a$data <- as.Date(a$data)
  a <- subset(a, ano >= CFG$ano_ini & ano <= CFG$ano_fim)
  a$mes_f <- fmes(a$mes)
  a
}

# Lê uma tabela já gravada pelo pipeline, pela chave do registro
ler_tab <- function(chave) {
  if (is.null(REG$tab[[chave]])) stop("Tabela '", chave, "' ainda não gerada: rode os módulos anteriores.")
  read.csv(file.path(DIR$tab, REG$tab[[chave]]$arq), stringsAsFactors = FALSE)
}

# ----------------------------------------------------------------------------
# Leitura de planilhas: normalização de nomes, datas mensais e números
# ----------------------------------------------------------------------------
norm <- function(x) { x <- tolower(trimws(as.character(x))); x <- iconv(x, to = "ASCII//TRANSLIT"); gsub("[^a-z0-9]", "", x) }
mes_alias <- list(c("jan","janeiro","january","1","01"), c("fev","fevereiro","feb","february","2","02"),
                  c("mar","marco","march","3","03"), c("abr","abril","apr","april","4","04"),
                  c("mai","maio","may","5","05"), c("jun","junho","june","6","06"),
                  c("jul","julho","july","7","07"), c("ago","agosto","aug","august","8","08"),
                  c("set","setembro","sep","september","9","09"), c("out","outubro","oct","october","10"),
                  c("nov","novembro","november","11"), c("dez","dezembro","dec","december","12"))
para_data <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  x <- tolower(trimws(as.character(x)))
  m3 <- sub("^([a-z]{3}).*$", "\\1", iconv(x, to = "ASCII//TRANSLIT"))
  mm <- vapply(m3, function(a) { k <- which(vapply(mes_alias, function(v) a %in% v, TRUE)); if (length(k)) k[1] else NA_integer_ }, 1L)
  aa <- suppressWarnings(as.integer(sub("^[a-z]+[^0-9]*([0-9]{2,4})$", "\\1", x)))
  if (mean(!is.na(mm) & !is.na(aa)) > 0.8) {
    aa <- ifelse(aa < 100, ifelse(aa >= 50, 1900 + aa, 2000 + aa), aa)
    return(as.Date(sprintf("%d-%02d-01", aa, mm)))
  }
  for (f in c("%d/%m/%Y", "%Y-%m-%d", "%d-%m-%Y", "%Y/%m/%d")) { d <- as.Date(x, f); if (mean(!is.na(d)) > 0.8) return(d) }
  d <- as.Date(paste0("01/", x), "%d/%m/%Y"); if (mean(!is.na(d)) > 0.8) return(d)
  rep(as.Date(NA), length(x))
}
num <- function(x) { if (is.numeric(x)) return(x); suppressWarnings(as.numeric(gsub(",", ".", gsub("[^0-9,.-]", "", as.character(x))))) }

