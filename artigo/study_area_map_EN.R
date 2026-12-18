# English version for the GeoHazards manuscript (labels translated; installations by generic type only).
###############################################################################
# mapa_area_estudo_Barcarena.R
#
# Mapa da área de estudo: uso e cobertura da terra (MapBiomas Coleção 11, 2024;
# classes de nível 1), estação pluviométrica da ANA e principais empreendimentos
# do Polo Industrial de Barcarena (PA), com mapa de localização na Amazônia Legal,
# símbolo de Norte e escala gráfica.
#
# Script independente (não faz parte do pipeline). Uso:
#   Rscript mapa_area_estudo_Barcarena.R
#
# Pacotes: terra, sf, ggplot2, ggrepel, patchwork; geobr (somente se os limites
# da Amazônia Legal e das UFs não forem fornecidos como arquivos locais).
#   install.packages(c("terra", "sf", "ggplot2", "ggrepel", "patchwork", "geobr"))
###############################################################################

# o script está em UTF-8: garante uma localidade UTF-8 para os textos com acentos
if (!isTRUE(l10n_info()[["UTF-8"]]))
  for (lc in c("C.UTF-8", "en_US.UTF-8", "pt_BR.UTF-8"))
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", lc)))) break

suppressPackageStartupMessages({
  library(terra); library(sf); library(ggplot2); library(ggrepel); library(patchwork)
})
sf_use_s2(FALSE)

# =============================================================================
# CONFIGURAÇÃO
# =============================================================================
CFG <- list(
  dir_trab   = Sys.getenv("MAPA_DIR", "/Users/eve/papers2/victor-grd/R1"),
  arq_lulc   = Sys.getenv("MAPA_LULC", "/Users/eve/papers2/victor-grd/R1/brazil_coverage-col11_2024.tif"),
  arq_mun    = Sys.getenv("MAPA_MUN",  "/Users/eve/dat-grads/ibge_2022/PA_Municipios_2022/PA_Municipios_2022.shp"),
  cod_mun    = "1501303",                       # Barcarena (CD_MUN)
  # Limites para o mapa de localização. Deixe "" para baixar com o pacote geobr.
  arq_amazonia = Sys.getenv("MAPA_AMZ", "/Users/eve/dat-grads/amazleg/brazilian_legal_amazon.shp"),
  arq_ufs      = Sys.getenv("MAPA_UFS", "/Users/eve/dat-grads/ibge_2022/BR_UF_2022/BR_UF_2022.shp"),
  # Domínio do mapa principal
  lon_min = -48.9, lon_max = -48.4, lat_min = -1.7, lat_max = -1.3,
  # Sede municipal de Barcarena
  sede = data.frame(nome = "Barcarena (town centre)", lat = -1.5, lon = -48.63),
  # Estação pluviométrica da ANA
  estacao = data.frame(nome = "Vila do Conde (ANA)", lat = -1.5656, lon = -48.7669),
  # Área fora do município: "escurecer" (sombreamento translúcido), "mascarar"
  # (somente o município com LULC) ou "nenhum"
  fora_municipio = "escurecer",
  opacidade_fora = 0.55,
  # Agregação do raster para o desenho (1 = resolução original de 30 m)
  fator_agregacao = 2,
  ano_lulc = 2024,
  saida_png = "Figure1_study_area.png",
  saida_csv = "study_area_LULC_classes.csv",
  largura_cm = 30, altura_cm = 18, dpi = 300
)

# =============================================================================
# EMPREENDIMENTOS DO POLO INDUSTRIAL (coordenadas em graus, minutos e segundos)
# =============================================================================
empresas <- read.table(text = '
id|segmento|empresa|lat|lon
1|Sanitation|Water supply and sanitation|1°30\'53.89"S|48°42\'27.40"W
2|Industrial|Primary metal plant|1°33\'12.14"S|48°44\'03.66"W
3|Industrial|Metal transformation plant and associated structures|1°33\'01.79"S|48°44\'21.45"W
4|Industrial|Metal transformation plant – associated structures|1°35\'34.74"S|48°43\'59.38"W
5|Industrial|Mineral processing plant and residue disposal areas|1°32\'44.83"S|48°44\'06.45"W
6|Port and logistics|Mineral beneficiation plant|1°34\'03.78"S|48°45\'17.18"W
7|Port and logistics|Bulk mineral terminal|1°34\'24.68"S|48°46\'28.74"W
8|Not implemented|Project not implemented|1°35\'37.95"S|48°43\'48.18"W
9|Energy|LNG terminal|1°32\'43.05"S|48°44\'42.23"W
10|Port and logistics|Grain terminal|1°30\'32.07"S|48°43\'34.22"W
11|Port and logistics|Container terminal|1°32\'43.27"S|48°44\'53.64"W
12|Industrial|Shipyard|1°29\'52.58"S|48°37\'23.44"W
13|Port and logistics|Grain terminal|1°30\'14.92"S|48°43\'22.67"W
14|Energy|Natural-gas power plant|1°32\'51.47"S|48°44\'43.36"W
15|Port and logistics|Port operator (bulk solids)|1°33\'57.24"S|48°45\'12.54"W
16|Port and logistics|Bulk storage terminal|1°34\'06.81"S|48°44\'52.86"W
17|Port and logistics|Multimodal back-port terminal|1°34\'09.37"S|48°44\'48.07"W
18|Industrial|Fertilizer blending plant|1°34\'30.52"S|48°46\'10.35"W
19|Port and logistics|Grain terminal|1°34\'40.24"S|48°46\'20.42"W
20|Port and logistics|Liquid fuel terminal|1°32\'33.41"S|48°44\'53.90"W
', sep = "|", header = TRUE, quote = "", stringsAsFactors = FALSE, strip.white = TRUE, encoding = "UTF-8")

dms <- function(x) {
  v <- as.numeric(regmatches(x, gregexpr("[0-9]+(\\.[0-9]+)?", x))[[1]])
  d <- v[1] + v[2] / 60 + v[3] / 3600
  if (grepl("[SW]", x)) -d else d
}
empresas <- subset(empresas, segmento != "Not implemented")   # installation 8 (not implemented) excluded
empresas$lat_dd <- vapply(empresas$lat, dms, 0)
empresas$lon_dd <- vapply(empresas$lon, dms, 0)

# =============================================================================
# LEGENDA MAPBIOMAS: CÓDIGOS DA COLEÇÃO -> CLASSES DE NÍVEL 1
# =============================================================================
classes <- data.frame(
  n1   = 1:5,
  nome = c("Forest", "Herbaceous and shrubby vegetation", "Farming", "Non-vegetated area", "Water"),
  cor  = c("#1f8d49", "#d6bc74", "#ffefc3", "#d4271e", "#2532e4"))
codigos <- list(
  `1` = c(1, 3, 4, 5, 6, 49),                        # formações florestais, mangue, floresta alagável, restinga arbórea
  `2` = c(10, 11, 12, 13, 29, 32, 50, 66),           # campo alagado, formação campestre, afloramento, apicum, restinga herbácea
  `3` = c(14, 9, 15, 18, 19, 20, 21, 35, 36, 39, 40, 41, 46, 47, 48, 62),  # pastagem, agricultura, silvicultura, mosaico
  `4` = c(22, 23, 24, 25, 30, 75),                   # praia/duna, área urbanizada, mineração, outras não vegetadas
  `5` = c(26, 31, 33))                               # rio/lago/oceano, aquicultura
rcl <- do.call(rbind, lapply(names(codigos), function(k) cbind(codigos[[k]], as.integer(k))))

# =============================================================================
# DADOS
# =============================================================================
setwd(CFG$dir_trab)
ext_mapa <- ext(CFG$lon_min, CFG$lon_max, CFG$lat_min, CFG$lat_max)

message("Lendo e recortando o MapBiomas...")
lulc <- crop(rast(CFG$arq_lulc), ext_mapa, snap = "out")
if (nlyr(lulc) > 1) lulc <- lulc[[1]]
cod_presentes <- sort(unique(values(lulc, na.rm = TRUE)[, 1]))
sem_classe <- setdiff(cod_presentes, c(rcl[, 1], 0, 27))
if (length(sem_classe)) warning("Códigos MapBiomas sem classe de nível 1 (ficam em branco): ", paste(sem_classe, collapse = ", "))
n1 <- classify(lulc, rcl, others = NA)
if (CFG$fator_agregacao > 1) n1 <- aggregate(n1, CFG$fator_agregacao, fun = "modal", na.rm = TRUE)

mun <- st_read(CFG$arq_mun, quiet = TRUE)
col_cod <- names(mun)[vapply(st_drop_geometry(mun), function(x) any(as.character(x) == CFG$cod_mun), logical(1))][1]
mun <- st_transform(st_make_valid(mun), 4326)
barc <- mun[as.character(mun[[col_cod]]) == CFG$cod_mun, ]
caixa <- st_as_sfc(st_bbox(c(xmin = CFG$lon_min, xmax = CFG$lon_max, ymin = CFG$lat_min, ymax = CFG$lat_max), crs = st_crs(4326)))
mun_rec <- suppressWarnings(st_intersection(mun, caixa))

# Área por classe no domínio e no município (pixels de 30 m em graus: área por célula)
area_cel <- cellSize(lulc, unit = "km")
lulc_n1 <- classify(lulc, rcl, others = NA)
tab_area <- function(r, a) {
  z <- zonal(a, r, fun = "sum", na.rm = TRUE); names(z) <- c("n1", "area_km2")
  z <- merge(classes[, c("n1", "nome")], z, all.x = TRUE); z$area_km2[is.na(z$area_km2)] <- 0
  z$pct <- 100 * z$area_km2 / sum(z$area_km2); z
}
a_dom <- tab_area(lulc_n1, area_cel)
v_barc <- vect(barc)
a_mun <- tab_area(mask(lulc_n1, v_barc), mask(area_cel, v_barc))
tab <- data.frame(classe = a_dom$nome, area_dominio_km2 = round(a_dom$area_km2, 1), pct_dominio = round(a_dom$pct, 1),
                  area_barcarena_km2 = round(a_mun$area_km2, 1), pct_barcarena = round(a_mun$pct, 1))
write.csv(tab, CFG$saida_csv, row.names = FALSE)
print(tab)

# Limites para o mapa de localização
ler_limite <- function(arq, f_geobr) {
  if (nzchar(arq) && file.exists(arq)) return(st_transform(st_make_valid(st_read(arq, quiet = TRUE)), 4326))
  if (!requireNamespace("geobr", quietly = TRUE)) return(NULL)
  # 1ª tentativa com o cache local; se o arquivo em cache estiver corrompido,
  # o geobr devolve NULL: baixa de novo sem usar o cache
  x <- tryCatch(f_geobr(cache = TRUE), error = function(e) NULL)
  if (is.null(x)) {
    message("  cache do geobr inválido: baixando novamente...")
    x <- tryCatch(f_geobr(cache = FALSE), error = function(e) NULL)
  }
  if (is.null(x)) return(NULL)
  st_transform(st_make_valid(x), 4326)
}
amz <- ler_limite(CFG$arq_amazonia, function(cache) geobr::read_amazon(year = 2012, showProgress = FALSE, cache = cache))
ufs <- ler_limite(CFG$arq_ufs, function(cache) geobr::read_state(year = 2020, showProgress = FALSE, cache = cache))
# Sem as UFs, o Pará é reconstruído a partir da malha municipal (contorno do estado no mapa de localização)
if (is.null(ufs)) {
  message("  UFs indisponíveis: usando o contorno do Pará obtido da malha municipal.")
  ufs <- st_sf(sigla = "PA", geometry = st_union(st_make_valid(mun)))
}
if (is.null(amz) || is.null(ufs)) warning("Limites da Amazônia Legal ou das UFs indisponíveis: instale o pacote geobr ou informe arq_amazonia e arq_ufs.")

# =============================================================================
# ELEMENTOS CARTOGRÁFICOS (seta de Norte e escala gráfica em km)
# =============================================================================
km_por_grau <- 111.32 * cos(mean(c(CFG$lat_min, CFG$lat_max)) * pi / 180)
escala_km <- function(x0, y0, comp_km = 10, n = 2, h = 0.007) {
  dx <- comp_km / km_por_grau / n
  seg <- data.frame(xmin = x0 + (0:(2 * n - 1)) * dx / 2, xmax = x0 + (1:(2 * n)) * dx / 2,
                    ymin = y0, ymax = y0 + h, fill = rep(c("black", "white"), n))
  lab <- data.frame(x = x0 + c(0, n * dx / 2, n * dx), y = y0 + h + 0.007,
                    l = c("0", format(comp_km / 2), paste(comp_km, "km")))
  list(geom_rect(data = seg, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = seg$fill,
                 colour = "black", linewidth = 0.25, inherit.aes = FALSE),
       geom_text(data = lab, aes(x = x, y = y, label = l), size = 2.6, colour = "white", fontface = "bold", inherit.aes = FALSE))
}
seta_norte <- function(x0, y0, h = 0.035) {
  w <- h * 0.35
  tri_l <- data.frame(x = c(x0, x0 - w, x0), y = c(y0 + h, y0, y0 + h * 0.3))
  tri_r <- data.frame(x = c(x0, x0 + w, x0), y = c(y0 + h, y0, y0 + h * 0.3))
  list(geom_polygon(data = tri_l, aes(x, y), fill = "black", colour = "black", linewidth = 0.3, inherit.aes = FALSE),
       geom_polygon(data = tri_r, aes(x, y), fill = "white", colour = "black", linewidth = 0.3, inherit.aes = FALSE),
       annotate("text", x = x0, y = y0 + h + 0.01, label = "N", fontface = "bold", size = 4, colour = "white"))
}

# =============================================================================
# MAPA PRINCIPAL
# =============================================================================
# símbolos vazados com contorno preto, para deixar visível a classe de uso por trás
seg_niveis <- c("Industrial", "Port and logistics", "Energy", "Sanitation")
seg_cor    <- c("Industrial" = "black", "Port and logistics" = "black", "Energy" = "black", "Sanitation" = "black")
seg_forma  <- c("Industrial" = 1, "Port and logistics" = 0, "Energy" = 5, "Sanitation" = 2)
seg_tam    <- c("Industrial" = 2.8, "Port and logistics" = 2.6, "Energy" = 3.2, "Sanitation" = 2.8)
empresas$segmento <- factor(empresas$segmento, levels = seg_niveis)

if (CFG$fora_municipio == "mascarar") n1 <- mask(n1, vect(barc))
fora <- st_difference(caixa, st_union(barc))
df_r <- as.data.frame(n1, xy = TRUE, na.rm = TRUE); names(df_r)[3] <- "n1"
df_r$classe <- factor(classes$nome[df_r$n1], levels = classes$nome)
est <- CFG$estacao

dx <- CFG$lon_max - CFG$lon_min; dy <- CFG$lat_max - CFG$lat_min
p_main <- ggplot() +
  geom_raster(data = df_r, aes(x, y, fill = classe)) +
  scale_fill_manual(values = setNames(classes$cor, classes$nome), drop = FALSE, guide = "none") +
  { if (CFG$fora_municipio == "escurecer") geom_sf(data = fora, fill = "black", colour = NA, alpha = CFG$opacidade_fora) } +
  geom_sf(data = mun_rec, fill = NA, colour = "grey25", linewidth = 0.25, linetype = "dashed") +
  geom_sf(data = barc, fill = NA, colour = "black", linewidth = 0.7) +
  # símbolos vazados, só com contorno preto (o segmento é identificado pela forma)
  geom_point(data = empresas, aes(lon_dd, lat_dd, colour = segmento, shape = segmento),
             size = seg_tam[as.character(empresas$segmento)], stroke = 1.1) +
  scale_colour_manual(values = seg_cor, guide = "none") +
  scale_shape_manual(values = seg_forma, guide = "none") +
  geom_label_repel(data = empresas, aes(lon_dd, lat_dd, label = id), size = 2.4, label.padding = unit(0.1, "lines"),
                   label.size = 0.15, fill = "white", alpha = 0.9, min.segment.length = 0, segment.size = 0.25,
                   box.padding = 0.25, point.padding = 0.15, max.overlaps = Inf, seed = 1) +
  geom_point(data = CFG$sede, aes(lon, lat), shape = 21, size = 3.4, fill = "white", colour = "black", stroke = 1) +
  geom_point(data = CFG$sede, aes(lon, lat), shape = 16, size = 1.3, colour = "black") +
  geom_text(data = CFG$sede, aes(lon - 0.009, lat, label = "Barcarena"), size = 2.8, fontface = "bold", colour = "white",
            hjust = 1) +
  geom_point(data = est, aes(lon, lat), shape = 24, size = 3.6, fill = "#00b0ff", colour = "black", stroke = 0.8) +
  geom_label_repel(data = est, aes(lon, lat, label = "E"), size = 2.6, fontface = "bold", fill = "#e1f5fe",
                   label.padding = unit(0.12, "lines"), nudge_x = -0.03, nudge_y = -0.02, segment.size = 0.25, seed = 2) +
  seta_norte(CFG$lon_max - 0.04 * dx, CFG$lat_max - 0.14 * dy) +
  escala_km(CFG$lon_min + 0.04 * dx, CFG$lat_min + 0.04 * dy, comp_km = 10) +
  coord_sf(xlim = c(CFG$lon_min, CFG$lon_max), ylim = c(CFG$lat_min, CFG$lat_max), expand = FALSE, crs = 4326, datum = 4326) +
  scale_x_continuous(breaks = seq(CFG$lon_min, CFG$lon_max, by = 0.1)) +
  scale_y_continuous(breaks = seq(CFG$lat_min, CFG$lat_max, by = 0.1)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_line(colour = "grey70", linewidth = 0.15, linetype = "dotted"),
        panel.ontop = TRUE, panel.background = element_rect(fill = NA),
        axis.text = element_text(size = 7.5), plot.margin = margin(4, 4, 4, 4))

# =============================================================================
# MAPA DE LOCALIZAÇÃO (Amazônia Legal)
# =============================================================================
p_loc <- NULL
if (!is.null(amz) && !is.null(ufs)) {
  att <- st_drop_geometry(ufs)
  ufs$pa <- Reduce(`|`, lapply(att, function(x) as.character(x) %in% c("PA", "15", "Pará", "PARÁ")), FALSE)
  bb <- st_bbox(amz)
  p_loc <- ggplot() +
    geom_sf(data = ufs, fill = "grey95", colour = "grey60", linewidth = 0.15) +
    geom_sf(data = amz, fill = "#c8e6c9", colour = "#2e7d32", linewidth = 0.35, alpha = 0.8) +
    geom_sf(data = ufs[ufs$pa, ], fill = NA, colour = "black", linewidth = 0.35) +
    geom_sf(data = barc, fill = "red", colour = "red", linewidth = 0.3) +
    geom_point(aes(x = mean(c(CFG$lon_min, CFG$lon_max)), y = mean(c(CFG$lat_min, CFG$lat_max))),
               shape = 0, size = 3, colour = "red", stroke = 0.9) +
    coord_sf(xlim = c(bb["xmin"] - 1, bb["xmax"] + 1), ylim = c(bb["ymin"] - 1, bb["ymax"] + 1), expand = FALSE, datum = NA) +
    labs(title = "Location in the Brazilian Legal Amazon") +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5),
          panel.border = element_rect(fill = NA, colour = "grey40", linewidth = 0.3), plot.margin = margin(2, 2, 26, 2))
}

# =============================================================================
# PAINEL DE LEGENDA (à direita)
# =============================================================================
lin <- list(); y <- 0; add <- function(...) { lin[[length(lin) + 1]] <<- data.frame(..., y = y) }
passo <- 1; titulo_gap <- 1.5
add(tipo = "titulo", txt = sprintf("Land use and land cover (MapBiomas, %d)", CFG$ano_lulc), cor = NA, forma = NA); y <- y - titulo_gap
for (i in seq_len(nrow(classes))) { add(tipo = "classe", txt = classes$nome[i], cor = classes$cor[i], forma = NA); y <- y - passo }
y <- y - 0.6
add(tipo = "titulo", txt = "Boundaries and monitoring", cor = NA, forma = NA); y <- y - titulo_gap
add(tipo = "linha_mun", txt = "Barcarena municipality", cor = "black", forma = NA); y <- y - passo
add(tipo = "linha_viz", txt = "Neighbouring municipalities", cor = "grey25", forma = NA); y <- y - passo
if (CFG$fora_municipio == "escurecer") { add(tipo = "fora", txt = "Outside the municipality (shaded)", cor = NA, forma = NA); y <- y - passo }
add(tipo = "sede", txt = "Barcarena town centre", cor = NA, forma = NA); y <- y - passo
add(tipo = "estacao", txt = "Vila do Conde rain gauge (ANA) [E]", cor = "#00b0ff", forma = 24); y <- y - passo - 0.6
add(tipo = "titulo", txt = "Industrial hub installations", cor = NA, forma = NA); y <- y - titulo_gap
for (sg in seg_niveis) {
  e <- empresas[which(empresas$segmento == sg), ]
  if (!nrow(e)) next
  add(tipo = "segmento", txt = sprintf("%s (n = %d)", sg, nrow(e)), cor = seg_cor[[sg]], forma = seg_forma[[sg]]); y <- y - passo
}
y <- y - 0.6
add(tipo = "nota", txt = "Numbers identify installations (see Table 1)", cor = NA, forma = NA); y <- y - passo
add(tipo = "nota", txt = "Geographic coordinates; datum WGS 84 / SIRGAS 2000", cor = NA, forma = NA); y <- y - passo
add(tipo = "nota", txt = sprintf("Sources: MapBiomas Collection 11 (%d); IBGE (2022); ANA", CFG$ano_lulc), cor = NA, forma = NA); y <- y - passo
add(tipo = "nota", txt = "Prepared by the authors (2026)", cor = NA, forma = NA)
L <- do.call(rbind, lin)

p_leg <- ggplot(L) +
  geom_text(data = subset(L, tipo == "titulo"), aes(0, y, label = txt), hjust = 0, fontface = "bold", size = 2.9) +
  geom_tile(data = subset(L, tipo == "classe"), aes(0.35, y, fill = I(cor)), width = 0.5, height = 0.6, colour = "grey40", linewidth = 0.2) +
  geom_text(data = subset(L, tipo == "classe"), aes(0.85, y, label = txt), hjust = 0, size = 2.6) +
  geom_segment(data = subset(L, tipo == "linha_mun"), aes(x = 0.1, xend = 0.6, y = y, yend = y), linewidth = 0.8) +
  geom_segment(data = subset(L, tipo == "linha_viz"), aes(x = 0.1, xend = 0.6, y = y, yend = y), linewidth = 0.3, linetype = "dashed", colour = "grey25") +
  geom_tile(data = subset(L, tipo == "fora"), aes(0.35, y), fill = "grey45", width = 0.5, height = 0.6, colour = "grey40", linewidth = 0.2) +
  geom_text(data = subset(L, tipo %in% c("linha_mun", "linha_viz", "fora")), aes(0.85, y, label = txt), hjust = 0, size = 2.6) +
  geom_point(data = subset(L, tipo == "sede"), aes(0.35, y), shape = 21, size = 3, fill = "white", colour = "black", stroke = 1) +
  geom_point(data = subset(L, tipo == "sede"), aes(0.35, y), shape = 16, size = 1.1) +
  geom_text(data = subset(L, tipo == "sede"), aes(0.85, y, label = txt), hjust = 0, size = 2.6) +
  geom_point(data = subset(L, tipo == "estacao"), aes(0.35, y), shape = 24, fill = "#00b0ff", colour = "black", size = 2.6, stroke = 0.7) +
  geom_text(data = subset(L, tipo == "estacao"), aes(0.85, y, label = txt), hjust = 0, size = 2.6) +
  geom_point(data = subset(L, tipo == "segmento"), aes(0.35, y, shape = I(forma), colour = I(cor)), size = 2.6, stroke = 1.1) +
  geom_text(data = subset(L, tipo == "segmento"), aes(0.85, y, label = txt), hjust = 0, size = 2.6) +
  geom_text(data = subset(L, tipo == "nota"), aes(0, y, label = txt), hjust = 0, size = 2.1, colour = "grey30") +
  scale_x_continuous(limits = c(0, 10), expand = c(0, 0)) +
  scale_y_continuous(limits = c(min(L$y) - 0.5, 0.6), expand = c(0, 0)) +
  theme_void() + theme(plot.margin = margin(2, 2, 2, 6))

# =============================================================================
# COMPOSIÇÃO E GRAVAÇÃO
# =============================================================================
direita <- if (is.null(p_loc)) p_leg else (p_leg / p_loc) + plot_layout(heights = c(1.15, 1))
fig <- (p_main | direita) + plot_layout(widths = c(2.15, 1))
ggsave(CFG$saida_png, fig, width = CFG$largura_cm, height = CFG$altura_cm, units = "cm", dpi = CFG$dpi, bg = "white")
message("Mapa gravado em: ", file.path(getwd(), CFG$saida_png))
message("Áreas por classe gravadas em: ", file.path(getwd(), CFG$saida_csv))
