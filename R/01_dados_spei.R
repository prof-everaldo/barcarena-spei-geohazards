###############################################################################
# 01_dados_spei.R — Recorte da BR-DWGD, máscara continental, balanço hídrico
#                   e SPEI-1 / SPEI-3 por célula e para a série regional
#
# SPEI (Vicente-Serrano et al., 2010): D = P - ETo acumulado em 1 e 3 meses,
# ajustado à distribuição log-logística (ub-PWM; Beguería et al., 2014),
# separadamente para cada mês do calendário. Calibração: todo o período de
# análise (CFG$ano_ini a CFG$ano_fim). O cálculo começa um ano antes para
# que o SPEI-3 de janeiro e fevereiro do primeiro ano não fique vazio.
# A série regional é o SPEI do D médio da área (não a média dos SPEI).
###############################################################################

suppressPackageStartupMessages(library(SPEI))
logm("\n=== MÓDULO 01 — Dados e SPEI | ", format(Sys.time()), " ===")
logm("terra ", as.character(packageVersion("terra")), " | ncdf4 ", as.character(packageVersion("ncdf4")),
     " | SPEI ", as.character(packageVersion("SPEI")))

ref <- list(ini = c(CFG$ano_ini, 1), fim = c(CFG$ano_fim, 12))

# --- funções do módulo -------------------------------------------------------
ler_recortar <- function(arq, rotulo) {
  if (!file.exists(arq)) stop("Arquivo não encontrado: ", arq)
  r <- rast(arq)
  logm("[", rotulo, "] ", basename(arq), " | variável: ", paste(unique(varnames(r)), collapse = ", "),
       " | camadas: ", nlyr(r))
  tt <- time(r)
  if (is.null(tt) || all(is.na(tt))) {
    a0 <- as.integer(regmatches(basename(arq), regexpr("[12][0-9]{3}", basename(arq))))
    tt <- seq(as.Date(sprintf("%d-01-01", a0)), by = "month", length.out = nlyr(r))
    logm("  AVISO: eixo de tempo ausente; datas reconstruídas a partir de ", a0)
  }
  tt <- as.Date(format(as.Date(tt), "%Y-%m-01"))
  if (any(duplicated(tt))) stop("Datas mensais duplicadas em ", arq)
  time(r) <- tt
  rc <- crop(r, ext(CFG$lon_min, CFG$lon_max, CFG$lat_min, CFG$lat_max), snap = "out")
  if (crs(rc) == "") crs(rc) <- "EPSG:4326"
  logm("  recorte: ", nrow(rc), " x ", ncol(rc), " = ", ncell(rc), " células | ",
       format(min(tt), "%Y-%m"), " a ", format(max(tt), "%Y-%m"))
  rc
}

sel_anos <- function(r, a, b) {
  anos <- as.integer(format(time(r), "%Y"))
  r[[which(anos >= a & anos <= b)]]
}

# Médias mensais muito baixas indicam mm/dia: converte para mm/mês
garantir_mm_mes <- function(r, rotulo, limiar) {
  media <- global(mean(r, na.rm = TRUE), "mean", na.rm = TRUE)[1, 1]
  if (media < limiar) {
    dias <- as.integer(format(as.Date(format(time(r) + 32, "%Y-%m-01")) - 1, "%d"))
    r <- r * dias
    logm("  ", rotulo, ": média ", round(media, 2), " -> convertido de mm/dia para mm/mês")
  } else logm("  ", rotulo, ": média mensal ", round(media, 1), " (mm/mês)")
  r
}

para_array_nc <- function(r) {
  a <- as.array(r)
  a <- a[nrow(r):1, , , drop = FALSE]
  aperm(a, c(2, 1, 3))
}

escrever_nc <- function(lista, arq, info_vars, titulo, extra = list()) {
  r0 <- lista[[1]]
  lons <- xFromCol(r0, 1:ncol(r0)); lats <- rev(yFromRow(r0, 1:nrow(r0)))
  dts <- time(r0); t0 <- as.Date(sprintf("%d-01-01", as.integer(format(min(dts), "%Y"))))
  d_lon <- ncdim_def("lon", "degrees_east", lons, longname = "longitude")
  d_lat <- ncdim_def("lat", "degrees_north", lats, longname = "latitude")
  d_tim <- ncdim_def("time", paste0("days since ", t0, " 00:00:00"), as.numeric(dts - t0),
                     unlim = TRUE, calendar = "standard", longname = "time")
  vdefs <- lapply(names(lista), function(v)
    ncvar_def(v, info_vars[[v]]$unidade, list(d_lon, d_lat, d_tim), missval = -9999,
              longname = info_vars[[v]]$nome, prec = "float", compression = 4))
  if (file.exists(arq)) file.remove(arq)
  nc <- nc_create(arq, vdefs, force_v4 = TRUE)
  for (i in seq_along(lista)) {
    v <- names(lista)[i]
    ncvar_put(nc, vdefs[[i]], para_array_nc(lista[[v]]))
    if (!is.null(info_vars[[v]]$std)) ncatt_put(nc, v, "standard_name", info_vars[[v]]$std)
    if (!is.null(info_vars[[v]]$obs)) ncatt_put(nc, v, "comment", info_vars[[v]]$obs)
  }
  ncatt_put(nc, "lon", "axis", "X"); ncatt_put(nc, "lat", "axis", "Y"); ncatt_put(nc, "time", "axis", "T")
  ncatt_put(nc, 0, "Conventions", "CF-1.8")
  ncatt_put(nc, 0, "title", titulo)
  ncatt_put(nc, 0, "source", "BR-DWGD monthly (Xavier et al., 2022)")
  ncatt_put(nc, 0, "history", paste(format(Sys.time()), "- barcarena-spei-ameacas, módulo 01"))
  for (k in names(extra)) ncatt_put(nc, 0, k, extra[[k]])
  nc_close(nc)
  logm("  gravado: ", arq)
}

calc_spei <- function(D, data_ini, escala) {
  if (all(is.na(D))) return(rep(NA_real_, length(D)))
  y <- ts(D, start = c(as.integer(format(data_ini, "%Y")), as.integer(format(data_ini, "%m"))), frequency = 12)
  args <- list(data = y, scale = escala, distribution = "log-Logistic", fit = "ub-pwm",
               ref.start = ref$ini, ref.end = ref$fim, na.rm = TRUE)
  if ("verbose" %in% names(formals(SPEI::spei))) args$verbose <- FALSE
  out <- as.numeric(suppressWarnings(do.call(SPEI::spei, args))$fitted)
  out[!is.finite(out)] <- NA_real_
  out
}

# --- 1. leitura e recorte ----------------------------------------------------
pr_all  <- ler_recortar(CFG$arq_pr,  "pr")
eto_all <- ler_recortar(CFG$arq_eto, "ETo")
if (!isTRUE(all.equal(as.vector(ext(pr_all)), as.vector(ext(eto_all)))) || !identical(time(pr_all), time(eto_all)))
  stop("pr e ETo não têm a mesma grade ou o mesmo eixo de tempo.")
ano_calc <- CFG$ano_ini - 1
pr  <- sel_anos(pr_all,  ano_calc, CFG$ano_fim)
eto <- sel_anos(eto_all, ano_calc, CFG$ano_fim)
n_esp <- (CFG$ano_fim - ano_calc + 1) * 12
if (nlyr(pr) != n_esp) stop("Esperados ", n_esp, " meses e encontrados ", nlyr(pr))
pr  <- garantir_mm_mes(pr,  "pr",  30)
eto <- garantir_mm_mes(eto, "ETo", 15)

# --- 2. máscara continental --------------------------------------------------
id_pix <- rast(pr[[1]]); values(id_pix) <- 1:ncell(id_pix); names(id_pix) <- "id"
poli <- ler_poligono(crs(pr))
frac <- rasterize(poli, id_pix, cover = TRUE, background = 0); names(frac) <- "frac_terra"
mascara <- !is.na(pr[[1]]) & (frac >= CFG$frac_min)
if (length(CFG$pix_excluir)) mascara[CFG$pix_excluir] <- FALSE
mascara <- classify(mascara, cbind(0, NA))
val <- which(!is.na(values(mascara)))
logm("[Máscara] fração mínima de terra ", CFG$frac_min, " | células válidas: ", length(val),
     " de ", ncell(mascara), " (IDs ", paste(val, collapse = ", "), ")")
if (!length(val)) stop("Nenhuma célula restou após a máscara.")
pr_sem_mascara <- pr
pr  <- mask(pr,  mascara)
eto <- mask(eto, mascara)
writeRaster(c(id_pix, frac, setNames(!is.na(mascara), "mascara")), ARQ$mascara, overwrite = TRUE)

png(file.path(DIR$dados, "mapa_celulas_Barcarena.png"), width = 1600, height = 1300, res = 200)
pr_anual <- sum(sel_anos(pr_sem_mascara, CFG$ano_ini, CFG$ano_fim)) / (CFG$ano_fim - CFG$ano_ini + 1)
plot(pr_anual, col = hcl.colors(20, "YlGnBu"), mar = c(4, 3, 4, 5), cex.main = 0.85,
     main = sprintf("BR-DWGD: chuva média anual %d-%d (mm) e ID das células\npreto = mantida | vermelho = mascarada | (%% de terra)",
                    CFG$ano_ini, CFG$ano_fim))
lines(crop(poli, ext(pr_anual)), col = "grey20", lwd = 1.5)
ids <- values(id_pix)[, 1]; ok <- !is.na(values(mascara)[, 1])
text(xyFromCell(id_pix, ids), labels = sprintf("%d\n(%.0f%%)", ids, 100 * values(frac)[, 1]),
     cex = 0.6, col = ifelse(ok, "black", "red"), font = ifelse(ok, 2, 1))
points(CFG$estacao$lon, CFG$estacao$lat, pch = 17, col = "red")
invisible(dev.off())

# --- 3. balanço hídrico e SPEI por célula ------------------------------------
D <- pr - eto; time(D) <- time(pr)
D3 <- rast(D)
values(D3) <- t(apply(values(D), 1, function(x) as.numeric(stats::filter(x, rep(1, 3), sides = 1))))
time(D3) <- time(D)
data_ini <- min(time(D))
mD <- values(D)
spei_r <- list()
for (k in CFG$escalas) {
  logm("[SPEI-", k, "] log-logística (ub-PWM), calibração ", CFG$ano_ini, "-", CFG$ano_fim)
  m <- t(apply(mD, 1, calc_spei, data_ini = data_ini, escala = k))
  if (ncol(m) != ncol(mD)) m <- t(m)
  rk <- rast(D); values(rk) <- m; time(rk) <- time(D)
  spei_r[[paste0("spei", k)]] <- rk
}
pr_f  <- sel_anos(pr,  CFG$ano_ini, CFG$ano_fim); eto_f <- sel_anos(eto, CFG$ano_ini, CFG$ano_fim)
D_f   <- sel_anos(D,   CFG$ano_ini, CFG$ano_fim); D3_f  <- sel_anos(D3,  CFG$ano_ini, CFG$ano_fim)
spei_f <- lapply(spei_r, sel_anos, a = CFG$ano_ini, b = CFG$ano_fim)
for (k in names(spei_f)) {
  v <- values(spei_f[[k]])[val, , drop = FALSE]
  logm(sprintf("  %s: NA = %d | média = %.3f | dp = %.3f | mín = %.2f | máx = %.2f",
               toupper(k), sum(is.na(v)), mean(v, na.rm = TRUE), sd(v, na.rm = TRUE),
               min(v, na.rm = TRUE), max(v, na.rm = TRUE)))
}

info <- list(
  pr  = list(nome = "Precipitação mensal", unidade = "mm month-1", std = "lwe_thickness_of_precipitation_amount"),
  ETo = list(nome = "Evapotranspiração de referência mensal (FAO-56 Penman-Monteith)", unidade = "mm month-1"),
  D   = list(nome = "Balanço hídrico climático (pr - ETo)", unidade = "mm month-1"),
  D3  = list(nome = "Balanço hídrico climático acumulado em 3 meses", unidade = "mm"),
  spei1 = list(nome = sprintf("SPEI-1 (calibração %d-%d)", CFG$ano_ini, CFG$ano_fim), unidade = "1",
               obs = "log-logistic, ub-pwm; pacote SPEI (Beguería & Vicente-Serrano)"),
  spei3 = list(nome = sprintf("SPEI-3 (calibração %d-%d)", CFG$ano_ini, CFG$ano_fim), unidade = "1",
               obs = "log-logistic, ub-pwm; pacote SPEI (Beguería & Vicente-Serrano)"),
  Tmax = list(nome = "Temperatura máxima do ar (média mensal)", unidade = "degC", std = "air_temperature"),
  Tmin = list(nome = "Temperatura mínima do ar (média mensal)", unidade = "degC", std = "air_temperature"))
escrever_nc(c(list(pr = pr_f, ETo = eto_f, D = D_f, D3 = D3_f), spei_f), ARQ$nc_spei, info,
            "BR-DWGD - Barcarena (PA): balanço hídrico, SPEI-1 e SPEI-3",
            extra = list(spei_calibration = sprintf("%d-01 a %d-12", CFG$ano_ini, CFG$ano_fim),
                         spei_distribution = "log-Logistic (ub-pwm)"))

# --- 4. série regional (SPEI do D médio da área) -----------------------------
media_area <- function(r) global(r, "mean", na.rm = TRUE)[, 1]
pr_m <- media_area(pr); eto_m <- media_area(eto); D_m <- pr_m - eto_m
area <- data.frame(data = time(pr), ano = as.integer(format(time(pr), "%Y")), mes = as.integer(format(time(pr), "%m")),
                   pr_mm = pr_m, ETo_mm = eto_m, D_mm = D_m,
                   D3_mm = as.numeric(stats::filter(D_m, rep(1, 3), sides = 1)))
for (k in CFG$escalas) area[[paste0("spei", k)]] <- calc_spei(D_m, data_ini, k)
area <- subset(area, ano >= CFG$ano_ini & ano <= CFG$ano_fim)
write.csv(area, ARQ$area, row.names = FALSE)
logm("  gravado: ", ARQ$area)

# --- 5. Tmax e Tmin (opcionais) ----------------------------------------------
for (v in c("Tmax", "Tmin")) {
  a <- CFG[[paste0("arq_", tolower(v))]]
  if (!nzchar(a) || !file.exists(a)) { logm("  ", v, ": arquivo não informado ou ausente - pulado"); next }
  rv <- mask(sel_anos(ler_recortar(a, v), CFG$ano_ini, CFG$ano_fim), mascara)
  if (global(mean(rv, na.rm = TRUE), "mean", na.rm = TRUE)[1, 1] > 200) rv <- rv - 273.15
  escrever_nc(setNames(list(rv), v), file.path(DIR$dados, sprintf("BR-DWGD_Barcarena_%s_%s.nc", v, PER)),
              info, paste("BR-DWGD - Barcarena (PA):", info[[v]]$nome))
}

# --- 6. séries por célula ----------------------------------------------------
xy <- xyFromCell(pr_f, val)
px <- do.call(rbind, lapply(seq_along(val), function(k) {
  i <- val[k]
  data.frame(id = i, lon = unname(xy[k, 1]), lat = unname(xy[k, 2]), frac_terra = round(values(frac)[i, 1], 3),
             data = time(pr_f), pr_mm = values(pr_f)[i, ], ETo_mm = values(eto_f)[i, ],
             D_mm = values(D_f)[i, ], D3_mm = values(D3_f)[i, ],
             spei1 = values(spei_f$spei1)[i, ], spei3 = values(spei_f$spei3)[i, ], row.names = NULL)
}))
write.csv(px, ARQ$pixels, row.names = FALSE)
logm("  gravado: ", ARQ$pixels)
rm(pr_all, eto_all, pr, eto, D, D3, spei_r, mD); invisible(gc())
