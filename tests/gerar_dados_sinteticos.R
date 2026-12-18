###############################################################################
# tests/gerar_dados_sinteticos.R — Gera um conjunto de dados SINTÉTICOS com a
# mesma estrutura das entradas reais, para testar a instalação e o pipeline
# sem baixar a BR-DWGD. Os resultados obtidos com estes dados não têm
# significado físico.
#
# Uso: ver tests/rodar_teste.R, que gera os dados e roda o pipeline completo.
###############################################################################

suppressPackageStartupMessages({ library(terra); library(ncdf4); library(writexl) })
set.seed(42)
dd <- "tests/dados_sinteticos"; dir.create(dd, recursive = TRUE, showWarnings = FALSE)

# grade 0,1° (centros de célula) cobrindo o domínio com folga
lons <- seq(-49.15, -48.15, by = 0.1); lats <- seq(-1.95, -1.05, by = 0.1)
datas <- seq(as.Date("1961-01-01"), as.Date("2025-12-01"), by = "month")
nt <- length(datas); mes <- as.integer(format(datas, "%m")); ano <- as.integer(format(datas, "%Y"))

# precipitação: ciclo sazonal amazônico oriental + ENSO sintético + ruído gama
clim_pr  <- c(330, 365, 430, 410, 320, 200, 155, 120, 100, 92, 110, 210)
clim_eto <- c(108, 93, 100, 98, 108, 113, 125, 140, 143, 147, 134, 123)
enso <- as.numeric(arima.sim(list(ar = 0.93), nt)) * 0.35
tend <- (ano - 1985) * 0.004 * (mes %in% 4:7)              # leve umedecimento abr-jul
pr_reg  <- clim_pr[mes] * exp(-0.25 * enso + tend) * rgamma(nt, 12, 12)
eto_reg <- clim_eto[mes] * (1 + 0.04 * enso) * rnorm(nt, 1, 0.04)

mk_arr <- function(reg, ruido) {
  a <- array(NA_real_, c(length(lons), length(lats), nt))
  for (i in seq_along(lons)) for (j in seq_along(lats))
    a[i, j, ] <- reg * (1 + 0.03 * (lons[i] + 48.6) - 0.02 * (lats[j] + 1.5)) * rnorm(nt, 1, ruido)
  pmax(a, 0)
}
grava <- function(arr, var, unid, arq) {
  d1 <- ncdim_def("lon", "degrees_east", lons); d2 <- ncdim_def("lat", "degrees_north", lats)
  d3 <- ncdim_def("time", "days since 1961-01-01", as.numeric(datas - as.Date("1961-01-01")), calendar = "standard")
  v <- ncvar_def(var, unid, list(d1, d2, d3), -9999, prec = "float")
  nc <- nc_create(arq, v); ncvar_put(nc, v, arr); nc_close(nc)
}
grava(mk_arr(pr_reg, 0.08), "pr", "mm", file.path(dd, "pr_sint.nc"))
grava(mk_arr(eto_reg, 0.02), "ETo", "mm", file.path(dd, "ETo_sint.nc"))

# "municípios": Barcarena (continente + uma ilha) e um vizinho
cont <- vect("POLYGON ((-48.82 -1.42, -48.52 -1.38, -48.48 -1.66, -48.62 -1.72, -48.80 -1.65, -48.82 -1.42))", crs = "EPSG:4674")
ilha <- vect("POLYGON ((-48.86 -1.30, -48.80 -1.30, -48.80 -1.36, -48.86 -1.36, -48.86 -1.30))", crs = "EPSG:4674")
viz  <- vect("POLYGON ((-48.50 -1.30, -48.20 -1.30, -48.20 -1.60, -48.50 -1.60, -48.50 -1.30))", crs = "EPSG:4674")
barc <- aggregate(rbind(cont, ilha)); barc$CD_MUN <- "1501303"; barc$NM_MUN <- "Barcarena"
viz$CD_MUN <- "1500000"; viz$NM_MUN <- "Vizinho"
writeVector(rbind(barc, viz), file.path(dd, "municipios_sint.shp"), overwrite = TRUE)

# estação: chuva da célula mais próxima com viés e quebra após 2007
i <- which.min(abs(lons + 48.7669)); j <- which.min(abs(lats + 1.5656))
est <- pr_reg * ifelse(ano <= 2007, 0.68, 0.93) * rgamma(nt, 6, 6)
sel <- ano >= 1985
write_xlsx(data.frame(date = datas[sel], VilaConde = round(est[sel], 1)), file.path(dd, "estacao_sint.xlsx"))
# índices oceânicos no formato tabular do NOAA PSL (ano + 12 meses)
grava_psl <- function(v, arq) {
  m <- matrix(round(v, 2), ncol = 12, byrow = TRUE)
  linhas <- c("1961 2025", sprintf("%d %s", 1961:2025, apply(m, 1, paste, collapse = " ")), "-99.99", "indice sintetico")
  writeLines(linhas, arq)
}
grava_psl(enso * 2.5, file.path(dd, "oni_sint.data"))
grava_psl(as.numeric(arima.sim(list(ar = 0.8), nt)) * 0.3, file.path(dd, "tna_sint.data"))
# planilha de índices no formato da dissertação (data "jan/85" + índices)
s85 <- ano >= 1985
mm <- c("jan","fev","mar","abr","mai","jun","jul","ago","set","out","nov","dez")
tna_s <- as.numeric(arima.sim(list(ar = 0.8), nt)) * 0.3; tsa_s <- as.numeric(arima.sim(list(ar = 0.8), nt)) * 0.3
write_xlsx(data.frame(Date = paste0(mm[mes], "/", substr(ano, 3, 4))[s85],
                      MEIv2 = round(enso * 2.3 + rnorm(nt, 0, 0.2), 2)[s85], RONI = round(enso * 2.5, 2)[s85],
                      Nino4 = round(enso * 1.8 + rnorm(nt, 0, 0.2), 2)[s85], Nino12 = round(enso * 2 + rnorm(nt, 0, 0.4), 2)[s85],
                      TNA = round(tna_s, 2)[s85], TSA = round(tsa_s, 2)[s85], Grad = round(tna_s - tsa_s, 2)[s85]),
           file.path(dd, "indices_sint.xlsx"))
cat("Dados sintéticos gravados em", dd, "\n")
