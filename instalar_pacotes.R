# Instala as dependências do pipeline (CRAN)
pacotes <- c("terra", "ncdf4", "SPEI", "ggplot2", "patchwork", "scales", "readxl", "writexl")
opcionais <- c("ragg", "sf", "ggrepel")  # ragg: PNG de melhor qualidade; sf e ggrepel: mapa da Figura 1 (artigo/study_area_map_EN.R)
faltam <- c(pacotes, opcionais)[!vapply(c(pacotes, opcionais), requireNamespace, logical(1), quietly = TRUE)]
if (length(faltam)) install.packages(faltam, repos = "https://cloud.r-project.org")
for (p in c(pacotes, opcionais)) cat(sprintf("%-10s %s\n", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NÃO INSTALADO"))
if (!nzchar(Sys.which("dot")))
  cat("\nGraphviz não encontrado: as Figuras 2 e 9 (diagramas) não serão geradas.\n",
      "No Mac: brew install graphviz   (ou instale os pacotes DiagrammeR e DiagrammeRsvg)\n", sep = "")
