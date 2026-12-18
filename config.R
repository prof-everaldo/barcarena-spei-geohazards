###############################################################################
# config.R — Parâmetros do pipeline (edite aqui antes de rodar)
#
# Todos os caminhos podem ser absolutos ou relativos à raiz do repositório.
# Qualquer caminho também pode ser definido por variável de ambiente
# (indicada entre parênteses), o que permite rodar o pipeline sem editar
# este arquivo:  BSA_PR=/caminho/pr.nc Rscript run_pipeline.R
###############################################################################

CFG <- list(

  # --------------------------------------------------------------------------
  # Entradas
  # --------------------------------------------------------------------------
  # BR-DWGD mensal (Xavier et al., 2022), versão 3.2.4, 0,1° (ver dados/README.md)
  arq_pr   = Sys.getenv("BSA_PR",   "/Users/eve/DADOS/BR-DWGD_monthly/pr_1961_2025_BR-DWGD_monthly_v_3.2.4.nc"),
  arq_eto  = Sys.getenv("BSA_ETO",  "/Users/eve/DADOS/BR-DWGD_monthly/ETo_1961_2025_BR-DWGD_monthly_v_3.2.4.nc"),
  # Tmax e Tmin são opcionais (apenas recortados e gravados; deixe "" para pular)
  arq_tmax = Sys.getenv("BSA_TMAX", "/Users/eve/DADOS/BR-DWGD_monthly/Tmax_1961_2025_BR-DWGD_monthly_v_3.2.4.nc"),
  arq_tmin = Sys.getenv("BSA_TMIN", "/Users/eve/DADOS/BR-DWGD_monthly/Tmin_1961_2025_BR-DWGD_monthly_v_3.2.4.nc"),

  # Malha municipal do IBGE 2022 do Pará (shapefile)
  arq_shp  = Sys.getenv("BSA_SHP",  "/Users/eve/dat-grads/ibge_2022/PA_Municipios_2022/PA_Municipios_2022.shp"),
  cod_mun  = "1501303",                 # Barcarena (campo CD_MUN)

  # Estação pluviométrica usada apenas na avaliação da precipitação (módulo 06).
  # Deixe arq = "" para pular a validação.
  estacao = list(
    nome    = "Vila do Conde",
    lat     = -1.5656,
    lon     = -48.7669,
    arq     = Sys.getenv("BSA_ESTACAO", "/Users/eve/papers2/victor-grd/R1/prec_mensal_estacao.xlsx"),
    formato = "auto",                   # "auto" | "hidroweb" | "longo" | "largo"
    aba     = 1,
    cod_ausente = c(-999, -9999, -99.9, -1),
    B_perm  = 5000                      # permutações dos testes de homogeneidade
  ),

  # Índices climáticos mensais (módulo 03). Planilha com uma coluna de data
  # (ex.: "jan/85") e uma coluna por índice; os nomes são lidos do cabeçalho.
  # Usada na dissertação: MEIv2, RONI, Nino4, Nino12, TNA, TSA e Grad (TNA - TSA).
  arq_indices = Sys.getenv("BSA_INDICES", "/Users/eve/papers2/victor-grd/R1/indices.xlsx"),
  indice_enso      = "RONI",            # define as fases do ENSO
  limiar_enso      = 0.5,               # El Niño >= +0,5; La Niña <= -0,5
  indice_gradiente = "Grad",            # gradiente meridional do Atlântico (TNA - TSA)
  limiar_grad_dp   = 0.5,               # fases do gradiente: |anomalia padronizada| >= 0,5
  indices_trimestrais = c("RONI", "ONI"),  # já são médias de 3 meses (não suavizar de novo)
  # Alternativa sem planilha: ONI e TNA do NOAA PSL (requer internet)
  usar_indices = TRUE,
  fonte_oni = Sys.getenv("BSA_ONI", "https://psl.noaa.gov/data/correlation/oni.data"),
  fonte_tna = Sys.getenv("BSA_TNA", "https://psl.noaa.gov/data/correlation/tna.data"),

  # --------------------------------------------------------------------------
  # Saída
  # --------------------------------------------------------------------------
  dir_saida = Sys.getenv("BSA_SAIDA", "saidas"),
  dpi       = 300,

  # --------------------------------------------------------------------------
  # Domínio, período e máscara
  # --------------------------------------------------------------------------
  lon_min = -48.9, lon_max = -48.4,
  lat_min = -1.7,  lat_max = -1.3,
  ano_ini = 1985,  ano_fim = 2025,      # período de análise e de calibração do SPEI
  P1 = c(1985, 2004),                   # subperíodos para comparação
  P2 = c(2005, 2025),                   # P2 = clima recente (usado no calendário)
  frac_min      = 0.5,                  # fração mínima de terra para manter a célula
  so_continente = TRUE,                 # descarta ilhas (mantém o maior polígono)
  pix_excluir   = integer(0),           # IDs de células a excluir manualmente

  # --------------------------------------------------------------------------
  # Ameaças e estatística
  # --------------------------------------------------------------------------
  escalas   = c(1, 3),                  # SPEI-1 e SPEI-3
  lim_umido = 1.0,                      # ameaça úmida: SPEI-1 >= +1
  lim_seco  = -1.0,                     # ameaça seca:  SPEI-3 <= -1
  niveis_z  = c(1.0, 1.5, 2.0),         # moderado, severo, extremo (McKee et al., 1993)
  B_boot    = 5000,                     # reamostragens bootstrap (IC 95%)
  N_perm    = 9999,                     # permutações (contagens anuais)
  N_mc      = as.integer(Sys.getenv("BSA_NMC", "10000")),                     # permutações Monte Carlo (significância de campo)
  alfa      = 0.05,
  alfa_fdr_campo = 0.10,                # alfa_FDR = 2 x alfa_global (Wilks, 2016)
  q_fdr     = 0.10,                     # limiar FDR para tendências no calendário
  semente   = 2025,
  meses_chuvosos = c(12, 1:5),          # dez-mai
  meses_secos    = 6:11,                # jun-nov
  # --------------------------------------------------------------------------
  # Calendário condicional sazonal (módulo 09) — regra do artigo
  # --------------------------------------------------------------------------
  leads_cond  = c(0L, 3L),              # antecedência da fase (meses): 0 = mesmo mês; 3 = fase observada 3 meses antes
  razao_ativa = 1.5,                    # sobe 1 classe se fase/climatologia >= 1,5; desce se <= 1/1,5 (0,67)
  p_cond      = 0.05,                   # e o teste exato de Fisher (fase x ocorrência) tiver p < 0,05

  # --------------------------------------------------------------------------
  # Artigo GeoHazards (módulos 10 e 11)
  # --------------------------------------------------------------------------
  dpi_artigo  = 300,                    # resolução das figuras do artigo (PNG)
  larg_artigo = 7.0,                    # largura das figuras do artigo (polegadas; página MDPI = 7,2)
  # Fonte dos diagramas (Figuras 2 e 9, Graphviz). No macOS, "Avenir Next Condensed" existe por padrão.
  fonte_diagramas = Sys.getenv("BSA_FONTE_DIAG", if (Sys.info()[["sysname"]] == "Darwin") "Avenir Next Condensed" else "DejaVu Sans Condensed")
)

