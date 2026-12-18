# barcarena-spei-geohazards

**From drought and excess-water indices to a preventive calendar: ENSO-conditioned hydroclimatic hazards for an industrial hub in the eastern Amazon — pipeline em R do artigo (GeoHazards)**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX) <!-- substituir após o depósito no Zenodo -->

Esta é a versão do pipeline que acompanha o artigo. Ela vai dos dados ao **calendário preventivo** (climatológico e condicionado ao ENSO). A aplicação a sistemas industriais específicos fica fora do pipeline, porque depende do tipo de polo industrial.

A partir da base em grade BR-DWGD (1985–2025), o pipeline:

- define a **ameaça úmida** (SPEI-1 ≥ +1) e a **ameaça seca** (SPEI-3 ≤ −1) e as converte em **limiares físicos** mensais (mm);
- calcula probabilidade mensal (IC bootstrap; 1985–2004 × 2005–2025), eventos (teoria de sequências), tendências (Mann–Kendall com Hamed–Rao, Sen, Pettitt) e **significância de campo** (Walker, FDR de Wilks, Monte Carlo);
- relaciona as ameaças ao ENSO e ao gradiente do Atlântico tropical (Spearman com FDR; probabilidade condicional com teste de Fisher);
- monta o **calendário climatológico** e o **calendário condicionado** (regra sazonal: ±1 classe se razão fase/climatologia ≥ 1,5 ou ≤ 0,67 e p < 0,05; fase do mesmo mês e de 3 meses antes);
- gera as **figuras e tabelas do artigo em inglês** e o **`relatorio_artigo.txt`**, que confere cada número do manuscrito.

## Estrutura

```
barcarena-spei-geohazards/
├── run_pipeline.R                 # ponto de entrada (módulos 01–06 e 08–11)
├── config.R                       # caminhos e parâmetros (editar aqui)
├── instalar_pacotes.R             # instala as dependências
├── R/
│   ├── 00_utils.R                 # funções comuns e estatísticas
│   ├── 01_dados_spei.R            # [M01] recorte, máscara, balanço hídrico, SPEI
│   ├── 02_ameacas.R               # [M02] ameaças, limiares, probabilidade, tendências, eventos
│   ├── 03_moduladores.R           # [M03] ENSO e Atlântico: correlações e probabilidade condicional
│   ├── 04_espacial_campo.R        # [M04] células e significância de campo
│   ├── 05_calendario.R            # [M05] calendário climatológico
│   ├── 06_validacao_estacao.R     # [M06] validação com a estação
│   ├── 08_relatorio.R             # [M08] relatório de resultados (português)
│   ├── 09_calendario_condicional.R# [M09] calendário condicionado ao ENSO (leads 0 e 3)
│   ├── 10_figuras_tabelas_artigo.R# figuras 2–9 e S1, tabelas 1–5 e S1–S5 (inglês)
│   ├── 11_relatorio_artigo.R      # relatorio_artigo.txt e checagem_manuscrito.csv
│   └── extras/09b_calendario_condicional_janelas.R  # variante por janelas móveis (não usada no artigo)
├── artigo/
│   ├── fig2_workflow.dot          # diagrama da Figura 2 (Graphviz)
│   ├── fig9_storylines.dot        # diagrama da Figura 9 (Graphviz)
│   └── study_area_map_EN.R        # mapa da Figura 1 (roda à parte, com os shapefiles)
├── dados/README.md                # como obter as entradas
└── tests/                         # teste de ponta a ponta com dados sintéticos
```

## Requisitos (Mac)

1. R ≥ 4.2 (https://cran.r-project.org) e, de preferência, o RStudio.
2. Pacotes: no Terminal, na pasta do repositório, `Rscript instalar_pacotes.R`.
3. Graphviz, para as Figuras 2 e 9: `brew install graphviz` (Homebrew). Sem ele, o módulo 10 avisa e pula só esses dois diagramas.

## Uso

1. Coloque os dados de entrada como em [`dados/README.md`](dados/README.md) (os mesmos da dissertação) ou ajuste os caminhos em `config.R`.
2. Na pasta do repositório:

```bash
Rscript run_pipeline.R            # tudo (01–06, 08–11); Monte Carlo com N_mc = 10000 leva alguns minutos
Rscript run_pipeline.R 9 10 11    # só calendário condicionado, figuras/tabelas e relatório (depois de rodar tudo uma vez)
```

3. Figura 1 (mapa): abra `artigo/study_area_map_EN.R`, ajuste os caminhos dos shapefiles no início do script e rode.
4. Teste sem dados reais: `Rscript tests/rodar_teste.R`.

## Saídas do artigo (`saidas/artigo/`)

| Arquivo | Conteúdo |
|---|---|
| `figuras/Figure2_workflow.png` … `Figure9_storylines.png`, `FigureS1_validation.png` | Figuras do manuscrito (PNG, 600 dpi, 7 pol. de largura) |
| `tabelas/Table1_…csv` … `Table5_…csv` | Tabelas 1–5 do manuscrito (inglês) |
| `tabelas/TableS1_…` … `TableS5_…` | Material suplementar: eventos úmidos e secos, tendências e significância de campo, robustez espacial, regra condicional com lead 3 |
| `relatorio_artigo.txt` | Conferência item a item: valor do texto × valor do pipeline (OK / VERIFICAR), tabelas completas e sessão do R |
| `checagem_manuscrito.csv` | A mesma conferência em planilha |

As saídas da dissertação (tabelas e figuras em português, `relatorios/relatorio_resultados.md`) continuam em `saidas/tabelas`, `saidas/figuras` e `saidas/relatorios`.

## Reprodutibilidade

- Semente fixa (`CFG$semente`). Bootstrap e Monte Carlo podem variar na terceira casa decimal se `B_boot`, `N_mc` ou a semente mudarem; o relatório usa `N_mc = 10000`, como no artigo.
- O módulo 11 confere também que o módulo 09 (lead 0) reproduz exatamente a Tabela 10 do módulo 03.

## Como citar

Use [`CITATION.cff`](CITATION.cff) ou o DOI do Zenodo. Cite também a base de dados: Xavier, A. C., Scanlon, B. R., King, C. W., & Alves, A. I. (2022). New improved Brazilian daily weather gridded data (1961–2020). *International Journal of Climatology*, 42, 8390–8404. https://doi.org/10.1002/joc.7731

## Licença

Código sob a licença MIT (ver [`LICENSE`](LICENSE)). Os dados de entrada têm licenças próprias, indicadas em `dados/README.md`.
