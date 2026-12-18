# Dados de entrada

Os dados de entrada não são redistribuídos neste repositório. Obtenha-os nas fontes oficiais e grave-os nas pastas abaixo, ou indique outros caminhos em `config.R`.

| Arquivo | Pasta sugerida | Fonte |
|---|---|---|
| `pr_1961_2025_BR-DWGD_monthly_v_3.2.4.nc`, `ETo_..._v_3.2.4.nc` (e, opcionalmente, `Tmax`, `Tmin`) | `dados/BR-DWGD/` | Brazilian Daily Weather Gridded Data (Xavier et al., 2022): https://sites.google.com/site/alexandrecandidoxavierufes/brazilian-daily-weather-gridded-data |
| `PA_Municipios_2022.shp` (com `.dbf`, `.shx`, `.prj`) | `dados/IBGE/` | IBGE, Malha Municipal 2022: https://www.ibge.gov.br/geociencias/organizacao-do-territorio/malhas-territoriais.html |
| `prec_mensal_estacao.xlsx` (colunas `date` e precipitação mensal, em mm) | `dados/estacao/` | Estação pluviométrica Vila do Conde, ANA/CPRM, via HidroWeb: https://www.snirh.gov.br/hidroweb |
| `indices.xlsx` (coluna `Date` no formato "jan/85" e uma coluna por índice: MEIv2, RONI, Nino4, Nino12, TNA, TSA, Grad) | `dados/indices/` | NOAA PSL e NOAA CPC (séries mensais dos índices). Sem a planilha, o módulo 03 baixa ONI e TNA do NOAA PSL |

## Observações

- **BR-DWGD:** o pipeline aceita precipitação e ETo em mm/mês ou mm/dia; a unidade é detectada e convertida automaticamente.
- **Estação:**
  - o leitor detecta os formatos "longo" (data e valor), "largo" (ano e 12 colunas de meses) e o padrão do HidroWeb (em que o dado consistido prevalece sobre o bruto);
  - meses preenchidos com outra estação devem ser documentados pelo usuário;
  - a estação é usada só para avaliar a precipitação da grade.
