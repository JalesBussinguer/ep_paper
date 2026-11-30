# Resultados da rodada de revisão (resposta ao parecer)

Planos: [plano_resposta_parecer_jales.md](plano_resposta_parecer_jales.md),
[plano_metricas_paisagem.md](plano_metricas_paisagem.md),
[decisao_gi_grid_paisagem.md](decisao_gi_grid_paisagem.md).
Todos os números abaixo estão nas tabelas de `output/revisao_parecer/` e
`output/paisagem/` (versionadas). Este documento **não interpreta**: só descreve
o que saiu. Comandos para reproduzir: seção "Rodada de revisão" do
[README](../README.md).

## Onde está cada coisa

| Pasta / arquivo | Conteúdo |
|---|---|
| `output/revisao_parecer/bloco1/` | Gi* 2020–25 e 2021–25 (`municipios_hotspots_cerrado_<período>.csv`, com `p_sim_*`, `q_fdr_*`); **`tabela_definicoes_hotspot.csv`** (tabela 1.4); `rotulos_municipais.csv` (fonte dos rótulos dos blocos 2 e 4); por período: `robustez_gi_*.csv`, `robustez_gi_centro_gravidade_km.csv` e mapas no formato da Fig. 1 |
| `output/revisao_parecer/bloco2/<definição>/` | Mesmos nomes de arquivo das saídas atuais (`comparacao_hotspot_controle*.csv`, `tipologia_*`, …) mais `revisao_*` (núcleo × nunca, gradiente, destinos) e `revisao2_*` (padronização por tamanho); `figuras/` (Figs. 5–7 com sufixo da definição); `resumo_comparacao_definicoes.csv` (todas as definições lado a lado) |
| `output/revisao_parecer/bloco3/` | `hex_gi_<grade>_<período>.csv`, `comparacao_hex_municipio.csv`, `municipios_hotspot_por_hexagono.csv`, `cobertura_filtro_bioma.csv`, `area_desmatada_municipio_albers_vs_5880.csv`, mapas |
| `output/revisao_parecer/bloco4/`, `bloco5/` | `decisoes.md` e `versoes.json` (as tabelas do bloco 4 ficam em `output/paisagem/`) |
| `output/paisagem/` | `hex_celulas_*.gpkg`, `prodes_peca_ano_*.csv`, `hex_metricas_*.csv`, `hex_grupos.csv`, `linha_base_2019.csv`, `variacao_bruta.csv`, `variacao_padronizada.csv` (+ `_familia_principal_holm.csv`), `estratos_perda.csv`, `filtros.csv`, `filtros_grade.csv`, `viabilidade_*.csv`, `figuras/` |
| `bloco*/decisoes.md`, `bloco*/versoes.json` | decisões tomadas (pedido do plano, seção 8) e versões de bibliotecas, sementes e CRS |

**Não versionados** (regeneráveis): `output/paisagem/hex_pecas_*.gpkg` (peças
hexágono ∩ município, > 100 MB; `python -m src.hex_grid`), caches de métricas,
logs e `_trajetorias_pixel.parquet` (`python -m src.run_block2`).

## Bloco 1 — Gi* municipal 2021–2025 e FDR

| Definição | 2020–25: municípios (% da área) | 2021–25: municípios (% da área) |
|---|---|---|
| União Ai ∪ Pi, sem FDR (atual) | 348 (66,9%) | 279 (72,8%) |
| União, só 95% e 99% | 295 (60,8%) | 239 (70,0%) |
| União, FDR q ≤ 0,10 (pseudo-p) | 147 (35,6%) | 147 (53,5%) |
| União, FDR q ≤ 0,05 (pseudo-p) | 69 (19,8%) | 84 (35,2%) |
| União, FDR q ≤ 0,01 | 0 | 0 |
| Núcleo robusto (8 combinações) | 101 (36,4%) | 108 (51,8%) |
| Núcleo robusto com FDR | 21 (10,4%) | 24 (16,7%) |

- Jaccard contra a definição atual (2021–25): sem FDR 0,67; FDR q ≤ 0,10 0,41; núcleo 0,30.
- O `p_sim` do esda é unilateral (`alternative='directed'`); a FDR usa `min(1, 2·p_sim)`.
- Com 999 permutações o menor p bilateral é 0,002, então q ≤ 0,01 não detecta município algum.
- FDR q ≤ 0,05 em 2020–25: 229 municípios com o p do Z (original) e 69 com o pseudo-p.
- 2021–25: 144 persistentes, 42 emergentes (só 2024–25), 9 que desaparecem.
- Centro de gravidade: 262 km (2020–22 → 2023–25) e 98 km (2021–23 → 2024–25); EPSG:5880 e Albers diferem < 1 km.

## Bloco 2 — RQ2/RQ3 com os rótulos novos

Conversão no ano da detecção, hotspot / controle (%):

| Definição | Com 2020 | Sem 2020 | V de Cramér (com / sem 2020) |
|---|---|---|---|
| Atual | 40,9 / 19,8 | 56,4 / 47,7 | 0,24 / 0,09 |
| União 2021–25 | 45,4 / 19,2 | 58,2 / 45,0 | 0,31 / 0,13 |
| FDR q ≤ 0,10 | 48,8 / 24,4 | 59,7 / 48,7 | 0,29 / 0,14 |
| Núcleo 2021–25 | 50,8 / 18,4 | 60,1 / 47,2 | 0,38 / 0,14 |

- Testes: 2.000 permutações (p mínimo 0,0005 em todas as definições) e 500 réplicas de bootstrap por município.
- "Já antrópico antes do evento" (atual): 31,4% × 53,1% com 2020; 20,6% × 28,6% sem 2020.
- Padronização por tamanho do fragmento (atual), diferença bruta → padronizada:
  conversão no ano da detecção +21,1 → +5,5 pp (IC 2,4–9,6) com 2020 e +8,7 → +1,6 pp (IC −4,6 a +8,2; p = 0,40) sem 2020;
  "já antrópico" −21,7 → −11,4 pp (IC −14,5 a −7,9) com 2020 e −7,9 → −6,4 pp (IC −11,7 a −1,3) sem 2020.
- Núcleo × nunca (conversão no ano da detecção): 49,8% × 18,6% com 2020; 59,8% × 50,6% sem 2020.
- Destino (Coleção 4, atual): mosaico 73,7% (hotspot) × 55,3% (controle). Destino em 2025 padronizado por tamanho: pastagem −13,6 pp, mosaico +12,9 pp.
- A regra das análises `revision_analyses` e `size_destination_analyses` foi recriada a partir de `docs/` e dos CSVs existentes (os módulos originais não estavam no repositório); conferir.
- Com a definição atual, as saídas reproduzem `output/refinamento/` byte a byte.

## Bloco 3 — Gi* em hexágonos (MAUP)

- Grade: 18.721 hexágonos de 100 km² e 2.838 de 625 km² após o filtro de bioma (≥ 90%); o filtro preserva 96,3% e 92,9% da área desmatada 2020–25. Área igual conferida contra a área elipsoidal (100,00001 km²). A string da Albers é a atribuída ao IBGE e **não foi conferida** com a definição oficial.
- Jaccard entre municípios "hotspot por hexágono" (≥ 50% da área desmatada em hexágonos hotspot) e o Gi* municipal (2021–25, união, mesma regra):

| Regra | 100 km² | 625 km² |
|---|---|---|
| Sem FDR | 0,44 | 0,47 |
| FDR q ≤ 0,10 | 0,12 | 0,31 |
| FDR q ≤ 0,05 | 0,02 | 0,08 |

- 100 km², 2021–25, sem FDR: 2.427 hexágonos hotspot concentram 52,6% da área desmatada (municípios hotspot: 72,8%); 129 municípios hotspot por hexágono contra 279 no Gi* municipal.
- Área desmatada em Albers × EPSG:5880 (2020–25): mediana 0,57% por município; total −0,8%.

## Bloco 4 — Métricas de paisagem (10 m, vizinhança 8, hotspot × controle)

- 18.699 células de 100 km² após os filtros (6.193 em 268 municípios hotspot; 12.506 em 880 controles). 287 municípios (100 km²) e 645 (625 km²) não são município principal de nenhum hexágono e saem da análise.
- Linha de base 2019, hotspot − controle (100 km²): PLAND +28,3 pp (24,7 a 31,5); LPI +33,3 pp (29,5 a 37,2); ED −10,7 m/ha (−14,0 a −7,1). Em 625 km², praticamente igual.
- Variação bruta 2019→2025, hotspot − controle (100 km²): ΔPLAND −5,1 pp; ΔLPI −5,5 pp; ΔED +2,0 m/ha (todos p < 0,001).
- Variação padronizada pela perda de vegetação (6 estratos), família principal com Holm:

| Hexágono | Métrica | Diferença (IC 95%) | p de Holm |
|---|---|---|---|
| 100 km² | ΔLPI | −0,47 pp (−0,72 a −0,19) | 0,026 |
| 100 km² | ΔED | +1,37 m/ha (0,81 a 1,90) | 0,002 |
| 625 km² | ΔLPI | +0,45 pp (−0,08 a +1,00) | 0,0625 |
| 625 km² | ΔED | +1,14 m/ha (0,39 a 1,83) | 0,002 |

- Sensibilidades e rótulos alternativos (sem correção de multiplicidade): ΔED entre +1,0 e +1,5 em todas; ΔLPI entre −1,1 e +0,5 conforme variante e tamanho.
- Viabilidade a 10 m: 0,37 s por hexágono (1 processo); execução com 12 processos em ~17 min (100 km²) e ~16 min (625 km²). Métricas conferidas contra pylandstats 3.1.0 (iguais sem NoData).

## Bloco 5 — Destinos com a Coleção 11

**Sem resultados C4 × C11**: os GeoTIFFs ainda não foram exportados/baixados.
O asset confirmado pelo toolkit oficial é
`projects/mapbiomas-public/assets/brazil/lulc/collection11/mapbiomas_brazil_collection11_coverage_v3`
(Coleção 11.0, v3; publicação em 12/08/2026). O toolkit exporta um GeoTIFF por
ano e usa a convenção `mapbiomas_brazil-collection_11_0-coverage-cerrado-{year}.tif`.
O CRS e a resolução efetiva permanecem pendentes da inspeção dos seis arquivos.
O código (`src/collection11_destinations.py`) foi validado com rasters sintéticos
de grades desalinhadas e tabelas com dados fictícios. Códigos da legenda lidos do
PDF oficial (soja 39, outras temporárias 41, mosaico 21, pastagem 15, perenes
36/46/47/35/48).

## Orçamento PSA — fonte e status

A página oficial de estatísticas lista a tabela C11 por bioma, estado e
município. A planilha indicada é `MAPBIOMAS_BRAZIL-COL.11-BIOME_STATE_MUNICIPALITY.xlsx`,
v1, aba `COVERAGE_11`, com as colunas requeridas `biome`, `geocode`, `class` e
`y2025`. O orçamento não foi recalculado: `src/pes_budget_hotspots.py` e a regra
de elegibilidade/taxas do PSA não estão disponíveis no repositório, portanto
nenhum valor ou critério foi presumido.

## Pendências

- Bloco 5 (exportar/baixar os rasters C11 e executar cruzamento), bloco 6 (validação visual) e os textos do artigo.
- Orçamento PSA: obter a regra/taxas e o script de cálculo antes de estimar valores.
- Conferir a definição oficial da Albers e as regras recriadas dos módulos do bloco 2.
- Decidir a definição principal de hotspot e o número de permutações para a FDR.
