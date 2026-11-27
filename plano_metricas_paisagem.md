# Plano de análise — métricas de paisagem (versão enxuta, hexágonos de área igual)

Para: Jales · De: Philipe · Data: 2026-11-26 (versão 3; substitui as versões
com modelo de regressão e com grid H3)
Contexto: resposta ao parecer da professora (25/11/2026, nota 6,3). O
principal ponto foi o escopo: falta ao artigo uma pergunta de ecologia da
paisagem (padrão–processo–escala). Este plano parte da sua ideia (métricas em
2019 e 2025, hotspot × não-hotspot) e acrescenta só o necessário para o
resultado não ser circular nem enviesado pelo tamanho dos municípios.
**Sem modelo de regressão:** a comparação usa padronização direta, a mesma
ferramenta do ajuste por tamanho de fragmento que já está no artigo.

Código: no `ep_paper`, módulo novo `src/landscape_metrics.py`, com caminhos e
parâmetros em `src/config.py`, como o resto do pipeline. Roda na máquina com
os rasters (`H:\mapbiomas_maps`).

Discussão que levou a esta versão: `docs/decisao_gi_grid_paisagem.md`.

---

## 0. Ideia original e o que muda

**Ideia (Jales):** t0 = 2019, t1 = 2025; mesmas métricas de paisagem nos dois
anos; Δ = t1 − t0; comparar Δ entre municípios hotspot e não-hotspot; se os
hotspots fragmentam mais, isso indica o desmatamento como driver da
fragmentação (sem causalidade) e orienta políticas.

**O que se mantém:** t0/t1, os grupos municipais do artigo e a linguagem não
causal. As métricas vêm do MapBiomas, não do PRODES, então **não herdam o
artefato da coorte 2020**.

**O que muda e por quê:**

| Problema | Por que importa | Ajuste |
|---|---|---|
| 1. Circularidade | Hotspot foi definido por ter mais área desmatada, então perde mais vegetação e quase toda métrica muda mais. "Hotspot fragmenta mais" seria quase tautológico. | Comparar a mudança de configuração **dentro de classes de mesma perda de vegetação** (padronização direta). |
| 2. Direção ambígua | Desmatar em blocos pode reduzir área sem criar fragmentos; eliminar fragmentos pequenos pode até reduzir o NP. | Poucas métricas, cada uma ligada a um processo, com direção esperada declarada antes. |
| 3. Tamanho dos municípios (extensão) | LPI, ED e m_eff dependem da extensão da paisagem. Os hotspots são ~3,4× maiores (mediana 1.481 km² contra 436 km² nos demais, área no bioma, `municipios_hotspots_cerrado.csv`), o que confunde tamanho com grupo. | Métricas em **hexágonos de área exatamente igual** (grid plano numa projeção de área igual); o rótulo continua o do município. |
| 4. Pontos de partida diferentes | Os não-hotspots incluem o sul consolidado, com pouca vegetação já em 2019. | Comparar também a estrutura de 2019 (linha de base) por grupo. |

---

## 1. Pergunta e hipótese

**Pergunta.** Para a mesma perda de vegetação nativa (2019–2025), as
paisagens dentro de municípios hotspot mudam de configuração de modo
diferente das paisagens dentro dos demais municípios?

**RH4 (rótulo provisório).** O desmatamento nos hotspots avança em blocos
contíguos. Para a mesma perda de vegetação, ele reduz mais o maior fragmento
(LPI) e aumenta menos a densidade de borda (ED) do que no restante do bioma.

**Hipóteses estatísticas (para cada métrica de configuração e tamanho de hexágono):**

- H0: a variação padronizada da métrica é igual nos dois grupos.
- H1: difere (bilateral; a direção esperada é a da RH4).
- α = 0,05. Com 2 métricas × 2 tamanhos de hexágono na análise principal, aplicar
  Bonferroni (α/4 = 0,0125) ou Holm, e declarar qual.

Interpretação: o resultado é sobre **paisagens de 100 km² dentro de
municípios hotspot**, não sobre a estrutura do município inteiro. Isso vai
explícito no texto.

---

## 2. Dados

- **MapBiomas Coleção 4 (10 m)**, anos 2019 e 2025, os mesmos rasters do
  artigo (`config.MAPBIOMAS_DIR`, padrão `brazil_coverage-col4_10m_{year}.tif`).
- **Classe "nativa" = grupo `vegetacao_natural` do artigo**, para manter a
  consistência com as trajetórias (`CLASS_GROUP_BY_CODE` em
  `src/mapbiomas_event_transition_analysis.py`): códigos
  1, 3, 4, 5, 6, 10, 11, 12, 13, 23, 29, 32, 49, 50.
  - Atenção: o grupo inclui 23 (praia e duna), 29 (afloramento rochoso) e 32
    (apicum), que são naturais mas não são vegetação. **Sensibilidade:** rodar
    também sem 23, 29 e 32 e anotar a diferença em PLAND.
- **Não nativo:** todos os outros códigos válidos.
- **Sem dados** (0, 27, 91): máscara (NoData). Excluir células com mais de 5%
  de NoData.
- Limite do bioma: `config.CERRADO_BOUNDARY_PATH`. Municípios:
  `config.MUNICIPALITIES_PATH`.
- CRS das métricas: **projeção de área igual** (ver seção 3), não o
  EPSG:5880 do artigo (a policônica não é de área igual). Conferir o CRS
  nativo dos rasters: se for geográfico, o pixel não tem tamanho métrico
  constante (a área cai com a latitude). Recortar o raster por hexágono e
  reprojetar só o recorte para a projeção de área igual, por vizinho mais
  próximo (dado categórico, nunca bilinear), antes das métricas.
- **Grupos municipais** (já existem):
  1. hotspot inclusivo × controle: `gi_bin` ou `gi_bin_pct` começando com
     "Hot" em `output/municipios_hotspots_cerrado.csv`;
  2. núcleo robusto × nunca hotspot: `output/refinamento/robustez_gi_municipios.csv`
     (lógica em `robust_labels()` de `src/revision_analyses.py`);
  3. quando existir, o Gi* municipal refeito (2021–2025, FDR) pedido no
     parecer. Os rótulos ficam numa tabela separada: trocar o rótulo não exige
     recalcular as métricas.

---

## 3. Grid de hexágonos de área igual

**Por que não H3:** as células H3 não têm área igual. Medido numa grade de
pontos a cada 0,5° em 2–25° S × 41–60° O (h3 4.5.1): res 6 de 31,0 a
43,6 km² (mediana 39,6) e res 5 de 217 a 305 km² (mediana 277), ou seja,
**até 40% de diferença** dentro da região. Isso traria de volta o efeito de
extensão nas métricas. Reprojetar as células H3 não resolve: a forma e a
área delas são fixadas pelo próprio sistema, sobre a esfera.

- **Projeção de área igual:** Albers cônica para o Brasil, datum SIRGAS 2000.
  **Conferir o código EPSG ou a definição oficial antes de usar.** Sugestão a
  verificar (parâmetros de memória, atribuídos ao IBGE):
  `+proj=aea +lat_0=-12 +lon_0=-54 +lat_1=-2 +lat_2=-22 +x_0=5000000 +y_0=10000000 +ellps=GRS80 +units=m +no_defs`.
  Registrar a definição usada em `config.py`.
- **Hexágonos regulares gerados no plano dessa projeção** (geopandas/shapely),
  cobrindo o bioma:
  - **principal: 100 km²** (≈ 10 km);
  - **sensibilidade de escala: 625 km²** (≈ 25 km).
  - Lado do hexágono regular: área = (3√3/2)·lado², então lado ≈ 6,204 km
    para 100 km² e ≈ 15,51 km para 625 km² (conferir no código; a área de
    cada célula gerada deve dar 100,0 e 625,0 km²).
- **O mesmo grid serve ao teste de MAUP do Gi\*** (essencial 4 do parecer),
  que é outra frente: gerar uma vez e reaproveitar.
- **Filtros:**
  - hexágono com ≥ 90% da área dentro do bioma;
  - PLAND₂₀₁₉ ≥ 1% (abaixo disso, LPI e ED ficam indefinidos ou instáveis);
  - ≤ 5% de NoData.
  - Registrar quantas células saem em cada filtro.
- **Município da célula:** o município com a maior área de sobreposição
  (`cd_mun_principal`), e a fração dessa sobreposição (`frac_mun_principal`).
  **Sensibilidade:** manter só células com `frac_mun_principal` ≥ 0,9.
  Registrar quantos municípios ficam sem nenhuma célula (os muito pequenos):
  eles saem da análise de paisagem.
- Número de células: da ordem de 20 mil hexágonos de 100 km² (área do bioma ÷
  100 km²; conferir o número real).

---

## 4. Métricas

Classe focal = nativa. Regra de vizinhança dos fragmentos: **8 vizinhos**
(sensibilidade: 4). Calcular por célula, em 2019 e em 2025.

| Métrica | Processo | Esperado nos hotspots (RH4) | Δ |
|---|---|---|---|
| PLAND (% nativa) | Quantidade de vegetação; **define os estratos** | Perda maior (trivial) | 2025 − 2019 (pp) |
| LPI (maior fragmento, % da célula) | Perda dos blocos contínuos | Queda maior | 2025 − 2019 (pp) |
| ED (densidade de borda, m/ha) | Criação de borda | Aumento menor | 2025 − 2019 |
| Área núcleo total (% da célula), **opcional** | Habitat de interior | Queda maior | 2025 − 2019 |

- **Biblioteca:** `pylandstats` (Python) ou `landscapemetrics` (R). Conferir
  na documentação como cada uma trata NoData e a borda da paisagem. Registrar
  se o limite da célula conta como borda de fragmento (recomendado: **não**
  contar, para a ED medir só borda nativo/não nativo).
- **Área núcleo:** só se houver referência que justifique a profundidade de
  borda para o Cerrado. Sem referência, não entra.

---

## 5. Grão e viabilidade

- **Principal: 10 m.** Sensibilidade: 30 m por agregação de **maioria** (bloco
  3×3); registrar se a agregação é antes ou depois de binarizar.
- **Teste de viabilidade primeiro (obrigatório):** rodar em 200 hexágonos de
  100 km² sorteados (metade em municípios hotspot), a 10 m, e medir o tempo.
  Extrapolar para o bioma. **Se ficar inviável a 10 m, a principal passa a ser
  30 m.** Avisar antes de decidir.

---

## 6. Análise (sem modelo)

Unidade de análise: a célula, com o rótulo do município principal.
Inferência: bootstrap por **município** (cluster), igual à RQ3.

### 6.1 Linha de base (2019)

- Média e mediana de PLAND, LPI e ED em 2019 por grupo.
- Diferença entre grupos com IC 95% por bootstrap de municípios (1.999
  réplicas; semente fixa em `config.py`).
- Pergunta: as paisagens dos hotspots partiam de vegetação mais contínua? (É
  o pressuposto da RH2.)

### 6.2 Variação bruta (2019 → 2025)

- Média de ΔLPI e ΔED por grupo; diferença com IC por bootstrap de
  municípios.
- Teste de permutação: permutar o rótulo de grupo **entre municípios** (todas
  as células de um município levam o mesmo rótulo), 1.999 permutações. O p
  mínimo é 1/2000 = 0,0005; informar o número de permutações no texto (o
  parecer cobrou isso).
- É a sua proposta original. Espera-se diferença, em parte pela circularidade.

### 6.3 Variação padronizada pela perda de vegetação (análise principal)

1. **Estratos de perda:** classes de ΔPLAND da célula, definidas no conjunto
   (hotspot + controle). Sugestão: sem perda (|ΔPLAND| < 0,5 pp) + quintis das
   células com perda. Registrar os limites.
2. **Pesos-padrão:** fração das células do conjunto (hotspot + controle) em
   cada estrato. É o mesmo critério da padronização por tamanho do artigo
   (`size_destination_analyses.py`: distribuição conjunta como padrão).
3. **Média padronizada de cada grupo:** Σ_k peso_k × média de Δm do grupo no
   estrato k.
4. **Diferença padronizada** (hotspot − controle), com IC por bootstrap de
   municípios e p por permutação dos rótulos municipais.
5. **Contagem por estrato e grupo:** reportar. Se algum estrato tiver poucas
   células num grupo (por exemplo, < 30 células ou < 10 municípios), juntar
   estratos vizinhos e registrar.
6. **Leitura:**
   - diferença bruta que **some** após a padronização → "a diferença é de
     quantidade, não de configuração";
   - diferença que **se mantém** → o desmatamento concentrado muda a
     configuração além da quantidade perdida (RH4).
   - As duas leituras são resultado.

### 6.4 Repetições

- Comparações: hotspot × controle (principal); núcleo robusto × nunca
  hotspot.
- Com rótulo do Gi* refeito (2021–2025, FDR), quando existir.
- Sensibilidades, sem correção de multiplicidade e descritas como tal:
  hexágonos de 625 km²; grão 30 m; vizinhança 4; células com `frac_mun_principal` ≥ 0,9;
  classe nativa sem 23/29/32.

### 6.5 Ponte com o município (apresentação)

- Mediana de ΔLPI e ΔED das células de cada município → mapa municipal. É só
  para visualização e para a discussão de política; o teste é o de 6.3.

---

## 7. Saídas

Em `output/paisagem/` (criar):

- `hex_celulas_{100|625}km2.gpkg`: `hex_id, area_km2, frac_bioma, cd_mun_principal,
  frac_mun_principal, pct_nodata`.
- `hex_metricas_{100|625}km2_{10|30}m.csv`: `hex_id, ano, pland, lpi, ed
  [, core_total]`.
- `hex_grupos.csv`: `cd_mun, grupo_inclusivo, grupo_robusto
  [, grupo_gi2021_fdr]`.
- `linha_base_2019.csv`: métrica × grupo × tamanho de hexágono, com média, mediana, IC.
- `variacao_bruta.csv` e `variacao_padronizada.csv`: métrica × tamanho de
  hexágono × grão × comparação, com médias por grupo, diferença, IC, p de permutação,
  número de células e de municípios.
- `estratos_perda.csv`: limites, pesos-padrão, contagens por grupo.
- `filtros.csv`: células excluídas por filtro.
- Figuras em `output/paisagem/figuras/`:
  1. ΔLPI e ΔED por estrato de perda, hotspot × controle (pontos com IC);
  2. mapa municipal da mediana de ΔLPI (6.5) com contorno dos hotspots;
  3. boxplots da linha de base de 2019 por grupo.

---

## 8. Checagens de sanidade

- PLAND₂₀₁₉ agregado (ponderado pela área das células) ≈ vegetação natural
  total do grupo `vegetacao_natural` nos rasters. Anotar os dois números.
- ΔPLAND média deve ser mais negativa nas células de municípios hotspot (é a
  circularidade esperada; se não for, há erro de rótulo).
- Abrir 3 células no QGIS (uma sem perda, uma com perda alta em hotspot, uma
  com perda alta em controle) e conferir se LPI e ED batem com a impressão
  visual nos dois anos.
- Área de cada hexágono gerado = 100,0 (ou 625,0) km² na projeção de área
  igual (checa a projeção e o lado).

---

## 9. Ordem de execução

1. Viabilidade (seção 5). Me avisar do resultado.
2. Hexágonos de 100 km² + métricas + rótulos.
3. Análises 6.1–6.3 para hotspot × controle.
4. Núcleo × nunca; 625 km²; sensibilidades (6.4).
5. Quando o Gi* municipal refeito existir: só trocar `hex_grupos.csv` e rodar
   6.1–6.3 de novo.

## 10. O que me mandar

- Os arquivos da seção 7.
- Uma tabela curta de **decisões tomadas**: grão principal, limites dos
  estratos, estratos juntados, versão da biblioteca, tratamento da borda da
  célula, número de células por filtro, tempo de processamento.
- Qualquer coisa que pareça estranha, **sem interpretar ainda**: a
  interpretação e o texto ficam para fazermos juntos.

## 11. Fora deste plano

- Modelo de regressão, MSPA, contexto por fragmento (anéis de 1/5/10 km),
  Gi* no grid como rótulo da análise de paisagem: fora, por escopo.
- Validação visual independente e cruzamento com a Coleção 11 (soja): outras
  frentes do parecer.
- Referências: nenhuma entra no `.bib` sem PDF, fichamento e `bib-audit`
  (inclusive as sugeridas pela professora: Turner 1989, Fahrig 2013, Soille &
  Vogt 2009, Olofsson et al. 2014, Strassburg et al. 2017).

## 12. Pontos em aberto

- Grão principal (depende do teste de viabilidade).
- Bonferroni ou Holm para os 4 testes principais.
- Se a sensibilidade sem 23/29/32 mudar muito PLAND, qual classe nativa vira a
  principal.
- Rótulo final da hipótese (RH4) e onde entra no texto (extensão da RQ3 ou RQ
  nova).
- Área núcleo: entra só com referência para a profundidade de borda.
- Definição exata da projeção de área igual (EPSG ou proj string oficial).
- **À parte, para o artigo:** as áreas do artigo foram calculadas em
  EPSG:5880 (policônica), que não é de área igual. Medir a distorção
  comparando com a projeção de área igual; o tamanho dela no Cerrado ainda não
  é conhecido.
