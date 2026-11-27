# Plano de experimentos — resposta ao parecer da professora

Para: Jales · De: Philipe · Data: 2026-11-26
Parecer: "Avaliação de artigos — Ecologia da Paisagem (PPG AMSA)", 25/11/2026,
seção "Parecer — Jales e Philipe" (nota 6,3). Arquivo na raiz do repositório
do artigo.

Este documento lista **o que precisa rodar no seu computador** (onde estão os
dados e os rasters) para responder aos apontamentos. O que é só texto, ou roda
no Mac a partir das suas saídas, aparece na seção 9 como tarefa minha.

A análise de métricas de paisagem tem plano próprio, mais detalhado:
`docs/plano_metricas_paisagem.md` (versão 3). Aqui ela aparece só como um
bloco.

---

## 0. Regras gerais (valem para tudo)

1. **Não sobrescrever as saídas atuais.** Os números do manuscrito vêm de
   `ep_paper/output/`. Gravar tudo desta rodada em uma pasta nova, por exemplo
   `output/revisao_parecer/`, com subpastas por bloco. De preferência, num
   branch git próprio no `ep_paper`.
2. **Período como parâmetro.** Colocar o período da análise (hoje 2020–2025)
   em `src/config.py`, para rodar 2020–2025 e 2021–2025 com o mesmo código.
3. **Sementes fixas** em `config.py`, as mesmas de hoje quando o passo já
   existe (`GI_STAR_SEED = 42`, `SAMPLE_SEED = 20260101`).
4. **Registrar versões:** bibliotecas (esda, libpysal, rasterio, geopandas,
   pylandstats ou landscapemetrics), versão/coleção e **data de download** de
   cada dado (PRODES, MapBiomas, IBGE). A professora cobrou versão e data de
   acesso nas referências.
5. **Não interpretar ainda.** Mandar números, tabelas e figuras, e anotar o
   que parecer estranho. A interpretação e o texto fazemos juntos.

---

## Ordem e dependências

| Bloco | Apontamento | Depende de | Prioridade |
|---|---|---|---|
| 1. Gi* municipal 2021–2025 e FDR | Essenciais 3 e 5; menor (FDR no pseudo-p); menor (centro de gravidade) | — | **1ª (bloqueia 2)** |
| 2. Refazer RQ2/RQ3 com os rótulos novos | Consequência do bloco 1 | 1 | 2ª |
| 3. Gi* em hexágonos (MAUP) | Essencial 4 | grid do bloco 4 | 3ª |
| 4. Métricas de paisagem | Essencial 1 (escopo) | — | 3ª (em paralelo) |
| 5. Destinos com a Coleção 11 (soja) | Essencial 6 | — | 4ª |
| 6. Validação visual independente | Essencial 2 | — | 5ª (tamanho a decidir) |
| 7. Itens pequenos | Menores (Tabela 2, áreas em 5880, versões) | — | quando der |

O essencial 7 (texto longo demais, dividir em dois artigos) e os outros
menores de texto ficam comigo (seção 9).

---

## Bloco 1 — Gi* municipal sem a coorte 2020 e com FDR coerente

**Apontamentos:**
- Essencial 3: a coorte 2020 (48% da área, 84% dos fragmentos, mediana
  0,011 km²) foi excluída das comparações, mas não do cálculo dos hotspots.
  Refazer o Gi* com 2021–2025 e usar essa versão como principal.
- Essencial 5: a classificação-base é a união de Ai ou Pi, em qualquer nível
  de confiança, sem FDR (a definição mais permissiva). Usar o núcleo robusto
  ou a versão com FDR como principal.
- Menor: a FDR foi aplicada a p normais (de z), mas a classificação usa
  pseudo-p de permutação. Aplicar a FDR ao mesmo tipo de p.
- Menor: centro de gravidade em coordenadas policônicas; informar a projeção
  e o deslocamento em km.

**Onde está hoje:** `run_hotspot_analysis.py` (Gi* base, Queen, 999
permutações, saída `output/municipios_hotspots_cerrado.csv` com `gi_bin` e
`gi_bin_pct`); `src/gi_robustness.py` (Moran's I, 4 vizinhanças, Jaccard,
FDR, períodos, centro de gravidade; `attach_area(..., first_year,
last_year)` já recebe o período). A FDR hoje usa `two_sided_p(z)` dentro de
`classify_fdr`.

**Passos:**

1.1. **Gi* base 2021–2025:** mesmo desenho do atual (Ai e Pi; Queen de 1ª
ordem; 999 permutações; semente 42; níveis 90/95/99% pela regra do
`classify_hotspots`). Saída: `municipios_hotspots_cerrado_2021_2025.csv`, com
as mesmas colunas do arquivo atual **mais** os pseudo-p (`p_sim`) de cada
variável.

1.2. **FDR sobre o pseudo-p:** Benjamini–Hochberg aplicado ao `p_sim` do
`G_Local`. **Atenção:** conferir na documentação do `esda` se o `p_sim` do
`G_Local` é unilateral ou bilateral, e converter de forma coerente com a regra
bilateral do Gi_Bin antes da FDR. Anotar o que a documentação diz. Rodar para
2020–2025 e 2021–2025.

1.3. **Robustez com 2021–2025:** `gi_robustness` completo para o período novo
(Moran's I, 4 vizinhanças × 2 variáveis, Jaccard, FDR sobre pseudo-p). Gerar o
novo `robustez_gi_municipios.csv` (com ele sai o núcleo robusto 2021–2025,
hot spot nas 8 combinações).

1.4. **Tabela de definições de hotspot** (para escolhermos a principal). Para
2020–2025 e 2021–2025, uma linha por definição, com nº de municípios e % da
área desmatada:
- união Ai ∪ Pi, qualquer nível, sem FDR (a atual);
- união Ai ∪ Pi, só 95% e 99%;
- união Ai ∪ Pi, com FDR sobre pseudo-p (q ≤ 0,10, 0,05, 0,01);
- núcleo robusto (8 combinações).
- Mais o Jaccard de cada definição contra a atual (2020–2025, união, sem FDR).

1.5. **Centro de gravidade:** reportar o CRS usado e o deslocamento entre
sub-períodos **em km** (distância entre os dois centros). Calcular também numa
projeção de área igual (a mesma do bloco 4) e comparar. Para os sub-períodos
com 2021–2025, sugestão: 2021–2023 × 2024–2025. Rodar os dois (atuais e
novos) e me mandar; decidimos qual entra.

**Saídas:** `output/revisao_parecer/bloco1/`, com os CSVs acima, um mapa no
formato da Fig. 1 para 2021–2025 (área e fração) e a tabela 1.4.

---

## Bloco 2 — Refazer RQ2/RQ3 com os rótulos novos

**Por quê:** se o Gi* 2021–2025 (ou o núcleo/FDR) virar a definição
principal, todas as comparações hotspot × controle mudam.

**O que não muda:** a amostra de Poisson e a extração de pixels independem dos
rótulos (a amostra é estratificada por tamanho). **Não refazer** amostra nem
extração.

**Passos:**

2.1. Parametrizar a fonte dos rótulos: hoje `src/pixel_analysis.py` lê
`config.HOTSPOT_CSV_PATH` (`gi_bin`, `gi_bin_pct`) e
`src/revision_analyses.py` lê `robustez_gi_municipios.csv`. Apontar para os
arquivos do bloco 1 sem apagar os atuais.

2.2. Rodar, para cada definição candidata da tabela 1.4 (no mínimo: união
2021–2025 sem FDR, união 2021–2025 com FDR, núcleo robusto 2021–2025):
- `src.pixel_analysis` (tipos de trajetória, teste de permutação, V de
  Cramér, bootstrap por município);
- `src.revision_analyses` (núcleo × nunca, gradiente por nível de confiança,
  destinos);
- `src.size_destination_analyses` (padronização por tamanho, destino em
  2025);
- figuras correspondentes (Figs. 5, 6 e 7) com sufixo da definição.
- Com e sem a coorte 2020, como hoje.

2.3. Informar o **número de permutações** usado nos testes de comparação
(hoje 2.000; o parecer pede que apareça na seção 3.8, porque é diferente das
999 do Gi*).

**Saídas:** `output/revisao_parecer/bloco2/<definicao>/`, com os mesmos nomes
de arquivo de hoje (`revisao_*`, `revisao2_*`), para eu comparar lado a lado.

---

## Bloco 3 — Gi* em hexágonos (teste de MAUP)

**Apontamento (essencial 4):** a unidade de área não foi testada; municípios
variam muito de tamanho e o Pi favorece os pequenos. Repetir o Gi* numa grade
de hexágonos (10 e 25 km).

**Grid:** o **mesmo** do plano de métricas (seção 3 de
`plano_metricas_paisagem.md`): hexágonos regulares de 100 km² e 625 km² numa
projeção de área igual (Albers, SIRGAS 2000; conferir a definição antes de
usar). Gerar uma vez e usar nos blocos 3 e 4.

**Passos:**

3.1. Área desmatada PRODES por hexágono, 2021–2025 (e 2020–2025 para
comparar), por interseção polígono × hexágono na projeção de área igual.
`aggregate_polygon_intersections` em `src/aggregation.py` deve se adaptar;
conferir se depende de colunas municipais.

3.2. Gi* por hexágono: com área igual, área desmatada e fração desmatada são
praticamente equivalentes; usar a **área desmatada** (ou a fração, se houver
hexágonos de borda com área no bioma muito diferente; os filtros de ≥ 90% no
bioma resolvem). Queen (6 vizinhos), 999 permutações, semente 42, FDR sobre
pseudo-p. Esperam-se muitos zeros; o pseudo-p por permutação lida com isso.

3.3. Comparação com os municípios:
- % da área desmatada do bioma dentro de hexágonos hotspot × dentro de
  municípios hotspot;
- para cada município, % da sua área desmatada que cai em hexágonos hotspot;
  município "hotspot por hexágono" se ≥ 50% (registrar o limiar);
- Jaccard entre os municípios hotspot por hexágono e os municípios hotspot do
  Gi* municipal (mesmo período e mesma regra de FDR);
- mapa: hexágonos hotspot sobre o contorno dos municípios hotspot.

**Saídas:** `output/revisao_parecer/bloco3/`.

---

## Bloco 4 — Métricas de paisagem (resposta ao escopo)

**Apontamento (essencial 1 e reenquadramento):** falta a relação entre padrão
espacial, processo e escala; a estrutura da paisagem não foi avaliada
(limitação 13).

**Seguir integralmente `docs/plano_metricas_paisagem.md`** (versão 3):
hexágonos de 100 e 625 km² em projeção de área igual, rótulo do município,
PLAND/LPI/ED em 2019 e 2025, padronização direta pela perda de vegetação,
bootstrap por município, sem modelo. Começar pelo teste de viabilidade da
seção 5 daquele plano.

Os rótulos de grupo vêm do bloco 1. Como as métricas independem dos rótulos,
dá para calcular as métricas antes e só juntar os rótulos depois.

---

## Bloco 5 — Destinos com a Coleção 11 (separar soja)

**Apontamento (essencial 6):** o MapBiomas 10 m (Coleção 4) não tem classe de
soja, e o mosaico é o destino de 76% da área. A Coleção 11 (30 m) separa soja
e outras lavouras. Cruzar os destinos com ela.

**Passos:**

5.1. Obter os rasters da **Coleção 11 (30 m)** para os anos necessários:
2021–2025 (t+1 das coortes 2020–2024) e 2025. Hoje o artigo usa só a tabela
de estatísticas da Coleção 11 (`src/pes_budget_hotspots.py`), não o raster.
Registrar a versão e a data de download e onde ficou o dado.

5.2. Conferir na legenda oficial da Coleção 11 os códigos de soja, outras
lavouras temporárias, lavouras perenes, pastagem e mosaico. **Não usar códigos
de memória.**

5.3. Para cada pixel de 10 m da amostra que a análise atual classifica como
convertido (vegetação natural em t−1 → antrópico), ler a classe da Coleção 11
no **centro do pixel de 10 m**:
- no primeiro ano antrópico (t ou t+1, como na análise atual); e
- em 2025.

5.4. Tabelas, hotspot × controle (pesos de Horvitz–Thompson, bootstrap por
município, permutação, V de Cramér), com e sem 2020:
- destino pela Coleção 11 (soja, outras temporárias, perenes, pastagem,
  outras);
- cruzamento Coleção 4 × Coleção 11 (por exemplo, quanto do "mosaico" da
  Coleção 4 é soja na Coleção 11).

5.5. Informar quantos pixels convertidos caem em pixel de 30 m de classe
diferente por mistura de borda (por exemplo, classe natural na Coleção 11): é a
incompatibilidade de resolução entre as coleções, que vai como limitação.

**Saídas:** `output/revisao_parecer/bloco5/`.

---

## Bloco 6 — Validação visual independente

**Apontamento (essencial 2):** o achado central (RH2) é frágil. O componente
que resiste (menor fração "já antrópica") é quase o complemento da
concordância PRODES × MapBiomas e pode ser divergência entre produtos. A
professora sugere interpretar visualmente uma amostra estratificada de pontos
(500 a 1.000; Sentinel-2 ou Planet) em t−1, t e t+1. É a única forma de
separar divergência entre produtos de alteração prévia da cobertura.

**Antes de começar, decidir comigo o tamanho**, porque é trabalho manual
(estimar o tempo por ponto numa amostra-piloto de 30 pontos).

**Desenho sugerido:**

6.1. **População:** pixels de 10 m dentro dos polígonos PRODES das coortes
2021–2024 (e 2020 em separado, se der).

6.2. **Estratos:** grupo (hotspot × controle) × classe do MapBiomas em t−1
(natural × antrópica). O estrato "antrópica em t−1" é o que importa: é ele que
forma o "já antrópico". Alocar mais pontos nele.

6.3. **Interpretação às cegas:** o intérprete não vê o grupo nem a classe do
MapBiomas. Para cada ponto, em imagens Sentinel-2 de t−1, t e t+1 (estação
seca, quando possível): vegetação nativa / antrópica / incerto, com a data da
imagem usada. Um segundo intérprete numa subamostra (por exemplo, 20%) para
medir a concordância (kappa).

6.4. **Ponto de partida:** `src/visual_validation.py` já gera a amostra
estratificada e a planilha de links para conferência manual. Adaptar os
estratos e esconder as colunas de grupo e de classe MapBiomas da planilha do
intérprete.

6.5. **Saídas:** por estrato, a proporção de pontos que a imagem mostra como
nativos em t−1, com IC; com os pesos dos estratos, a estimativa da fração do
"já antrópico" que é alteração prévia real × divergência entre produtos, por
grupo. A referência de boas práticas sugerida pela professora é Olofsson et
al. (2014); vou conferir e fichar antes de citar.

---

## Bloco 7 — Itens pequenos

7.1. **Tabela 2 (tipos de trajetória):** a professora apontou que "A, A, not
N" e "A→N" não dizem em que anos a regeneração é avaliada (por exemplo: em
que tipo cai um pixel N, A, N?). Exportar, a partir das regras de
`src/pixel_analysis.py`, a lista **completa** de sequências de grupo
(t−1, t, t+1) e o tipo atribuído a cada uma, com a área (HT) de cada
sequência. Também informar em quais anos a regeneração é avaliada.

7.2. **Áreas em EPSG:5880:** as áreas do artigo foram calculadas na
policônica, que não é de área igual. Recalcular na projeção de área igual: a
área de cada município no bioma e a área desmatada total e por município
(2020–2025). Mandar as diferenças (absoluta e %), por município e no total.

7.3. **Versões e datas:** tabela com cada dado usado (PRODES Cerrado,
MapBiomas Coleção 4 10 m, Coleção 11 30 m, malha IBGE, limite do bioma):
versão, data de download e link de origem.

---

## 8. O que me mandar

- As pastas `output/revisao_parecer/bloco*/`.
- Uma tabela de **decisões tomadas** em cada bloco (conversão do pseudo-p,
  limiares, grão, versões, tempo de processamento).
- Primeiro, assim que sair, o **bloco 1 (tabela 1.4)**: preciso dela para
  decidir a definição principal antes do bloco 2.

---

## 9. O que fica comigo (Philipe, no Mac)

- Ler a documentação do INPE sobre o incremento do PRODES 2020 (essencial 3).
- Escolher a definição principal de hotspot com a tabela 1.4.
- Refazer a comparação com a lista do MMA (`src/compare_mma_priority_list.py`)
  e o orçamento de PSA (`src/pes_budget_hotspots.py`) com os rótulos novos.
- Deflacionar os valores em R$ 2020–2025 (a professora sugere o IGP-DI) antes
  da mediana da margem da soja (`src/soy_margin_matopiba.py`).
- Texto: resumo com 3 achados; Tabela 2 reescrita com o 7.1; nº de
  permutações na seção 3.8; "p < 0,001" uma vez e foco no tamanho de efeito;
  limitações de 13 para 4–5; divisão em dois artigos (essencial 7) e
  Background na Introdução; referências com versão e data (com o 7.3).
- Referências sugeridas (Turner 1989, Fahrig 2013, Soille & Vogt 2009,
  Olofsson et al. 2014, Strassburg et al. 2017): PDF, fichamento e
  `bib-audit` antes de entrar no texto.
