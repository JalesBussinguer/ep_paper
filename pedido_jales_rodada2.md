# Pedido ao Jales — rodada 2 da resposta ao parecer (2026-11-30)

Para: Jales (e o Claude dele, no computador com os dados) · De: Philipe

## Contexto (o problema)

Os blocos 1–4 do `plano_resposta_parecer_jales.md` rodaram e estão no branch
`revisao-parecer` do `ep_paper` (commit `8c6c441`). Decidimos:

- **Definição principal de hotspot = núcleo robusto 2021–2025**
  (`nucleo_2021_2025` em `src/hotspot_definitions.py`: hot nas 8 combinações
  vizinhança × variável, Gi* 2021–2025; 108 municípios; controle = "nunca hot",
  975; 352 excluídos). União 2021–25 sem FDR, união FDR q ≤ 0,10 e a definição
  antiga (`atual`) viram sensibilidade.
- Validação visual (bloco 6) fica como limitação + protocolo (não rodar).

O que falta e só roda na sua máquina:

1. **Bloco 5 (Coleção 11, soja):** sem resultado porque os rasters C11 não
   estavam em `H:\mapbiomas_c11`. É o essencial 6 do parecer: o destino
   "mosaico" da Coleção 4 (10 m) não separa soja. O código
   (`src/collection11_destinations.py`) já existe e foi testado com rasters
   sintéticos.
2. **Figuras do artigo em inglês para a definição principal** (as do bloco 1,
   3 e 4 estão em português e com rótulos de trabalho).
3. **Bloco 7** (itens pequenos 7.1 e 7.3).

Mesmas regras de antes: não sobrescrever `output/refinamento/`; gravar em
`output/revisao_parecer/`; sementes fixas; registrar versões; não interpretar.

---

## Instruções para o Claude do Jales

Trabalhe no `ep_paper`, branch `revisao-parecer`. Leia antes
`docs/resultados_revisao.md` e `docs/plano_resposta_parecer_jales.md`.
**Diretiva:** não inventar. Se uma URL, nome de arquivo, código de classe ou
versão não puder ser confirmado na fonte oficial, pare e registre a dúvida em
`decisoes.md` do bloco, em vez de supor.

### Tarefa 1 — Bloco 5: destinos com a Coleção 11

1.1. **Baixar os rasters de cobertura da Coleção 11 do MapBiomas Brasil
(30 m)** para os anos **2020, 2021, 2022, 2023, 2024 e 2025**, a partir da
página oficial de downloads do MapBiomas (ou do asset público no Google Earth
Engine, exportando o recorte do Cerrado). Registrar em
`output/revisao_parecer/bloco5/versoes.json`: coleção e versão exatas, URL de
origem, data de download, CRS e tamanho do pixel. **Não deduzir a URL por
padrão de nome**: copiar do site.

1.2. **Corrigir os anos em `src/config.py`:**
`MAPBIOMAS_C11_YEARS = tuple(range(2021, 2026))` não inclui **2020**. Na
coorte 2020, o 1º ano antrópico pode ser t = 2020 (regra de
`pa.time_to_conversion`), e esses pixels ficariam com código 255 ("sem C11").
Trocar para `tuple(range(2020, 2026))`. Ajustar
`MAPBIOMAS_C11_DIR` e `MAPBIOMAS_C11_RASTER_PATTERN` ao nome real dos arquivos
baixados (o padrão atual é suposição).

1.3. **Conferir a legenda** em `src/mapbiomas_legend_c11.py` contra o PDF
oficial da legenda da Coleção 11 (soja 39, outras temporárias 41, mosaico 21,
pastagem 15, perenes 36/46/47/35/48, e as classes naturais). Anotar a versão do
PDF.

1.4. Rodar:

```bash
python -m src.collection11_destinations extract
python -m src.collection11_destinations tables nucleo_2021_2025 uniao_2021_2025 uniao_fdr_q10_2021_2025 atual
```

1.5. Conferir e anotar em `bloco5/decisoes.md`:
- `% sem C11` em `mistura_resolucao.csv` deve ficar perto de zero depois do
  item 1.2 (se não ficar, investigar antes de seguir);
- `% C11 natural` (pixel convertido na C4 que a C11 de 30 m ainda chama de
  natural): é a incompatibilidade de resolução, vai como limitação;
- tempo de execução.

Saídas esperadas, por definição: `destino_c11_primeiro_ano{,_sem_2020}{,_testes}.csv`,
`destino_c11_2025{,_sem_2020}{,_testes}.csv`,
`cruzamento_c4_c11_primeiro_ano.csv`, `cruzamento_c4_c11_2025.csv`,
`mistura_resolucao.csv`.

### Tarefa 2 — Figuras do artigo (inglês, definição principal)

Gravar em `output/revisao_parecer/figuras_artigo/`, 300 dpi, largura útil de
13,1 cm (sn-jnl), fonte ≥ 7 pt, **todos os textos em inglês**, sem título
dentro da figura (a legenda vai no LaTeX), com norte, escala, CRS e legenda nos
mapas. Seguir o estilo de `src/figures.py` (as figuras de
`output/refinamento/figuras/` já estão em inglês).

| Arquivo | Conteúdo |
|---|---|
| `fig01_hotspots_gi_star_2021_2025.png` | Como a Fig. 1 atual, para 2021–2025: painel (a) Gi_Bin da área desmatada (Ai), (b) Gi_Bin da fração desmatada (Pi), (c) número de combinações (0–8) em que o município é hot, com contorno do núcleo robusto (8/8) |
| `fig02_dinamica_temporal_2021_2025.png` | Como a Fig. 2 atual, para 2021–2025 (Gi* anual 2021…2025 e persistência; centro de gravidade 2021–23 → 2024–25) |
| `fig03_robustez_gi_star_2021_2025.png` | Como a Fig. 3 atual, para 2021–2025, com a FDR sobre o pseudo-p (`min(1, 2·p_sim)`) |
| `fig_hex_gi_2021_2025.png` | Dois painéis: Gi* em hexágonos de 100 km² e de 625 km² (2021–2025, classes Gi_Bin sem FDR, e os hexágonos que sobrevivem à FDR q ≤ 0,10 destacados), com o contorno dos municípios do núcleo robusto 2021–25 |
| `fig_paisagem_estratos.png` | Como `output/paisagem/figuras/fig1_delta_por_estrato_*`, mas para a comparação **`nucleo_nunca`**, 2×2 painéis: ΔLPI e ΔED × hexágonos de 100 e 625 km²; eixo x "Vegetation-loss stratum (0 = no loss)"; legenda "Robust hotspot core" × "Never hotspot" |
| `fig_paisagem_linha_base.png` | Como `fig3_linha_de_base_2019_*`, para `nucleo_nunca`, 100 e 625 km², em inglês |

Fig. 5–7 do núcleo (`bloco2/nucleo_2021_2025/figuras/`): conferir se estão em
inglês; se não, regenerar em inglês com o mesmo nome.

### Tarefa 3 — Bloco 7

3.1. **Tabela de sequências (Tabela 2 do artigo):** a partir das regras de
`pixel_analysis.typology` / `add_reference_columns`, exportar
`output/revisao_parecer/bloco7/sequencias_tipologia.csv` com **todas** as
sequências de grupo (t−1, t, t+1) observadas (N = natural, A = antrópico,
O = outro/água/não observado, ou os grupos que o código usa), o tipo atribuído a
cada uma, a área HT (km²) e a % da área, para hotspot (núcleo 2021–25), controle
e total, coortes 2020–2024. Informar em que anos a "regeneração" é avaliada
(o parecer pergunta: em que tipo cai N, A, N?).

3.2. **Versões e datas dos dados:**
`output/revisao_parecer/bloco7/fontes_dados.csv` com colunas
`dado, versao_colecao, data_download, url_origem, resolucao, crs, arquivo_local`
para PRODES Cerrado (incremento anual), MapBiomas Coleção 4 10 m, MapBiomas
Coleção 11 30 m (rasters e tabela de estatísticas usada em
`pes_budget_hotspots.py`), malhas municipais IBGE 2019/2024 e limite do bioma.
Usar metadados dos arquivos/sites; o que não souber, deixar "desconhecido".

3.3. **Documentação do INPE sobre o incremento PRODES 2020:** se houver nota
técnica do PRODES Cerrado explicando o que entra no incremento de 2020
(resíduos de anos anteriores, máscara, área mínima), baixar o PDF para
`docs/fontes/` e registrar o link. Não resumir de memória.

### Tarefa 4 — Opcional (só se sobrar tempo)

Rodar o Gi* municipal 2021–2025 com **9.999 permutações** (mesma semente) só
para a tabela 1.4 e as classes com FDR: com 999 o menor p bilateral é 0,002 e
a FDR q ≤ 0,01 não detecta nada. Gravar em
`output/revisao_parecer/bloco1/2021_2025_p9999/`. Não trocar a definição
principal.

### Entrega

Commit e push no branch `revisao-parecer`; atualizar a seção do bloco 5 e do
bloco 7 em `docs/resultados_revisao.md` (só números, sem interpretação). Avisar
o Philipe.
