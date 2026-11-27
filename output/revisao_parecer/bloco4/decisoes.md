# Decisões tomadas

- Análise principal: 10 m, vizinhança 8, classe nativa = grupo vegetacao_natural, hotspot = união Ai∪Pi sem FDR 2021-2025 (bloco 1); controle = demais municípios. Rótulos alternativos e sensibilidades em linhas separadas, sem correção de multiplicidade.
- Estratos de perda: ΔPLAND > −0.5 pp = 'sem perda'; quintis das células com perda no conjunto pooled; estratos com < 30 células ou < 10 municípios em um grupo são juntados ao vizinho (ver estratos_perda.csv).
- Bootstrap por município (1999 réplicas) e permutação de rótulos entre municípios (1999); semente 20261126.
- Família principal (LPI e ED × 2 tamanhos de hexágono = 4 testes): ajuste de Holm (e Bonferroni, informativo) em variacao_padronizada_familia_principal_holm.csv.
- Métricas implementadas com scipy.ndimage (vizinhança 8/4; borda da paisagem e de NoData não contam como borda; denominadores = pixels válidos dentro de hexágono∩bioma) e validadas contra pylandstats 3.1.0 (iguais quando não há NoData).
- Viabilidade a 10 m (200 hexágonos de 100 km², 1 processo): 0,37 s/hexágono; extrapolação 1,9 h em 1 processo / 0,16 h em 12. Execução real com 12 processos: 100 km² em 16,9 min (18.721 hexágonos) e 625 km² em 15,8 min (2.838 hexágonos). Grão principal mantido em 10 m; 30 m (maioria 3×3 do mapa binarizado, agregação DEPOIS de binarizar) como sensibilidade.
- Raster C4 em EPSG:4326: cada hexágono é lido em janela e reprojetado por vizinho mais próximo para pixels de 10 m exatos na projeção de área igual; pixels fora de hexágono∩bioma e NoData (0, 27, 91) saem da paisagem. Células excluídas por filtro: ver filtros.csv (PLAND 2019 < 1% retira 22 de 18.721 células de 100 km²).
- 287 municípios (100 km²) e 645 (625 km²) não são município principal de nenhum hexágono e saem da análise de paisagem (filtros_grade.csv).
