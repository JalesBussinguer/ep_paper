# Decisões tomadas

- Grade: hexágonos regulares de topo plano (lado = √(2A/(3√3))), reticulado determinístico, em projeção Albers (string não conferida com a definição oficial; área igual verificada contra área elipsoidal GRS80).
- frac_mun_principal = área da maior peça hexágono∩município ÷ área do hexágono dentro do bioma.
- Filtro de bioma: frac_bioma ≥ 0.9.
- PRODES reprojetado para a projeção de área igual e interseccionado com as peças hexágono∩município (recortadas pelo bioma); a área de hexágonos e municípios sai das mesmas peças.
- Gi* em hexágonos: variável = área desmatada PRODES (área igual: fração ≈ área); Queen de 6 vizinhos pelo reticulado; 999 permutações, semente 42; p bilateral = min(1, 2·p_sim); FDR de Benjamini-Hochberg sobre esse p.
- Hexágonos analisados: frac_bioma ≥ 0,90; a área desmatada dos hexágonos de borda descartados fica fora do Gi* (ver `cobertura_filtro_bioma.csv`).
- Município 'hotspot por hexágono': ≥ 50% da sua área desmatada (período) em hexágonos hotspot; comparado (Jaccard) com o Gi* municipal da mesma definição de FDR, tanto união Ai∪Pi quanto só área.
- Sanidade: área desmatada municipal 2020-2025 em Albers (peças) × EPSG:5880 (saídas atuais): soma 81.121,7 × 81.788,4 km² (−0,8%); ver area_desmatada_municipio_albers_vs_5880.csv.
