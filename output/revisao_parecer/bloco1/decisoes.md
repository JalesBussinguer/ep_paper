# Decisões tomadas

- p_sim do esda.G_Local (padrão alternative='directed') é unilateral; o p bilateral usado na FDR é min(1, 2·p_sim).
- FDR: Benjamini-Hochberg sobre o p bilateral derivado do pseudo-p (999 permutações, semente 42).
- Núcleo robusto: hot spot (classe, sem FDR) nas 8 combinações (4 vizinhanças × 2 variáveis); 'Nunca' = hot em nenhuma das 8.
- Sub-períodos do centro de gravidade: 2020-22 × 2023-25 e 2021-23 × 2024-25; centros em EPSG:5880 e Albers; deslocamento plano e geodésico (GRS80) em km.
- ATENÇÃO: com 999 permutações o menor p bilateral é 0,002; com 1.435 testes a FDR só consegue q ≥ ~0,002·1435/k, então q ≤ 0,01 não detecta nenhum município. A FDR sobre pseudo-p fica limitada pela resolução das permutações (aumentar o nº de permutações para explorar).
