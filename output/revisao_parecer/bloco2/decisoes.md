# Decisões tomadas

- atual: {'Controle': 1087, 'Hotspot': 348}; 0.6 min.
- Testes de comparação: 2000 permutações de rótulos entre municípios e 500 réplicas bootstrap por município (iguais às das saídas atuais); p mínimo = 1/(1+permutações).
- Amostra de Poisson e extração de pixels reaproveitadas sem alteração; só os rótulos municipais mudam.
- Padronização por tamanho: classes de SAMPLE_SIZE_BREAKS_KM2, pesos = distribuição conjunta da área HT; estratos vazios em um grupo saem e os pesos são renormalizados.
- atual: {'Controle': 1087, 'Hotspot': 348}; 0.5 min.
- uniao_2021_2025: {'Controle': 1156, 'Hotspot': 279}; 0.5 min.
- uniao_fdr_q10_2021_2025: {'Controle': 1288, 'Hotspot': 147}; 0.5 min.
- uniao_fdr_q05_2021_2025: {'Controle': 1351, 'Hotspot': 84}; 0.5 min.
- nucleo_2021_2025: {'Controle': 975, 'Excluído': 352, 'Hotspot': 108}; 0.4 min.
