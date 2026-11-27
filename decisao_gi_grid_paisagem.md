# Decisão pendente — Gi* no grid de hexágonos × no município (análise de paisagem)

Data: 2026-11-26 · Status: **decidido em 2026-11-26 (Philipe)**: métricas em células H3 (res 6; res 5 como sensibilidade) com o **rótulo do município** e padronização direta pela perda de vegetação, **sem modelo e sem Gi\* no grid**. Ver `docs/plano_metricas_paisagem.md` (versão 2). O restante deste arquivo registra a discussão.
Relacionado: `docs/plano_metricas_paisagem.md` (a seção A3 muda conforme a
decisão).

## Pergunta 1 — Na análise de métricas de paisagem por hexágono, o Gi* deveria rodar no mesmo grid?

**Resposta curta:** sim, para a Parte A (estrutura da paisagem). O Gi*
municipal continua necessário para RQ1–RQ4 e para a política. Há uma
armadilha estatística (colinearidade com a perda de vegetação) a tratar.

### Por que o mesmo grid é melhor

1. **Coerência entre padrão e resposta.** Com o rótulo municipal, um hexágono
   vira "hotspot" só por estar num município hotspot, mesmo sem desmatamento
   dentro dele (falácia ecológica). A regra de "≥ 50% da área" e os
   hexágonos "puros" existem só para remendar esse descasamento. No mesmo
   grid, os dois problemas desaparecem.
2. **Responde ao essencial 4 do parecer (MAUP).** O Gi* em hexágonos já
   estava no plano de resposta. Com o mesmo grid, ele serve às duas coisas:
   teste de MAUP (Jaccard entre hotspots de hexágono agregados por município
   e hotspots municipais) e rótulo da análise de paisagem.
3. **Escala coerente.** Padrão (Gi*) e estrutura (métricas) na mesma unidade
   e em duas escalas (100 e 625 km²). Se o resultado muda entre escalas,
   isso já é resultado.
4. **Simplifica a variável.** Com hexágonos de área igual, área desmatada e
   fração desmatada ficam praticamente equivalentes (salvo a fração do
   hexágono dentro do bioma). Some a dupla Ai/Pi, o viés do Pi a favor dos
   municípios pequenos e a classificação por união de critérios criticada no
   essencial 5.
5. **Vizinhança regular.** Na contiguidade Queen entre hexágonos, cada um tem
   6 vizinhos, contra um número muito variável entre municípios. O código
   atual (`build_contiguity_weights` e `compute_gi_star` em
   `ep_paper/src/hotspots.py`) recebe qualquer GeoDataFrame.

### A armadilha: colinearidade com a perda de vegetação

No mesmo grid, o rótulo de hotspot fica muito correlacionado com a perda de
vegetação do próprio hexágono: o desmatamento PRODES no hexágono e a perda
medida pelo MapBiomas medem quase a mesma coisa. Os grupos podem quase não se
sobrepor em perda. Aí o efeito do grupo só é estimável na faixa comum; fora
dela, o modelo extrapola.

Por outro lado, isso torna a pergunta mais precisa. O Gi* soma o próprio
hexágono **e os vizinhos**, então condicionar à perda do próprio hexágono
compara **hexágonos com a mesma perda, uns dentro de um aglomerado de
desmatamento e outros isolados**. Essa é a definição operacional de
desmatamento "concentrado × difuso" que a RH4 quer.

**O que fazer:**

- Verificar a sobreposição antes do modelo: histograma da perda por grupo;
  restringir à faixa comum ou reportar quantos hexágonos ficam fora dela.
- Variável contínua como alternativa ao rótulo binário: defasagem espacial da
  perda (média nos vizinhos, sem o próprio hexágono) ou z-score do Gi*.
  Sugestão: binário como principal (continuidade com o artigo), contínua como
  robustez.
- Manter as fontes separadas: Gi* sobre o PRODES, métricas sobre o MapBiomas.
  Calcular o Gi* sobre a perda do MapBiomas tornaria a circularidade
  mecânica.

### O que não muda

- RQ1–RQ4 e a política continuam no Gi* municipal: a lista do MMA, o crédito
  e P1–P4 operam por município. São dois Gi* com papéis diferentes, e o texto
  precisa dizer isso explicitamente.
- Parte B (contexto por fragmento): rótulo municipal como principal
  (continuação da RH2/RQ3); rótulo do hexágono como sensibilidade.
- Coorte 2020: Gi* em hexágono com 2021–2025 como versão principal, igual ao
  municipal refeito.

### Custos e decisões novas

- Agregar o PRODES por hexágono (interseção polígono × grid).
  `aggregate_polygon_intersections` em `ep_paper/src/aggregation.py`
  provavelmente se adapta, mas **não foi conferido** se depende de colunas
  municipais. Roda na máquina com os dados.
- FDR obrigatória: milhares de testes (algo como 20 mil hexágonos de
  100 km²; número a conferir), contra 1.435 municípios.
- Muitos zeros: o pseudo-p por permutação lida com isso (já é o que o código
  faz).
- Vizinhança: Queen (6 vizinhos) como principal; banda de distância ou Queen
  de 2ª ordem como sensibilidade.
- Opcional, fora do plano principal: combinações entre escalas (Gi* em
  625 km² com métricas em 100 km²) como teste de "escala de efeito".

## Pergunta 2 — Dá para fazer as análises de forma independente (Gi* municipal original + métricas por hexágono)?

**Resposta curta:** sim, e é o desenho mais limpo, desde que a análise por
hexágono **não use o rótulo municipal como variável principal**.

| Opção | Grupo na análise de hexágono | Avaliação |
|---|---|---|
| A. Gi* próprio nos hexágonos | Hotspot de hexágono, calculado no mesmo grid | **Recomendada.** Independente da análise municipal e coerente na escala |
| B. Sem rótulo, variável contínua | Perda de vegetação dos vizinhos (defasagem espacial) | Também independente; mais simples, mas se afasta do vocabulário de "hotspot" |
| C. Rótulo municipal levado ao hexágono | O do plano atual | Não é independente e atribui à parte o rótulo do todo. Evitar como principal |

### O que se ganha separando

- Trabalho em paralelo: o Gi* municipal é refeito (2021–2025, FDR) enquanto o
  Jales roda os hexágonos, sem dependência entre os dois.
- Inferência separada: cada análise com sua unidade, suas hipóteses e sua
  correção para múltiplos testes.
- Papéis claros: o município responde RQ1–RQ4 e a política; o hexágono, a
  pergunta de ecologia da paisagem.

### O risco e as três pontes

Se as análises não conversarem, o artigo vira "dois artigos colados", que é a
crítica do essencial 7. A independência vale para execução e inferência, não
para a narrativa. Três pontes, sem criar dependência:

1. **Concordância entre os mapas:** agregar os hotspots de hexágono por
   município e comparar com os municipais (Jaccard, % da área desmatada
   coberta). É também o teste de MAUP do essencial 4. Se coincidirem, a
   análise de paisagem fala sobre os mesmos lugares que a de política; se
   divergirem, isso é resultado.
2. **Cruzamento descritivo:** métricas dos hexágonos resumidas pelo grupo
   municipal (hotspot × não-hotspot), sem teste nem modelo, só como ponte
   para a discussão de política.
3. **Uma pergunta comum:** onde o desmatamento se concentra (município, escala
   de gestão) e o que essa concentração faz com a estrutura da vegetação
   remanescente (hexágono, escala de paisagem).

**Cuidado na escrita:** o resultado dos hexágonos não "explica" os hotspots
municipais, nem o contrário. A ligação é a concordância espacial, não
causalidade.

## O que muda se a opção A for adotada

- **`docs/plano_metricas_paisagem.md`, seção A3:**
  - Gi* sobre o desmatamento PRODES 2021–2025 por hexágono, em cada escala
    (Queen, 999 permutações, FDR), como rótulo principal;
  - defasagem espacial da perda como versão contínua (robustez);
  - rótulo municipal só no cruzamento descritivo (ponte 2);
  - verificação de sobreposição como passo obrigatório antes do modelo;
  - passo novo: agregar o PRODES 2021–2025 por hexágono.
- **Slides:** "Design" e "Analysis" passam a mostrar o Gi* no mesmo grid, a
  frase "mesma perda, dentro × fora de aglomerado", os dois Gi* com papéis
  diferentes e as três pontes.

## Desfecho (2026-11-26)

- O usuário considerou o modelo de regressão fora do escopo e perguntou
  sobre o efeito do tamanho dos municípios. Checagem:
  hotspots têm mediana de 1.481 km² no bioma, contra 436 km² nos demais
  (`municipios_hotspots_cerrado.csv`). Como LPI, ED e m_eff dependem da
  extensão, métricas por município confundiriam tamanho com grupo.
- Decisão: métricas em células H3 de tamanho igual, rótulo do município
  principal da célula, comparação padronizada por classes de perda de
  vegetação da célula, IC por bootstrap de municípios.
- Correção registrada: dar o rótulo do município à célula **não é falácia
  ecológica** quando a afirmação é sobre "paisagens dentro de municípios
  hotspot"; seria falácia só se a célula fosse chamada de "célula hotspot".
  Por isso o Gi* no grid (opção A acima) deixou de ser necessário.

## Atualização (2026-11-26): H3 descartado

Medição com h3 4.5.1 (grade de 0,5° em 2–25° S × 41–60° O): área das células
de 31,0 a 43,6 km² na res 6 e de 217 a 305 km² na res 5, até 40% de diferença.
Isso reintroduz o efeito de extensão. Reprojetar o H3 não resolve (a geometria
é fixada pelo sistema, sobre a esfera). Decisão: hexágonos regulares gerados no
plano de uma projeção de área igual (Albers), 100 km² (principal) e 625 km²
(sensibilidade); o mesmo grid serve ao teste de MAUP do Gi*.
