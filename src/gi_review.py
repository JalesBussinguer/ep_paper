"""
Bloco 1 da resposta ao parecer: Gi* municipal 2021-2025 sem a coorte 2020,
FDR aplicada ao pseudo-p de permutação, tabela de definições de hotspot,
deslocamento do centro de gravidade em km e rótulos municipais para os
blocos seguintes.

Uso:
    python -m src.gi_review
"""

import logging

import numpy as np
import pandas as pd

from . import config, gi_robustness, hotspots, provenance, visualization

logger = logging.getLogger(__name__)

BASE = "Queen (base)"
VARIABLES = (("area", "area_desmatada_km2"), ("pct", "pct_area_desmatada"))
NEIGHBORHOODS = (
    "Queen (base)",
    "Queen de 2ª ordem",
    "8 vizinhos mais próximos",
    "Banda de distância (150 km)",
)
DEFINITION_LABELS = {
    "uniao_sem_fdr": "União Ai ∪ Pi, qualquer nível, sem FDR (atual)",
    "uniao_95_99": "União Ai ∪ Pi, só 95% e 99%",
    "uniao_fdr_q10": "União Ai ∪ Pi, FDR pseudo-p q ≤ 0,10",
    "uniao_fdr_q05": "União Ai ∪ Pi, FDR pseudo-p q ≤ 0,05",
    "uniao_fdr_q01": "União Ai ∪ Pi, FDR pseudo-p q ≤ 0,01",
    "uniao_fdr_z_q05": "União Ai ∪ Pi, FDR sobre p do Z (original) q ≤ 0,05",
    "nucleo_robusto": "Núcleo robusto (hot nas 8 combinações, sem FDR)",
    "nucleo_robusto_fdr": "Núcleo robusto (hot nas 8 combinações, com FDR)",
}


def hot_label(series):
    return series.astype(str).str.startswith("Hot").to_numpy()


def hot_level(series, levels):
    text = series.astype(str)
    return text.isin([f"Hot Spot {level}%" for level in levels]).to_numpy()


def fdr_hot(q, z, level):
    return (np.asarray(z) > 0) & (np.asarray(q) <= level)


def legacy_fdr_hot(z, level):
    adjusted = gi_robustness.benjamini_hochberg(gi_robustness.two_sided_p(z))
    return fdr_hot(adjusted, z, level)


def build_definitions(robust):
    """Indicadores (bool) de hotspot por definição, a partir de `robustez_gi_municipios`."""
    tag = lambda short, name=BASE: f"{short}|{name}"  # noqa: E731
    out = {}
    classe = {s: robust[f"classe|{tag(s)}"] for s, _ in VARIABLES}
    out["uniao_sem_fdr"] = np.logical_or.reduce([hot_label(classe[s]) for s in classe])
    out["uniao_95_99"] = np.logical_or.reduce([hot_level(classe[s], (95, 99)) for s in classe])
    for level, name in ((0.10, "q10"), (0.05, "q05"), (0.01, "q01")):
        out[f"uniao_fdr_{name}"] = np.logical_or.reduce(
            [fdr_hot(robust[f"q_fdr|{tag(s)}"], robust[f"z|{tag(s)}"], level) for s in classe]
        )
    out["uniao_fdr_z_q05"] = np.logical_or.reduce(
        [legacy_fdr_hot(robust[f"z|{tag(s)}"].to_numpy(), 0.05) for s in classe]
    )
    combos = [(s, n) for s, _ in VARIABLES for n in NEIGHBORHOODS]
    out["nucleo_robusto"] = np.logical_and.reduce(
        [hot_label(robust[f"classe|{tag(s, n)}"]) for s, n in combos]
    )
    out["nucleo_robusto_fdr"] = np.logical_and.reduce(
        [hot_label(robust[f"classe_fdr|{tag(s, n)}"]) for s, n in combos]
    )
    any_hot = np.logical_or.reduce([hot_label(robust[f"classe|{tag(s, n)}"]) for s, n in combos])
    out["_nunca_hotspot"] = ~any_hot
    return out


def current_reference():
    """Definição atual do manuscrito (união Ai ∪ Pi sem FDR, 2020-2025)."""
    data = pd.read_csv(config.HOTSPOT_CSV_PATH, dtype={"CD_MUN": "string"},
                       usecols=["CD_MUN", "gi_bin", "gi_bin_pct"])
    hot = hot_label(data["gi_bin"]) | hot_label(data["gi_bin_pct"])
    return pd.Series(hot, index=data["CD_MUN"])


def definitions_table(period, robust, definitions, reference):
    total_area = robust["area_desmatada_km2"].sum()
    ref = reference.reindex(robust["CD_MUN"]).fillna(False).to_numpy(bool)
    rows = []
    for key, label in DEFINITION_LABELS.items():
        hot = definitions[key]
        union = (hot | ref).sum()
        rows.append(
            dict(
                periodo=period,
                definicao=key,
                descricao=label,
                n_municipios=int(hot.sum()),
                pct_area_desmatada=100 * robust.loc[hot, "area_desmatada_km2"].sum() / total_area,
                jaccard_vs_atual=(hot & ref).sum() / union if union else np.nan,
            )
        )
    return pd.DataFrame(rows)


def base_gi_table(period, first, last, municipalities, yearly, weights_cache):
    """Gi* base (Queen, 999 permutações) com pseudo-p e colunas no formato do arquivo atual."""
    frame = gi_robustness.attach_area(municipalities, yearly, first, last)
    sub = yearly[(yearly["year"] >= first) & (yearly["year"] <= last)]
    frame["n_poligonos"] = frame["CD_MUN"].map(sub.groupby("CD_MUN")["n_poligonos"].sum()).fillna(0).astype(int)
    weights = weights_cache.setdefault("queen", hotspots.build_contiguity_weights(frame))
    for short, column in VARIABLES:
        z, p = hotspots.compute_gi_star(frame, column, weights)
        suffix = "" if short == "area" else "_pct"
        frame[f"gi_z_score{suffix}"] = z
        frame[f"gi_p_value{suffix}"] = p
        frame[f"p_sim_{short}"] = p
        frame[f"p_bilateral_{short}"] = gi_robustness.bilateral_pseudo_p(p)
        frame[f"gi_bin{suffix}"] = hotspots.classify_hotspots(z, p)
        frame[f"q_fdr_{short}"] = gi_robustness.benjamini_hochberg(frame[f"p_bilateral_{short}"])
    return frame


def render_maps(frame, period, out_dir):
    projected = frame.to_crs(config.METRIC_CRS)
    visualization.render_hotspot_map_pil(
        projected, "gi_bin",
        f"Hotspots de desmatamento no Cerrado ({period})\nGetis-Ord Gi* sobre área desmatada acumulada por município",
        out_dir / f"mapa_hotspots_area_desmatada_{period.replace('-', '_')}.png",
    )
    visualization.render_hotspot_map_pil(
        projected, "gi_bin_pct",
        f"Hotspots de desmatamento no Cerrado ({period})\nGetis-Ord Gi* sobre % da área municipal desmatada",
        out_dir / f"mapa_hotspots_pct_desmatado_{period.replace('-', '_')}.png",
    )


def main(periods=None, make_maps=True):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    block = provenance.block_dir(1)
    periods = periods or config.ANALYSIS_PERIODS
    municipalities, yearly = gi_robustness.load_municipal_frame()
    reference = current_reference()
    tables, labels = [], None

    for period, (first, last) in periods.items():
        out_dir = block / period.replace("-", "_")
        out_dir.mkdir(parents=True, exist_ok=True)
        logger.info("Período %s", period)

        gi_robustness.main(
            first_year=first, last_year=last, out_dir=out_dir,
            subperiods=config.REVIEW_SUBPERIODS[period], fdr_source="pseudo",
            compare_original=(period == "2020-2025"),
        )
        robust = pd.read_csv(out_dir / "robustez_gi_municipios.csv", dtype={"CD_MUN": "string"})

        base = base_gi_table(period, first, last, municipalities, yearly, {})
        suffix = period.replace("-", "_")
        columns = [c for c in base.columns if c != "geometry"]
        base[columns].sort_values("gi_z_score", ascending=False).to_csv(
            block / f"municipios_hotspots_cerrado_{suffix}.csv", index=False, encoding="utf-8"
        )
        if make_maps:
            try:
                render_maps(base, period, out_dir)
            except Exception:  # a etapa gráfica não deve invalidar os números
                logger.exception("Falha ao gerar mapas de %s", period)

        definitions = build_definitions(robust)
        tables.append(definitions_table(period, robust, definitions, reference))

        flags = pd.DataFrame({"CD_MUN": robust["CD_MUN"]})
        for key in DEFINITION_LABELS:
            flags[f"hot|{period}|{key}"] = definitions[key]
        flags[f"nucleo_status|{period}"] = np.select(
            [definitions["nucleo_robusto"], definitions["_nunca_hotspot"]],
            ["Núcleo", "Nunca"], default="Intermediário",
        )
        labels = flags if labels is None else labels.merge(flags, on="CD_MUN", validate="one_to_one")

    labels["hot|atual|uniao_sem_fdr"] = labels["CD_MUN"].map(reference).fillna(False).astype(bool)
    labels.to_csv(block / "rotulos_municipais.csv", index=False, encoding="utf-8")
    pd.concat(tables, ignore_index=True).to_csv(
        block / "tabela_definicoes_hotspot.csv", index=False, encoding="utf-8"
    )

    provenance.log_decision(
        1,
        "p_sim do esda.G_Local (padrão alternative='directed') é unilateral; "
        "o p bilateral usado na FDR é min(1, 2·p_sim).",
    )
    provenance.log_decision(1, "FDR: Benjamini-Hochberg sobre o p bilateral derivado do pseudo-p (999 permutações, semente 42).")
    provenance.log_decision(
        1,
        "ATENÇÃO: com 999 permutações o menor p bilateral é 0,002; com 1.435 testes a FDR "
        "só consegue q ≥ ~0,002·1435/k, então q ≤ 0,01 não detecta nenhum município. "
        "A FDR sobre pseudo-p fica limitada pela resolução das permutações (aumentar o nº de permutações para explorar).",
    )
    provenance.log_decision(1, "Núcleo robusto: hot spot (classe, sem FDR) nas 8 combinações (4 vizinhanças × 2 variáveis); 'Nunca' = hot em nenhuma das 8.")
    provenance.log_decision(1, "Sub-períodos do centro de gravidade: 2020-22 × 2023-25 e 2021-23 × 2024-25; centros em EPSG:5880 e Albers; deslocamento plano e geodésico (GRS80) em km.")
    provenance.write_versions(1)
    logger.info("Bloco 1 concluído em %s", block)


if __name__ == "__main__":
    main()
