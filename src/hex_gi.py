"""
Bloco 3 da resposta ao parecer: Gi* em hexágonos de área igual (teste de MAUP).

Etapas:
1. agrega o PRODES por peça (hexágono ∩ município) e ano, numa só passagem
   pelos polígonos, para as duas grades;
2. Gi* sobre a área desmatada de cada hexágono (Queen, 6 vizinhos, 999
   permutações, semente 42) e FDR sobre o pseudo-p bilateral;
3. compara com o Gi* municipal: % da área em hotspots, município "hotspot por
   hexágono" (≥ 50% da sua área desmatada em hexágonos hotspot) e Jaccard.

Uso:
    python -m src.hex_gi [aggregate|gi|compare]
"""

import logging
import sys
import time

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from . import aggregation, config, gi_robustness, hex_grid, hotspots, io_utils, provenance  # noqa: E402

logger = logging.getLogger(__name__)

HEX_DEFINITIONS = {
    "sem_fdr": "Gi* hexágono, qualquer nível, sem FDR",
    "fdr_q10": "Gi* hexágono, FDR pseudo-p q ≤ 0,10",
    "fdr_q05": "Gi* hexágono, FDR pseudo-p q ≤ 0,05",
    "fdr_q01": "Gi* hexágono, FDR pseudo-p q ≤ 0,01",
}
# definição do hexágono -> chave da definição municipal equivalente (bloco 1)
MUNICIPAL_MATCH = {
    "sem_fdr": "uniao_sem_fdr",
    "fdr_q10": "uniao_fdr_q10",
    "fdr_q05": "uniao_fdr_q05",
    "fdr_q01": "uniao_fdr_q01",
}


def pieces_year_path(area_km2):
    return config.LANDSCAPE_DIR / f"prodes_peca_ano_{hex_grid.size_tag(area_km2)}.csv"


def aggregate_prodes(areas=None):
    """Uma passagem pelo PRODES, acumulando área por (peça, ano) em cada grade."""
    areas = areas or config.HEX_AREAS_KM2
    grids = {area: hex_grid.load_grid(area)[1] for area in areas}
    parts = {area: [] for area in areas}
    start = time.time()
    for number, chunk in enumerate(
        io_utils.iter_deforestation_polygon_chunks(metric_crs=config.EQUAL_AREA_CRS), start=1
    ):
        for area, pieces in grids.items():
            for part in aggregation.iter_polygon_intersections([chunk], pieces, unit_id="piece_id"):
                parts[area].append(
                    part.groupby(["piece_id", "year"], as_index=False)["area_km2"].sum()
                )
        logger.info("Bloco %d agregado (%.1f min)", number, (time.time() - start) / 60)
    for area in areas:
        table = pd.concat(parts[area]).groupby(["piece_id", "year"], as_index=False)["area_km2"].sum()
        pieces = grids[area][["piece_id", "hex_id", "CD_MUN"]]
        table = table.merge(pieces, on="piece_id", validate="many_to_one")
        table.to_csv(pieces_year_path(area), index=False, encoding="utf-8")
    provenance.log_decision(
        3, "PRODES reprojetado para a projeção de área igual e interseccionado com as peças hexágono∩município "
        "(recortadas pelo bioma); a área de hexágonos e municípios sai das mesmas peças.",
    )


def area_check_against_5880(area_km2):
    """Compara a área desmatada municipal em Albers (peças) com a de EPSG:5880 (saídas atuais)."""
    pieces = pd.read_csv(pieces_year_path(area_km2), dtype={"CD_MUN": "string"})
    pieces = pieces[(pieces["year"] >= 2020) & (pieces["year"] <= 2025)]
    albers = pieces.groupby("CD_MUN")["area_km2"].sum().rename("area_albers_km2")
    yearly = pd.read_csv(config.YEARLY_MUNICIPAL_AREA_PATH, dtype={"CD_MUN": "string"})
    yearly = yearly[(yearly["year"] >= 2020) & (yearly["year"] <= 2025)]
    policonica = yearly.groupby("CD_MUN")["area_km2"].sum().rename("area_5880_km2")
    table = pd.concat([albers, policonica], axis=1).fillna(0.0).reset_index()
    table["dif_km2"] = table["area_albers_km2"] - table["area_5880_km2"]
    table["dif_pct"] = 100 * table["dif_km2"] / table["area_5880_km2"].where(table["area_5880_km2"] > 0)
    return table


def hex_area_frame(hexes, pieces_year, first, last):
    subset = pieces_year[(pieces_year["year"] >= first) & (pieces_year["year"] <= last)]
    area = subset.groupby("hex_id")["area_km2"].sum()
    frame = hexes.copy()
    frame["area_desmatada_km2"] = frame["hex_id"].map(area).fillna(0.0)
    return frame


def classify(z, p_sim, base_labels):
    """Indicadores de hotspot por definição (bool) a partir do Gi* do hexágono."""
    bilateral = gi_robustness.bilateral_pseudo_p(p_sim)
    q = gi_robustness.benjamini_hochberg(bilateral)
    flags = {"sem_fdr": gi_robustness.is_hot(base_labels)}
    for level, name in ((0.10, "fdr_q10"), (0.05, "fdr_q05"), (0.01, "fdr_q01")):
        flags[name] = (z > 0) & (q <= level)
    return flags, bilateral, q


def run_gi(areas=None, periods=None):
    areas = areas or config.HEX_AREAS_KM2
    periods = periods or config.ANALYSIS_PERIODS
    out = provenance.block_dir(3)
    results = {}
    for area in areas:
        tag = hex_grid.size_tag(area)
        hexes, _pieces = hex_grid.load_grid(area)
        retained = hexes[hexes["filtro_bioma"]].reset_index(drop=True)
        pieces_year = pd.read_csv(pieces_year_path(area), dtype={"CD_MUN": "string"})
        weights = hex_grid.lattice_weights(retained)
        for period, (first, last) in periods.items():
            frame = hex_area_frame(retained, pieces_year, first, last)
            z, p = hotspots.compute_gi_star(frame, "area_desmatada_km2", weights)
            labels = hotspots.classify_hotspots(z, p)
            flags, bilateral, q = classify(z, p, labels)
            table = pd.DataFrame(
                dict(
                    hex_id=frame["hex_id"], cd_mun_principal=frame["cd_mun_principal"],
                    frac_mun_principal=frame["frac_mun_principal"],
                    area_desmatada_km2=frame["area_desmatada_km2"],
                    gi_z_score=z, p_sim=p, p_bilateral=bilateral, q_fdr=q, gi_bin=labels,
                    **{f"hot_{name}": flag for name, flag in flags.items()},
                )
            )
            table.to_csv(out / f"hex_gi_{tag}_{period.replace('-', '_')}.csv", index=False, encoding="utf-8")
            results[(area, period)] = (frame, table)
            logger.info("%s %s: %s", tag, period, {k: int(v.sum()) for k, v in flags.items()})
    provenance.log_decision(
        3, "Gi* em hexágonos: variável = área desmatada PRODES (área igual: fração ≈ área); Queen de 6 vizinhos pelo reticulado; "
        f"{config.GI_STAR_PERMUTATIONS} permutações, semente {config.GI_STAR_SEED}; p bilateral = min(1, 2·p_sim); FDR de Benjamini-Hochberg sobre esse p.",
    )
    provenance.log_decision(3, "Hexágonos analisados: frac_bioma ≥ 0,90; a área desmatada dos hexágonos de borda descartados fica fora do Gi* (ver `cobertura_filtro_bioma.csv`).")
    return results


def municipal_flags(period):
    flags = pd.read_csv(provenance.block_dir(1) / "rotulos_municipais.csv", dtype={"CD_MUN": "string"})
    robust = pd.read_csv(
        provenance.block_dir(1) / period.replace("-", "_") / "robustez_gi_municipios.csv", dtype={"CD_MUN": "string"}
    )
    area_only = {
        "sem_fdr": gi_robustness.is_hot(robust["classe|area|Queen (base)"]),
        "fdr_q10": (robust["z|area|Queen (base)"] > 0) & (robust["q_fdr|area|Queen (base)"] <= 0.10),
        "fdr_q05": (robust["z|area|Queen (base)"] > 0) & (robust["q_fdr|area|Queen (base)"] <= 0.05),
        "fdr_q01": (robust["z|area|Queen (base)"] > 0) & (robust["q_fdr|area|Queen (base)"] <= 0.01),
    }
    union = {name: flags[f"hot|{period}|{key}"].to_numpy(bool) for name, key in MUNICIPAL_MATCH.items()}
    municipal = pd.DataFrame({"CD_MUN": flags["CD_MUN"]})
    for name in HEX_DEFINITIONS:
        municipal[f"mun_uniao_{name}"] = union[name]
        municipal[f"mun_area_{name}"] = np.asarray(area_only[name], dtype=bool)
    return municipal.merge(robust[["CD_MUN", "area_desmatada_km2"]], on="CD_MUN", validate="one_to_one")


def jaccard(a, b):
    union = (a | b).sum()
    return (a & b).sum() / union if union else np.nan


def compare(results=None, threshold=None):
    threshold = threshold or config.HEX_HOTSPOT_MUNICIPALITY_SHARE
    out = provenance.block_dir(3)
    rows, share_tables, coverage = [], [], []
    for area in config.HEX_AREAS_KM2:
        tag = hex_grid.size_tag(area)
        hexes, pieces = hex_grid.load_grid(area)
        pieces_year = pd.read_csv(pieces_year_path(area), dtype={"CD_MUN": "string"})
        retained_ids = set(hexes.loc[hexes["filtro_bioma"], "hex_id"])
        for period, (first, last) in config.ANALYSIS_PERIODS.items():
            table = pd.read_csv(out / f"hex_gi_{tag}_{period.replace('-', '_')}.csv", dtype={"cd_mun_principal": "string"})
            subset = pieces_year[(pieces_year["year"] >= first) & (pieces_year["year"] <= last)]
            total_biome = subset["area_km2"].sum()
            retained_total = subset[subset["hex_id"].isin(retained_ids)]["area_km2"].sum()
            coverage.append(dict(grade=tag, periodo=period, area_total_bioma_km2=total_biome,
                                 area_hexagonos_filtrados_km2=retained_total,
                                 pct_coberto_pelo_filtro=100 * retained_total / total_biome))
            municipal = municipal_flags(period)
            by_mun_total = subset.groupby("CD_MUN")["area_km2"].sum()
            for name, description in HEX_DEFINITIONS.items():
                hot_hexes = set(table.loc[table[f"hot_{name}"], "hex_id"])
                hot_area = subset[subset["hex_id"].isin(hot_hexes)]["area_km2"].sum()
                in_hot = subset[subset["hex_id"].isin(hot_hexes)].groupby("CD_MUN")["area_km2"].sum()
                share = (in_hot.reindex(by_mun_total.index).fillna(0.0) / by_mun_total.where(by_mun_total > 0)).rename("share")
                frame = municipal.merge(share.reset_index(), on="CD_MUN", how="left")
                frame["share"] = frame["share"].fillna(0.0)
                by_hex = (frame["share"] >= threshold).to_numpy()
                frame["hotspot_por_hexagono"] = by_hex
                frame.insert(0, "grade", tag)
                frame.insert(1, "periodo", period)
                frame.insert(2, "definicao_hexagono", name)
                share_tables.append(frame)
                for kind in ("uniao", "area"):
                    municipal_hot = frame[f"mun_{kind}_{name}"].to_numpy(bool)
                    mun_hot_area = frame.loc[municipal_hot, "area_desmatada_km2"].sum()
                    rows.append(
                        dict(
                            grade=tag, periodo=period, definicao_hexagono=name, descricao=description,
                            referencia_municipal=f"Gi* municipal ({'união Ai∪Pi' if kind == 'uniao' else 'só área'})",
                            n_hexagonos_hotspot=len(hot_hexes),
                            pct_area_em_hexagonos_hotspot_do_filtro=100 * hot_area / retained_total if retained_total else np.nan,
                            pct_area_em_hexagonos_hotspot_do_bioma=100 * hot_area / total_biome,
                            n_municipios_hotspot=int(municipal_hot.sum()),
                            pct_area_em_municipios_hotspot=100 * mun_hot_area / frame["area_desmatada_km2"].sum(),
                            limiar_share_municipio=threshold,
                            n_municipios_hotspot_por_hexagono=int(by_hex.sum()),
                            jaccard_municipios=jaccard(by_hex, municipal_hot),
                        )
                    )
    pd.DataFrame(rows).to_csv(out / "comparacao_hex_municipio.csv", index=False, encoding="utf-8")
    pd.concat(share_tables).to_csv(out / "municipios_hotspot_por_hexagono.csv", index=False, encoding="utf-8")
    pd.DataFrame(coverage).drop_duplicates().to_csv(out / "cobertura_filtro_bioma.csv", index=False, encoding="utf-8")
    provenance.log_decision(
        3, f"Município 'hotspot por hexágono': ≥ {threshold:.0%} da sua área desmatada (período) em hexágonos hotspot; "
        "comparado (Jaccard) com o Gi* municipal da mesma definição de FDR, tanto união Ai∪Pi quanto só área.",
    )
    return pd.DataFrame(rows)


def make_map(area=100.0, period="2021-2025", definition="fdr_q10"):
    """Hexágonos hotspot sobre o contorno dos municípios hotspot (união, mesma regra de FDR)."""
    out = provenance.block_dir(3)
    tag = hex_grid.size_tag(area)
    hexes, _ = hex_grid.load_grid(area)
    table = pd.read_csv(out / f"hex_gi_{tag}_{period.replace('-', '_')}.csv")
    hexes = hexes.merge(table[["hex_id", "gi_z_score", f"hot_{definition}"]], on="hex_id", how="inner")
    boundary, municipalities = hex_grid.load_equal_area_layers()
    flags = municipal_flags(period)
    hot_codes = flags.loc[flags[f"mun_uniao_{definition}"], "CD_MUN"]
    hot_municipalities = municipalities[municipalities["CD_MUN"].isin(hot_codes)]
    fig, ax = plt.subplots(figsize=(9, 9))
    gpd.GeoSeries([boundary], crs=config.EQUAL_AREA_CRS).boundary.plot(ax=ax, color="black", linewidth=0.5)
    hexes[~hexes[f"hot_{definition}"]].plot(ax=ax, color="#EEEEEE", edgecolor="none")
    hexes[hexes[f"hot_{definition}"]].plot(ax=ax, column="gi_z_score", cmap="YlOrRd", edgecolor="none", legend=True,
                                          legend_kwds={"shrink": 0.5, "label": "Gi* z (hexágonos hotspot)"})
    hot_municipalities.boundary.plot(ax=ax, color="#1B4F72", linewidth=0.5)
    ax.set_title(f"Gi* em hexágonos de {int(area)} km² ({period}, {HEX_DEFINITIONS[definition]})\n"
                 "contorno azul: municípios hotspot (Gi* municipal, mesma regra)", fontsize=10)
    ax.set_axis_off()
    path = out / f"mapa_hex_{tag}_{period.replace('-', '_')}_{definition}.png"
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return path


def main(step=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    config.LANDSCAPE_DIR.mkdir(parents=True, exist_ok=True)
    if step in (None, "aggregate"):
        aggregate_prodes()
        area_check_against_5880(config.HEX_AREAS_KM2[0]).to_csv(
            provenance.block_dir(3) / "area_desmatada_municipio_albers_vs_5880.csv", index=False, encoding="utf-8"
        )
    if step in (None, "gi"):
        run_gi()
    if step in (None, "compare"):
        compare()
        for period in config.ANALYSIS_PERIODS:
            make_map(period=period)
    provenance.write_versions(3)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
