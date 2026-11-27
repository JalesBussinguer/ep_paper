"""
Robustez do Getis-Ord Gi*: autocorrelação global (Moran's I), sensibilidade à
definição de vizinhança, correção de testes múltiplos (FDR de Benjamini-
Hochberg) e estabilidade temporal dos hotspots (períodos e anos).

Uso:
    python -m src.gi_robustness
"""

import logging

import geopandas as gpd
import numpy as np
import pandas as pd
from esda.moran import Moran
from libpysal.weights import DistanceBand, KNN, Queen, higher_order, w_union
from libpysal.weights.util import min_threshold_distance
from pyproj import Geod
from scipy import stats
from shapely.geometry import Point

from . import aggregation, config, hotspots, io_utils

logger = logging.getLogger(__name__)

FDR_LEVELS = {0.10: 90, 0.05: 95, 0.01: 99}
PERIODS = {"2020-2022": (2020, 2022), "2023-2025": (2023, 2025)}


def load_municipal_frame():
    """Municípios recortados pelo Cerrado + áreas desmatadas por ano."""
    boundary = io_utils.load_cerrado_boundary()
    municipalities = aggregation.clip_municipalities_to_biome(
        io_utils.load_municipalities(), boundary
    ).reset_index(drop=True)
    yearly = pd.read_csv(config.YEARLY_MUNICIPAL_AREA_PATH, dtype={"CD_MUN": "string"})
    return municipalities, yearly


def attach_area(municipalities, yearly, first_year, last_year):
    subset = yearly[(yearly["year"] >= first_year) & (yearly["year"] <= last_year)]
    area = subset.groupby("CD_MUN")["area_km2"].sum()
    frame = municipalities.copy()
    frame["area_desmatada_km2"] = frame["CD_MUN"].map(area).fillna(0.0)
    frame["pct_area_desmatada"] = 100 * frame["area_desmatada_km2"] / frame["AREA_CERRADO_KM2"]
    return frame


def build_weights(municipalities):
    """Variantes de vizinhança, todas com pesos binários e Gi* com star=True."""
    queen = hotspots.build_contiguity_weights(municipalities)
    variants = {"Queen (base)": queen}

    queen_raw = Queen.from_dataframe(municipalities, use_index=False, silence_warnings=True)
    order_two = w_union(queen_raw, higher_order(queen_raw, 2, silence_warnings=True))
    order_two.transform = "B"
    variants["Queen de 2ª ordem"] = order_two

    knn = KNN.from_dataframe(municipalities, k=8, use_index=False)
    knn.transform = "B"
    variants["8 vizinhos mais próximos"] = knn

    points = np.column_stack(
        [municipalities.geometry.centroid.x, municipalities.geometry.centroid.y]
    )
    threshold = max(150_000.0, float(min_threshold_distance(points)) * 1.001)
    band = DistanceBand(points, threshold=threshold, binary=True, silence_warnings=True)
    band.transform = "B"
    variants[f"Banda de distância ({threshold / 1000:.0f} km)"] = band
    return variants


def two_sided_p(z):
    return 2 * stats.norm.sf(np.abs(z))


def bilateral_pseudo_p(p_sim):
    """
    p bilateral a partir do pseudo-p do `G_Local`. O esda usa por padrão
    `alternative='directed'` (unilateral, na direção do desvio observado), então
    o equivalente bilateral é 2·p_sim (limitado a 1).
    """
    return np.minimum(1.0, 2.0 * np.asarray(p_sim, dtype=float))


def benjamini_hochberg(p_values):
    p_values = np.asarray(p_values, dtype=float)
    order = np.argsort(p_values)
    ranked = p_values[order] * len(p_values) / (np.arange(len(p_values)) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def classify_fdr(z, p_values, p_source="z"):
    """
    Hotspots após correção FDR. `p_source="z"` (padrão, comportamento original)
    deriva o p bilateral do Z score; `p_source="pseudo"` usa o pseudo-p de
    permutação (convertido a bilateral), o mesmo p usado na classificação base.
    """
    raw = two_sided_p(z) if p_source == "z" else bilateral_pseudo_p(p_values)
    adjusted = benjamini_hochberg(raw)
    labels = np.full(len(z), "Não significante", dtype=object)
    resolved = np.zeros(len(z), dtype=bool)
    for alpha, level in sorted(FDR_LEVELS.items()):  # 0.01 primeiro
        hot = ~resolved & (z > 0) & (adjusted <= alpha)
        cold = ~resolved & (z < 0) & (adjusted <= alpha)
        labels[hot] = f"Hot Spot {level}%"
        labels[cold] = f"Cold Spot {level}%"
        resolved |= hot | cold
    return labels, adjusted


def is_hot(labels):
    return pd.Series(labels).astype(str).str.startswith("Hot").to_numpy()


def cohen_kappa(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    observed = (a == b).mean()
    expected = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return (observed - expected) / (1 - expected) if expected < 1 else np.nan


def run_gi(frame, column, weights):
    z, p = hotspots.compute_gi_star(frame, column, weights)
    labels = hotspots.classify_hotspots(z, p)
    return z, p, labels


def center_of_gravity(frame, crs):
    """Centro de gravidade da área desmatada: média ponderada dos centroides em `crs`."""
    centroids = frame.geometry.to_crs(crs).centroid
    weights = frame["area_desmatada_km2"].to_numpy()
    x = np.average(centroids.x, weights=weights)
    y = np.average(centroids.y, weights=weights)
    lon, lat = gpd.GeoSeries([Point(x, y)], crs=crs).to_crs("EPSG:4326").iloc[0].coords[0]
    return x, y, lon, lat


def center_shift_table(municipalities, yearly, subperiods):
    """Centros por sub-período e deslocamento (km) entre eles, em duas projeções."""
    geod = Geod(ellps="GRS80")
    rows = []
    names = list(subperiods)
    for crs_name, crs in (("EPSG:5880 (policônica)", config.METRIC_CRS),
                          ("Albers área igual", config.EQUAL_AREA_CRS)):
        centers = {}
        for period, (start, end) in subperiods.items():
            frame = attach_area(municipalities, yearly, start, end)
            centers[period] = center_of_gravity(frame, crs)
        first, last = centers[names[0]], centers[names[-1]]
        planar_km = float(np.hypot(last[0] - first[0], last[1] - first[1]) / 1000)
        _, _, geodesic_m = geod.inv(first[2], first[3], last[2], last[3])
        for period, (x, y, lon, lat) in centers.items():
            rows.append(
                dict(crs=crs_name, periodo=period, x_m=x, y_m=y, lon=lon, lat=lat,
                     deslocamento_plano_km=planar_km, deslocamento_geodesico_km=geodesic_m / 1000)
            )
    return pd.DataFrame(rows)


def main(first_year=None, last_year=None, out_dir=None, subperiods=None, fdr_source="z",
         compare_original=True):
    """
    Parâmetros:
        first_year, last_year: período da análise (padrão: todos os anos disponíveis).
        out_dir: pasta de saída (padrão: output/refinamento, saídas do manuscrito).
        subperiods: dict nome -> (início, fim) para estabilidade e centro de gravidade.
        fdr_source: "z" (original) ou "pseudo" (FDR sobre o pseudo-p de permutação).
    """
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    out_dir = out_dir or config.REFINED_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    subperiods = subperiods or PERIODS
    municipalities, yearly = load_municipal_frame()
    all_years = sorted(yearly["year"].unique())
    first_year = first_year or all_years[0]
    last_year = last_year or all_years[-1]
    years = [y for y in all_years if first_year <= y <= last_year]
    full = attach_area(municipalities, yearly, first_year, last_year)
    variants = build_weights(full)

    # 1. Moran's I global
    moran_rows = []
    queen_weights = hotspots.build_contiguity_weights(full)
    queen_weights.transform = "R"
    for column in ("area_desmatada_km2", "pct_area_desmatada"):
        for transform_name, values in (
            ("original", full[column].to_numpy()),
            ("log(1+x)", np.log1p(full[column].to_numpy())),
        ):
            np.random.seed(config.GI_STAR_SEED)
            moran = Moran(values, queen_weights, permutations=999)
            moran_rows.append(
                dict(
                    variavel=column,
                    transformacao=transform_name,
                    morans_i=moran.I,
                    esperado=moran.EI,
                    z_simulado=moran.z_sim,
                    p_simulado=moran.p_sim,
                )
            )
    pd.DataFrame(moran_rows).to_csv(out_dir / "robustez_gi_moran.csv", index=False, encoding="utf-8")

    # 2. Sensibilidade à vizinhança + FDR
    results = full[["CD_MUN", "NM_MUN", "SIGLA_UF", "area_desmatada_km2", "pct_area_desmatada"]].copy()
    summary_rows = []
    base_hot = {}
    for column, short in (("area_desmatada_km2", "area"), ("pct_area_desmatada", "pct")):
        for name, weights in variants.items():
            z, p, labels = run_gi(full, column, weights)
            fdr_labels, fdr_adjusted = classify_fdr(z, p, p_source=fdr_source)
            tag = f"{short}|{name}"
            results[f"z|{tag}"] = z
            results[f"p_sim|{tag}"] = p
            results[f"classe|{tag}"] = labels
            results[f"classe_fdr|{tag}"] = fdr_labels
            results[f"q_fdr|{tag}"] = fdr_adjusted
            hot, hot_fdr = is_hot(labels), is_hot(fdr_labels)
            if name == "Queen (base)":
                base_hot[short] = hot
            reference = base_hot[short]
            union = (hot | reference).sum()
            summary_rows.append(
                dict(
                    variavel=short,
                    vizinhanca=name,
                    n_hotspots=int(hot.sum()),
                    n_hotspots_fdr=int(hot_fdr.sum()),
                    n_hotspots_pvalor_perm_90=int(hot.sum()),
                    jaccard_vs_base=(hot & reference).sum() / union if union else np.nan,
                    kappa_vs_base=cohen_kappa(hot, reference),
                    n_cold=int(pd.Series(labels).astype(str).str.startswith("Cold").sum()),
                    vizinhos_medios=float(np.mean(list(weights.cardinalities.values()))),
                )
            )
    pd.DataFrame(summary_rows).to_csv(out_dir / "robustez_gi_vizinhanca.csv", index=False, encoding="utf-8")
    results.to_csv(out_dir / "robustez_gi_municipios.csv", index=False, encoding="utf-8")

    # Reprodução do Gi* original (sanidade; só vale para o período completo original)
    if compare_original:
        original = pd.read_csv(config.HOTSPOT_CSV_PATH, dtype={"CD_MUN": "string"}, usecols=["CD_MUN", "gi_bin"])
        merged = results.merge(original, on="CD_MUN")
        agreement = (merged["classe|area|Queen (base)"] == merged["gi_bin"]).mean()
        logger.info("Concordância com o Gi* original (área): %.4f", agreement)

    # 3. Estabilidade temporal
    queen = variants["Queen (base)"]
    period_rows = []
    period_labels = {}
    for period, (start, end) in subperiods.items():
        frame = attach_area(municipalities, yearly, start, end)
        for column, short in (("area_desmatada_km2", "area"), ("pct_area_desmatada", "pct")):
            z, p, labels = run_gi(frame, column, queen)
            period_labels[(period, short)] = (z, labels)
            period_rows.append(
                dict(
                    periodo=period,
                    variavel=short,
                    n_hotspots=int(is_hot(labels).sum()),
                    area_total_km2=float(frame["area_desmatada_km2"].sum()),
                )
            )
    persistence = full[["CD_MUN", "NM_MUN", "SIGLA_UF"]].copy()
    first_name, last_name = list(subperiods)[0], list(subperiods)[-1]
    for short in ("area", "pct"):
        first = is_hot(period_labels[(first_name, short)][1])
        second = is_hot(period_labels[(last_name, short)][1])
        persistence[f"status_{short}"] = np.select(
            [first & second, second & ~first, first & ~second],
            ["Persistente", f"Emergente (só {last_name})", f"Desaparece (só {first_name})"],
            default="Sem hotspot",
        )
        persistence[f"z_{first_name.replace('-', '_')}_{short}"] = period_labels[(first_name, short)][0]
        persistence[f"z_{last_name.replace('-', '_')}_{short}"] = period_labels[(last_name, short)][0]
        period_rows.append(
            dict(
                periodo="Sobreposição", variavel=short,
                n_hotspots=int((first & second).sum()),
                area_total_km2=(first & second).sum() / max((first | second).sum(), 1),
            )
        )

    yearly_hot = {}
    for year in years:
        frame = attach_area(municipalities, yearly, year, year)
        z, p, labels = run_gi(frame, "area_desmatada_km2", queen)
        yearly_hot[year] = is_hot(labels)
        period_rows.append(
            dict(periodo=str(year), variavel="area", n_hotspots=int(yearly_hot[year].sum()),
                 area_total_km2=float(frame["area_desmatada_km2"].sum()))
        )
    persistence["anos_como_hotspot"] = np.sum([yearly_hot[y] for y in years], axis=0)
    persistence["area_total_km2"] = full["area_desmatada_km2"].to_numpy()
    persistence.sort_values("anos_como_hotspot", ascending=False).to_csv(
        out_dir / "robustez_gi_estabilidade_municipios.csv", index=False, encoding="utf-8"
    )
    pd.DataFrame(period_rows).to_csv(
        out_dir / "robustez_gi_periodos.csv", index=False, encoding="utf-8"
    )

    # Deslocamento do centro de gravidade da área desmatada (lon/lat no padrão original)
    centroids = municipalities.geometry.centroid.to_crs("EPSG:4326")
    shift_rows = []
    for period, (start, end) in subperiods.items():
        frame = attach_area(municipalities, yearly, start, end)
        weights_area = frame["area_desmatada_km2"].to_numpy()
        point = (np.average(centroids.x, weights=weights_area), np.average(centroids.y, weights=weights_area))
        shift_rows.append(dict(periodo=period, lon=point[0], lat=point[1]))
    shift = pd.DataFrame(shift_rows)
    shift.to_csv(out_dir / "robustez_gi_centro_gravidade.csv", index=False, encoding="utf-8")
    center_shift_table(municipalities, yearly, subperiods).to_csv(
        out_dir / "robustez_gi_centro_gravidade_km.csv", index=False, encoding="utf-8"
    )
    logger.info("Robustez do Gi* concluída")


if __name__ == "__main__":
    main()
