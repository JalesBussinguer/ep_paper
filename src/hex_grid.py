"""
Grade de hexágonos regulares de área exatamente igual (100 e 625 km²), gerada
no plano de uma projeção de área igual (`config.EQUAL_AREA_CRS`), e sua
interseção com os municípios recortados pelo Cerrado. A grade é compartilhada
pelo teste de MAUP do Gi* (bloco 3) e pelas métricas de paisagem (bloco 4).

Uso:
    python -m src.hex_grid
"""

import logging
import math

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from libpysal.weights import KNN, W

from . import aggregation, config, io_utils, provenance

logger = logging.getLogger(__name__)

SQRT3 = math.sqrt(3.0)


def size_tag(area_km2):
    return f"{int(round(area_km2))}km2"


def hexagon_side_m(area_km2):
    """Lado do hexágono regular: área = (3√3/2)·lado²."""
    return math.sqrt(2.0 * area_km2 * 1e6 / (3.0 * SQRT3))


def lattice_indices(bounds, side):
    """Faixas de colunas/linhas do reticulado (topo plano) que cobrem `bounds`."""
    min_x, min_y, max_x, max_y = bounds
    cols = np.arange(math.floor(min_x / (1.5 * side)) - 1, math.ceil(max_x / (1.5 * side)) + 2)
    rows = np.arange(math.floor(min_y / (SQRT3 * side)) - 1, math.ceil(max_y / (SQRT3 * side)) + 2)
    return cols, rows


def generate_hexagons(bounds, area_km2):
    """Hexágonos de topo plano; o centro de (col, row) é determinístico, sem deriva."""
    side = hexagon_side_m(area_km2)
    cols, rows = lattice_indices(bounds, side)
    col, row = np.meshgrid(cols, rows, indexing="ij")
    col, row = col.ravel(), row.ravel()
    cx = 1.5 * side * col
    cy = SQRT3 * side * (row + 0.5 * (col % 2))
    angles = np.radians(np.arange(0, 360, 60))
    xs = cx[:, None] + side * np.cos(angles)[None, :]
    ys = cy[:, None] + side * np.sin(angles)[None, :]
    coordinates = np.stack([xs, ys], axis=-1)
    polygons = shapely.polygons(coordinates)
    return col, row, polygons


def build_grid(area_km2, boundary, municipalities):
    """
    Retorna (hexágonos, peças). Hexágonos: todos os que tocam o bioma, com
    `frac_bioma` e município principal. Peças: hexágono ∩ município (recortados
    pelo bioma), as unidades usadas na agregação do PRODES.

    `boundary` e `municipalities` já devem estar em `config.EQUAL_AREA_CRS`.
    """
    col, row, polygons = generate_hexagons(boundary.bounds, area_km2)
    shapely.prepare(boundary)
    touching = shapely.intersects(polygons, boundary)
    col, row, polygons = col[touching], row[touching], polygons[touching]
    covered = shapely.covered_by(polygons, boundary)
    clipped = polygons.copy()
    if (~covered).any():
        clipped[~covered] = shapely.intersection(polygons[~covered], boundary)
    in_biome_km2 = shapely.area(clipped) / 1e6
    keep = in_biome_km2 > 1e-6
    col, row, polygons, clipped, in_biome_km2 = (
        col[keep], row[keep], polygons[keep], clipped[keep], in_biome_km2[keep]
    )

    hexes = gpd.GeoDataFrame(
        {
            "hex_id": np.arange(len(polygons)),
            "col": col,
            "row": row,
            "area_km2": shapely.area(polygons) / 1e6,
            "frac_bioma": in_biome_km2 / (shapely.area(polygons) / 1e6),
        },
        geometry=polygons,
        crs=config.EQUAL_AREA_CRS,
    )
    clipped_frame = gpd.GeoDataFrame(
        {"hex_id": hexes["hex_id"].to_numpy()}, geometry=clipped, crs=config.EQUAL_AREA_CRS
    )
    pieces = gpd.overlay(
        clipped_frame,
        municipalities[["CD_MUN", "geometry"]],
        how="intersection",
        keep_geom_type=True,
    )
    pieces["area_km2"] = pieces.geometry.area / 1e6
    pieces = pieces[pieces["area_km2"] > 1e-6].reset_index(drop=True)
    pieces.insert(0, "piece_id", np.arange(len(pieces)))

    main = (
        pieces.sort_values("area_km2", ascending=False)
        .drop_duplicates("hex_id")
        .set_index("hex_id")
    )
    total = pieces.groupby("hex_id")["area_km2"].sum()
    hexes["cd_mun_principal"] = hexes["hex_id"].map(main["CD_MUN"])
    hexes["frac_mun_principal"] = hexes["hex_id"].map(main["area_km2"] / total)
    hexes["filtro_bioma"] = hexes["frac_bioma"] >= config.HEX_MIN_FRAC_BIOME
    return hexes, pieces


def verify_equal_area(hexes, area_km2, sample=200, seed=0):
    """Área plana = alvo e, numa amostra, área elipsoidal ≈ alvo (confere a projeção)."""
    planar = hexes["area_km2"].to_numpy()
    if not np.allclose(planar, area_km2, rtol=1e-9):
        raise AssertionError(f"Hexágonos com área plana diferente de {area_km2} km²")
    from pyproj import Geod

    rng = np.random.default_rng(seed)
    chosen = hexes.iloc[rng.choice(len(hexes), size=min(sample, len(hexes)), replace=False)]
    geographic = chosen.to_crs("EPSG:4326")
    geod = Geod(ellps="GRS80")
    areas = np.array([abs(geod.geometry_area_perimeter(g)[0]) / 1e6 for g in geographic.geometry])
    return float(areas.min()), float(areas.max())


def lattice_weights(hexes):
    """Pesos binários de vizinhança Queen (6 vizinhos) a partir do reticulado.

    Hexágonos sem vizinho no conjunto são ligados ao vizinho mais próximo.
    """
    index = {(int(c), int(r)): i for i, (c, r) in enumerate(zip(hexes["col"], hexes["row"]))}
    neighbors = {}
    for i, (c, r) in enumerate(zip(hexes["col"].astype(int), hexes["row"].astype(int))):
        shift = 0 if c % 2 == 0 else 1
        around = [(c, r - 1), (c, r + 1), (c - 1, r - 1 + shift), (c - 1, r + shift),
                  (c + 1, r - 1 + shift), (c + 1, r + shift)]
        neighbors[i] = [index[n] for n in around if n in index]
    islands = [i for i, n in neighbors.items() if not n]
    if islands:
        centroids = np.column_stack([hexes.geometry.centroid.x, hexes.geometry.centroid.y])
        nearest = KNN(centroids, k=1).neighbors
        for i in islands:
            neighbors[i] = [nearest[i][0]]
    weights = W(neighbors, {i: [1.0] * len(n) for i, n in neighbors.items()}, silence_warnings=True)
    weights.transform = "B"
    return weights


def load_equal_area_layers():
    boundary = io_utils.load_cerrado_boundary()
    municipalities = aggregation.clip_municipalities_to_biome(
        io_utils.load_municipalities(), boundary
    ).reset_index(drop=True)
    boundary_ea = gpd.GeoSeries([boundary], crs=config.METRIC_CRS).to_crs(config.EQUAL_AREA_CRS).iloc[0]
    municipalities_ea = municipalities.to_crs(config.EQUAL_AREA_CRS)
    return boundary_ea, municipalities_ea


def grid_paths(area_km2):
    tag = size_tag(area_km2)
    return (
        config.LANDSCAPE_DIR / f"hex_celulas_{tag}.gpkg",
        config.LANDSCAPE_DIR / f"hex_pecas_{tag}.gpkg",
    )


def load_grid(area_km2):
    hexes_path, pieces_path = grid_paths(area_km2)
    return gpd.read_file(hexes_path), gpd.read_file(pieces_path)


def main(areas=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    config.LANDSCAPE_DIR.mkdir(parents=True, exist_ok=True)
    boundary, municipalities = load_equal_area_layers()
    stats = []
    for area in areas or config.HEX_AREAS_KM2:
        hexes, pieces = build_grid(area, boundary, municipalities)
        low, high = verify_equal_area(hexes, area)
        hexes_path, pieces_path = grid_paths(area)
        hexes.to_file(hexes_path, driver="GPKG")
        pieces.to_file(pieces_path, driver="GPKG")
        kept = hexes[hexes["filtro_bioma"]]
        municipalities_with_cells = kept["cd_mun_principal"].nunique()
        stats.append(
            dict(
                area_km2=area,
                lado_km=hexagon_side_m(area) / 1000,
                n_hexagonos_tocam_bioma=len(hexes),
                n_hexagonos_filtro_bioma=len(kept),
                n_municipios_total=len(municipalities),
                n_municipios_com_celula_principal=municipalities_with_cells,
                n_municipios_sem_celula=len(municipalities) - municipalities_with_cells,
                area_elipsoidal_min_km2=low,
                area_elipsoidal_max_km2=high,
            )
        )
        logger.info("Grade %s km²: %d hexágonos (%d após filtro de bioma)", area, len(hexes), len(kept))
    pd.DataFrame(stats).to_csv(config.LANDSCAPE_DIR / "filtros_grade.csv", index=False, encoding="utf-8")
    provenance.log_decision(
        3, "Grade: hexágonos regulares de topo plano (lado = √(2A/(3√3))), reticulado determinístico, "
        "em projeção Albers (string não conferida com a definição oficial; área igual verificada contra área elipsoidal GRS80).",
    )
    provenance.log_decision(3, "frac_mun_principal = área da maior peça hexágono∩município ÷ área do hexágono dentro do bioma.")
    provenance.log_decision(3, f"Filtro de bioma: frac_bioma ≥ {config.HEX_MIN_FRAC_BIOME}.")


if __name__ == "__main__":
    main()
