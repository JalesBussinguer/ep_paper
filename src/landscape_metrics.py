"""
Métricas de paisagem (PLAND, LPI, ED) por hexágono de área igual, em 2019 e
2025, a partir dos rasters MapBiomas Coleção 4 (10 m, EPSG:4326).

Para cada hexágono (recortado pelo bioma) o raster de cada ano é lido numa
janela, reprojetado por vizinho mais próximo para a projeção de área igual em
pixels de 10 m exatos e mascarado pelo hexágono. Classe focal: vegetação nativa
(`config.LANDSCAPE_NATIVE_CODES`). NoData (0, 27, 91) e pixels fora do
hexágono/bioma saem da paisagem; a borda da paisagem e as bordas com NoData NÃO
contam como borda de fragmento. A ED mede só borda nativo/não nativo.

Todas as variantes saem de uma única leitura: grão 10 m ou 30 m (maioria 3×3 do
mapa binarizado), vizinhança de 8 ou 4 e classe nativa com ou sem 23/29/32.

Uso:
    python -m src.landscape_metrics viability
    python -m src.landscape_metrics run [100|625]
"""

import logging
import math
import sys
import time

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely
from affine import Affine
from joblib import Parallel, delayed
from rasterio.features import geometry_mask
from rasterio.warp import Resampling, reproject, transform_bounds
from rasterio.windows import Window, from_bounds
from scipy import ndimage

from . import config, hex_grid, provenance

logger = logging.getLogger(__name__)

YEARS = (2019, 2025)
OUTSIDE = 255
RES_M = 10.0
CHUNK = 40

VARIANTS = {
    "10m_n8_nativa": dict(grain=10, rule=8, strict=False),
    "10m_n4_nativa": dict(grain=10, rule=4, strict=False),
    "10m_n8_estrita": dict(grain=10, rule=8, strict=True),
    "30m_n8_nativa": dict(grain=30, rule=8, strict=False),
}


def lookup_table(strict):
    table = np.zeros(256, dtype=np.uint8)
    codes = config.LANDSCAPE_NATIVE_CODES_STRICT if strict else config.LANDSCAPE_NATIVE_CODES
    table[list(codes)] = 1
    table[list(config.LANDSCAPE_NODATA_CODES)] = OUTSIDE
    table[OUTSIDE] = OUTSIDE
    return table


def majority_blocks(binary, factor=3):
    """Maioria entre os pixels válidos de cada bloco factor×factor (empate → não nativo)."""
    rows, cols = (binary.shape[0] // factor) * factor, (binary.shape[1] // factor) * factor
    blocks = binary[:rows, :cols].reshape(rows // factor, factor, cols // factor, factor)
    native = (blocks == 1).sum(axis=(1, 3))
    other = (blocks == 0).sum(axis=(1, 3))
    out = np.where(native > other, 1, 0).astype(np.uint8)
    out[(native + other) == 0] = OUTSIDE
    return out


def patch_metrics(binary, res_m, rule):
    """PLAND, LPI, ED (m/ha) e nº de fragmentos da classe 1 numa matriz {0, 1, OUTSIDE}."""
    valid = binary != OUTSIDE
    n_valid = int(valid.sum())
    if n_valid == 0:
        return dict(pland=np.nan, lpi=np.nan, ed=np.nan, n_patches=0, n_valid_px=0)
    native = binary == 1
    structure = np.ones((3, 3), dtype=int) if rule == 8 else None
    labels, n_patches = ndimage.label(native, structure=structure)
    largest = int(np.bincount(labels.ravel())[1:].max()) if n_patches else 0
    horizontal = (binary[:, :-1] != binary[:, 1:]) & valid[:, :-1] & valid[:, 1:]
    vertical = (binary[:-1, :] != binary[1:, :]) & valid[:-1, :] & valid[1:, :]
    edge_m = (int(horizontal.sum()) + int(vertical.sum())) * res_m
    area_ha = n_valid * res_m * res_m / 10_000.0
    return dict(
        pland=100.0 * int(native.sum()) / n_valid,
        lpi=100.0 * largest / n_valid,
        ed=edge_m / area_ha,
        n_patches=int(n_patches),
        n_valid_px=n_valid,
    )


def read_hex_raster(dataset, geometry):
    """Classes MapBiomas do hexágono em pixels de 10 m na projeção de área igual."""
    min_x, min_y, max_x, max_y = geometry.bounds
    x0 = math.floor(min_x / RES_M) * RES_M
    y1 = math.ceil(max_y / RES_M) * RES_M
    width = int(math.ceil((max_x - x0) / RES_M))
    height = int(math.ceil((y1 - min_y) / RES_M))
    transform = Affine(RES_M, 0, x0, 0, -RES_M, y1)

    west, south, east, north = transform_bounds(
        config.EQUAL_AREA_CRS, dataset.crs, x0, y1 - height * RES_M, x0 + width * RES_M, y1, densify_pts=21
    )
    window = from_bounds(west, south, east, north, transform=dataset.transform)
    col_off = max(0, int(math.floor(window.col_off)) - 2)
    row_off = max(0, int(math.floor(window.row_off)) - 2)
    col_end = min(dataset.width, int(math.ceil(window.col_off + window.width)) + 2)
    row_end = min(dataset.height, int(math.ceil(window.row_off + window.height)) + 2)
    window = Window(col_off, row_off, col_end - col_off, row_end - row_off)
    source = dataset.read(1, window=window)

    destination = np.full((height, width), OUTSIDE, dtype=np.uint8)
    reproject(
        source=source,
        destination=destination,
        src_transform=dataset.window_transform(window),
        src_crs=dataset.crs,
        dst_transform=transform,
        dst_crs=config.EQUAL_AREA_CRS,
        resampling=Resampling.nearest,
        dst_nodata=OUTSIDE,
        init_dest_nodata=True,
    )
    inside = geometry_mask([geometry], out_shape=(height, width), transform=transform, invert=True)
    return destination, inside


def hex_year_metrics(codes, inside):
    """Todas as variantes para um hexágono e ano; devolve lista de registros."""
    nodata_codes = np.isin(codes, config.LANDSCAPE_NODATA_CODES) & inside
    pct_nodata = 100.0 * nodata_codes.sum() / max(int(inside.sum()), 1)
    records = []
    cache = {}
    for name, spec in VARIANTS.items():
        key = (spec["strict"], spec["grain"])
        if key not in cache:
            binary = lookup_table(spec["strict"])[np.where(inside, codes, OUTSIDE)]
            cache[key] = majority_blocks(binary) if spec["grain"] == 30 else binary
        res = RES_M * (3 if spec["grain"] == 30 else 1)
        metrics = patch_metrics(cache[key], res, spec["rule"])
        metrics.update(variante=name, pct_nodata=pct_nodata)
        records.append(metrics)
    return records


def process_chunk(records):
    """`records`: lista de (hex_id, wkb do hexágono recortado em área igual)."""
    paths = {
        year: config.MAPBIOMAS_DIR / config.MAPBIOMAS_RASTER_PATTERN.format(year=year) for year in YEARS
    }
    datasets = {year: rasterio.open(path) for year, path in paths.items()}
    rows = []
    try:
        for hex_id, wkb in records:
            geometry = shapely.from_wkb(wkb)
            for year, dataset in datasets.items():
                codes, inside = read_hex_raster(dataset, geometry)
                for record in hex_year_metrics(codes, inside):
                    record.update(hex_id=hex_id, ano=year)
                    rows.append(record)
    finally:
        for dataset in datasets.values():
            dataset.close()
    return pd.DataFrame(rows)


def clipped_records(area_km2, hex_ids=None):
    """Hexágonos filtrados (frac_bioma), recortados pelo bioma, prontos para o worker."""
    hexes, _ = hex_grid.load_grid(area_km2)
    hexes = hexes[hexes["filtro_bioma"]]
    if hex_ids is not None:
        hexes = hexes[hexes["hex_id"].isin(hex_ids)]
    boundary, _ = hex_grid.load_equal_area_layers()
    shapely.prepare(boundary)
    geometries = hexes.geometry.to_numpy()
    covered = shapely.covered_by(geometries, boundary)
    clipped = geometries.copy()
    if (~covered).any():
        clipped[~covered] = shapely.intersection(geometries[~covered], boundary)
    wkbs = shapely.to_wkb(clipped)
    return list(zip(hexes["hex_id"].astype(int).tolist(), wkbs))


def viability(n_total=200, seed=None, area_km2=100.0, n_workers=1):
    """Mede o tempo a 10 m em hexágonos sorteados (metade em municípios hotspot) e extrapola."""
    seed = seed or config.LANDSCAPE_SEED
    hexes, _ = hex_grid.load_grid(area_km2)
    hexes = hexes[hexes["filtro_bioma"]]
    flags = pd.read_csv(provenance.block_dir(1) / "rotulos_municipais.csv", dtype={"CD_MUN": "string"})
    hot = set(flags.loc[flags[f"hot|{config.MAIN_PERIOD}|uniao_sem_fdr"], "CD_MUN"])
    is_hot = hexes["cd_mun_principal"].isin(hot)
    rng = np.random.default_rng(seed)
    chosen = np.concatenate(
        [
            rng.choice(hexes.loc[is_hot, "hex_id"].to_numpy(), n_total // 2, replace=False),
            rng.choice(hexes.loc[~is_hot, "hex_id"].to_numpy(), n_total - n_total // 2, replace=False),
        ]
    )
    records = clipped_records(area_km2, hex_ids=set(chosen.tolist()))
    start = time.time()
    table = process_chunk(records)
    elapsed = time.time() - start
    per_hex = elapsed / len(records)
    total_hexes = len(hexes)
    report = dict(
        grade_km2=area_km2, n_hexagonos_teste=len(records), tempo_teste_s=elapsed,
        s_por_hexagono_1_processo=per_hex, n_hexagonos_bioma=total_hexes,
        horas_estimadas_1_processo=per_hex * total_hexes / 3600,
        horas_estimadas_12_processos=per_hex * total_hexes / 3600 / 12,
    )
    out = config.LANDSCAPE_DIR
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([report]).to_csv(out / f"viabilidade_{hex_grid.size_tag(area_km2)}.csv", index=False, encoding="utf-8")
    table.to_csv(out / f"viabilidade_metricas_{hex_grid.size_tag(area_km2)}.csv", index=False, encoding="utf-8")
    return report, table


def run(area_km2, n_jobs=12, max_hexes=None):
    """Calcula as métricas de todos os hexágonos filtrados (retomável por bloco)."""
    tag = hex_grid.size_tag(area_km2)
    cache = config.LANDSCAPE_DIR / f"cache_metricas_{tag}"
    cache.mkdir(parents=True, exist_ok=True)
    records = clipped_records(area_km2)[:max_hexes]
    chunks = [records[i:i + CHUNK] for i in range(0, len(records), CHUNK)]
    pending = [(i, c) for i, c in enumerate(chunks) if not (cache / f"chunk_{i:05d}.csv").exists()]
    logger.info("%s: %d hexágonos, %d blocos (%d pendentes)", tag, len(records), len(chunks), len(pending))

    def work(index, chunk):
        process_chunk(chunk).to_csv(cache / f"chunk_{index:05d}.csv", index=False)

    start = time.time()
    Parallel(n_jobs=n_jobs, verbose=5)(delayed(work)(i, c) for i, c in pending)
    logger.info("Métricas %s em %.1f min", tag, (time.time() - start) / 60)
    table = pd.concat([pd.read_csv(p) for p in sorted(cache.glob("chunk_*.csv"))], ignore_index=True)
    for grain in (10, 30):
        part = table[table["variante"].str.startswith(f"{grain}m")]
        part.to_csv(config.LANDSCAPE_DIR / f"hex_metricas_{tag}_{grain}m.csv", index=False, encoding="utf-8")
    return table


def main(command="viability", argument=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    if command == "viability":
        report, _ = viability(area_km2=float(argument or 100.0))
        logger.info("Viabilidade: %s", report)
    elif command == "run":
        run(float(argument or 100.0))
        provenance.write_versions(4)
    else:
        raise SystemExit(f"Comando desconhecido: {command}")


if __name__ == "__main__":
    main(*(sys.argv[1:3]))
