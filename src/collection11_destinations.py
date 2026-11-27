"""
Bloco 5 da resposta ao parecer: destinos da conversão com a Coleção 11 do
MapBiomas (30 m), que separa soja de outras lavouras.

1. `extract`: para cada fragmento PRODES da amostra, lê a trajetória C4 (10 m)
   de cada pixel (regra do centro do pixel, como em `pixel_extraction`),
   identifica os pixels convertidos (natural em t−1 → antrópico, como em
   `pixel_analysis.time_to_conversion`) e lê a classe C11 no CENTRO do pixel de
   10 m no 1º ano antrópico e em 2025. Agrega por (fragmento, trajetória C4,
   classe C11 no 1º ano, classe C11 em 2025).
2. `tables`: tabelas hotspot × controle (pesos de Horvitz-Thompson, bootstrap por
   município, permutação, V de Cramér), com e sem 2020, o cruzamento C4 × C11 e a
   mistura de resolução.

Uso:
    python -m src.collection11_destinations extract
    python -m src.collection11_destinations tables [definição ...]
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
from joblib import Parallel, delayed
from rasterio.features import geometry_mask
from rasterio.warp import transform as warp_transform
from rasterio.windows import Window

from . import config
from . import hotspot_definitions as hd
from . import mapbiomas_legend_c11 as c11
from . import pixel_analysis as pa
from . import provenance
from .pixel_extraction import YEARS, raster_paths

logger = logging.getLogger(__name__)

CHUNK_SIZE = 200
COUNTS_NAME = "contagens_c4_c11.csv.gz"


def c11_paths():
    return {
        year: config.MAPBIOMAS_C11_DIR / config.MAPBIOMAS_C11_RASTER_PATTERN.format(year=year)
        for year in config.MAPBIOMAS_C11_YEARS
    }


def window_for(dataset, min_x, min_y, max_x, max_y, pad=1):
    """Janela do raster que cobre a caixa (nas coordenadas do raster), limitada às bordas."""
    inverse = ~dataset.transform
    corners = [inverse * (x, y) for x in (min_x, max_x) for y in (min_y, max_y)]
    cols, rows = zip(*corners)
    col0 = max(0, int(math.floor(min(cols))) - pad)
    row0 = max(0, int(math.floor(min(rows))) - pad)
    col1 = min(dataset.width, int(math.ceil(max(cols))) + pad)
    row1 = min(dataset.height, int(math.ceil(max(rows))) + pad)
    return Window(col0, row0, max(col1 - col0, 0), max(row1 - row0, 0))


def sample_c11_at_centers(datasets11, xs, ys, source_crs, years_needed):
    """
    Classe C11 no centro de cada pixel de 10 m (coordenadas `xs`, `ys` em `source_crs`),
    para cada ano de `datasets11`. Retorna (n, n_anos) com 255 fora do raster.
    """
    result = np.full((len(xs), len(datasets11)), c11.UNAVAILABLE_CODE, dtype=np.uint8)
    for column, (year, dataset) in enumerate(datasets11.items()):
        if year not in years_needed:
            continue
        if dataset.crs != source_crs:
            px, py = warp_transform(source_crs, dataset.crs, xs.tolist(), ys.tolist())
            px, py = np.asarray(px), np.asarray(py)
        else:
            px, py = xs, ys
        inverse = ~dataset.transform
        cols = np.floor(inverse.a * px + inverse.b * py + inverse.c).astype(np.int64)
        rows = np.floor(inverse.d * px + inverse.e * py + inverse.f).astype(np.int64)
        inside = (cols >= 0) & (cols < dataset.width) & (rows >= 0) & (rows < dataset.height)
        if not inside.any():
            continue
        window = Window(
            int(cols[inside].min()), int(rows[inside].min()),
            int(cols[inside].max() - cols[inside].min() + 1), int(rows[inside].max() - rows[inside].min() + 1),
        )
        block = dataset.read(1, window=window)
        result[inside, column] = block[rows[inside] - window.row_off, cols[inside] - window.col_off]
    return result


def process_fragment(geometry, c4_datasets, c11_datasets):
    """Contagens (trajetória C4, C11 1º ano, C11 2025) dos pixels convertidos do fragmento."""
    reference = c4_datasets[0]
    min_x, min_y, max_x, max_y = geometry.bounds
    window = window_for(reference, min_x, min_y, max_x, max_y, pad=0)
    if window.width == 0 or window.height == 0:
        return None
    transform = reference.window_transform(window)
    mask = geometry_mask([geometry], out_shape=(window.height, window.width), transform=transform,
                         all_touched=False, invert=True)
    n_pixels = int(mask.sum())
    if n_pixels == 0:
        return None
    rows, cols = np.nonzero(mask)
    keys = np.zeros(n_pixels, dtype=np.uint64)
    for index, dataset in enumerate(c4_datasets):
        values = dataset.read(1, window=window)[mask]
        keys |= values.astype(np.uint64) << np.uint64(8 * index)
    classes = pa.decode_keys(keys)
    return keys, classes, rows, cols, transform


def converted_pixels(classes, cohort_year):
    """Máscara dos pixels convertidos e índice (em YEARS) do 1º ano antrópico."""
    table = pd.DataFrame({"year": np.full(len(classes), cohort_year)})
    natural_before, converted, first, _ = pa.time_to_conversion(table, classes)
    keep = natural_before & converted
    return keep, (cohort_year - pa.FIRST_YEAR) + first


def process_chunk(records):
    c4 = [rasterio.open(path) for path in raster_paths()]
    c11_datasets = {year: rasterio.open(path) for year, path in c11_paths().items() if path.exists()}
    rows_out = []
    try:
        for sample_id, wkb, cohort_year in records:
            geometry = shapely.from_wkb(wkb)
            parsed = process_fragment(geometry, c4, c11_datasets)
            if parsed is None:
                continue
            keys, classes, rows, cols, transform = parsed
            keep, year_index = converted_pixels(classes, cohort_year)
            if not keep.any():
                continue
            keys, rows, cols, year_index = keys[keep], rows[keep], cols[keep], year_index[keep]
            xs = transform.c + (cols + 0.5) * transform.a + (rows + 0.5) * transform.b
            ys = transform.f + (cols + 0.5) * transform.d + (rows + 0.5) * transform.e
            first_year = np.array(YEARS)[year_index]
            available = list(c11_datasets)
            sampled = sample_c11_at_centers(c11_datasets, xs, ys, c4[0].crs, set(np.unique(first_year)) | {YEARS[-1]})
            column_of = {year: i for i, year in enumerate(available)}
            first_class = np.full(len(xs), c11.UNAVAILABLE_CODE, dtype=np.uint8)
            for year in np.unique(first_year):
                if year in column_of:
                    pick = first_year == year
                    first_class[pick] = sampled[pick, column_of[year]]
            last_class = (
                sampled[:, column_of[YEARS[-1]]] if YEARS[-1] in column_of
                else np.full(len(xs), c11.UNAVAILABLE_CODE, dtype=np.uint8)
            )
            frame = pd.DataFrame({"key": keys, "c11_primeiro": first_class, "c11_2025": last_class})
            counts = frame.groupby(["key", "c11_primeiro", "c11_2025"], as_index=False).size()
            counts.insert(0, "sample_id", sample_id)
            rows_out.append(counts.rename(columns={"size": "n_pixels"}))
    finally:
        for dataset in (*c4, *c11_datasets.values()):
            dataset.close()
    if not rows_out:
        return pd.DataFrame(columns=["sample_id", "key", "c11_primeiro", "c11_2025", "n_pixels"])
    return pd.concat(rows_out, ignore_index=True)


def extract(n_jobs=12):
    missing = [str(path) for path in c11_paths().values() if not path.exists()]
    if missing:
        logger.warning("Rasters C11 ausentes (os pixels desses anos ficam sem classe C11): %s", missing)
    fragments = gpd.read_file(config.SAMPLE_FRAGMENTS_PATH).to_crs("EPSG:4326")
    order = np.argsort(-fragments["area_km2"].to_numpy())
    wkbs = shapely.to_wkb(fragments.geometry.array)
    ids, years = fragments["sample_id"].to_numpy(), fragments["year"].to_numpy()
    records = [(int(ids[i]), wkbs[i], int(years[i])) for i in order]
    chunks = [records[i:i + CHUNK_SIZE] for i in range(0, len(records), CHUNK_SIZE)]
    start = time.time()
    parts = Parallel(n_jobs=n_jobs, verbose=5)(delayed(process_chunk)(chunk) for chunk in chunks)
    logger.info("Extração C4×C11 em %.1f min", (time.time() - start) / 60)
    counts = pd.concat(parts, ignore_index=True)
    out = provenance.block_dir(5) / COUNTS_NAME
    counts.to_csv(out, index=False, compression="gzip")
    provenance.log_decision(5, "Extração: pixels naturais em t−1 que viram antrópicos (regra de pa.time_to_conversion); classe C11 lida no centro do pixel de 10 m (regra do centro, sem reamostrar) no 1º ano antrópico e em 2025.")
    provenance.log_decision(5, f"Anos C11 usados: {list(config.MAPBIOMAS_C11_YEARS)}; pixels cujo 1º ano antrópico não tem raster C11 recebem 255 ('{c11.LABEL_UNAVAILABLE}').")
    return counts


# ---------------------------------------------------------------- tabelas

def build_table(counts, definition):
    sample = pd.read_csv(config.SAMPLE_TABLE_PATH, dtype={"CD_MUN": "string"})
    labels = hd.labels_frame(definition)
    municipalities = pa.classify_municipalities(labels)
    table, classes = pa.build_pixel_table(sample, counts, municipalities)
    lookup = c11.label_lookup()
    table["destino_c11_primeiro"] = lookup[table["c11_primeiro"].to_numpy()]
    table["destino_c11_2025"] = lookup[table["c11_2025"].to_numpy()]
    table["destino_c4"] = pa.destination_label(_first_class(table, classes))
    return table, classes


def _first_class(table, classes):
    """Classe C4 no 1º ano antrópico de cada trajetória (as contagens só trazem convertidos)."""
    _, _, _, destination_class = pa.time_to_conversion(table, classes)
    return destination_class


def crosstab(table, left, right):
    """Área HT (km²) cruzando duas colunas de rótulo, por grupo e no total."""
    rows = []
    for scope, part in (("Todos", table), ("Hotspot", table[table["grupo"] == "Hotspot"]),
                        ("Controle", table[table["grupo"] == "Controle"])):
        grouped = part.groupby([left, right])["area_w"].sum().rename("area_estimada_km2").reset_index()
        grouped["escopo"] = scope
        grouped["pct_da_linha"] = 100 * grouped["area_estimada_km2"] / grouped.groupby([left])["area_estimada_km2"].transform("sum")
        rows.append(grouped)
    return pd.concat(rows, ignore_index=True)


def mixture_table(table):
    """Pixels C4 convertidos cuja classe C11 (30 m) é natural: incompatibilidade de resolução."""
    rows = []
    for scope, part in (("Todos", table), ("Hotspot", table[table["grupo"] == "Hotspot"]),
                        ("Controle", table[table["grupo"] == "Controle"])):
        total = part["area_w"].sum()
        for column in ("destino_c11_primeiro", "destino_c11_2025"):
            natural = part.loc[part[column] == c11.LABEL_NATURAL, "area_w"].sum()
            unavailable = part.loc[part[column] == c11.LABEL_UNAVAILABLE, "area_w"].sum()
            rows.append(dict(escopo=scope, momento=column, area_convertida_c4_km2=total,
                             pct_c11_natural=100 * natural / total if total else np.nan,
                             pct_sem_c11=100 * unavailable / total if total else np.nan,
                             n_pixels_amostra=int(part["n_pixels"].sum())))
    return pd.DataFrame(rows)


def tables(counts=None, definitions=("atual",)):
    out_root = provenance.block_dir(5)
    if counts is None:
        counts = pd.read_csv(out_root / COUNTS_NAME, dtype={"key": "uint64"})
    for definition in definitions:
        out = out_root / definition
        out.mkdir(exist_ok=True)
        table, classes = build_table(counts, definition)
        table = table[table["year"] <= pa.YEARS[-1] - 1]
        for suffix, frame in (("", table), ("_sem_2020", table[table["year"] != 2020])):
            for moment, column in (("primeiro_ano", "destino_c11_primeiro"), ("2025", "destino_c11_2025")):
                usable = frame[frame[column] != c11.LABEL_UNAVAILABLE]
                result, summary = pa.compare_groups(usable, column, c11.DESTINATION_LABELS, np.random.default_rng(pa.SEED + 31))
                result.to_csv(out / f"destino_c11_{moment}{suffix}.csv", index=False, encoding="utf-8")
                summary.to_csv(out / f"destino_c11_{moment}{suffix}_testes.csv", index=False, encoding="utf-8")
        crosstab(table, "destino_c4", "destino_c11_primeiro").to_csv(out / "cruzamento_c4_c11_primeiro_ano.csv", index=False, encoding="utf-8")
        crosstab(table, "destino_c4", "destino_c11_2025").to_csv(out / "cruzamento_c4_c11_2025.csv", index=False, encoding="utf-8")
        mixture_table(table).to_csv(out / "mistura_resolucao.csv", index=False, encoding="utf-8")
    provenance.log_decision(
        5, f"Tabelas: pesos de Horvitz-Thompson, bootstrap por município ({pa.N_BOOT}), permutação ({pa.N_PERM}) e V de Cramér via pixel_analysis.compare_groups; "
        "pixels sem C11 no ano são excluídos das comparações e reportados em mistura_resolucao.csv.",
    )
    provenance.write_versions(5)


def main(command="tables", *definitions):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    if command == "extract":
        extract()
    elif command == "tables":
        tables(definitions=definitions or ("atual", "uniao_2021_2025"))
    else:
        raise SystemExit(f"Comando desconhecido: {command}")


if __name__ == "__main__":
    main(*sys.argv[1:])
