import json

import numpy as np
import pandas as pd
import pytest
import rasterio
import shapely
from affine import Affine
from libpysal.weights import Queen

from src import (
    collection11_destinations as c11d,
    config,
    gi_robustness,
    hex_grid,
    hotspot_definitions as hd,
    landscape_analysis as la,
    landscape_metrics as lm,
    mapbiomas_legend_c11 as legend,
    pixel_analysis,
    review_deliverables,
    size_destination_analyses as sda,
)


def test_bilateral_p_and_fdr_use_pseudo_p():
    p_sim = np.array([0.001, 0.004, 0.2, 0.6])
    assert np.allclose(gi_robustness.bilateral_pseudo_p(p_sim), [0.002, 0.008, 0.4, 1.0])
    z = np.array([3.0, 2.5, 0.5, -0.1])
    labels, q = gi_robustness.classify_fdr(z, p_sim, p_source="pseudo")
    assert q[0] <= q[1] <= q[2]
    assert labels[0].startswith("Hot") and labels[3] == "Não significante"
    legacy_labels, legacy_q = gi_robustness.classify_fdr(z, p_sim)
    assert not np.allclose(q, legacy_q)


def test_hexagons_have_exact_area_and_lattice_matches_queen():
    for area in (100.0, 625.0):
        col, row, polygons = hex_grid.generate_hexagons((0, 0, 200_000, 150_000), area)
        assert np.allclose(shapely.area(polygons) / 1e6, area, rtol=1e-9)
    col, row, polygons = hex_grid.generate_hexagons((0, 0, 60_000, 50_000), 100.0)
    import geopandas as gpd

    frame = gpd.GeoDataFrame({"col": col, "row": row}, geometry=shapely.set_precision(polygons, 0.01))
    queen = Queen.from_dataframe(frame, use_index=False, silence_warnings=True)
    lattice = hex_grid.lattice_weights(frame)
    assert all(set(queen.neighbors[i]) == set(lattice.neighbors[i]) for i in range(len(frame)))


def test_patch_metrics_match_pylandstats():
    pls = pytest.importorskip("pylandstats")
    rng = np.random.default_rng(5)
    binary = (rng.random((120, 140)) > 0.55).astype(np.uint8)
    for rule in (8, 4):
        mine = lm.patch_metrics(binary, 10.0, rule)
        landscape = pls.Landscape((binary + 1).astype(np.int16), res=(10, 10), neighborhood_rule=str(rule))
        reference = landscape.compute_class_metrics_df(
            metrics=["proportion_of_landscape", "largest_patch_index", "edge_density", "number_of_patches"]
        ).loc[2]
        assert mine["pland"] == pytest.approx(reference["proportion_of_landscape"])
        assert mine["lpi"] == pytest.approx(reference["largest_patch_index"])
        assert mine["ed"] == pytest.approx(reference["edge_density"])
        assert mine["n_patches"] == reference["number_of_patches"]


def test_nodata_and_landscape_border_do_not_count_as_edge():
    binary = np.full((4, 4), lm.OUTSIDE, dtype=np.uint8)
    binary[1:3, 1:3] = 1
    metrics = lm.patch_metrics(binary, 10.0, 8)
    assert metrics["pland"] == 100.0 and metrics["ed"] == 0.0


def test_majority_blocks():
    binary = np.zeros((3, 6), dtype=np.uint8)
    binary[:, :3] = 1
    binary[0, 0] = lm.OUTSIDE
    out = lm.majority_blocks(binary)
    assert out.tolist() == [[1, 0]]


def _synthetic_cells(rng, hotspot_loss_shift):
    rows = []
    for municipality in range(60):
        hot = municipality < 30
        for _ in range(40):
            loss = rng.choice([0.0, 5.0, 20.0, 40.0], p=[0.4, 0.3, 0.2, 0.1] if not hot else [0.1, 0.2, 0.3, 0.4])
            rows.append(
                dict(cd_mun_principal=str(municipality), grupo="Hotspot" if hot else "Controle",
                     dpland=-loss, dlpi=-loss * 0.5 + rng.normal(0, 1), hex_id=len(rows))
            )
    return pd.DataFrame(rows)


def test_standardization_removes_composition_effect():
    rng = np.random.default_rng(1)
    cells = _synthetic_cells(rng, 0)
    raw = la.compare_groups(cells, "dlpi", n_boot=200, n_perm=200)
    assert raw["diferenca"] < -3 and raw["p_permutacao"] < 0.05
    strata = pd.factorize(cells["dpland"], sort=True)[0]
    weights = np.bincount(strata) / len(strata)
    std = la.compare_groups(cells, "dlpi", strata=strata, n_strata=len(weights), weights=weights, n_boot=200, n_perm=200)
    assert abs(std["diferenca"]) < abs(raw["diferenca"]) / 3
    assert std["ic95_inf"] < 0 < std["ic95_sup"]


def test_size_standardization_in_pixel_table():
    rng = np.random.default_rng(2)
    rows = []
    for municipality in range(40):
        hot = municipality < 20
        for _ in range(30):
            stratum = int(rng.random() < (0.8 if hot else 0.2))
            converted = rng.random() < (0.7 if stratum else 0.2)
            rows.append(dict(CD_MUN=str(municipality), grupo="Hotspot" if hot else "Controle",
                             estrato=stratum, tipologia="A" if converted else "B", area_w=1.0))
    frame = pd.DataFrame(rows)
    summary, _ = sda.standardized_comparison(frame, "tipologia", ["A", "B"], "estrato", ["p", "g"],
                                             np.random.default_rng(0), n_boot=100, n_perm=100)
    row = summary[summary["categoria"] == "A"].iloc[0]
    assert row["diferenca_bruta_pp"] > 20
    assert abs(row["diferenca_padronizada_pp"]) < 10


def test_c11_legend_codes():
    assert legend.label_for_code(39) == legend.LABEL_SOY
    assert legend.label_for_code(41) == legend.LABEL_TEMPORARY
    assert legend.label_for_code(21) == legend.LABEL_MOSAIC
    for code in (3, 6, 4, 7, 5, 49, 12, 77, 11, 84, 50, 32, 29):
        assert legend.label_for_code(code) == legend.LABEL_NATURAL
    for code in (36, 46, 47, 35, 48):
        assert legend.label_for_code(code) == legend.LABEL_PERENNIAL


def test_c11_years_include_2020_and_cover_through_2025():
    assert config.MAPBIOMAS_C11_YEARS == tuple(range(2020, 2026))


def test_c11_paths_follow_official_toolkit_export_names():
    paths = c11d.c11_paths()
    assert list(paths) == list(range(2020, 2026))
    assert paths[2020].name == "mapbiomas_brazil-collection_11_0-coverage-cerrado-2020.tif"
    assert paths[2025].name == "mapbiomas_brazil-collection_11_0-coverage-cerrado-2025.tif"


def test_sequence_codes_and_typology_follow_pixel_rules():
    assert review_deliverables.sequence_label(0, 1, 0) == "N-A-N"
    result = pixel_analysis.typology(
        np.array([0]), np.array([1]), np.array([0]), np.array([False])
    )
    assert pixel_analysis.TYPE_LABELS[result[0]] == "Conversão no ano da detecção"


def _write_raster(path, array, transform):
    with rasterio.open(path, "w", driver="GTiff", height=array.shape[0], width=array.shape[1], count=1,
                       dtype="uint8", crs="EPSG:4326", transform=transform) as dst:
        dst.write(array, 1)


def test_block5_status_records_exported_raster_metadata(tmp_path, monkeypatch):
    c11_dir = tmp_path / "c11"
    c11_dir.mkdir()
    monkeypatch.setattr(config, "MAPBIOMAS_C11_DIR", c11_dir)
    monkeypatch.setattr(config, "REVIEW_DIR", tmp_path / "review")
    transform = Affine(0.00025, 0, -50.0, 0, -0.00025, -10.0)
    for year in config.MAPBIOMAS_C11_YEARS:
        path = c11_dir / config.MAPBIOMAS_C11_RASTER_PATTERN.format(year=year)
        _write_raster(path, np.ones((2, 2), dtype=np.uint8), transform)

    review_deliverables.write_block5_status()

    status_path = config.REVIEW_DIR / "bloco5" / "versoes.json"
    status = json.loads(status_path.read_text(encoding="utf-8"))["mapbiomas_c11"]
    assert status["anos_ausentes"] == []
    assert status["crs"] == "EPSG:4326"
    assert status["rasters"][0]["unidade_resolucao"] == "graus"
    assert status["rasters"][0]["transform"][:6] == list(transform)[:6]


def test_c11_sampled_at_c4_pixel_centers_with_misaligned_grids(tmp_path):
    c4_dir, c11_dir = tmp_path / "c4", tmp_path / "c11"
    c4_dir.mkdir(), c11_dir.mkdir()
    c4_transform = Affine(0.001, 0, -50.0, 0, -0.001, -10.0)
    for year in range(2019, 2026):
        array = np.full((20, 20), 3, dtype=np.uint8)
        if year >= 2021:
            array[:, :10] = 15
        _write_raster(c4_dir / f"c4_{year}.tif", array, c4_transform)
    # grade C11 de 0,003° deslocada em 0,0015°: o centro dos pixels C4 não cai no centro dos pixels C11
    c11_transform = Affine(0.003, 0, -50.0015, 0, -0.003, -9.9985)
    for year in range(2021, 2026):
        array = np.full((10, 10), 3, dtype=np.uint8)
        array[:, :3] = 39
        _write_raster(c11_dir / f"c11_{year}.tif", array, c11_transform)

    geometry = shapely.box(-50.0, -10.02, -49.98, -10.0)
    overrides = dict(
        MAPBIOMAS_DIR=c4_dir, MAPBIOMAS_RASTER_PATTERN="c4_{year}.tif",
        MAPBIOMAS_C11_DIR=c11_dir, MAPBIOMAS_C11_RASTER_PATTERN="c11_{year}.tif",
    )
    with hd.override_config(**overrides):
        counts = c11d.process_chunk([(7, shapely.to_wkb(geometry), 2021)])
    assert counts["n_pixels"].sum() == 200  # só a metade esquerda converte
    assert set(counts["c11_primeiro"]) <= {39, 3}
    expected_soy = counts.loc[counts["c11_primeiro"] == 39, "n_pixels"].sum()
    # soja em x < -49,9925; centros C4 em -49,9995 + 0,001·i → colunas 0–6 (7 × 20 pixels)
    assert expected_soy == 140
    assert (counts["c11_2025"] == counts["c11_primeiro"]).all()
