"""Exportações reproduzíveis dos itens pequenos da rodada de revisão."""

import logging

import numpy as np
import pandas as pd

from . import config, pixel_analysis, provenance

SEQUENCE_SOURCE = (
    config.REVIEW_DIR / "bloco2" / "nucleo_2021_2025" / "_trajetorias_pixel.parquet"
)


def sequence_label(pre, detection, post):
    """Codifica os grupos temporais como N (natural), A (antrópico) ou O (outro)."""
    token = {pixel_analysis.NATURAL: "N", pixel_analysis.ANTHROPIC: "A"}
    return "-".join(token.get(int(group), "O") for group in (pre, detection, post))


def build_sequence_table(trajectories):
    required = {"year", "grupo", "area_w", "pre", "det", "pos"}
    missing = required.difference(trajectories.columns)
    if missing:
        raise ValueError(f"Colunas ausentes em {SEQUENCE_SOURCE}: {sorted(missing)}")

    frame = trajectories[trajectories["year"].between(2020, 2024)].copy()
    frame = frame[frame["grupo"].isin(["Hotspot", "Controle"])]
    if frame.empty:
        raise ValueError("Não há trajetórias das coortes 2020–2024 para exportar.")

    lookup = pixel_analysis.group_lookup()
    class_columns = ("pre", "det", "pos")
    group_columns = []
    for column in class_columns:
        codes = frame[column].to_numpy(dtype=np.int64)
        if ((codes < 0) | (codes >= len(lookup))).any():
            raise ValueError(f"Código de classe inválido na coluna {column}.")
        groups = lookup[codes]
        if (groups < 0).any():
            unknown = np.unique(codes[groups < 0]).tolist()
            raise ValueError(f"Classes MapBiomas sem grupo analítico: {unknown}")
        frame[f"_{column}_grupo"] = groups
        group_columns.append(f"_{column}_grupo")

    pre, detection, post = (frame[column].to_numpy() for column in group_columns)
    frame["sequencia"] = [
        sequence_label(a, b, c) for a, b, c in zip(pre, detection, post)
    ]
    frame["tipo"] = np.asarray(pixel_analysis.TYPE_LABELS)[
        pixel_analysis.typology(pre, detection, post, np.zeros(len(frame), dtype=bool))
    ]
    frame["t_1"] = frame["sequencia"].str.split("-").str[0]
    frame["t"] = frame["sequencia"].str.split("-").str[1]
    frame["t_mais_1"] = frame["sequencia"].str.split("-").str[2]

    frames = []
    for scope in ("Hotspot", "Controle", "Total"):
        part = frame if scope == "Total" else frame[frame["grupo"] == scope]
        grouped = (
            part.groupby(
                ["year", "sequencia", "t_1", "t", "t_mais_1", "tipo"],
                as_index=False,
                observed=True,
            )["area_w"]
            .sum()
            .rename(columns={"year": "coorte", "area_w": "area_HT_km2"})
        )
        denominator = grouped.groupby("coorte")["area_HT_km2"].transform("sum")
        grouped["pct_area"] = 100 * grouped["area_HT_km2"] / denominator
        grouped.insert(1, "grupo", scope)
        frames.append(grouped)
    result = pd.concat(frames, ignore_index=True)
    return result[
        ["grupo", "coorte", "sequencia", "t_1", "t", "t_mais_1", "tipo", "area_HT_km2", "pct_area"]
    ].sort_values(["coorte", "grupo", "sequencia"], ignore_index=True)


def write_sequences():
    if not SEQUENCE_SOURCE.exists():
        raise FileNotFoundError(f"Trajetórias de referência não encontradas: {SEQUENCE_SOURCE}")
    table = build_sequence_table(pd.read_parquet(SEQUENCE_SOURCE))
    out = provenance.block_dir(7) / "sequencias_tipologia.csv"
    table.to_csv(out, index=False, encoding="utf-8")
    provenance.log_decision(
        7,
        "Sequências calculadas com t−1, t e t+1; para coortes 2020–2024, o pós-evento observado é 2021–2025. "
        "A tipologia segue pixel_analysis.typology; N-A-N é classificada como 'Conversão no ano da detecção'.",
    )
    return table


def _raster_details(path):
    if not path.exists():
        return "desconhecido", "desconhecido"
    import rasterio

    with rasterio.open(path) as raster:
        crs = raster.crs.to_string() if raster.crs else "desconhecido"
        unit = raster.crs.linear_units if raster.crs and raster.crs.is_projected else "graus"
        resolution = " × ".join(f"{abs(value):g} {unit}" for value in raster.res)
    return resolution, crs


def data_sources_table():
    c4_paths = [
        config.MAPBIOMAS_DIR / config.MAPBIOMAS_RASTER_PATTERN.format(year=year)
        for year in config.MAPBIOMAS_YEARS
    ]
    c11_paths = [
        config.MAPBIOMAS_C11_DIR / config.MAPBIOMAS_C11_RASTER_PATTERN.format(year=year)
        for year in config.MAPBIOMAS_C11_YEARS
    ]
    c4_existing = [path for path in c4_paths if path.exists()]
    c11_existing = [path for path in c11_paths if path.exists()]
    c4_resolution, c4_crs = _raster_details(c4_existing[-1] if c4_existing else c4_paths[-1])
    c11_resolution, c11_crs = _raster_details(c11_existing[-1] if c11_existing else c11_paths[-1])
    rows = [
        {
            "dado": "PRODES Cerrado (incremento anual)",
            "versao_colecao": "desconhecido",
            "data_download": "desconhecido",
            "url_origem": "https://terrabrasilis.dpi.inpe.br/en/download-files/",
            "resolucao": "polígonos",
            "crs": "desconhecido",
            "arquivo_local": str(config.DEFORESTATION_PATH),
        },
        {
            "dado": "MapBiomas Coleção 4 (10 m)",
            "versao_colecao": "Coleção 4",
            "data_download": "desconhecido",
            "url_origem": "https://brasil.mapbiomas.org/downloads/",
            "resolucao": c4_resolution,
            "crs": c4_crs,
            "arquivo_local": "; ".join(str(path) for path in c4_existing) or "desconhecido",
        },
        {
            "dado": "MapBiomas Coleção 11 (30 m), rasters",
            "versao_colecao": "Coleção 11; versão específica desconhecida",
            "data_download": "não baixado",
            "url_origem": "https://brasil.mapbiomas.org/downloads/baixe-mapas-recortados-geotiff-via-google-earth-engine/",
            "resolucao": c11_resolution
            if c11_existing
            else "30 m (produto; raster local indisponível)",
            "crs": c11_crs,
            "arquivo_local": "; ".join(str(path) for path in c11_existing)
            or "desconhecido (rasters não disponíveis)",
        },
        {
            "dado": "MapBiomas Coleção 11, tabela de estatísticas de pes_budget_hotspots.py",
            "versao_colecao": "desconhecido",
            "data_download": "desconhecido",
            "url_origem": "desconhecido",
            "resolucao": "desconhecido",
            "crs": "desconhecido",
            "arquivo_local": "desconhecido (script/tabela não estão no repositório)",
        },
        {
            "dado": "Malha municipal IBGE 2019",
            "versao_colecao": "desconhecido",
            "data_download": "desconhecido",
            "url_origem": "desconhecido",
            "resolucao": "polígonos",
            "crs": "desconhecido",
            "arquivo_local": f"{config.MUNICIPALITIES_PATH} (edição não identificada)",
        },
        {
            "dado": "Malha municipal IBGE 2024",
            "versao_colecao": "desconhecido",
            "data_download": "desconhecido",
            "url_origem": "desconhecido",
            "resolucao": "polígonos",
            "crs": "desconhecido",
            "arquivo_local": f"{config.MUNICIPALITIES_PATH} (edição não identificada)",
        },
        {
            "dado": "Limite do bioma Cerrado",
            "versao_colecao": "desconhecido",
            "data_download": "desconhecido",
            "url_origem": "desconhecido",
            "resolucao": "polígono",
            "crs": "desconhecido",
            "arquivo_local": str(config.CERRADO_BOUNDARY_PATH),
        },
    ]
    return pd.DataFrame(
        rows,
        columns=[
            "dado",
            "versao_colecao",
            "data_download",
            "url_origem",
            "resolucao",
            "crs",
            "arquivo_local",
        ],
    )


def write_data_sources():
    out = provenance.block_dir(7) / "fontes_dados.csv"
    data_sources_table().to_csv(out, index=False, encoding="utf-8")
    provenance.log_decision(
        7,
        "Campos sem metadado confirmado foram registrados como desconhecidos; datas de modificação local não foram tratadas como datas de download.",
    )
    provenance.log_decision(
        7,
        "Nota técnica INPE sobre PRODES Cerrado 2020: https://www.inpe.br/noticias/noticia.php?Cod_Noticia=5643. "
        "A fonte oficial consultada é uma página HTML; não foi localizado PDF para baixar.",
    )
    return out


def note_block5_missing_source():
    c11_dir = config.MAPBIOMAS_C11_DIR
    c11_files = [path for path in c11_dir.glob("*") if path.is_file()] if c11_dir.exists() else []
    status = {
        "colecao": "MapBiomas Brasil Coleção 11",
        "resolucao_produto": "30 m",
        "url_pagina_oficial": "https://brasil.mapbiomas.org/downloads/baixe-mapas-recortados-geotiff-via-google-earth-engine/",
        "status_download": "não baixado; diretório local sem rasters C11",
        "versao_especifica": "desconhecida",
        "data_download": "não aplicável",
        "crs": "desconhecido",
        "tamanho_pixel": "30 m (resolução nominal do produto)",
        "arquivos_detectados": [path.name for path in c11_files],
        "padrao_local_configurado_pendente_de_confirmacao": config.MAPBIOMAS_C11_RASTER_PATTERN,
    }
    provenance.write_versions(5, extra={"mapbiomas_c11": status})
    provenance.log_decision(
        5,
        "Bloqueio: os GeoTIFFs C11 2020–2025 não estão no diretório local configurado. "
        "A página oficial confirma o toolkit de exportação, mas o asset/versão/CRS dos rasters ainda não foi confirmado; "
        "não foi presumido o nome dos arquivos nem uma URL direta.",
    )
    provenance.log_decision(
        5,
        "Legenda C11 conferida na página oficial de códigos: PDF da Coleção 11, publicado em 13/08/2026 "
        "(https://brasil.mapbiomas.org/wp-content/uploads/sites/3/2026/08/CodigosDeLegenda_LegendCodes_MapBiomas_Brazil_Collection11_PDF.pdf).",
    )


def main(command="block7"):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    if command == "block7":
        write_sequences()
        write_data_sources()
    elif command == "block5-status":
        note_block5_missing_source()
    else:
        raise SystemExit(f"Comando desconhecido: {command}")


if __name__ == "__main__":
    import sys

    main(*sys.argv[1:])
