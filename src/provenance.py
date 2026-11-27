"""Registro de versões de bibliotecas e de decisões por bloco da revisão."""

import json
import platform
from datetime import datetime
from importlib import metadata

from . import config

PACKAGES = (
    "esda", "libpysal", "geopandas", "shapely", "pyproj", "rasterio",
    "pandas", "numpy", "scipy", "pylandstats",
)

# Preencher manualmente (versão/coleção e data de download de cada dado).
DATA_SOURCES = {
    "PRODES Cerrado": {"versao": "", "data_download": "", "origem": ""},
    "MapBiomas Coleção 4 (10 m)": {"versao": "", "data_download": "", "origem": ""},
    "MapBiomas Coleção 11 (30 m)": {"versao": "", "data_download": "", "origem": ""},
    "Malha municipal IBGE": {"versao": "", "data_download": "", "origem": ""},
    "Limite do bioma Cerrado": {"versao": "", "data_download": "", "origem": ""},
}


def package_versions():
    versions = {}
    for name in PACKAGES:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = None
    return versions


def block_dir(block):
    path = config.REVIEW_DIR / f"bloco{block}"
    path.mkdir(parents=True, exist_ok=True)
    return path


def write_versions(block, extra=None):
    payload = {
        "gerado_em": datetime.now().isoformat(timespec="seconds"),
        "python": platform.python_version(),
        "bibliotecas": package_versions(),
        "dados": DATA_SOURCES,
        "equal_area_crs": config.EQUAL_AREA_CRS,
        "seeds": {
            "GI_STAR_SEED": config.GI_STAR_SEED,
            "SAMPLE_SEED": config.SAMPLE_SEED,
            "LANDSCAPE_SEED": config.LANDSCAPE_SEED,
        },
    }
    if extra:
        payload.update(extra)
    path = block_dir(block) / "versoes.json"
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return path


def log_decision(block, text):
    """Acrescenta uma linha à tabela de decisões do bloco (sem duplicar)."""
    path = block_dir(block) / "decisoes.md"
    if not path.exists():
        path.write_text("# Decisões tomadas\n\n", encoding="utf-8")
    line = f"- {text}\n"
    if line in path.read_text(encoding="utf-8"):
        return
    with path.open("a", encoding="utf-8") as handle:
        handle.write(line)
