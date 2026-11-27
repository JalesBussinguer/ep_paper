"""
Análises de revisão sobre a tabela por pixel: núcleo robusto × nunca hotspot,
gradiente por nível de confiança e destino da conversão (Coleção 4)
hotspot × controle. Todas usam pesos de Horvitz-Thompson, bootstrap por
município e permutação de rótulos entre municípios (`pixel_analysis`).
"""

import numpy as np
import pandas as pd

from . import pixel_analysis as pa

CONVERSION_DETECTION = pa.TYPE_LABELS[0]


def with_destination(table, classes):
    """Acrescenta o destino (1º ano antrópico) dos pixels convertidos, em `destino`."""
    natural_before, converted, _first, destination_class = pa.time_to_conversion(table, classes)
    frame = table.copy()
    frame["convertido"] = converted & natural_before
    frame["destino"] = np.where(frame["convertido"], pa.destination_label(destination_class), "")
    return frame


def nucleus_vs_never(frame, status, rng):
    """Núcleo robusto × nunca hotspot; `status` mapeia CD_MUN -> Núcleo/Intermediário/Nunca."""
    part = frame.assign(status_nucleo=frame["CD_MUN"].map(status))
    part = part[part["status_nucleo"].isin(["Núcleo", "Nunca"])].copy()
    part["grupo"] = np.where(part["status_nucleo"] == "Núcleo", "Hotspot", "Controle")
    return pa.compare_groups(part, "tipologia", pa.MAIN_TYPE_LABELS, rng)


def confidence_gradient(frame, rng):
    """Conversão no ano da detecção por nível de confiança, com n de municípios."""
    table = pa.summarize_shares(frame, "tipologia", pa.MAIN_TYPE_LABELS, ["hot_nivel"], rng)
    return table[table["categoria"] == CONVERSION_DETECTION]


def destinations(frame, rng):
    """Destino da área convertida (1º ano antrópico), hotspot × controle."""
    converted = frame[frame["destino"] != ""]
    return pa.compare_groups(converted, "destino", pa.DESTINATION_LABELS, rng)


def run(table, classes, status, out_dir, seed, tag=""):
    """Roda as três análises; `tag` identifica a variante (por exemplo, `_sem_2020`)."""
    rng = np.random.default_rng(seed)
    frame = with_destination(table, classes)
    frame = frame[frame["year"] <= pa.YEARS[-1] - 1]
    if tag == "_sem_2020":
        frame = frame[frame["year"] != 2020]

    result, summary = nucleus_vs_never(frame, status, rng)
    result.to_csv(out_dir / f"revisao_nucleo_vs_nunca{tag}.csv", index=False, encoding="utf-8")
    summary.to_csv(out_dir / f"revisao_nucleo_vs_nunca{tag}_testes.csv", index=False, encoding="utf-8")

    confidence_gradient(frame, rng).to_csv(
        out_dir / f"revisao_gradiente_confianca{tag}.csv", index=False, encoding="utf-8"
    )

    result, summary = destinations(frame, rng)
    result.to_csv(out_dir / f"revisao_destinos_hotspot_controle{tag}.csv", index=False, encoding="utf-8")
    summary.to_csv(out_dir / f"revisao_destinos_hotspot_controle{tag}_testes.csv", index=False, encoding="utf-8")
