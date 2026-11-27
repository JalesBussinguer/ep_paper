"""
Padronização direta por classe de tamanho do fragmento PRODES: compara
hotspot × controle (tipologia e destino em 2025) mantendo o mesmo perfil de
tamanhos nos dois grupos.

Os pesos-padrão são a distribuição conjunta (hotspot + controle) da área
estimada (Horvitz-Thompson) entre as classes de tamanho. Classes sem área em
algum dos grupos saem do cálculo e os pesos são renormalizados. IC95% por
bootstrap de municípios (dentro de cada grupo) e p por permutação dos rótulos
entre municípios, com pesos-padrão fixos.

Uso (via bloco 2): `run_block2`. Também pode ser chamado direto com a tabela
por pixel de `pixel_analysis`.
"""

import numpy as np
import pandas as pd

from . import config
from . import pixel_analysis as pa

VEGETATION_2025 = "Vegetação natural em 2025"
DESTINATION_2025_LABELS = pa.DESTINATION_LABELS + [VEGETATION_2025]
OTHER_2025 = "Outro uso antrópico"


def size_strata(table):
    breaks = np.asarray(config.SAMPLE_SIZE_BREAKS_KM2)
    return np.searchsorted(breaks, table["area_fragmento_km2"].to_numpy(), side="left")


def stratum_names():
    breaks = [0.0, *config.SAMPLE_SIZE_BREAKS_KM2]
    names = []
    for low, high in zip(breaks[:-1], breaks[1:]):
        names.append(f"> {low:g} km²" if np.isinf(high) else f"{low:g}–{high:g} km²")
    return names


def destination_2025(classes, natural_before, converted):
    """Destino em 2025 dos pixels naturais em t−1 que foram convertidos."""
    lookup = pa.group_lookup()
    last = classes[:, -1]
    by_code = np.array([pa.DESTINATION_BY_CODE.get(code, OTHER_2025) for code in range(256)], dtype=object)
    label = np.where(lookup[last] == pa.NATURAL, VEGETATION_2025, by_code[last])
    return np.where(natural_before & converted, label, "")


def _cluster_array(frame, category_col, categories, stratum_col, n_strata):
    clusters = pd.Index(frame["CD_MUN"].unique())
    cluster_index = clusters.get_indexer(frame["CD_MUN"])
    codes = pd.Categorical(frame[category_col], categories=categories).codes
    keep = codes >= 0
    array = np.zeros((len(clusters), n_strata, len(categories)))
    np.add.at(
        array,
        (cluster_index[keep], frame[stratum_col].to_numpy(int)[keep], codes[keep]),
        frame["area_w"].to_numpy()[keep],
    )
    is_hot = (frame.groupby("CD_MUN")["grupo"].first().reindex(clusters) == "Hotspot").to_numpy()
    return array, is_hot


def _standardize(sum_hot, sum_control, weights):
    total_hot, total_control = sum_hot.sum(axis=1), sum_control.sum(axis=1)
    usable = (total_hot > 0) & (total_control > 0)
    w = weights * usable
    w = w / w.sum()
    share_hot = sum_hot / np.where(total_hot > 0, total_hot, 1.0)[:, None]
    share_control = sum_control / np.where(total_control > 0, total_control, 1.0)[:, None]
    return 100 * (w[:, None] * share_hot).sum(axis=0), 100 * (w[:, None] * share_control).sum(axis=0), w


def standardized_comparison(frame, category_col, categories, stratum_col, strata_names, rng,
                            n_boot=pa.N_BOOT, n_perm=pa.N_PERM):
    """Retorna (tabela por categoria, tabela por estrato)."""
    n_strata = len(strata_names)
    array, is_hot = _cluster_array(frame, category_col, categories, stratum_col, n_strata)
    hot, control = array[is_hot], array[~is_hot]
    joint = array.sum(axis=(0, 2))
    weights = joint / joint.sum()

    observed_hot, observed_control, used = _standardize(hot.sum(axis=0), control.sum(axis=0), weights)
    crude_hot = 100 * hot.sum(axis=(0, 1)) / hot.sum()
    crude_control = 100 * control.sum(axis=(0, 1)) / control.sum()
    observed_diff = observed_hot - observed_control

    boot = np.empty((n_boot, len(categories)))
    for b in range(n_boot):
        resampled = []
        for part in (hot, control):
            index = rng.integers(0, len(part), len(part))
            resampled.append(part[index].sum(axis=0))
        h, c, _ = _standardize(resampled[0], resampled[1], weights)
        boot[b] = h - c
    low, high = np.percentile(boot, [2.5, 97.5], axis=0)

    n_hot = len(hot)
    flat = array.reshape(len(array), n_strata, len(categories))
    perm = np.empty((n_perm, len(categories)))
    for p in range(n_perm):
        order = rng.permutation(len(flat))
        h, c, _ = _standardize(flat[order[:n_hot]].sum(axis=0), flat[order[n_hot:]].sum(axis=0), weights)
        perm[p] = h - c
    p_value = (1 + (np.abs(perm) >= np.abs(observed_diff)).sum(axis=0)) / (1 + n_perm)

    summary = pd.DataFrame(
        dict(
            categoria=categories,
            hotspot_bruto_pct=crude_hot,
            controle_bruto_pct=crude_control,
            diferenca_bruta_pp=crude_hot - crude_control,
            hotspot_padronizado_pct=observed_hot,
            controle_padronizado_pct=observed_control,
            diferenca_padronizada_pp=observed_diff,
            ic95_inf=low,
            ic95_sup=high,
            p_permutacao=p_value,
            n_permutacoes=n_perm,
            n_bootstrap=n_boot,
            n_municipios_hotspot=n_hot,
            n_municipios_controle=len(control),
        )
    )
    strata = pd.DataFrame(
        dict(
            estrato=strata_names,
            peso_padrao_original=weights,
            peso_padrao_usado=used,
            area_hotspot_km2=hot.sum(axis=(0, 2)),
            area_controle_km2=control.sum(axis=(0, 2)),
        )
    )
    return summary, strata


def run(table, classes, rng, out_dir, tag=""):
    """Tipologia e destino em 2025, padronizados por tamanho do fragmento."""
    if tag == "_sem_2020":
        keep = (table["year"] != 2020).to_numpy()
        table, classes = table[keep].reset_index(drop=True), classes[keep]
    table = table.copy()
    table["estrato_tamanho"] = size_strata(table)
    names = stratum_names()

    typology = table[table["year"] <= pa.YEARS[-1] - 1]
    summary, strata = standardized_comparison(
        typology, "tipologia", pa.MAIN_TYPE_LABELS, "estrato_tamanho", names, rng
    )
    summary.to_csv(out_dir / f"revisao2_tipologia_padronizada_tamanho{tag}.csv", index=False, encoding="utf-8")
    strata.to_csv(out_dir / f"revisao2_estratos_tamanho_tipologia{tag}.csv", index=False, encoding="utf-8")

    natural_before, converted, _first, _dest = pa.time_to_conversion(table, classes)
    table["destino_2025"] = destination_2025(classes, natural_before, converted)
    converted_frame = table[table["destino_2025"] != ""]
    converted_frame = converted_frame[converted_frame["year"] <= pa.YEARS[-1] - 1]
    summary, strata = standardized_comparison(
        converted_frame, "destino_2025", DESTINATION_2025_LABELS, "estrato_tamanho", names, rng
    )
    summary.to_csv(out_dir / f"revisao2_destino_2025_padronizado_tamanho{tag}.csv", index=False, encoding="utf-8")
    strata.to_csv(out_dir / f"revisao2_estratos_tamanho_destino{tag}.csv", index=False, encoding="utf-8")
