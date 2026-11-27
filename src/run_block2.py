"""
Bloco 2 da resposta ao parecer: refaz as comparações hotspot × controle
(RQ2/RQ3) para cada definição candidata de hotspot, com e sem a coorte 2020.
Não refaz a amostra nem a extração de pixels.

Uso:
    python -m src.run_block2 [definição ...]
"""

import logging
import sys
import time

import numpy as np
import pandas as pd

from . import (
    config, figures, hotspot_definitions as hd, pixel_analysis, provenance,
    revision_analyses, size_destination_analyses,
)

logger = logging.getLogger(__name__)

FIGURE_FILES = (
    "fig05_tipologia_hotspot_controle.png",
    "fig06_conversao_acumulada.png",
    "fig07_conversao_destino.png",
)


def make_figures(out_dir, name, layers):
    figures.style()
    figures_dir = out_dir / "figuras"
    figures_dir.mkdir(exist_ok=True)
    figures.fig_typology()
    figures.fig_conversion()
    frame, states, outline = layers
    figures.fig_conversion_maps(frame, states, outline)
    for file in FIGURE_FILES:
        source = figures_dir / file
        if source.exists():
            source.replace(figures_dir / f"{source.stem}_{name}{source.suffix}")


def headline(out_dir, name):
    """Linha-resumo da definição: conversão no ano da detecção e teste global."""
    rows = []
    for suffix in ("", "_sem_2020"):
        comparison = pd.read_csv(out_dir / f"comparacao_hotspot_controle{suffix}.csv")
        tests = pd.read_csv(out_dir / f"comparacao_hotspot_controle{suffix}_testes.csv")
        for _, label in comparison.iterrows():
            rows.append(
                dict(
                    definicao=name, coorte_2020="sem" if suffix else "com",
                    categoria=label["categoria"], hotspot_pct=label["hotspot_pct"],
                    controle_pct=label["controle_pct"], diferenca_pp=label["diferenca_pp"],
                    ic95_inf=label["ic95_inf"], ic95_sup=label["ic95_sup"],
                    v_cramer=tests["v_cramer"].iloc[0],
                    p_permutacao_municipios=tests["p_permutacao_municipios"].iloc[0],
                    n_municipios_hotspot=tests["n_municipios_hotspot"].iloc[0],
                    n_municipios_controle=tests["n_municipios_controle"].iloc[0],
                )
            )
    return rows


def main(names=None, with_figures=True):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    block = provenance.block_dir(2)
    names = names or list(hd.DEFINITIONS)
    layers = figures.load_map_layers() if with_figures else None
    if layers is not None:
        layers[0]["CD_MUN"] = layers[0]["CD_MUN"].astype("string")
    summary = []
    for name in names:
        start = time.time()
        out_dir = block / name
        out_dir.mkdir(parents=True, exist_ok=True)
        labels = hd.write_labels(name, out_dir / "_rotulos_municipais.csv")
        status = hd.nucleus_status(name)
        logger.info("Definição %s: %s", name, labels["grupo_definicao"].value_counts().to_dict())
        with hd.override_config(
            HOTSPOT_CSV_PATH=out_dir / "_rotulos_municipais.csv",
            REFINED_DIR=out_dir,
            FIGURES_DIR=out_dir / "figuras",
        ):
            table, classes, _ = pixel_analysis.main()
            for tag in ("", "_sem_2020"):
                revision_analyses.run(table, classes, status, out_dir, pixel_analysis.SEED + 11, tag)
                size_destination_analyses.run(
                    table, classes, np.random.default_rng(pixel_analysis.SEED + 23), out_dir, tag
                )
            if with_figures:
                make_figures(out_dir, name, layers)
        summary.extend(headline(out_dir, name))
        provenance.log_decision(
            2, f"{name}: {labels['grupo_definicao'].value_counts().to_dict()}; {(time.time() - start) / 60:.1f} min."
        )
    pd.DataFrame(summary).to_csv(block / "resumo_comparacao_definicoes.csv", index=False, encoding="utf-8")
    provenance.log_decision(
        2,
        f"Testes de comparação: {pixel_analysis.N_PERM} permutações de rótulos entre municípios e "
        f"{pixel_analysis.N_BOOT} réplicas bootstrap por município (iguais às das saídas atuais); "
        "p mínimo = 1/(1+permutações).",
    )
    provenance.log_decision(
        2, "Amostra de Poisson e extração de pixels reaproveitadas sem alteração; só os rótulos municipais mudam.",
    )
    provenance.log_decision(
        2, "Padronização por tamanho: classes de SAMPLE_SIZE_BREAKS_KM2, pesos = distribuição conjunta da área HT; estratos vazios em um grupo saem e os pesos são renormalizados.",
    )
    provenance.write_versions(2)
    logger.info("Bloco 2 concluído")


if __name__ == "__main__":
    main(sys.argv[1:] or None)
