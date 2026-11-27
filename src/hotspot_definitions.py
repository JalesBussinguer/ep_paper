"""
Definições alternativas de hotspot municipal (saída do bloco 1) em um formato
que o restante do pipeline já consome: um CSV com as colunas do arquivo atual
(`gi_bin`, `gi_bin_pct`) mais `grupo_definicao` (Hotspot, Controle, Excluído).
"""

import contextlib

import numpy as np
import pandas as pd

from . import config, provenance

NUCLEUS = "nucleo_robusto"
ORIGINAL_HOTSPOT_CSV = config.HOTSPOT_CSV_PATH

DEFINITIONS = {
    "atual": dict(period=None, key=None, fdr=False, nucleus=False),
    "uniao_2021_2025": dict(period="2021-2025", key="uniao_sem_fdr", fdr=False, nucleus=False),
    "uniao_fdr_q10_2021_2025": dict(period="2021-2025", key="uniao_fdr_q10", fdr=True, nucleus=False),
    "uniao_fdr_q05_2021_2025": dict(period="2021-2025", key="uniao_fdr_q05", fdr=True, nucleus=False),
    "nucleo_2021_2025": dict(period="2021-2025", key=NUCLEUS, fdr=False, nucleus=True),
}


@contextlib.contextmanager
def override_config(**values):
    """Substitui atributos de `config` durante a execução (os módulos os leem em tempo de chamada)."""
    previous = {name: getattr(config, name) for name in values}
    for name, value in values.items():
        setattr(config, name, value)
    try:
        yield
    finally:
        for name, value in previous.items():
            setattr(config, name, value)


def _period_dir(period):
    return provenance.block_dir(1) / period.replace("-", "_")


def labels_frame(name):
    """Tabela municipal da definição `name` (formato do `municipios_hotspots_cerrado.csv`)."""
    spec = DEFINITIONS[name]
    original = pd.read_csv(
        ORIGINAL_HOTSPOT_CSV, dtype={"CD_MUN": "string"},
        usecols=["CD_MUN", "NM_MUN", "SIGLA_UF", "NM_UF", "gi_bin", "gi_bin_pct"],
    )
    if spec["period"] is None:
        original["grupo_definicao"] = np.where(
            original["gi_bin"].str.startswith("Hot") | original["gi_bin_pct"].str.startswith("Hot"),
            "Hotspot", "Controle",
        )
        return original

    robust = pd.read_csv(_period_dir(spec["period"]) / "robustez_gi_municipios.csv", dtype={"CD_MUN": "string"})
    flags = pd.read_csv(provenance.block_dir(1) / "rotulos_municipais.csv", dtype={"CD_MUN": "string"})
    period = spec["period"]
    column = "classe_fdr" if spec["fdr"] else "classe"
    frame = original[["CD_MUN", "NM_MUN", "SIGLA_UF", "NM_UF"]].merge(
        robust[["CD_MUN", f"{column}|area|Queen (base)", f"{column}|pct|Queen (base)"]],
        on="CD_MUN", how="inner", validate="one_to_one",
    ).rename(columns={f"{column}|area|Queen (base)": "gi_bin", f"{column}|pct|Queen (base)": "gi_bin_pct"})
    frame = frame.merge(flags[["CD_MUN", f"hot|{period}|{spec['key']}", f"nucleo_status|{period}"]],
                        on="CD_MUN", validate="one_to_one")
    hot = frame[f"hot|{period}|{spec['key']}"].astype(bool)
    if spec["nucleus"]:
        status = frame[f"nucleo_status|{period}"]
        frame["grupo_definicao"] = np.select(
            [hot, status == "Nunca"], ["Hotspot", "Controle"], default="Excluído"
        )
    else:
        frame["grupo_definicao"] = np.where(hot, "Hotspot", "Controle")
    return frame.drop(columns=[f"hot|{period}|{spec['key']}", f"nucleo_status|{period}"])


def nucleus_status(name):
    """Status núcleo/intermediário/nunca (CD_MUN -> status) do período da definição."""
    period = DEFINITIONS[name]["period"] or "2020-2025"
    flags = pd.read_csv(provenance.block_dir(1) / "rotulos_municipais.csv", dtype={"CD_MUN": "string"})
    return flags.set_index("CD_MUN")[f"nucleo_status|{period}"]


def write_labels(name, path):
    frame = labels_frame(name)
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8")
    return frame
