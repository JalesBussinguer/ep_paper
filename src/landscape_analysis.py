"""
Análise das métricas de paisagem por hexágono (plano de métricas, seção 6):
linha de base 2019, variação bruta 2019→2025 e variação padronizada pela perda
de vegetação (padronização direta, sem modelo). A unidade é a célula; o rótulo
é o do município principal; a inferência usa bootstrap e permutação por
município (conglomerado).

Uso:
    python -m src.landscape_analysis
"""

import logging

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from . import config, hex_grid, provenance  # noqa: E402

logger = logging.getLogger(__name__)

PERIOD = config.MAIN_PERIOD
METRICS = ("pland", "lpi", "ed")
TEST_METRICS = ("lpi", "ed")
LOSS_THRESHOLD_PP = 0.5
MIN_CELLS, MIN_MUNICIPALITIES = 30, 10


# ----------------------------------------------------------------- insumos

def municipal_groups():
    """CD_MUN -> grupos; fonte única: bloco 1 (`rotulos_municipais.csv`)."""
    flags = pd.read_csv(provenance.block_dir(1) / "rotulos_municipais.csv", dtype={"CD_MUN": "string"})
    groups = pd.DataFrame({"CD_MUN": flags["CD_MUN"]})
    groups["grupo_inclusivo"] = np.where(flags[f"hot|{PERIOD}|uniao_sem_fdr"], "Hotspot", "Controle")
    groups["grupo_robusto"] = flags[f"nucleo_status|{PERIOD}"].map({"Núcleo": "Hotspot", "Nunca": "Controle"})
    groups["grupo_atual_2020_2025"] = np.where(flags["hot|atual|uniao_sem_fdr"], "Hotspot", "Controle")
    return groups


COMPARISONS = {
    "hotspot_controle": "grupo_inclusivo",
    "nucleo_nunca": "grupo_robusto",
    "hotspot_controle_atual": "grupo_atual_2020_2025",
}


def cell_table(area_km2, grain, variant):
    """Uma linha por célula, com métricas de 2019 e 2025 e filtros aplicados na etapa seguinte."""
    tag = hex_grid.size_tag(area_km2)
    metrics = pd.read_csv(config.LANDSCAPE_DIR / f"hex_metricas_{tag}_{grain}m.csv")
    metrics = metrics[metrics["variante"] == variant]
    wide = metrics.pivot(index="hex_id", columns="ano", values=["pland", "lpi", "ed", "pct_nodata"])
    wide.columns = [f"{name}_{year}" for name, year in wide.columns]
    wide = wide.reset_index()
    for metric in METRICS:
        wide[f"d{metric}"] = wide[f"{metric}_2025"] - wide[f"{metric}_2019"]
    wide["pct_nodata_max"] = wide[["pct_nodata_2019", "pct_nodata_2025"]].max(axis=1)
    hexes, _ = hex_grid.load_grid(area_km2)
    keep = ["hex_id", "cd_mun_principal", "frac_mun_principal", "frac_bioma"]
    return wide.merge(hexes[keep], on="hex_id", validate="one_to_one")


def apply_filters(cells, groups, label_col, min_frac=0.0):
    """Aplica os filtros em ordem e devolve (células, tabela de contagens)."""
    steps = [("filtro de bioma (frac_bioma ≥ 0,90)", len(cells))]
    cells = cells.merge(groups[["CD_MUN", label_col]].rename(columns={"CD_MUN": "cd_mun_principal"}),
                        on="cd_mun_principal", how="left")
    mask = cells["pland_2019"] >= config.HEX_MIN_PLAND_2019
    cells = cells[mask]
    steps.append((f"PLAND 2019 ≥ {config.HEX_MIN_PLAND_2019}%", len(cells)))
    cells = cells[cells["pct_nodata_max"] <= config.HEX_MAX_NODATA_PCT]
    steps.append((f"NoData ≤ {config.HEX_MAX_NODATA_PCT}%", len(cells)))
    if min_frac:
        cells = cells[cells["frac_mun_principal"] >= min_frac]
        steps.append((f"frac_mun_principal ≥ {min_frac}", len(cells)))
    cells = cells[cells[label_col].notna()].rename(columns={label_col: "grupo"})
    steps.append(("município com rótulo no grupo da comparação", len(cells)))
    table = pd.DataFrame(steps, columns=["filtro", "n_celulas_restantes"])
    table["n_excluidas"] = -table["n_celulas_restantes"].diff().fillna(0).astype(int)
    return cells.reset_index(drop=True), table


# -------------------------------------------------------- estatística

def make_strata(delta, edges):
    """Índice de estrato: 0 = sem perda relevante; 1.. = classes de perda (da menor à maior)."""
    index = np.zeros(len(delta), dtype=int)
    loss = delta <= -LOSS_THRESHOLD_PP
    index[loss] = 1 + np.searchsorted(edges, -delta[loss], side="right")
    return index


def loss_edges(delta, n_classes=5):
    """Limites (em pp de perda) dos quintis das células com perda, no conjunto pooled."""
    loss = -delta[delta <= -LOSS_THRESHOLD_PP]
    if len(loss) == 0:
        return np.array([])
    return np.unique(np.quantile(loss, np.linspace(0, 1, n_classes + 1)[1:-1]))


def stratum_counts(cells, strata):
    frame = pd.DataFrame({"s": strata, "grupo": cells["grupo"].to_numpy(), "m": cells["cd_mun_principal"].to_numpy()})
    cells_n = frame.groupby(["s", "grupo"]).size().unstack(fill_value=0)
    muns_n = frame.groupby(["s", "grupo"])["m"].nunique().unstack(fill_value=0)
    return cells_n, muns_n


def merge_sparse_strata(cells, strata):
    """Junta estratos vizinhos com menos de MIN_CELLS células ou MIN_MUNICIPALITIES municípios em um grupo."""
    strata = strata.copy()
    merges = []
    while True:
        cells_n, muns_n = stratum_counts(cells, strata)
        for g in ("Hotspot", "Controle"):
            for table in (cells_n, muns_n):
                if g not in table:
                    table[g] = 0
        bad = [s for s in cells_n.index
               if (cells_n.loc[s, ["Hotspot", "Controle"]] < MIN_CELLS).any()
               or (muns_n.loc[s, ["Hotspot", "Controle"]] < MIN_MUNICIPALITIES).any()]
        if not bad or len(cells_n) == 1:
            return strata, merges
        s = bad[0]
        order = list(cells_n.index)
        position = order.index(s)
        target = order[position + 1] if position + 1 < len(order) else order[position - 1]
        strata[strata == s] = target
        merges.append((int(s), int(target)))


def cluster_arrays(cells, value, strata, n_strata):
    clusters = pd.Index(cells["cd_mun_principal"].unique())
    m = clusters.get_indexer(cells["cd_mun_principal"])
    n = np.zeros((len(clusters), n_strata))
    s = np.zeros((len(clusters), n_strata))
    np.add.at(n, (m, strata), 1.0)
    np.add.at(s, (m, strata), cells[value].to_numpy())
    is_hot = (cells.groupby("cd_mun_principal")["grupo"].first().reindex(clusters) == "Hotspot").to_numpy()
    return n, s, is_hot


def _std_mean(s_h, n_h, s_c, n_c, weights):
    usable = (n_h > 0) & (n_c > 0)
    w = weights * usable
    w = w / w.sum(axis=-1, keepdims=True)
    mean_h = np.where(n_h > 0, s_h / np.where(n_h > 0, n_h, 1), 0.0)
    mean_c = np.where(n_c > 0, s_c / np.where(n_c > 0, n_c, 1), 0.0)
    return (w * mean_h).sum(axis=-1), (w * mean_c).sum(axis=-1)


def compare_groups(cells, value, strata=None, n_strata=1, weights=None, rng=None,
                   n_boot=config.LANDSCAPE_BOOT, n_perm=config.LANDSCAPE_PERMUTATIONS):
    """Diferença hotspot − controle de `value` (padronizada se houver estratos) com IC e p."""
    rng = rng or np.random.default_rng(config.LANDSCAPE_SEED)
    strata = np.zeros(len(cells), dtype=int) if strata is None else strata
    n, s, is_hot = cluster_arrays(cells, value, strata, n_strata)
    if weights is None:
        weights = np.ones(n_strata) / n_strata if n_strata > 1 else np.ones(1)
    n_h, s_h, n_c, s_c = n[is_hot], s[is_hot], n[~is_hot], s[~is_hot]
    obs_h, obs_c = _std_mean(s_h.sum(0), n_h.sum(0), s_c.sum(0), n_c.sum(0), weights)

    def draw(part_n, part_s):
        counts = rng.multinomial(len(part_n), np.full(len(part_n), 1.0 / len(part_n)), size=n_boot)
        return counts @ part_n, counts @ part_s

    bn_h, bs_h = draw(n_h, s_h)
    bn_c, bs_c = draw(n_c, s_c)
    boot_h, boot_c = _std_mean(bs_h, bn_h, bs_c, bn_c, np.broadcast_to(weights, bn_h.shape))
    low, high = np.percentile(boot_h - boot_c, [2.5, 97.5])

    n_hot = len(n_h)
    perm = np.empty(n_perm)
    for i in range(n_perm):
        order = rng.permutation(len(n))
        ph, pc = _std_mean(s[order[:n_hot]].sum(0), n[order[:n_hot]].sum(0),
                           s[order[n_hot:]].sum(0), n[order[n_hot:]].sum(0), weights)
        perm[i] = ph - pc
    diff = obs_h - obs_c
    return dict(
        media_hotspot=obs_h, media_controle=obs_c, diferenca=diff, ic95_inf=low, ic95_sup=high,
        p_permutacao=(1 + np.sum(np.abs(perm) >= abs(diff))) / (1 + n_perm), n_permutacoes=n_perm,
        n_bootstrap=n_boot, n_celulas_hotspot=int(n_h.sum()), n_celulas_controle=int(n_c.sum()),
        n_municipios_hotspot=int((n_h.sum(axis=1) > 0).sum()), n_municipios_controle=int((n_c.sum(axis=1) > 0).sum()),
    )


def descriptive(cells, value):
    return {g: (cells.loc[cells["grupo"] == g, value].mean(), cells.loc[cells["grupo"] == g, value].median())
            for g in ("Hotspot", "Controle")}


# ----------------------------------------------------------------- análise

def analyse_spec(area_km2, grain, variant, comparison, min_frac=0.0, seed_offset=0):
    """Roda 6.1–6.3 para uma combinação; devolve (baseline, bruta, padronizada, estratos, filtros)."""
    groups = municipal_groups()
    cells = cell_table(area_km2, grain, variant)
    cells, filters = apply_filters(cells, groups, COMPARISONS[comparison], min_frac)
    spec = dict(tamanho_km2=area_km2, grao_m=grain, variante=variant, comparacao=comparison, frac_mun_min=min_frac)
    rng = np.random.default_rng(config.LANDSCAPE_SEED + seed_offset)

    base, raw, standard = [], [], []
    for metric in METRICS:
        stats = compare_groups(cells, f"{metric}_2019", rng=rng)
        desc = descriptive(cells, f"{metric}_2019")
        base.append(dict(spec, metrica=metric, mediana_hotspot=desc["Hotspot"][1], mediana_controle=desc["Controle"][1], **stats))
    for metric in ("pland", *TEST_METRICS):
        stats = compare_groups(cells, f"d{metric}", rng=rng)
        desc = descriptive(cells, f"d{metric}")
        raw.append(dict(spec, metrica=f"d{metric}", mediana_hotspot=desc["Hotspot"][1], mediana_controle=desc["Controle"][1], **stats))

    delta = cells["dpland"].to_numpy()
    edges = loss_edges(delta)
    strata_raw = make_strata(delta, edges)
    strata, merges = merge_sparse_strata(cells, strata_raw)
    levels = sorted(np.unique(strata))
    mapping = {old: new for new, old in enumerate(levels)}
    strata = np.array([mapping[s] for s in strata])
    weights = np.bincount(strata, minlength=len(levels)) / len(strata)
    cells_n, muns_n = stratum_counts(cells, strata)
    strata_table = pd.DataFrame(
        dict(estrato=levels, estrato_novo=range(len(levels)), peso_padrao=weights,
             n_celulas_hotspot=cells_n.get("Hotspot", 0).reindex(range(len(levels))).to_numpy(),
             n_celulas_controle=cells_n.get("Controle", 0).reindex(range(len(levels))).to_numpy(),
             n_municipios_hotspot=muns_n.get("Hotspot", 0).reindex(range(len(levels))).to_numpy(),
             n_municipios_controle=muns_n.get("Controle", 0).reindex(range(len(levels))).to_numpy())
    )
    strata_table = pd.concat([pd.DataFrame([spec] * len(strata_table)), strata_table], axis=1)
    strata_table["limites_perda_pp"] = ";".join(f"{e:.3f}" for e in edges)
    strata_table["estratos_juntados"] = ";".join(f"{a}->{b}" for a, b in merges)
    for metric in TEST_METRICS:
        stats = compare_groups(cells, f"d{metric}", strata=strata, n_strata=len(levels), weights=weights, rng=rng)
        standard.append(dict(spec, metrica=f"d{metric}", n_estratos=len(levels), **stats))
    filters = pd.concat([pd.DataFrame([spec] * len(filters)), filters], axis=1)
    return pd.DataFrame(base), pd.DataFrame(raw), pd.DataFrame(standard), strata_table, filters, cells, strata


def holm(table, p_col="p_permutacao"):
    """Ajuste de Holm sobre as linhas da tabela (família principal)."""
    p = table[p_col].to_numpy()
    order = np.argsort(p)
    adjusted = np.empty(len(p))
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, (len(p) - rank) * p[index])
        adjusted[index] = min(1.0, running)
    out = table.copy()
    out["p_holm"] = adjusted
    out["p_bonferroni"] = np.minimum(1.0, p * len(p))
    return out


def figures(cells, strata, area_km2, out_dir):
    """Figura 1 (Δ por estrato, hotspot × controle) e figura 3 (linha de base 2019)."""
    tag = hex_grid.size_tag(area_km2)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    cells = cells.assign(estrato=strata)
    for ax, metric, label in zip(axes, TEST_METRICS, ("ΔLPI (pp)", "ΔED (m/ha)")):
        for offset, group, color in ((-0.12, "Hotspot", "#B2182B"), (0.12, "Controle", "#4D6A7A")):
            part = cells[cells["grupo"] == group].groupby("estrato")[f"d{metric}"].agg(["mean", "std", "count"])
            error = 1.96 * part["std"] / np.sqrt(part["count"])
            ax.errorbar(part.index + offset, part["mean"], yerr=error, fmt="o", color=color, label=group, capsize=2)
        ax.set_xlabel("Estrato de perda de vegetação (0 = sem perda; maior = mais perda)")
        ax.set_ylabel(label)
        ax.axhline(0, color="#999", lw=0.6)
        ax.legend(frameon=False)
    fig.suptitle("IC por célula (descritivo); inferência por bootstrap de municípios em variacao_padronizada.csv", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_dir / f"fig1_delta_por_estrato_{tag}.png", dpi=200)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
    for ax, metric in zip(axes, METRICS):
        data = [cells.loc[cells["grupo"] == g, f"{metric}_2019"].dropna() for g in ("Hotspot", "Controle")]
        ax.boxplot(data, tick_labels=["Hotspot", "Controle"], showfliers=False)
        ax.set_title(f"{metric.upper()} 2019")
    fig.tight_layout()
    fig.savefig(out_dir / f"fig3_linha_de_base_2019_{tag}.png", dpi=200)
    plt.close(fig)


def municipal_bridge(cells, area_km2, out_dir):
    """Mediana de ΔLPI e ΔED por município (visualização e discussão de política)."""
    tag = hex_grid.size_tag(area_km2)
    bridge = cells.groupby("cd_mun_principal").agg(
        dlpi_mediana=("dlpi", "median"), ded_mediana=("ded", "median"),
        dpland_mediana=("dpland", "median"), n_celulas=("hex_id", "size"), grupo=("grupo", "first"),
    ).reset_index().rename(columns={"cd_mun_principal": "CD_MUN"})
    bridge.to_csv(out_dir / f"ponte_municipal_{tag}.csv", index=False, encoding="utf-8")
    _, municipalities = hex_grid.load_equal_area_layers()
    frame = municipalities.merge(bridge, on="CD_MUN", how="left")
    fig, ax = plt.subplots(figsize=(8, 8))
    frame.plot(ax=ax, color="#F3F3F3", edgecolor="none")
    frame.dropna(subset=["dlpi_mediana"]).plot(ax=ax, column="dlpi_mediana", cmap="RdBu", legend=True,
                                                legend_kwds={"shrink": 0.5, "label": "Mediana de ΔLPI (pp)"}, edgecolor="none")
    frame[frame["grupo"] == "Hotspot"].boundary.plot(ax=ax, color="black", linewidth=0.4)
    ax.set_axis_off()
    ax.set_title(f"Mediana de ΔLPI por município (hexágonos de {int(area_km2)} km²); contorno: hotspots")
    fig.savefig(out_dir / f"fig2_mapa_municipal_dlpi_{tag}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main(areas=None):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    out_dir = config.LANDSCAPE_DIR
    (out_dir / "figuras").mkdir(parents=True, exist_ok=True)
    areas = areas or config.HEX_AREAS_KM2
    municipal_groups().rename(columns={"CD_MUN": "cd_mun"}).to_csv(out_dir / "hex_grupos.csv", index=False, encoding="utf-8")

    specs = []
    for area in areas:
        for comparison in ("hotspot_controle", "nucleo_nunca", "hotspot_controle_atual"):
            specs.append((area, 10, "10m_n8_nativa", comparison, 0.0))
        for grain, variant in ((10, "10m_n4_nativa"), (10, "10m_n8_estrita"), (30, "30m_n8_nativa")):
            specs.append((area, grain, variant, "hotspot_controle", 0.0))
        specs.append((area, 10, "10m_n8_nativa", "hotspot_controle", 0.9))

    outputs = {"base": [], "raw": [], "std": [], "strata": [], "filters": []}
    for number, (area, grain, variant, comparison, min_frac) in enumerate(specs):
        logger.info("Spec %d/%d: %s km², %s, %s, frac≥%s", number + 1, len(specs), area, variant, comparison, min_frac)
        try:
            base, raw, std, strata_table, filters, cells, strata = analyse_spec(
                area, grain, variant, comparison, min_frac, seed_offset=number
            )
        except FileNotFoundError:
            logger.warning("Métricas ausentes para %s km² / %dm; ignorado", area, grain)
            continue
        for key, table in zip(outputs, (base, raw, std, strata_table, filters)):
            outputs[key].append(table)
        if (variant, comparison, min_frac) == ("10m_n8_nativa", "hotspot_controle", 0.0):
            figures(cells, strata, area, out_dir / "figuras")
            municipal_bridge(cells, area, out_dir / "figuras")

    names = {"base": "linha_base_2019", "raw": "variacao_bruta", "std": "variacao_padronizada",
             "strata": "estratos_perda", "filters": "filtros"}
    for key, name in names.items():
        if outputs[key]:
            pd.concat(outputs[key], ignore_index=True).to_csv(out_dir / f"{name}.csv", index=False, encoding="utf-8")

    standard = pd.concat(outputs["std"], ignore_index=True)
    main_family = standard[
        (standard["variante"] == "10m_n8_nativa") & (standard["comparacao"] == "hotspot_controle")
        & (standard["frac_mun_min"] == 0.0)
    ]
    holm(main_family).to_csv(out_dir / "variacao_padronizada_familia_principal_holm.csv", index=False, encoding="utf-8")
    provenance.log_decision(
        4, "Análise principal: 10 m, vizinhança 8, classe nativa = grupo vegetacao_natural, hotspot = união Ai∪Pi sem FDR 2021-2025 "
        "(bloco 1); controle = demais municípios. Rótulos alternativos e sensibilidades em linhas separadas, sem correção de multiplicidade.",
    )
    provenance.log_decision(
        4, f"Estratos de perda: ΔPLAND > −{LOSS_THRESHOLD_PP} pp = 'sem perda'; quintis das células com perda no conjunto pooled; "
        f"estratos com < {MIN_CELLS} células ou < {MIN_MUNICIPALITIES} municípios em um grupo são juntados ao vizinho (ver estratos_perda.csv).",
    )
    provenance.log_decision(4, f"Bootstrap por município ({config.LANDSCAPE_BOOT} réplicas) e permutação de rótulos entre municípios ({config.LANDSCAPE_PERMUTATIONS}); semente {config.LANDSCAPE_SEED}.")
    provenance.log_decision(4, "Família principal (LPI e ED × 2 tamanhos de hexágono = 4 testes): ajuste de Holm (e Bonferroni, informativo) em variacao_padronizada_familia_principal_holm.csv.")
    provenance.log_decision(
        4, "Métricas implementadas com scipy.ndimage (vizinhança 8/4; borda da paisagem e de NoData não contam como borda; denominadores = pixels válidos "
        "dentro de hexágono∩bioma) e validadas contra pylandstats 3.1.0 (iguais quando não há NoData).",
    )
    provenance.write_versions(4)


if __name__ == "__main__":
    main()
