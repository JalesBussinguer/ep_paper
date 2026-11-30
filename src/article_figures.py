"""Figuras em inglês para a definição principal da rodada de revisão."""

import logging

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

from . import config, figures as base_figures, hex_grid, landscape_analysis

logger = logging.getLogger(__name__)

WIDTH_IN = 13.1 / 2.54
OUTPUT_DIR = config.REVIEW_DIR / "figuras_artigo"
PERIOD_DIR = config.REVIEW_DIR / "bloco1" / "2021_2025"
BLOCK1_DIR = config.REVIEW_DIR / "bloco1"
BLOCK3_DIR = config.REVIEW_DIR / "bloco3"
NUCLEUS = "nucleo_2021_2025"
NEIGHBORHOODS = (
    "Queen (base)",
    "Queen de 2ª ordem",
    "8 vizinhos mais próximos",
    "Banda de distância (150 km)",
)
CORE_COLOR = "#111111"
FDR_COLOR = "#F2C14E"
HOT_LABEL = "Hotspot"
CONTROL_LABEL = "Control"


def _prepare():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    base_figures.style()
    plt.rcParams.update(
        {
            "font.size": 7,
            "axes.titlesize": 7.5,
            "axes.labelsize": 7,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "savefig.bbox": None,
        }
    )


def _save(fig, filename):
    path = OUTPUT_DIR / filename
    fig.savefig(path, dpi=300, facecolor="white", bbox_inches=None)
    plt.close(fig)
    logger.info("Figura salva: %s", path)


def _layers():
    frame, states, outline = base_figures.load_map_layers()
    frame["CD_MUN"] = frame["CD_MUN"].astype("string")
    return frame, states, outline


def _core_ids():
    flags = pd.read_csv(
        BLOCK1_DIR / "rotulos_municipais.csv", dtype={"CD_MUN": "string"}
    )
    core = flags.loc[flags["nucleo_status|2021-2025"] == "Núcleo", "CD_MUN"]
    return set(core)


def _map_elements(ax, bounds):
    map_width = bounds[2] - bounds[0]
    map_height = bounds[3] - bounds[1]
    scale_km = base_figures.visualization.map_scale_length_km(map_width)
    scale_m = scale_km * 1000
    x0 = bounds[0] + map_width * 0.04
    y = bounds[1] + map_height * 0.045
    ax.plot([x0, x0 + scale_m], [y, y], color="black", linewidth=3, zorder=10)
    ax.plot([x0, x0 + scale_m], [y, y], color="white", linewidth=1.2, zorder=11)
    ax.text(
        x0 + scale_m / 2,
        y + map_height * 0.012,
        f"{scale_km:g} km",
        ha="center",
        va="bottom",
        fontsize=7,
        zorder=12,
    )
    ax.annotate(
        "N",
        xy=(0.95, 0.96),
        xytext=(0.95, 0.87),
        xycoords="axes fraction",
        textcoords="axes fraction",
        ha="center",
        va="bottom",
        fontsize=7,
        fontweight="bold",
        arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 1.0},
        zorder=12,
    )
    ax.text(
        0.99,
        0.015,
        "EPSG:5880",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=7,
        clip_on=False,
        zorder=12,
    )


def _gi_frame(frame):
    table = pd.read_csv(
        PERIOD_DIR / "robustez_gi_municipios.csv", dtype={"CD_MUN": "string"}
    )
    return frame.merge(table, on="CD_MUN", how="inner", validate="one_to_one")


def _core_outline(ax, merged, core_ids):
    core = merged[merged["CD_MUN"].isin(core_ids)]
    if not core.empty:
        core.boundary.plot(ax=ax, color=CORE_COLOR, linewidth=0.65, zorder=6)


def _plot_gi_map(ax, merged, column, title, states, outline, core_ids=None):
    order = list(base_figures.GI_COLORS)
    merged.plot(ax=ax, color="#F7F7F7", edgecolor="none")
    for category in order:
        part = merged[merged[column] == category]
        if not part.empty:
            part.plot(
                ax=ax,
                color=base_figures.GI_COLORS[category],
                edgecolor="white",
                linewidth=0.05,
            )
    ax.set_title(title, fontsize=7.5)
    bounds = outline.total_bounds
    base_figures.finish_map(ax, outline, states, bounds)
    if core_ids:
        _core_outline(ax, merged, core_ids)
    _map_elements(ax, bounds)


def _hot_count(robust):
    columns = [
        column
        for column in robust.columns
        if column.startswith("classe|area|") or column.startswith("classe|pct|")
    ]
    if len(columns) != 8:
        raise ValueError(f"Esperadas 8 classes Gi*; encontradas {len(columns)}.")
    return robust[columns].apply(
        lambda row: sum(str(value).startswith("Hot Spot") for value in row), axis=1
    )


def _plot_hot_count_map(ax, merged, states, outline, core_ids, title=None):
    bounds = outline.total_bounds
    frame = merged.copy()
    frame["n_hot_combinations"] = _hot_count(frame)
    frame.plot(ax=ax, column="n_hot_combinations", cmap="OrRd", vmin=0, vmax=8, edgecolor="white", linewidth=0.05)
    _core_outline(ax, frame, core_ids)
    base_figures.finish_map(ax, outline, states, bounds)
    _map_elements(ax, bounds)
    if title:
        ax.set_title(title, fontsize=7.5, loc="right", pad=2)
    image = ax.collections[0]
    colorbar = ax.figure.colorbar(image, ax=ax, fraction=0.038, pad=0.015, ticks=range(9))
    colorbar.set_label("Hotspot combinations (0–8)", fontsize=7)
    colorbar.ax.tick_params(labelsize=7)


def figure_01(frame, states, outline, merged, core_ids):
    fig, axes = plt.subplots(3, 1, figsize=(WIDTH_IN, 9.0))
    _plot_gi_map(
        axes[0], merged, "classe|area|Queen (base)", "Deforested area (Ai)", states, outline
    )
    _plot_gi_map(
        axes[1], merged, "classe|pct|Queen (base)", "Deforested share (Pi)", states, outline
    )
    _plot_hot_count_map(
        axes[2],
        merged,
        states,
        outline,
        core_ids,
        "Hotspot combinations (0–8)",
    )
    for ax, letter in zip(axes, "abc"):
        base_figures.panel_label(ax, letter)
    handles = [
        Patch(facecolor=base_figures.GI_COLORS[category], label=base_figures.GI_LABELS[category])
        for category in base_figures.GI_COLORS
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=7)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.13, top=0.96, hspace=0.1)
    _save(fig, "fig01_hotspots_gi_star_2021_2025.png")


def figure_02(frame, states, outline):
    yearly = pd.read_csv(config.YEARLY_MUNICIPAL_AREA_PATH)
    area = yearly[yearly["year"].between(2021, 2025)].groupby("year")["area_km2"].sum()
    periods = pd.read_csv(PERIOD_DIR / "robustez_gi_periodos.csv")
    annual = periods[periods["periodo"].astype(str).isin([str(year) for year in range(2021, 2026)])]
    annual = annual.pivot(index="periodo", columns="variavel", values="n_hotspots").reindex(
        [str(year) for year in range(2021, 2026)]
    )
    stability = pd.read_csv(
        PERIOD_DIR / "robustez_gi_estabilidade_municipios.csv", dtype={"CD_MUN": "string"}
    )
    merged = frame.merge(stability[["CD_MUN", "status_area"]], on="CD_MUN", how="left")

    fig = plt.figure(figsize=(WIDTH_IN, 7.5))
    grid = fig.add_gridspec(2, 1, height_ratios=(0.75, 1.25), hspace=0.18)
    ax = fig.add_subplot(grid[0])
    years = [str(year) for year in range(2021, 2026)]
    ax.bar(years, area.reindex(range(2021, 2026)).to_numpy(), color="#6D8F6A", label="Deforested area")
    ax.set_ylabel("Deforested area (km²)")
    ax.set_xlabel("PRODES year")
    ax.set_ylim(bottom=0)
    twin = ax.twinx()
    if "area" in annual:
        twin.plot(years, annual["area"], marker="o", color="#B2182B", label="Ai hotspots")
    if "pct" in annual:
        twin.plot(years, annual["pct"], marker="s", color="#2166AC", label="Pi hotspots")
    twin.set_ylabel("Hotspot municipalities (n)")
    twin.set_ylim(bottom=0)
    handles, labels = ax.get_legend_handles_labels()
    other_handles, other_labels = twin.get_legend_handles_labels()
    ax.legend(
        handles + other_handles,
        labels + other_labels,
        frameon=False,
        loc="upper center",
        ncol=3,
    )
    base_figures.panel_label(ax, "a")

    ax = fig.add_subplot(grid[1])
    status_colors = {
        "Persistente": "#B2182B",
        "Emergente (só 2024-2025)": "#2166AC",
        "Desaparece (só 2021-2023)": "#F4A582",
    }
    status_labels = {
        "Persistente": "Persistent (both periods)",
        "Emergente (só 2024-2025)": "Emerging (2024–2025 only)",
        "Desaparece (só 2021-2023)": "Disappeared (2021–2023 only)",
        "Sem hotspot": "Never hotspot",
    }
    frame.plot(ax=ax, color="#F7F7F7", edgecolor="none")
    for status, color in status_colors.items():
        part = merged[merged["status_area"] == status]
        if not part.empty:
            part.plot(ax=ax, color=color, edgecolor="white", linewidth=0.05)
    bounds = outline.total_bounds
    base_figures.finish_map(ax, outline, states, bounds)
    _map_elements(ax, bounds)
    centers = pd.read_csv(PERIOD_DIR / "robustez_gi_centro_gravidade.csv")
    points = gpd.GeoSeries(
        gpd.points_from_xy(centers["lon"], centers["lat"]), crs="EPSG:4326"
    ).to_crs(config.METRIC_CRS)
    if len(points) >= 2:
        ax.annotate(
            "",
            xy=(points.iloc[1].x, points.iloc[1].y),
            xytext=(points.iloc[0].x, points.iloc[0].y),
            arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 1.2},
            zorder=7,
        )
        ax.scatter(points.geometry.x, points.geometry.y, s=12, color="white", edgecolor="black", zorder=8)
    handles = [Patch(facecolor="#F7F7F7", label=status_labels["Sem hotspot"])]
    handles.extend(Patch(facecolor=color, label=status_labels[status]) for status, color in status_colors.items())
    handles.append(Patch(facecolor="white", edgecolor="black", label="Center of gravity (2021–2023 → 2024–2025)"))
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=7)
    base_figures.panel_label(ax, "b")
    fig.subplots_adjust(left=0.09, right=0.87, bottom=0.13, top=0.92, hspace=0.18)
    _save(fig, "fig02_dinamica_temporal_2021_2025.png")


def figure_03(frame, states, outline, merged, core_ids):
    table = pd.read_csv(PERIOD_DIR / "robustez_gi_vizinhanca.csv")
    robust = merged
    fig, axes = plt.subplots(
        2, 2, figsize=(WIDTH_IN, 5.7), gridspec_kw={"height_ratios": (0.8, 1.1)}
    )
    positions = np.arange(len(NEIGHBORHOODS))
    width = 0.36
    for ax, variable, title, letter in (
        (axes[0, 0], "area", "Deforested area (Ai)", "a"),
        (axes[0, 1], "pct", "Deforested share (Pi)", "b"),
    ):
        part = table[table["variavel"] == variable].set_index("vizinhanca").reindex(NEIGHBORHOODS)
        q10 = []
        for neighborhood in NEIGHBORHOODS:
            z = robust[f"z|{variable}|{neighborhood}"]
            q = robust[f"q_fdr|{variable}|{neighborhood}"]
            q10.append(int(((z > 0) & (q <= 0.10)).sum()))
        ax.bar(positions - width / 2, part["n_hotspots"], width, color="#B2182B", label="Without FDR")
        ax.bar(positions + width / 2, q10, width, color="#F4A582", label="FDR, q ≤ 0.10")
        ax.set_xticks(positions, ("Queen", "Queen 2nd", "8 nearest", "150 km"))
        ax.tick_params(axis="x", labelrotation=25)
        for label in ax.get_xticklabels():
            label.set_ha("right")
        ax.set_ylabel("Hotspot municipalities (n)")
        ax.set_title(title)
        ax.legend(frameon=False, fontsize=7)
        base_figures.panel_label(ax, letter)

    jaccard = table[table["vizinhanca"] != NEIGHBORHOODS[0]].pivot(
        index="vizinhanca", columns="variavel", values="jaccard_vs_base"
    ).reindex(NEIGHBORHOODS[1:])
    ax = axes[1, 0]
    ax.barh(np.arange(3) - 0.18, jaccard["area"], 0.34, color="#4D6A7A", label="Ai")
    ax.barh(np.arange(3) + 0.18, jaccard["pct"], 0.34, color="#9DB4C0", label="Pi")
    ax.set_yticks(np.arange(3), ("Queen 2nd", "8 nearest", "150 km"))
    ax.set_xlim(0, 1)
    ax.set_xlabel("Jaccard index vs. Queen")
    ax.legend(frameon=False)
    ax.invert_yaxis()
    base_figures.panel_label(ax, "c")

    _plot_hot_count_map(
        axes[1, 1],
        robust,
        states,
        outline,
        core_ids,
        "Hotspot combinations (0–8)",
    )
    base_figures.panel_label(axes[1, 1], "d")
    fig.subplots_adjust(left=0.13, right=0.98, bottom=0.06, top=0.95, hspace=0.32, wspace=0.17)
    _save(fig, "fig03_robustez_gi_star_2021_2025.png")


def _hex_map(ax, area_km2, frame, states, outline, core_ids):
    tag = hex_grid.size_tag(area_km2)
    hexes, _ = hex_grid.load_grid(area_km2)
    table = pd.read_csv(BLOCK3_DIR / f"hex_gi_{tag}_2021_2025.csv")
    hexes = hexes[hexes["filtro_bioma"]].merge(
        table, on="hex_id", how="left", validate="one_to_one"
    )
    hexes = hexes.to_crs(config.METRIC_CRS)
    bounds = outline.total_bounds
    hexes.plot(ax=ax, color="#F4F4F4", edgecolor="white", linewidth=0.08)
    for category, color in base_figures.GI_COLORS.items():
        part = hexes[hexes["gi_bin"] == category]
        if not part.empty:
            part.plot(ax=ax, color=color, edgecolor="white", linewidth=0.08)
    surviving = hexes[hexes["hot_fdr_q10"].fillna(False)]
    if not surviving.empty:
        surviving.boundary.plot(ax=ax, color=FDR_COLOR, linewidth=0.65, zorder=5)
    core = frame[frame["CD_MUN"].isin(core_ids)]
    if not core.empty:
        core.boundary.plot(ax=ax, color=CORE_COLOR, linewidth=0.7, zorder=6)
    outline.plot(ax=ax, facecolor="none", edgecolor="black", linewidth=0.6, zorder=7)
    states.boundary.plot(ax=ax, color="#777777", linewidth=0.25, zorder=4)
    base_figures.finish_map(ax, outline, states, bounds)
    _map_elements(ax, bounds)
    ax.set_title(f"{area_km2:g} km² hexagons", fontsize=7.5)


def figure_hex(frame, states, outline, core_ids):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH_IN, 4.5))
    for ax, area in zip(axes, config.HEX_AREAS_KM2):
        _hex_map(ax, area, frame, states, outline, core_ids)
        base_figures.panel_label(ax, "a" if area == 100 else "b")
    handles = [
        Patch(facecolor=base_figures.GI_COLORS[category], label=base_figures.GI_LABELS[category])
        for category in base_figures.GI_COLORS
    ]
    handles.extend(
        [
            Patch(facecolor="none", edgecolor=FDR_COLOR, label="FDR q ≤ 0.10"),
            Patch(facecolor="none", edgecolor=CORE_COLOR, label="Robust hotspot core"),
        ]
    )
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=7)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.16, top=0.94, wspace=0.1)
    _save(fig, "fig_hex_gi_2021_2025.png")


def _landscape_cells(area_km2):
    cells = landscape_analysis.cell_table(area_km2, 10, "10m_n8_nativa")
    cells, _ = landscape_analysis.apply_filters(
        cells, landscape_analysis.municipal_groups(), "grupo_robusto"
    )
    raw = landscape_analysis.make_strata(
        cells["dpland"].to_numpy(),
        landscape_analysis.loss_edges(cells["dpland"].to_numpy()),
    )
    strata, _ = landscape_analysis.merge_sparse_strata(cells, raw)
    levels = sorted(np.unique(strata))
    mapping = {old: new for new, old in enumerate(levels)}
    strata = np.array([mapping[value] for value in strata])
    return cells.assign(estrato=strata)


def figure_landscape_strata():
    cells_by_area = {area: _landscape_cells(area) for area in config.HEX_AREAS_KM2}
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH_IN, 4.4))
    for row, metric in enumerate(("lpi", "ed")):
        for column, area in enumerate(config.HEX_AREAS_KM2):
            ax = axes[row, column]
            cells = cells_by_area[area]
            for offset, group, color, label in (
                (-0.12, "Hotspot", "#B2182B", "Robust hotspot core"),
                (0.12, "Controle", "#4D6A7A", "Never hotspot"),
            ):
                part = cells[cells["grupo"] == group].groupby("estrato")[f"d{metric}"].agg(["mean", "std", "count"])
                error = 1.96 * part["std"] / np.sqrt(part["count"])
                ax.errorbar(
                    part.index + offset,
                    part["mean"],
                    yerr=error,
                    fmt="o-",
                    ms=2.5,
                    lw=0.8,
                    color=color,
                    label=label,
                    capsize=1.5,
                )
            ax.axhline(0, color="#999999", lw=0.5)
            ax.set_title(f"Δ{metric.upper()} · {area:g} km²", fontsize=7.5)
            ax.set_ylabel("Change (percentage points)" if metric == "lpi" else "Change (m/ha)")
            ax.set_xlabel("Vegetation-loss stratum (0 = no loss)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, fontsize=7)
    fig.subplots_adjust(left=0.14, right=0.99, bottom=0.18, top=0.94, hspace=0.35, wspace=0.3)
    _save(fig, "fig_paisagem_estratos.png")


def figure_landscape_baseline():
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH_IN, 4.8))
    for row, area in enumerate(config.HEX_AREAS_KM2):
        cells = _landscape_cells(area)
        for column, metric in enumerate(("pland", "lpi", "ed")):
            ax = axes[row, column]
            values = [
                cells.loc[cells["grupo"] == group, f"{metric}_2019"].dropna().to_numpy()
                for group in ("Hotspot", "Controle")
            ]
            boxes = ax.boxplot(
                values,
                tick_labels=("Core", "Never"),
                showfliers=False,
                widths=0.65,
                patch_artist=True,
            )
            for box, color in zip(boxes["boxes"], ("#B2182B", "#4D6A7A")):
                box.set_facecolor(color)
                box.set_alpha(0.35)
            ax.set_title(f"{metric.upper()} · {area:g} km²", fontsize=7.5)
            ax.set_ylabel(
                "2019 baseline (m/ha)" if metric == "ed" else "2019 baseline (%)"
            )
    handles = [
        Patch(facecolor="#B2182B", alpha=0.35, label="Robust hotspot core"),
        Patch(facecolor="#4D6A7A", alpha=0.35, label="Never hotspot"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=7)
    fig.subplots_adjust(left=0.12, right=0.99, bottom=0.13, top=0.93, hspace=0.35, wspace=0.35)
    _save(fig, "fig_paisagem_linha_base.png")


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    _prepare()
    frame, states, outline = _layers()
    merged = _gi_frame(frame)
    core_ids = _core_ids()
    figure_01(frame, states, outline, merged, core_ids)
    figure_02(frame, states, outline)
    figure_03(frame, states, outline, merged, core_ids)
    figure_hex(frame, states, outline, core_ids)
    figure_landscape_strata()
    figure_landscape_baseline()


if __name__ == "__main__":
    main()
