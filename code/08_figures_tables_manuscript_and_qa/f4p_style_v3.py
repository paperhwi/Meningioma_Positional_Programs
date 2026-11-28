"""
Revision 2026-11-20 v3 — Shared ChenLiu-1996/figures4papers Publication Style Engine.
Exports to figures/revision_20261120_v3_f4p/{main,supplementary} (preserving v2 intact).
Slightly boosted base font size and compact 14.4-in width improve legibility at 178 mm print width (R08).
"""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
OUT_BASE = ROOT / "figures/revision_20261120_v3_f4p"
OUT_MAIN = OUT_BASE / "main"
OUT_SUPP = OUT_BASE / "supplementary"
MPL_CACHE = OUT_BASE / ".mplcache"
for _d in (OUT_MAIN, OUT_SUPP, MPL_CACHE):
    _d.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib import font_manager

PALETTE = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "blue_light": "#B7D0EC",
    "green_1": "#DDF3DE",
    "green_2": "#AADCA9",
    "green_3": "#8BCF8B",
    "teal": "#42949E",
    "red_1": "#F6CFCB",
    "red_2": "#E9A6A1",
    "red_strong": "#B64342",
    "neutral": "#CFCECE",
    "gray_mid": "#767676",
    "gray_dark": "#4D4D4D",
    "ink": "#272727",
    "highlight": "#FFD700",
    "amber": "#C97B1D",
    "violet": "#9A4D8E",
}

F4P_W = 14.4


def apply_f4p_style(font_size: float = 14.5, axes_linewidth: float = 2.2) -> None:
    for fname in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
        fp = Path("C:/Windows/Fonts") / fname
        if fp.exists():
            font_manager.fontManager.addfont(str(fp))

    plt.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans", "sans-serif"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "font.size": font_size,
        "axes.titlesize": font_size + 0.8,
        "axes.titleweight": "bold",
        "axes.titlepad": 9.0,
        "axes.labelsize": font_size,
        "axes.labelweight": "normal",
        "axes.labelpad": 6.0,
        "xtick.labelsize": font_size - 1.5,
        "ytick.labelsize": font_size - 1.5,
        "legend.fontsize": font_size - 2.0,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": axes_linewidth,
        "axes.edgecolor": PALETTE["ink"],
        "axes.labelcolor": PALETTE["ink"],
        "xtick.color": PALETTE["ink"],
        "ytick.color": PALETTE["ink"],
        "xtick.major.width": axes_linewidth * 0.85,
        "ytick.major.width": axes_linewidth * 0.85,
        "xtick.major.size": 5.5,
        "ytick.major.size": 5.5,
        "text.color": PALETTE["ink"],
        "axes.grid": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.unicode_minus": True,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.dpi": 600,
    })


def panel_tag(ax, letter: str, x: float = -0.15, y: float = 1.06) -> None:
    ax.text(
        x, y, letter,
        transform=ax.transAxes,
        fontsize=20.5,
        fontweight="bold",
        va="bottom",
        ha="left",
        color=PALETTE["ink"],
    )


def div_cmap(low: str = PALETTE["blue_main"], high: str = PALETTE["red_strong"], name: str = "f4p_div"):
    return mcolors.LinearSegmentedColormap.from_list(name, [low, "#FFFFFF", high])


def seq_cmap_blue():
    return mcolors.LinearSegmentedColormap.from_list(
        "f4p_blue", ["#F4F7FB", "#B7D0EC", PALETTE["blue_secondary"], PALETTE["blue_main"], "#07254A"]
    )


def seq_cmap_red():
    return mcolors.LinearSegmentedColormap.from_list(
        "f4p_red", ["#FBF4F4", PALETTE["red_1"], PALETTE["red_2"], PALETTE["red_strong"], "#6B1919"]
    )


def save_f4p(fig, out_dir: Path, stem: str, dpi: int = 600) -> None:
    for ext in ("png", "pdf", "svg"):
        kwargs = {"bbox_inches": "tight", "pad_inches": 0.14, "facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = dpi
        fig.savefig(out_dir / f"{stem}.{ext}", **kwargs)
    plt.close(fig)
    print(f"[f4p-v3] Saved {out_dir.name}/{stem}.png/.pdf/.svg", flush=True)
