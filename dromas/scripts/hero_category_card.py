#!/usr/bin/env python3
"""Render the hero-category card for the DROMAS front page.

The front-page hero today is a continuous x continuous card (CCLE
Paclitaxel x CACNA1H, ``ccle-density.webp``).  The planned "Surprise me"
shuffle needs the same card for categorical (event) features: drug response
split by mutation status.  This script draws that template from the frozen
reference snapshot so the numbers stay reproducible:

    GDSC2 Dabrafenib AUC, grouped by GDSC mutation_gene BRAF status
    (golden anchor 63 recorded / 642 no record / 48 excluded).

The card mimics the hero's look: dark green plate, light green marks,
Source Sans 3 (the site's own woff2 is instanced when given).

Usage:
    python3 hero_category_card.py <droma.sqlite> [<SourceSans3.woff2>] [-o outdir]

Outputs ``hero_category_card.{pdf,svg,png}`` plus ``groups.csv`` (the
plotted data) in the output directory (default: alongside this script).
"""

from __future__ import annotations

import argparse
import csv
import sqlite3
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors
from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyBboxPatch, Rectangle
from scipy.stats import norm

# --- data contract -------------------------------------------------------

DRUG_PROJECT = "GDSC2"
DRUG = "Dabrafenib"
EVENT_PROJECT = "GDSC"
EVENT_TABLE = "GDSC_mutation_gene"
FEATURE = "BRAF"
# analyzeDrugEventPair() golden anchors; the script refuses to draw
# anything else.
ANCHOR = {"recorded": 63, "no_record": 642, "excluded": 48}

GROUPS = (
    # key, label, tint, centre on the 0-2 category axis
    ("no_record", "No BRAF mutation recorded", "#9BC9B8", 0.52),
    ("recorded", "BRAF mutation recorded", "#BDEDBC", 1.48),
)


def extract_groups(db: Path) -> tuple[list[tuple[str, float]], int]:
    """Pull the two AUC groups straight from the snapshot.

    Mirrors ``analyzeDrugEventPair()`` semantics: a sample is *recorded*
    when it has a BRAF row in the event table, *no record* when it appears
    in the event table without one, and *excluded* when the mutation
    project never profiled it.  Sample sets are compared by column name.
    """
    con = sqlite3.connect(f"file:{db}?immutable=1", uri=True)
    con.row_factory = sqlite3.Row
    try:
        drug = con.execute(
            f'SELECT * FROM "{DRUG_PROJECT}_drug_auc" WHERE feature_id = ?',
            (DRUG,),
        ).fetchone()
        if drug is None:
            sys.exit(f"no {DRUG} row in {DRUG_PROJECT}_drug_auc")
        recorded_samples = {
            row["samples"]
            for row in con.execute(
                f'SELECT samples FROM "{EVENT_TABLE}" WHERE features = ?',
                (FEATURE,),
            )
        }
        profiled = {
            row["samples"]
            for row in con.execute(f'SELECT DISTINCT samples FROM "{EVENT_TABLE}"')
        }
    finally:
        con.close()

    columns = [k for k in drug.keys() if k != "feature_id"]
    measured = {c: drug[c] for c in columns if drug[c] is not None}
    rows: list[tuple[str, float]] = []
    counts = {"recorded": 0, "no_record": 0}
    for column, value in measured.items():
        if column in recorded_samples:
            rows.append(("recorded", value))
            counts["recorded"] += 1
        elif column in profiled:
            rows.append(("no_record", value))
            counts["no_record"] += 1
    excluded = len(measured) - len(rows)
    if counts != {k: ANCHOR[k] for k in counts} or excluded != ANCHOR["excluded"]:
        sys.exit(
            f"anchor mismatch: {counts} + {excluded} excluded "
            f"(expected {ANCHOR}); refusing to render"
        )
    for _, value in rows:
        assert np.isfinite(value) and 0.0 <= value <= 1.0, value
    return rows, excluded


# --- card ----------------------------------------------------------------

PAPER = "#EBF3EB"
CARD = "#17372D"
INK = "#F0F8F1"
MUTED = "#C2D9CB"
QUIET = "#ABC5B7"


def load_font(source: Path | None, weight: int, outdir: Path):
    """Instance the site's variable woff2 to one weight, or fall back."""
    if source is None:
        return None
    target = outdir / f"SourceSans3-{weight}.ttf"
    try:
        from fontTools.ttLib import TTFont
        from fontTools.varLib.instancer import instantiateVariableFont

        with TTFont(source) as font:
            instantiateVariableFont(
                font, {"wght": weight}, inplace=True, updateFontNames=True
            )
            font.flavor = None
            font.save(target)
        return FontProperties(fname=target)
    except Exception as exc:  # missing fontTools or unreadable font
        print(f"font fallback ({exc}); using Arial/Helvetica", file=sys.stderr)
        return None


def draw(rows, excluded, fonts, outdir) -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 12,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
    })

    def font(weight):
        return fonts.get(weight)

    fig = plt.figure(figsize=(10.6, 7.5), facecolor=PAPER)

    # plate with soft stacked shadow
    shadow = [(offset, 0.018) for offset in np.linspace(0.027, 0.004, 16)]
    for offset, alpha in [*shadow, (0, 1)]:
        fig.add_artist(FancyBboxPatch(
            (0.049 - offset * 0.22, 0.072 - offset),
            0.902 + offset * 0.44, 0.855 + offset * 0.62,
            boxstyle="round,pad=0.005,rounding_size=0.020",
            transform=fig.transFigure, linewidth=0, facecolor=CARD, alpha=alpha,
        ))

    fig.text(0.095, 0.843,
             f"{DRUG_PROJECT} drug response · {EVENT_PROJECT} mutation data",
             fontsize=14.3, color=MUTED, fontproperties=font(600), va="center")
    fig.text(0.094, 0.783, f"{DRUG} and {FEATURE} mutation",
             fontsize=27.2, color=INK, fontproperties=font(700), va="center")

    left, bottom, width, height = 0.193, 0.289, 0.691, 0.423
    ax = fig.add_axes((left, bottom, width, height), facecolor="none", zorder=2)
    ax.set(xlim=(0, 2), ylim=(0, 1.015))
    ax.set_xticks([])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.50", "0.75", "1.00"])
    ax.tick_params(axis="y", length=0, pad=9, labelcolor=MUTED)
    for label in ax.get_yticklabels():
        label.set_fontproperties(font(400))
        label.set_fontsize(12.1)
    ax.set_ylabel(f"{DRUG} AUC", color=INK, fontsize=13.5,
                  fontproperties=font(600), labelpad=12)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.axvline(0, color="#668D7C", lw=0.8, zorder=0, clip_on=False)
    ax.axhline(0, color="#668D7C", lw=0.7, zorder=0)
    ax.grid(axis="y", color="#537263", linewidth=0.65, alpha=0.72)
    ax.set_axisbelow(True)

    def plot_group(values, center, tint):
        # Half violin: Gaussian KDE (0.045 AUC bandwidth) reflected at 0
        # and 1 so the shape stays inside the AUC domain.
        y = np.linspace(0, 1, 500)
        bandwidth = 0.045
        z = (y[:, None] - values) / bandwidth
        density = (
            norm.pdf(z) + norm.pdf(-y[:, None] - values) / bandwidth * bandwidth
            + norm.pdf(y[:, None] + values - 2) / bandwidth * bandwidth
        ).mean(axis=1)
        profile = density / density.max()
        start = center + 0.064
        edge = start + 0.275 * profile
        for fraction in np.linspace(0.15, 1, 9):
            ax.fill_betweenx(y, start, start + fraction * (edge - start),
                             color=tint, alpha=0.032, linewidth=0, zorder=2)
        ax.plot(np.where(profile >= 0.012, edge, np.nan), y,
                color=tint, alpha=0.78, lw=1.15, solid_capstyle="round", zorder=3)

        # Beeswarm: jitter on the category axis only; the AUC stays exact.
        sorted_values = np.sort(values)
        assert np.all(np.diff(y) > 0)
        local = np.interp(sorted_values, y, profile)
        span = 0.065 + 0.235 * np.sqrt(local)
        rng = np.random.default_rng(2026 + sorted_values.size)
        jitter = rng.uniform(-0.5, 0.5, sorted_values.size)
        x = center - 0.193 + span * jitter
        ax.scatter(x, sorted_values,
                   s=8 if sorted_values.size > 100 else 13.5,
                   color=tint, alpha=0.33 if sorted_values.size > 100 else 0.67,
                   linewidths=0, zorder=4)

        # Mini box: IQR + median
        q1, median, q3 = np.quantile(sorted_values, [0.25, 0.50, 0.75])
        ax.add_patch(Rectangle((center - 0.016, q1), 0.058, q3 - q1,
                               facecolor=colors.to_rgba(tint, 0.2),
                               edgecolor=tint, linewidth=0.85, zorder=5))
        ax.plot([center - 0.024, center + 0.05], [median, median],
                color=INK, linewidth=1.45, solid_capstyle="round", zorder=6)

    for key, label, tint, center in GROUPS:
        values = np.array([v for k, v in rows if k == key])
        plot_group(values, center, tint)
        x = left + width * center / 2
        fig.text(x, 0.252, label, color=INK, ha="center", va="center",
                 fontsize=14.5, fontproperties=font(600))
        fig.text(x, 0.216, f"n = {values.size}", color=tint, ha="center",
                 va="center", fontsize=12.5, fontproperties=font(600))

    fig.add_artist(mpl.lines.Line2D(
        [0.095, 0.884], [0.177, 0.177], transform=fig.transFigure,
        color="#527265", linewidth=0.7))
    fig.text(0.095, 0.143,
             "Each dot is a cell line · Box shows the middle 50% and median · "
             "Lower AUC indicates greater sensitivity",
             fontsize=11.25, color=MUTED, fontproperties=font(400), va="center")
    fig.text(0.095, 0.109,
             f"DROMAS reference snapshot · {excluded} cell lines excluded for "
             "lack of a matched mutation profile",
             fontsize=10.75, color=QUIET, fontproperties=font(400), va="center")

    stem = outdir / "hero_category_card"
    fig.savefig(stem.with_suffix(".pdf"), dpi=300)
    fig.savefig(stem.with_suffix(".svg"), dpi=300)
    fig.savefig(stem.with_suffix(".png"), dpi=300)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("db", type=Path, help="droma sqlite snapshot")
    parser.add_argument("font", nargs="?", type=Path, default=None,
                        help="optional SourceSans3 variable woff2")
    parser.add_argument("-o", "--outdir", type=Path, default=None)
    args = parser.parse_args()

    outdir = args.outdir or Path(__file__).resolve().parent
    outdir.mkdir(parents=True, exist_ok=True)
    rows, excluded = extract_groups(args.db)
    fonts = {}
    if args.font is not None:
        for weight in (400, 600, 700):
            fonts[weight] = load_font(args.font, weight, outdir)
    draw(rows, excluded, fonts, outdir)
    with (outdir / "groups.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["status", "auc"])
        writer.writerows(rows)
    print(f"n_recorded={ANCHOR['recorded']} n_no_record={ANCHOR['no_record']} "
          f"excluded={ANCHOR['excluded']} -> {outdir / 'hero_category_card.png'}")


if __name__ == "__main__":
    main()
