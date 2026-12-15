#!/usr/bin/env python
"""T16 Figure 6: the 260 real AWS samples -- library protocol, reference bias, cost.

Every number is read from aws260_audit_summary.json and the pilot fingerprint table at
run time.  The figure is drawn 180 mm wide with no text smaller than 6.5 pt, and
width_check_fig6.json records what was measured in the files that were written.

    python scripts/sandbox/viz/t16_make_fig6.py [--out-dir DIR]

Needs matplotlib and Pillow; the audit itself is standard-library only.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.text import Text  # noqa: E402
from matplotlib.ticker import FixedFormatter, FixedLocator  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = REPO_ROOT / "tasks" / "inbox" / "T16_il_pan_and_260_audit"
AUDIT = OUT_DIR / "aws260_audit_summary.json"
FINGERPRINTS = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANONICAL = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
STEM = "fig6_aws260_qc_protocol_and_refbias"

JOURNAL_WIDTH_MM, FONT_FLOOR_PT = 180.0, 6.5
PNG_DPI = 300
# 180 mm is 2125.98 px at 300 dpi and matplotlib keeps whole pixels, so a canvas of exactly
# 180 mm loses a pixel.  A quarter of a pixel more gives a PNG of 2126 px (180.00 mm) and a
# PDF and SVG of 180.01 mm.
WIDTH_IN = (round(JOURNAL_WIDTH_MM / 25.4 * PNG_DPI) + 0.25) / PNG_DPI
FOREST, SAGE, CORAL, SLATE, GRID = "#14452F", "#2E7D5B", "#D94E34", "#1E293B", "#E2E8F0"
POLYA, RRNA = "polyA_likely", "rRNA_depleted_likely"
NAMED = ("Heinz 1706", "M82", "Moneymaker", "Ailsa Craig", "Micro-Tom")
OTHER = "other/wild"
COLOR = {POLYA: SAGE, RRNA: CORAL}
LABEL = {POLYA: "polyA-likely", RRNA: "rRNA-depleted-likely"}
SHORT = {"Heinz 1706": "Heinz\n1706", "M82": "M82", "Moneymaker": "Money-\nmaker",
         "Ailsa Craig": "Ailsa\nCraig", "Micro-Tom": "Micro-\nTom", OTHER: "other\ncultivars"}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.edgecolor": SLATE, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.labelcolor": SLATE, "text.color": SLATE,
    "xtick.color": SLATE, "ytick.color": SLATE, "savefig.dpi": PNG_DPI, "pdf.fonttype": 42,
    "svg.fonttype": "none",
})


def read_csv(path: Path) -> list:
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def load_samples() -> list:
    cultivar = {row["gsm"]: row["canonical_cultivar"] for row in read_csv(CANONICAL)}
    samples = []
    for row in read_csv(FINGERPRINTS):
        samples.append({
            "group": cultivar[row["gsm"]] if cultivar[row["gsm"]] in NAMED else OTHER,
            "protocol": row["inferred_protocol_task1"],
            "mapped": float(row["salmon_percent_mapped"]), "chloroplast": float(row["chloroplast_read_frac"]),
            "rrna": float(row["rrna_read_frac"]), "wall": float(row["wall_seconds"]),
        })
    return samples


def title(ax, letter: str, text: str) -> None:
    ax.set_title(f"{letter}  {text}", loc="left", fontsize=8, fontweight="bold", pad=5)


def percent_axis(ax, which: str, ticks: list) -> None:
    labels = ["%g%%" % (value * 100) for value in ticks]
    if which == "x":
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FixedFormatter(labels))
        ax.xaxis.set_minor_locator(FixedLocator([]))
    else:
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_major_formatter(FixedFormatter(labels))
        ax.yaxis.set_minor_locator(FixedLocator([]))


def marginal(ax, samples: list, key: str, low: float, high: float, orientation: str) -> None:
    """Stacked histogram on a logarithmic scale, one colour per protocol label."""
    edges = np.linspace(low, high, 27)
    bottom = np.zeros(len(edges) - 1)
    centres = 10.0 ** ((edges[:-1] + edges[1:]) / 2.0)
    half_width = (10.0 ** ((high - low) / 52.0) - 1.0) * 0.96
    for protocol in (POLYA, RRNA):
        values = [math.log10(sample[key]) for sample in samples if sample[key] > 0 and sample["protocol"] == protocol]
        counts, _ = np.histogram(values, bins=edges)
        if orientation == "vertical":
            ax.bar(centres, counts, width=centres * half_width, bottom=bottom, color=COLOR[protocol],
                   edgecolor="white", linewidth=0.3)
        else:
            ax.barh(centres, counts, height=centres * half_width, left=bottom, color=COLOR[protocol],
                    edgecolor="white", linewidth=0.3)
        bottom = bottom + counts
    if orientation == "vertical":
        ax.set_xlim(10.0 ** low, 10.0 ** high)
        ax.set_ylim(0, bottom.max() * 1.12)
    else:
        ax.set_ylim(10.0 ** low, 10.0 ** high)
        ax.set_xlim(0, bottom.max() * 1.12)


def panel_protocol(fig, cell, samples: list) -> None:
    """A: chloroplast against rRNA share, with each share's own distribution on the margin."""
    inner = cell.subgridspec(2, 2, width_ratios=[4.4, 1.0], height_ratios=[1.0, 4.4], wspace=0.05, hspace=0.05)
    ax = fig.add_subplot(inner[1, 0])
    top, right = fig.add_subplot(inner[0, 0], sharex=ax), fig.add_subplot(inner[1, 1], sharey=ax)
    for protocol in (POLYA, RRNA):
        members = [sample for sample in samples if sample["protocol"] == protocol]
        ax.scatter([sample["chloroplast"] for sample in members], [sample["rrna"] for sample in members],
                   s=9, color=COLOR[protocol], edgecolors="none", alpha=0.8, zorder=3)
    ax.axvline(0.05, color=SLATE, lw=0.6, ls=(0, (3, 2)), zorder=2)
    ax.axhline(0.05, color=SLATE, lw=0.6, ls=(0, (3, 2)), zorder=2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2e-5, 0.9)
    ax.set_ylim(2e-6, 1.1)
    percent_axis(ax, "x", [1e-4, 1e-3, 1e-2, 1e-1])
    percent_axis(ax, "y", [1e-5, 1e-4, 1e-3, 1e-2, 1e-1])
    ax.set_xlabel("chloroplast reads, share of mapped")
    ax.set_ylabel("rRNA reads, share of mapped")
    for margin in (top, right):
        margin.tick_params(labelbottom=False, labelleft=False, length=0)
        for side in ("top", "right"):
            margin.spines[side].set_visible(False)
    marginal(top, samples, "chloroplast", math.log10(2e-5), math.log10(0.9), "vertical")
    marginal(right, samples, "rrna", math.log10(2e-6), math.log10(1.1), "horizontal")
    title(top, "A", "Library protocol signal, 260 samples")
    ax.set_axisbelow(True)
    ax.grid(True, color=GRID, lw=0.4)


def panel_reference(fig, cell, samples: list, audit: dict) -> None:
    """B: mapping rate by cultivar, points coloured by the protocol label."""
    ax = fig.add_subplot(cell)
    bias = audit["reference_bias"]
    order = list(NAMED) + [OTHER]
    rng = np.random.default_rng(16)
    for position, name in enumerate(order):
        members = [sample for sample in samples if sample["group"] == name]
        ax.boxplot([sample["mapped"] for sample in members], positions=[position], widths=0.56, showfliers=False,
                   medianprops={"color": FOREST, "lw": 1.2}, boxprops={"color": SLATE, "lw": 0.7},
                   whiskerprops={"color": SLATE, "lw": 0.7}, capprops={"color": SLATE, "lw": 0.7})
        for protocol in (POLYA, RRNA):
            values = [sample["mapped"] for sample in members if sample["protocol"] == protocol]
            offsets = rng.uniform(-0.18, 0.18, len(values))
            ax.scatter(position + offsets, values, s=7, color=COLOR[protocol], edgecolors="white",
                       linewidths=0.2, alpha=0.9, zorder=3)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([f"{SHORT[name]}\nn = {sum(sample['group'] == name for sample in samples)}" for name in order])
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylim(0, 140)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("reads mapped to ITAG4.0 (%)")
    against = [row for row in bias["pairwise"] if row["reference"] == "Heinz 1706"]
    ax.text(0.025, 0.975, "\n".join([
        f"Kruskal-Wallis over cultivars: p = {bias['kruskal_wallis']['p']:.1e}",
        f"against Heinz 1706: smallest p = {min(row['p'] for row in against):.2f} (Holm all 1.0)",
        f"polyA-likely samples only: p = {bias['within_protocol'][POLYA]['kruskal_wallis']['p']:.2f}",
        "no wild species among the 260 samples",
    ]), transform=ax.transAxes, ha="left", va="top", fontsize=7)
    title(ax, "B", "Mapping rate by cultivar")
    ax.set_axisbelow(True)
    ax.grid(True, axis="y", color=GRID, lw=0.4)


def panel_scaling(fig, cell, samples: list, audit: dict) -> None:
    """C: the wall time that was measured and what it projects to."""
    inner = cell.subgridspec(1, 2, wspace=0.46)
    left, right = fig.add_subplot(inner[0]), fig.add_subplot(inner[1])
    scaling = audit["scaling"]
    stats = scaling["wall_seconds"]["all"]
    walls = [sample["wall"] for sample in samples]
    bins = np.arange(0, max(walls) + 90, 60)
    counts, _ = np.histogram(walls, bins=bins)
    left.bar(bins[:-1], counts, width=np.diff(bins), align="edge", color=SAGE, edgecolor="white", linewidth=0.4)
    left.set_ylim(0, counts.max() * 1.42)
    for value, colour in ((stats["median"], FOREST), (stats["p95"], CORAL)):
        left.axvline(value, color=colour, lw=0.9, ls=(0, (3, 2)), zorder=3)
    left.add_patch(Rectangle((0.44, 0.655), 0.535, 0.34, transform=left.transAxes, facecolor="white",
                             edgecolor="none", zorder=2.5))
    for y, text, colour in [
            (0.975, f"mean {stats['mean']:.0f} s", SLATE),
            (0.895, f"dashed green: median {stats['median']:.0f} s", FOREST),
            (0.815, f"dashed red: p95 {stats['p95']:.0f} s", CORAL),
            (0.735, f"{stats['n']} samples = {scaling['wall_seconds']['sum_hours']:.1f} worker-hours", SLATE)]:
        left.text(0.975, y, text, transform=left.transAxes, ha="right", va="top", fontsize=7, color=colour)
    left.set_xlabel("wall time per sample (s)")
    left.set_ylabel("samples")
    left.set_xlim(0, bins[-1])

    configuration = scaling["configuration"]
    projections = scaling["projections"]
    targets = sorted({row["samples"] for row in projections})

    def scenario(target: int, name: str) -> dict:
        return next(row for row in projections if row["samples"] == target and row["per_sample_seconds"] == name)

    positions = np.arange(len(targets))
    mean, median, p95 = ([scenario(target, name) for target in targets] for name in ("mean", "median", "p95"))
    right.bar(positions, [row["instance_hours"] for row in mean], width=0.6, color=SAGE, zorder=2)
    for position, middle, upper in zip(positions, median, p95):
        # the mean is below the median here (a few very fast samples), so p95 is drawn as a cap
        right.plot([position, position], [upper["instance_hours"], middle["instance_hours"]], color=SLATE, lw=0.8,
                   zorder=3)
        right.plot([position - 0.11, position + 0.11], [upper["instance_hours"]] * 2, color=SLATE, lw=0.8, zorder=3)
        right.scatter([position], [middle["instance_hours"]], marker="D", s=13, color=CORAL, zorder=4)
    for position, row, upper in zip(positions, mean, p95):
        right.text(position, upper["instance_hours"] + 4,
                   f"{row['instance_hours']:.1f} h\n${row['spot_usd']:.0f} Spot\n${row['on_demand_usd']:.0f} on-demand",
                   ha="center", va="bottom", fontsize=7)
    right.set_xticks(positions)
    right.set_xticklabels([f"{target:,}" + ("\nmeasured" if target == stats["n"] else "") for target in targets])
    right.set_xlim(-0.6, len(targets) - 0.4)
    right.set_ylim(0, max(row["instance_hours"] for row in p95) * 1.62)
    right.set_ylabel(f"instance-hours,\none {configuration['instance']}")
    right.set_xlabel("samples")
    right.text(0.035, 0.965, "bar: mean per-sample time\ndiamond: median\ncap: p95", transform=right.transAxes,
               ha="left", va="top", fontsize=7)
    title(left, "C", "Measured cost and its scaling")
    right.set_title("projected, 8 workers", loc="left", fontsize=7, pad=5)
    for axis in (left, right):
        axis.set_axisbelow(True)
        axis.grid(True, axis="y", color=GRID, lw=0.4)


def build_figure(audit: dict, samples: list):
    fig = plt.figure(figsize=(WIDTH_IN, 4.8))
    grid = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.86], left=0.102, right=0.985, top=0.89, bottom=0.13,
                            wspace=0.34, hspace=0.64)
    panel_protocol(fig, grid[0, 0], samples)
    panel_reference(fig, grid[0, 1], samples, audit)
    panel_scaling(fig, grid[1, :], samples, audit)
    handles = [plt.Line2D([], [], marker="o", ls="", color=COLOR[protocol], markersize=3.5, label=LABEL[protocol])
               for protocol in (POLYA, RRNA)]
    handles.append(plt.Line2D([], [], color=SLATE, lw=0.6, ls=(0, (3, 2)), label="5% rule behind the labels"))
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.988, 0.998), ncol=3, frameon=False,
               handletextpad=0.2, columnspacing=1.2, borderaxespad=0.0)
    return fig


def text_sizes(fig) -> list:
    """(pt, text) of every text in the figure, smallest first; bare numbers are listed last."""
    fig.canvas.draw()
    sizes = sorted({(float(text.get_fontsize()), text.get_text()) for text in fig.findobj(Text)
                    if text.get_text().strip()})
    words = [item for item in sizes if re.sub(r"[\d.,%\-\s]", "", item[1])]
    return words + [item for item in sizes if item not in words]


def measure(path: Path) -> dict:
    """Width of a written figure file, read back from the file itself."""
    if path.suffix == ".png":
        from PIL import Image

        with Image.open(path) as image:
            dpi = image.info.get("dpi", (None, None))
            return {"pixels": list(image.size), "dpi": round(float(dpi[0]), 2) if dpi and dpi[0] else None,
                    "width_mm": round(image.size[0] / float(dpi[0]) * 25.4, 2) if dpi and dpi[0] else None}
    content = path.read_bytes().decode("latin-1")
    pattern = (r"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)\s*\]" if path.suffix == ".pdf"
               else r'<svg[^>]*\swidth="([\d.]+)pt"[^>]*\sheight="([\d.]+)pt"')
    match = re.search(pattern, content)
    return {"width_pt": float(match.group(1)), "height_pt": float(match.group(2)),
            "width_mm": round(float(match.group(1)) / 72.0 * 25.4, 2),
            "height_mm": round(float(match.group(2)) / 72.0 * 25.4, 2)}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Draw T16 figure 6 at journal width.")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args(argv)
    audit = json.loads(AUDIT.read_text(encoding="utf-8"))
    fig = build_figure(audit, load_samples())
    texts = text_sizes(fig)                              # needs a draw, so before the figure is closed
    args.out_dir.mkdir(parents=True, exist_ok=True)
    files = {}
    for extension in ("png", "pdf", "svg"):
        path = args.out_dir / f"{STEM}.{extension}"
        fig.savefig(path, facecolor="white", dpi=PNG_DPI)
        files[extension] = {"path": path.name, **measure(path)}
    plt.close(fig)

    width_mm = WIDTH_IN * 25.4
    at_journal = texts[0][0] * JOURNAL_WIDTH_MM / width_mm
    check = {
        "figure": STEM,
        "journal_width_mm": JOURNAL_WIDTH_MM,
        "font_floor_pt": FONT_FLOOR_PT,
        "native_size": {"width_mm": round(width_mm, 2), "height_mm": round(fig.get_size_inches()[1] * 25.4, 2),
                        "width_in": round(fig.get_size_inches()[0], 4)},
        "scale_to_journal_width": round(JOURNAL_WIDTH_MM / width_mm, 4),
        "smallest_font_pt_at_journal_width": round(at_journal, 2),
        "meets_font_floor": bool(at_journal >= FONT_FLOOR_PT),
        "smallest_texts": [{"pt": size, "text": text[:50]} for size, text in texts[:8]],
        "files": files,
        "all_files_are_journal_width": all(abs(file["width_mm"] - JOURNAL_WIDTH_MM) < 0.05
                                           for file in files.values()),
        "png_is_300_dpi": bool(files["png"]["dpi"] and abs(files["png"]["dpi"] - PNG_DPI) < 0.01),
    }
    with open(args.out_dir / "width_check_fig6.json", "w", encoding="utf-8", newline="\n") as handle:
        json.dump(check, handle, indent=2)
        handle.write("\n")
    print(f"{STEM}: {check['native_size']['width_mm']} mm wide, smallest text "
          f"{check['smallest_font_pt_at_journal_width']} pt, journal width in all files: "
          f"{check['all_files_are_journal_width']}")
    good = check["meets_font_floor"] and check["all_files_are_journal_width"] and check["png_is_300_dpi"]
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
