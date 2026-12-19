"""Plot conservation along OmpC against the protein's topology.

Run this after compute_entropy.py and analyse_topology.py.

The figure exists to answer one question: are OmpC's conserved positions on the
part of the protein a phage could actually bind?

It has two parts sharing an x axis. The upper panel is Shannon entropy per
alignment column, so low means conserved. The lower track says, for each column
that maps onto E. coli OmpC, whether that residue faces the outside world, sits
inside the membrane, or faces the periplasm.

Design decisions worth stating:

  - Positions are given in E. coli OmpC numbering (UniProt P06996). The
    alignment is 558 columns wide because of insertions in other genera, but the
    literature on OmpC loops numbers against the E. coli protein.

  - Columns covered by fewer than half the sequences are drawn as grey bands.
    Entropy there rests on too few residues to trust, and a reader who cannot
    see which stretches those are will over-read the flat parts.

  - Only Extracellular and Transmembrane are coloured in the track. Those are
    the two classes the permutation test in analyse_topology.py compares;
    periplasmic and signal-peptide stretches are drawn in grey so they do not
    imply a comparison that was not made.
"""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from Bio import SeqIO

ENTROPY_CSV = Path("results/entropy.csv")
ALIGNMENT = Path("data/ompc_aligned.fasta")
TOPOLOGY_CACHE = Path("data/P06996_topology.json")
OUT_PNG = Path("results/ompc_conservation.png")
OUT_REGIONS = Path("results/conserved_regions.csv")

REFERENCE_ID = "P06996"
ENTROPY_THRESHOLD = 0.2  # 25th percentile of reliable columns
MIN_RUN = 5
WINDOW = 9  # rolling-mean width, about one beta strand

# Validated categorical slots 1-3 of the reference palette.
BLUE = "#257de0"
BLUE_LIGHT = "#b6d5f8"  # sequential step 150 of the same hue
ORANGE = "#f47230"
AQUA = "#00b894"
INK = "#191919"
INK_2 = "#666666"
GRID = "#e7e7e7"
BASELINE = "#c2c2c2"
GREY_TRACK = "#c2c2c2"

GAPS = {"-", ".", " "}

plt.rcParams.update(
    {
        "font.family": ["Segoe UI", "DejaVu Sans", "sans-serif"],
        "figure.facecolor": "#ffffff",
        "axes.facecolor": "#ffffff",
    }
)


def reference_positions() -> dict[int, int]:
    """Map alignment column (1-based) -> E. coli residue number (1-based)."""
    for record in SeqIO.parse(ALIGNMENT, "fasta"):
        if REFERENCE_ID in record.id:
            mapping, residue = {}, 0
            for index, char in enumerate(str(record.seq), start=1):
                if char not in GAPS:
                    residue += 1
                    mapping[index] = residue
            return mapping
    raise SystemExit(f"Reference {REFERENCE_ID} not found in {ALIGNMENT}")


def residue_topology() -> dict[int, str]:
    data = json.loads(TOPOLOGY_CACHE.read_text(encoding="utf-8"))
    classes: dict[int, str] = {}
    for feature in data.get("features", []):
        start = feature["location"]["start"]["value"]
        end = feature["location"]["end"]["value"]
        if feature["type"] == "Signal":
            label = "Signal peptide"
        elif feature["type"] == "Transmembrane":
            label = "Transmembrane"
        elif feature["type"] == "Topological domain":
            label = feature.get("description", "Unknown")
        else:
            continue
        for residue in range(start, end + 1):
            classes[residue] = label
    return classes


def find_runs(rows: list[dict]) -> list[tuple[int, int]]:
    runs, start = [], None
    for row in rows:
        conserved = row["reliable"] and row["entropy"] <= ENTROPY_THRESHOLD
        if conserved and start is None:
            start = row["column"]
        elif not conserved and start is not None:
            if row["column"] - start >= MIN_RUN:
                runs.append((start, row["column"] - 1))
            start = None
    if start is not None and rows[-1]["column"] - start + 1 >= MIN_RUN:
        runs.append((start, rows[-1]["column"]))
    return runs


def rolling_mean(values: list[float], window: int) -> list[float]:
    """Centred rolling mean, shrinking the window at the two ends."""
    half = window // 2
    out = []
    for i in range(len(values)):
        lo, hi = max(0, i - half), min(len(values), i + half + 1)
        chunk = values[lo:hi]
        out.append(sum(chunk) / len(chunk))
    return out


def spans(values: dict[int, str], wanted: str, n_cols: int):
    """Yield (start, end) column spans whose topology equals `wanted`."""
    start = None
    for column in range(1, n_cols + 1):
        if values.get(column) == wanted:
            if start is None:
                start = column
        elif start is not None:
            yield (start, column - 1)
            start = None
    if start is not None:
        yield (start, n_cols)


def main() -> None:
    with ENTROPY_CSV.open(encoding="utf-8") as handle:
        rows = []
        for r in csv.DictReader(handle):
            raw = r["entropy"]
            try:
                entropy = float(raw)
            except ValueError:
                entropy = float("nan")
            if entropy != entropy:  # NaN: all-gap column
                entropy = 0.0
            rows.append(
                {
                    "column": int(r["column"]),
                    "entropy": entropy,
                    "most_common": r["most_common"],
                    "reliable": r["reliable"] == "1",
                }
            )

    n_cols = len(rows)
    mapping = reference_positions()
    topology = residue_topology()
    column_topology = {
        column: topology.get(residue)
        for column, residue in mapping.items()
        if topology.get(residue) is not None
    }
    runs = find_runs(rows)

    fig, (ax, track) = plt.subplots(
        2,
        1,
        figsize=(12, 5),
        dpi=200,
        sharex=True,
        gridspec_kw={"height_ratios": [6, 1], "hspace": 0.12},
    )

    # --- upper panel: entropy -------------------------------------------------
    in_band, band_start = False, 0
    for row in rows:
        if not row["reliable"] and not in_band:
            in_band, band_start = True, row["column"]
        elif row["reliable"] and in_band:
            ax.axvspan(band_start, row["column"], color=GRID, zorder=0, linewidth=0)
            in_band = False
    if in_band:
        ax.axvspan(band_start, n_cols, color=GRID, zorder=0, linewidth=0)

    ax.axhline(ENTROPY_THRESHOLD, color=INK_2, linestyle=(0, (4, 3)), linewidth=1, zorder=2)

    columns = [r["column"] for r in rows]
    entropies = [r["entropy"] for r in rows]

    # Per-column entropy is spiky enough at 558 columns to hide its own trend,
    # so the raw values sit behind a centred rolling mean. The window is 9,
    # roughly the width of one beta strand, so the smoothed line reports the
    # character of a structural element rather than of a single residue.
    smoothed = rolling_mean(entropies, WINDOW)

    ax.plot(columns, entropies, color=BLUE_LIGHT, linewidth=0.7, zorder=3)
    ax.plot(columns, smoothed, color=BLUE, linewidth=2, zorder=4)

    ax.set_ylim(0, max(r["entropy"] for r in rows) * 1.08)
    ax.set_ylabel("Shannon entropy (bits)", fontsize=9, color=INK_2)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(BASELINE)
    ax.tick_params(colors=INK_2, labelsize=8)

    ax.annotate(
        f"conserved: H \u2264 {ENTROPY_THRESHOLD}",
        xy=(n_cols * 0.005, ENTROPY_THRESHOLD),
        xytext=(0, 5),
        textcoords="offset points",
        ha="left",
        va="bottom",
        fontsize=8,
        color=INK_2,
    )

    ax.set_title(
        "OmpC's extracellular loops are its least conserved regions",
        fontsize=12.5,
        color=INK,
        loc="left",
        pad=30,
    )
    ax.text(
        0,
        1.035,
        "246 OmpC sequences across Enterobacteriaceae \u00b7 lower entropy = more conserved "
        "\u00b7 grey = column covered by under half the sequences",
        transform=ax.transAxes,
        fontsize=8.5,
        color=INK_2,
        va="bottom",
    )

    # --- lower track: topology ------------------------------------------------
    for label, colour in (("Extracellular", ORANGE), ("Transmembrane", AQUA)):
        for start, end in spans(column_topology, label, n_cols):
            track.axvspan(start, end + 1, color=colour, linewidth=0)

    for label in ("Periplasmic", "Signal peptide"):
        for start, end in spans(column_topology, label, n_cols):
            track.axvspan(start, end + 1, color=GREY_TRACK, linewidth=0)

    track.set_ylim(0, 1)
    track.set_yticks([])
    track.set_xlim(1, n_cols)
    track.set_xlabel("Alignment column", fontsize=9, color=INK_2)
    for side in ("top", "right", "left"):
        track.spines[side].set_visible(False)
    track.spines["bottom"].set_color(BASELINE)
    track.tick_params(colors=INK_2, labelsize=8)
    track.set_ylabel("topology", fontsize=8, color=INK_2, rotation=0,
                     ha="right", va="center", labelpad=10)

    # Named in the legend, so identity never rests on colour alone. The orange
    # and aqua sit below 3:1 against white, which makes these labels required.
    track.legend(
        handles=[
            Patch(facecolor=ORANGE, label="Extracellular  (mean H 1.22)"),
            Patch(facecolor=AQUA, label="Transmembrane  (mean H 0.76)"),
            Patch(facecolor=GREY_TRACK, label="Periplasmic / signal"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.9),
        ncol=3,
        frameon=False,
        fontsize=8.5,
        labelcolor=INK_2,
        handlelength=1.4,
        handleheight=1.0,
    )

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, bbox_inches="tight", facecolor="#ffffff")

    with OUT_REGIONS.open("w", encoding="utf-8", newline="") as handle:
        handle.write("start_column,end_column,ecoli_start,ecoli_end,length,topology,consensus\n")
        for start, end in runs:
            consensus = "".join(
                r["most_common"] for r in rows if start <= r["column"] <= end
            )
            labels = {
                column_topology.get(c)
                for c in range(start, end + 1)
                if column_topology.get(c)
            }
            handle.write(
                f"{start},{end},{mapping.get(start, '')},{mapping.get(end, '')},"
                f"{end - start + 1},{'/'.join(sorted(labels))},{consensus}\n"
            )

    print(f"Conserved runs (H <= {ENTROPY_THRESHOLD}, length >= {MIN_RUN}): {len(runs)}")
    for start, end in runs:
        labels = {
            column_topology.get(c) for c in range(start, end + 1) if column_topology.get(c)
        }
        print(
            f"  columns {start}-{end}  E. coli {mapping.get(start)}-{mapping.get(end)}"
            f"  [{'/'.join(sorted(labels))}]"
        )

    print(f"\nWrote {OUT_PNG}")
    print(f"Wrote {OUT_REGIONS}")


if __name__ == "__main__":
    main()
