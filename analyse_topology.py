"""Ask where OmpC's conserved positions actually sit.

Run this after compute_entropy.py.

The question matters for phage engineering. A phage receptor-binding domain can
only touch what is exposed on the outside of the cell: the extracellular loops.
A conserved residue buried in the membrane or facing the periplasm is useless as
a binding target, however well conserved it is.

So this script does not just report conservation. It splits the conserved
positions by UniProt's own topology annotation for E. coli OmpC (P06996) into
Extracellular, Periplasmic and Transmembrane, and compares them.

Significance is tested by permutation rather than by a named test. The entropy
values along a sequence are not independent of each other, so the assumptions
behind a t-test or Mann-Whitney p-value do not hold cleanly. Shuffling the
topology labels across columns and re-measuring the difference asks the question
the data can actually answer: is the gap bigger than label-shuffling produces?
"""

import csv
import json
import urllib.request
from pathlib import Path

import numpy as np
from Bio import SeqIO

ENTROPY_CSV = Path("results/entropy.csv")
ALIGNMENT = Path("data/ompc_aligned.fasta")
TOPOLOGY_CACHE = Path("data/P06996_topology.json")
OUT = Path("results/topology_summary.csv")

REFERENCE_ID = "P06996"
URL = (
    "https://rest.uniprot.org/uniprotkb/P06996.json"
    "?fields=ft_topo_dom,ft_transmem,ft_signal,sequence"
)

ENTROPY_THRESHOLD = 0.2
N_PERMUTATIONS = 10000
RNG_SEED = 42


def load_topology() -> dict:
    """Fetch the annotation once and cache it, so results are reproducible."""
    if TOPOLOGY_CACHE.exists():
        return json.loads(TOPOLOGY_CACHE.read_text(encoding="utf-8"))

    with urllib.request.urlopen(URL) as response:
        data = json.loads(response.read().decode("utf-8"))

    TOPOLOGY_CACHE.parent.mkdir(parents=True, exist_ok=True)
    TOPOLOGY_CACHE.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def residue_topology(data: dict) -> dict[int, str]:
    """Map E. coli residue number -> topology class."""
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


def reference_positions() -> dict[int, int]:
    """Map alignment column -> E. coli residue number."""
    for record in SeqIO.parse(ALIGNMENT, "fasta"):
        if REFERENCE_ID in record.id:
            mapping, residue = {}, 0
            for index, char in enumerate(str(record.seq), start=1):
                if char not in {"-", ".", " "}:
                    residue += 1
                    mapping[index] = residue
            return mapping
    raise SystemExit(f"Reference {REFERENCE_ID} not found in {ALIGNMENT}")


def permutation_p(a: np.ndarray, b: np.ndarray, rng: np.random.Generator) -> float:
    """Two-sided p for the difference in means, by shuffling group labels."""
    observed = abs(a.mean() - b.mean())
    pooled = np.concatenate([a, b])
    n_a = len(a)

    count = 0
    for _ in range(N_PERMUTATIONS):
        rng.shuffle(pooled)
        if abs(pooled[:n_a].mean() - pooled[n_a:].mean()) >= observed:
            count += 1
    return (count + 1) / (N_PERMUTATIONS + 1)


def main() -> None:
    with ENTROPY_CSV.open(encoding="utf-8") as handle:
        rows = [r for r in csv.DictReader(handle) if r["reliable"] == "1"]

    mapping = reference_positions()
    topology = residue_topology(load_topology())

    grouped: dict[str, list[float]] = {}
    for row in rows:
        residue = mapping.get(int(row["column"]))
        if residue is None:
            continue
        label = topology.get(residue)
        if label is None:
            continue
        grouped.setdefault(label, []).append(float(row["entropy"]))

    print(f"Reliable columns mapped onto E. coli OmpC: {sum(len(v) for v in grouped.values())}\n")
    print(f"{'Topology':<18}{'n':>5}{'mean H':>9}{'median H':>10}{'conserved':>11}")
    print("-" * 53)

    summary = []
    for label in ("Extracellular", "Transmembrane", "Periplasmic", "Signal peptide"):
        values = np.array(grouped.get(label, []))
        if values.size == 0:
            continue
        conserved = (values <= ENTROPY_THRESHOLD).mean()
        print(
            f"{label:<18}{values.size:>5}{values.mean():>9.3f}"
            f"{np.median(values):>10.3f}{conserved * 100:>10.0f}%"
        )
        summary.append((label, values.size, values.mean(), np.median(values), conserved))

    extracellular = np.array(grouped.get("Extracellular", []))
    transmembrane = np.array(grouped.get("Transmembrane", []))

    if extracellular.size and transmembrane.size:
        rng = np.random.default_rng(RNG_SEED)
        p = permutation_p(extracellular.copy(), transmembrane.copy(), rng)
        difference = extracellular.mean() - transmembrane.mean()
        print(
            f"\nExtracellular minus transmembrane mean entropy: {difference:+.3f} bits"
        )
        print(f"Permutation p ({N_PERMUTATIONS} shuffles, seed {RNG_SEED}): {p:.4f}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8", newline="") as handle:
        handle.write("topology,n_columns,mean_entropy,median_entropy,fraction_conserved\n")
        for label, n, mean, median, conserved in summary:
            handle.write(f"{label},{n},{mean:.4f},{median:.4f},{conserved:.4f}\n")

    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
