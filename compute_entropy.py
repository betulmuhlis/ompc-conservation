"""Measure how conserved each position of the OmpC alignment is.

Run this after aligning with MAFFT.

Conservation is measured as Shannon entropy, column by column:

    H = -sum(p_i * log2(p_i))

where p_i is the frequency of amino acid i in that column. A column where
every sequence carries the same residue has H = 0. A column where all 20
amino acids appear equally often has H = log2(20) = 4.32, the maximum. So
LOW entropy means HIGH conservation.

Two decisions worth stating, because they change what the numbers mean:

  - Gaps are excluded from the entropy calculation rather than treated as a
    21st character. A gap is missing information, not an observed residue,
    and counting it as one would make a well-conserved column that happens to
    sit next to an insertion look variable.

  - Because of that, a column covered by only a few sequences can show
    entropy 0 while resting on almost no evidence. The gap fraction is
    therefore written out alongside every column, and columns above
    MAX_GAP_FRACTION are flagged as unreliable rather than silently kept.
"""

import math
from collections import Counter
from pathlib import Path

from Bio import AlignIO

IN = Path("data/ompc_aligned.fasta")
OUT = Path("results/entropy.csv")

# Above this gap fraction a column rests on too few sequences to trust.
MAX_GAP_FRACTION = 0.5

GAPS = {"-", ".", " "}


def column_entropy(column: str) -> tuple[float, float, str, int]:
    """Return (entropy, gap_fraction, most common residue, residues counted)."""
    residues = [c.upper() for c in column if c not in GAPS]
    gap_fraction = 1.0 - len(residues) / len(column)

    if not residues:
        return (float("nan"), 1.0, "-", 0)

    counts = Counter(residues)
    total = len(residues)

    entropy = 0.0
    for count in counts.values():
        p = count / total
        entropy -= p * math.log2(p)

    most_common = counts.most_common(1)[0][0]
    return (entropy, gap_fraction, most_common, total)


def main() -> None:
    alignment = AlignIO.read(IN, "fasta")
    n_cols = alignment.get_alignment_length()

    print(f"Sequences: {len(alignment)}")
    print(f"Columns:   {n_cols}")

    rows = []
    for i in range(n_cols):
        entropy, gap_fraction, most_common, counted = column_entropy(alignment[:, i])
        rows.append(
            {
                "column": i + 1,
                "entropy": entropy,
                "gap_fraction": gap_fraction,
                "most_common": most_common,
                "residues_counted": counted,
                "reliable": gap_fraction <= MAX_GAP_FRACTION,
            }
        )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8", newline="") as handle:
        handle.write("column,entropy,gap_fraction,most_common,residues_counted,reliable\n")
        for r in rows:
            handle.write(
                f"{r['column']},{r['entropy']:.4f},{r['gap_fraction']:.4f},"
                f"{r['most_common']},{r['residues_counted']},{int(r['reliable'])}\n"
            )

    reliable = [r for r in rows if r["reliable"]]
    invariant = [r for r in reliable if r["entropy"] == 0.0]

    print(f"\nReliable columns (gap fraction <= {MAX_GAP_FRACTION}): {len(reliable)}")
    print(f"Invariant among those (entropy 0):                {len(invariant)}")

    mean_entropy = sum(r["entropy"] for r in reliable) / len(reliable)
    print(f"Mean entropy across reliable columns:             {mean_entropy:.3f}")
    print(f"Maximum possible entropy:                         {math.log2(20):.3f}")

    print(f"\nWrote {len(rows)} rows to {OUT}")


if __name__ == "__main__":
    main()
