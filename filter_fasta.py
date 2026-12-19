"""Drop sequences that would add gaps rather than information to the alignment.

Run this after fetch_ompc.py and before aligning.

Two things are removed, each for a stated reason:

  - Fragments. Mature OmpC runs about 350-380 aa. UniProt also holds short
    partial entries, some as short as 53 aa. In a multiple alignment a fragment
    contributes a handful of residues and a long run of gaps, which deflates
    the apparent conservation of every column it fails to cover.

  - Fusion proteins. One entry, C6K7P8, is 523 aa and its own UniProt
    description calls it a "Putative YagA/OmpC fusion protein". Its extra
    domain is not OmpC and would align against nothing.

The bounds below are deliberately generous: the point is to exclude entries
that are clearly not a single full-length OmpC, not to trim natural variation.
"""

from pathlib import Path

from Bio import SeqIO

IN = Path("data/ompc_raw.fasta")
OUT = Path("data/ompc_filtered.fasta")

# Mature OmpC is ~350-380 aa. Allow room either side for genuine variation
# and for entries that still carry the signal peptide.
MIN_LEN = 300
MAX_LEN = 420


def main() -> None:
    records = list(SeqIO.parse(IN, "fasta"))

    if not records:
        print(f"No sequences in {IN}. Run fetch_ompc.py first.")
        return

    kept = []
    dropped = []

    for record in records:
        length = len(record.seq)
        if length < MIN_LEN:
            dropped.append((record, length, "fragment"))
        elif length > MAX_LEN:
            dropped.append((record, length, "too long for a single OmpC"))
        else:
            kept.append(record)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(kept, OUT, "fasta")

    print(f"Read    {len(records)} sequences from {IN}")
    print(f"Kept    {len(kept)}  ({MIN_LEN}-{MAX_LEN} aa)")
    print(f"Dropped {len(dropped)}")

    if dropped:
        print("\nDropped entries:")
        for record, length, reason in sorted(dropped, key=lambda d: d[1]):
            print(f"  {length:4d} aa  {record.id}  [{reason}]")

    print(f"\nWrote {len(kept)} sequences to {OUT}")


if __name__ == "__main__":
    main()
