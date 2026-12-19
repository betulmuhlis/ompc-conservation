"""Summarise the downloaded OmpC sequences.

Run this after fetch_ompc.py. It answers three questions before we spend
any time on alignment:
  - How many sequences did we actually get?
  - Are they all roughly the same length? (Very short ones are fragments.)
  - Do the headers look like real OmpC entries?
"""

from pathlib import Path

from Bio import SeqIO

IN = Path("data/ompc_raw.fasta")


def main() -> None:
    records = list(SeqIO.parse(IN, "fasta"))

    if not records:
        print(f"No sequences found in {IN}. Run fetch_ompc.py first.")
        return

    lengths = sorted(len(record.seq) for record in records)

    print(f"Sequences: {len(records)}")
    print(f"Shortest:  {lengths[0]} aa")
    print(f"Median:    {lengths[len(lengths) // 2]} aa")
    print(f"Longest:   {lengths[-1]} aa")

    # Full-length OmpC is around 350-370 aa. Anything far below that is a
    # fragment and would add gaps rather than information to the alignment.
    fragments = [n for n in lengths if n < 300]
    print(f"Under 300 aa (likely fragments): {len(fragments)}")

    print("\nFirst three entries:")
    for record in records[:3]:
        print(f"  {record.id}  {len(record.seq)} aa")
        print(f"    {record.description[:80]}")


if __name__ == "__main__":
    main()
