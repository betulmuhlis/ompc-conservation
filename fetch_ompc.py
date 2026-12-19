"""Download OmpC protein sequences for Escherichia coli from UniProt.

OmpC is an outer membrane porin and a known receptor for several
bacteriophages. We collect its sequences across E. coli entries so that we
can later measure how conserved each position is.
"""

import urllib.parse
import urllib.request
from pathlib import Path

# UniProt REST query.
#   gene:ompC        -> the gene we want
#   taxonomy_id:543  -> Enterobacteriaceae (E. coli, Klebsiella, Salmonella, ...)
QUERY = "gene:ompC AND taxonomy_id:543"

# The "stream" endpoint returns every match in a single response,
# so we do not have to page through results.
URL = (
    "https://rest.uniprot.org/uniprotkb/stream"
    f"?query={urllib.parse.quote(QUERY)}"
    "&format=fasta"
)

OUT = Path("data/ompc_raw.fasta")


def main() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)

    print(f"Query: {QUERY}")
    with urllib.request.urlopen(URL) as response:
        text = response.read().decode("utf-8")

    OUT.write_text(text, encoding="utf-8")

    # A FASTA header line starts with ">", so counting them counts sequences.
    count = text.count(">")
    print(f"Saved {count} sequences to {OUT}")


if __name__ == "__main__":
    main()
