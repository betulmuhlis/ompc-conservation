# Where is OmpC conserved, and could a phage bind there?

A conservation analysis of the outer membrane porin OmpC across
*Enterobacteriaceae*, built to test one specific claim: that a bacterial surface
protein offers conserved regions an engineered phage could target.

It does not. On OmpC, the parts facing outward are the least conserved parts of
the protein.

![Conservation along OmpC, with the protein's topology underneath](results/ompc_conservation.png)

## The question

OmpC is a porin in the outer membrane of *E. coli* and its relatives, and a
known receptor for several bacteriophages. Engineering a phage to bind a chosen
host means designing a receptor-binding domain against some patch of that
receptor — and the patch has to be two things at once:

- **conserved**, or the phage only works against one strain, and resistance
  arrives quickly;
- **exposed**, or the phage cannot reach it at all.

This analysis asks whether OmpC actually offers such a patch.

## Result

246 OmpC sequences, aligned, scored by Shannon entropy per column, then split by
UniProt's topology annotation for *E. coli* OmpC (P06996).

| Topology | columns | mean entropy | median | conserved (H ≤ 0.2) |
|---|---:|---:|---:|---:|
| Periplasmic | 54 | 0.610 | 0.251 | 44% |
| Transmembrane (β-strand) | 149 | 0.760 | 0.566 | 28% |
| **Extracellular (loops)** | **138** | **1.216** | **1.100** | **18%** |
| Signal peptide | 21 | 0.977 | 0.953 | 5% |

Extracellular residues carry **0.456 bits more entropy** than transmembrane
residues. Permutation test, 10,000 shuffles of the topology labels, seed 42:
**p = 0.0001**.

Only one stretch of five or more consecutive columns clears the conservation
threshold: **E. coli residues 110–114** — and those sit inside transmembrane
β-strand 107–115, buried in the membrane, where no phage can reach them.

The ordering is the point. The further a residue sits from the outside world,
the more conserved it is. Surface exposure and conservation pull against each
other on this protein, which is what you would expect if the extracellular
loops are where immune and phage pressure lands.

## What this does not show

A β-barrel's residues alternate between facing the lipid and facing the pore,
so conservation might be expected to alternate with period 2 along each strand.
**That hypothesis was tested and not supported.** The longest run of
consecutive reliable columns is 36, and across it the lag-2 autocorrelation
(+0.278) cannot be distinguished from lag-3 (+0.319); at n = 36 neither is
significant. The test is underpowered, so the question is open, not answered.

It is recorded here because a result that did not appear is still a result.

## Pipeline

```
fetch_ompc.py        UniProt REST, gene:ompC AND taxonomy_id:543     261 sequences
filter_fasta.py      drop fragments and one fusion protein           246 sequences
MAFFT --auto         multiple sequence alignment                     558 columns
compute_entropy.py   Shannon entropy per column                      366 reliable
analyse_topology.py  split by UniProt topology, permutation test     the result
plot_conservation.py figure and conserved-region table
```

## Decisions, and why

Each of these changes what the numbers mean, so each is stated rather than
buried in the code.

**Taxonomic scope: *Enterobacteriaceae*, not *E. coli*.** Restricting to
*E. coli* (taxonomy_id:562) gives 45 sequences, too few and too similar to
separate conserved positions from merely sampled ones. Family level
(taxonomy_id:543) gives 261 across *Enterobacter*, *Escherichia*, *Klebsiella*,
*Citrobacter*, *Salmonella* and others — enough variation for entropy to mean
something, while staying within one family so the alignment is still tractable.

**Fragments removed, below 300 aa.** Mature OmpC is about 350–380 aa. UniProt
also holds partial entries, the shortest here 53 aa. In an alignment a fragment
contributes a few residues and a long run of gaps, which deflates the apparent
entropy of every column it fails to cover.

**One sequence removed for being too long.** C6K7P8, at 523 aa, is described by
UniProt itself as a "Putative YagA/OmpC fusion protein". Its extra domain is
not OmpC.

**Gaps excluded from the entropy calculation, not counted as a 21st residue.**
A gap is missing information, not an observed amino acid. Counting it as one
would make a well-conserved column next to an insertion look variable.

**Columns under 50% coverage flagged, not dropped.** Excluding gaps creates the
opposite failure: a column covered by three sequences can score entropy 0 while
resting on almost nothing. Those columns are marked unreliable, excluded from
every statistic, and drawn as grey bands in the figure so the reader can see
where they are.

**Conservation threshold 0.2 bits.** Not a round number chosen by eye: it is the
25th percentile of entropy across reliable columns in this alignment, so
"conserved" means "in the most conserved quartile of this dataset".

**A region needs five consecutive columns.** One low-entropy column is noise; a
run of them is a feature.

**Significance by permutation, not by a named test.** Entropy values along a
sequence are not independent of one another, so the assumptions behind a t-test
or Mann-Whitney p-value do not hold cleanly. Shuffling the topology labels and
re-measuring asks the question the data can answer: is the gap larger than
label-shuffling produces?

**Positions reported in *E. coli* numbering.** The alignment is 558 columns wide
because of insertions in other genera, but the literature on OmpC loops numbers
residues against the *E. coli* protein.

## Reproducing it

```bash
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt     # Linux/macOS: .venv/bin/pip

python fetch_ompc.py
python filter_fasta.py
# align with MAFFT (see below)
python compute_entropy.py
python analyse_topology.py
python plot_conservation.py
```

Alignment step, with MAFFT on PATH:

```bash
mafft --auto data/ompc_filtered.fasta > data/ompc_aligned.fasta
```

MAFFT 7.526 was used here, run locally rather than through a web service so no
data or contact details left the machine. It is not vendored in this repository;
get it from [mafft.cbrc.jp](https://mafft.cbrc.jp/alignment/software/).

Tested with Python 3.14.10, Biopython 1.89, NumPy 2.5.5, Matplotlib 3.11.2.

## Data

Everything here comes from public sources and is committed so the result can be
checked without re-running the downloads, which would drift as UniProt updates.

| File | What |
|---|---|
| `data/ompc_raw.fasta` | 261 sequences, UniProt `gene:ompC AND taxonomy_id:543` |
| `data/ompc_filtered.fasta` | 246 sequences after filtering |
| `data/ompc_aligned.fasta` | MAFFT alignment, 558 columns |
| `data/P06996_topology.json` | UniProt topology annotation, cached |
| `results/entropy.csv` | per-column entropy, gap fraction, consensus residue |
| `results/topology_summary.csv` | the table above |
| `results/conserved_regions.csv` | conserved runs with their topology |

## Licence

MIT. See `LICENSE`.
