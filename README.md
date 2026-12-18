# Automated Phylogenetics Pipeline (`auto-phylo-builder`)

A zero-dependency Python 3.10+ phylogenetic reconstruction pipeline taking aligned multi-FASTA sequences through **evolutionary distance modeling (`p-distance`, `JC69`, `K2P`)**, **Neighbor-Joining (NJ) and UPGMA tree reconstruction**, **bootstrap clade support**, and **Newick / ASCII / SVG phylogram export**.

## How to Run

```bash
python run_pipeline.py --clean
```

Run unit tests:

```bash
python -m unittest discover -s tests -v
```
