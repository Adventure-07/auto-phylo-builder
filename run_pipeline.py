"""One-command CLI orchestrator for the Automated Phylogenetics Pipeline."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from phylo_distances import compute_distance_matrix, load_aligned_fasta, write_distance_matrix_csv
from phylo_report import write_phylogeny_outputs
from phylo_tree import annotate_bootstrap, build_neighbor_joining, build_upgma

DEFAULT_FASTA = Path("data/globin_aligned.fasta")
WORK_DIR = Path("work")
RESULTS_DIR = Path("results")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Automated multi-FASTA distance matrix, NJ/UPGMA tree reconstruction, and bootstrap support pipeline."
    )
    parser.add_argument("--input", type=Path, default=DEFAULT_FASTA, help="Aligned multi-FASTA path")
    parser.add_argument("--model", choices=["p", "jc69", "k2p"], default="k2p", help="Evolutionary distance model")
    parser.add_argument("--bootstraps", type=int, default=100, help="Number of bootstrap replicates")
    parser.add_argument("--clean", action="store_true", help="Clean work/ and results/ before running")
    return parser


def main() -> int:
    args = build_parser().parse_args()

    if args.clean:
        for folder in (WORK_DIR, RESULTS_DIR):
            if folder.exists():
                shutil.rmtree(folder)

    sequences = load_aligned_fasta(args.input)
    taxa = [s.seq_id for s in sequences]
    dist_matrix = compute_distance_matrix(sequences, model=args.model)
    write_distance_matrix_csv(sequences, dist_matrix, WORK_DIR / "distance_matrix.csv")

    nj_tree = build_neighbor_joining(taxa, dist_matrix)
    upgma_tree = build_upgma(taxa, dist_matrix)

    annotate_bootstrap(nj_tree, sequences, method="nj", model=args.model, replicates=args.bootstraps)
    annotate_bootstrap(upgma_tree, sequences, method="upgma", model=args.model, replicates=args.bootstraps)

    write_phylogeny_outputs(
        nj_tree=nj_tree,
        upgma_tree=upgma_tree,
        model=args.model,
        replicates=args.bootstraps,
        nj_nwk=RESULTS_DIR / "tree_nj.nwk",
        upgma_nwk=RESULTS_DIR / "tree_upgma.nwk",
        report_txt=RESULTS_DIR / "phylo_report.txt",
        html_path=RESULTS_DIR / "phylo_tree.html",
    )

    print(f"Completed phylogeny: {len(taxa)} taxa | model={args.model.upper()} | bootstraps={args.bootstraps}")
    print(f"NJ Newick: {RESULTS_DIR / 'tree_nj.nwk'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
