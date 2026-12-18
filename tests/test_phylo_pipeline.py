import tempfile
import unittest
from pathlib import Path

from phylo_distances import compute_distance_matrix, load_aligned_fasta, pairwise_distance
from phylo_report import write_phylogeny_outputs
from phylo_tree import annotate_bootstrap, build_neighbor_joining, build_upgma

REPO_ROOT = Path(__file__).resolve().parent.parent
GLOBIN_FASTA = REPO_ROOT / "data" / "globin_aligned.fasta"


class AutoPhyloTests(unittest.TestCase):
    def test_distance_models_monotonic(self) -> None:
        a = "ATGCGTACGT" * 10
        b = "ATGCGTACGA" * 10
        p = pairwise_distance(a, b, model="p")
        jc = pairwise_distance(a, b, model="jc69")
        k2p = pairwise_distance(a, b, model="k2p")
        self.assertAlmostEqual(p, 0.1)
        self.assertGreater(jc, p)
        self.assertGreater(k2p, 0.0)

    def test_globin_tree_recovers_hbb_hbd_sister_clade(self) -> None:
        seqs = load_aligned_fasta(GLOBIN_FASTA)
        taxa = [s.seq_id for s in seqs]
        mat = compute_distance_matrix(seqs, model="k2p")
        nj = build_neighbor_joining(taxa, mat)
        upgma = build_upgma(taxa, mat)

        self.assertEqual(len(nj.leaf_set()), len(seqs))
        self.assertEqual(len(upgma.leaf_set()), len(seqs))
        # Human_HBB and Gorilla_HBB are closest orthologs, nested inside the beta/delta clade with Human_HBD
        clades = upgma.clades()
        self.assertIn(frozenset({"Human_HBB", "Gorilla_HBB"}), clades)
        self.assertIn(frozenset({"Human_HBB", "Gorilla_HBB", "Human_HBD"}), clades)

    def test_bootstrap_and_end_to_end_outputs(self) -> None:
        seqs = load_aligned_fasta(GLOBIN_FASTA)
        taxa = [s.seq_id for s in seqs]
        mat = compute_distance_matrix(seqs, model="k2p")
        nj = annotate_bootstrap(build_neighbor_joining(taxa, mat), seqs, method="nj", model="k2p", replicates=30)
        upgma = annotate_bootstrap(build_upgma(taxa, mat), seqs, method="upgma", model="k2p", replicates=30)

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            nj_nwk = tmp / "nj.nwk"
            up_nwk = tmp / "upgma.nwk"
            rep_txt = tmp / "report.txt"
            html_out = tmp / "tree.html"
            write_phylogeny_outputs(nj, upgma, "k2p", 30, nj_nwk, up_nwk, rep_txt, html_out)
            self.assertTrue(nj_nwk.read_text(encoding="utf-8").strip().endswith(";"))
            self.assertTrue(up_nwk.read_text(encoding="utf-8").strip().endswith(";"))
            self.assertIn("<svg", html_out.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
