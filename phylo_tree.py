"""Stage 2: UPGMA and Neighbor-Joining (NJ) phylogenetic tree reconstruction + bootstrap."""

from __future__ import annotations

import random
from dataclasses import dataclass, field

from phylo_distances import AlignedSequence, compute_distance_matrix


@dataclass
class TreeNode:
    """Recursive phylogenetic tree node supporting branch lengths and bootstrap support."""

    name: str | None = None
    length: float = 0.0
    bootstrap: int | None = None
    children: list["TreeNode"] = field(default_factory=list)

    @property
    def is_leaf(self) -> bool:
        return len(self.children) == 0

    def leaf_set(self) -> frozenset[str]:
        if self.is_leaf:
            return frozenset({self.name or ""})
        acc: set[str] = set()
        for ch in self.children:
            acc.update(ch.leaf_set())
        return frozenset(acc)

    def clades(self) -> set[frozenset[str]]:
        """Collect all non-trivial internal bipartitions (clades) for bootstrap comparison."""
        all_leaves = self.leaf_set()
        found: set[frozenset[str]] = set()

        def walk(node: TreeNode) -> None:
            if node.is_leaf:
                return
            ls = node.leaf_set()
            if 1 < len(ls) < len(all_leaves):
                # Canonicalize split for unrooted/rooted comparison
                comp = all_leaves - ls
                found.add(min(ls, comp, key=lambda s: tuple(sorted(s))))
            for ch in node.children:
                walk(ch)

        walk(self)
        return found

    def to_newick(self, is_root: bool = True) -> str:
        if self.is_leaf:
            return f"{self.name}:{self.length:.5f}"
        inner = ",".join(ch.to_newick(is_root=False) for ch in self.children)
        label = str(self.bootstrap) if self.bootstrap is not None and not is_root else ""
        if is_root:
            return f"({inner});"
        return f"({inner}){label}:{self.length:.5f}"


def build_upgma(taxa: list[str], dist_matrix: list[list[float]]) -> TreeNode:
    """Reconstruct an ultrametric rooted phylogenetic tree using UPGMA."""
    clusters: list[tuple[TreeNode, int, float]] = [
        (TreeNode(name=t), 1, 0.0) for t in taxa
    ]
    mat: dict[tuple[int, int], float] = {}
    active = list(range(len(taxa)))
    nodes: dict[int, tuple[TreeNode, int, float]] = {i: clusters[i] for i in active}
    next_id = len(taxa)

    for i in range(len(taxa)):
        for j in range(i + 1, len(taxa)):
            mat[(i, j)] = dist_matrix[i][j]
            mat[(j, i)] = dist_matrix[i][j]

    while len(active) > 1:
        best_pair = min(
            ((active[a], active[b]) for a in range(len(active)) for b in range(a + 1, len(active))),
            key=lambda p: mat[(p[0], p[1])],
        )
        i, j = best_pair
        d_ij = mat[(i, j)]
        new_height = d_ij / 2.0

        node_i, size_i, h_i = nodes[i]
        node_j, size_j, h_j = nodes[j]
        node_i.length = max(0.0, new_height - h_i)
        node_j.length = max(0.0, new_height - h_j)

        merged = TreeNode(children=[node_i, node_j])
        merged_size = size_i + size_j

        remaining = [idx for idx in active if idx not in (i, j)]
        for k in remaining:
            d_ik = mat[(i, k)]
            d_jk = mat[(j, k)]
            d_mk = (size_i * d_ik + size_j * d_jk) / merged_size
            mat[(next_id, k)] = d_mk
            mat[(k, next_id)] = d_mk

        nodes[next_id] = (merged, merged_size, new_height)
        active = remaining + [next_id]
        next_id += 1

    return nodes[active[0]][0]


def build_neighbor_joining(taxa: list[str], dist_matrix: list[list[float]]) -> TreeNode:
    """Reconstruct an additive phylogenetic tree using Saitou & Nei's Neighbor-Joining."""
    active = list(range(len(taxa)))
    nodes: dict[int, TreeNode] = {i: TreeNode(name=taxa[i]) for i in active}
    mat: dict[tuple[int, int], float] = {}
    for i in range(len(taxa)):
        for j in range(len(taxa)):
            mat[(i, j)] = dist_matrix[i][j]
    next_id = len(taxa)

    while len(active) > 2:
        n = len(active)
        row_sums = {i: sum(mat[(i, j)] for j in active if j != i) for i in active}

        best_pair = min(
            ((active[a], active[b]) for a in range(n) for b in range(a + 1, n)),
            key=lambda p: (n - 2) * mat[(p[0], p[1])] - row_sums[p[0]] - row_sums[p[1]],
        )
        i, j = best_pair
        d_ij = mat[(i, j)]
        len_i = max(0.0, 0.5 * d_ij + (row_sums[i] - row_sums[j]) / (2 * (n - 2)))
        len_j = max(0.0, d_ij - len_i)

        nodes[i].length = len_i
        nodes[j].length = len_j
        merged = TreeNode(children=[nodes[i], nodes[j]])

        remaining = [idx for idx in active if idx not in (i, j)]
        for k in remaining:
            d_mk = max(0.0, 0.5 * (mat[(i, k)] + mat[(j, k)] - d_ij))
            mat[(next_id, k)] = d_mk
            mat[(k, next_id)] = d_mk
        mat[(next_id, next_id)] = 0.0

        nodes[next_id] = merged
        active = remaining + [next_id]
        next_id += 1

    if len(active) == 2:
        i, j = active
        half = max(0.0, mat[(i, j)] / 2.0)
        nodes[i].length = half
        nodes[j].length = half
        return TreeNode(children=[nodes[i], nodes[j]])

    return nodes[active[0]]


def annotate_bootstrap(
    tree: TreeNode,
    sequences: list[AlignedSequence],
    method: str = "nj",
    model: str = "k2p",
    replicates: int = 100,
    seed: int = 42,
) -> TreeNode:
    """Compute bootstrap support percentages (0..100) for internal clades of a tree."""
    taxa = [s.seq_id for s in sequences]
    seq_len = len(sequences[0].sequence)
    all_leaves = frozenset(taxa)
    rng = random.Random(seed)

    counts: dict[frozenset[str], int] = {}
    builder = build_neighbor_joining if method.lower() == "nj" else build_upgma

    for _ in range(replicates):
        cols = [rng.randrange(seq_len) for _ in range(seq_len)]
        rep_mat = compute_distance_matrix(sequences, model=model, columns=cols)
        rep_tree = builder(taxa, rep_mat)
        for clade in rep_tree.clades():
            counts[clade] = counts.get(clade, 0) + 1

    def assign(node: TreeNode, is_root: bool = True) -> None:
        if node.is_leaf:
            return
        if not is_root:
            ls = node.leaf_set()
            if 1 < len(ls) < len(all_leaves):
                comp = all_leaves - ls
                key = min(ls, comp, key=lambda s: tuple(sorted(s)))
                node.bootstrap = round((counts.get(key, 0) / replicates) * 100)
        for ch in node.children:
            assign(ch, is_root=False)

    assign(tree, is_root=True)
    return tree
