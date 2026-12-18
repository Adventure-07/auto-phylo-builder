"""Stage 3: ASCII cladogram, SVG phylogram HTML report, and summary writer."""

from __future__ import annotations

import html
from pathlib import Path

from phylo_tree import TreeNode


def render_ascii_tree(node: TreeNode, prefix: str = "", is_last: bool = True, is_root: bool = True) -> str:
    """Render a clean ASCII cladogram with branch lengths and bootstrap values."""
    lines: list[str] = []
    if is_root:
        lines.append("[Root]")
    else:
        connector = "└── " if is_last else "├── "
        if node.is_leaf:
            lines.append(f"{prefix}{connector}{node.name} ({node.length:.4f})")
        else:
            bs = f" [boot={node.bootstrap}%]" if node.bootstrap is not None else ""
            lines.append(f"{prefix}{connector}● ({node.length:.4f}){bs}")

    child_prefix = "" if is_root else prefix + ("    " if is_last else "│   ")
    for idx, ch in enumerate(node.children):
        lines.append(
            render_ascii_tree(
                ch,
                prefix=child_prefix,
                is_last=(idx == len(node.children) - 1),
                is_root=False,
            )
        )
    return "\n".join(lines)


def render_svg_phylogram(tree: TreeNode) -> str:
    """Generate a publication-clean horizontal SVG phylogram with bootstrap badges."""
    leaf_order: list[TreeNode] = []

    def collect_leaves(n: TreeNode) -> None:
        if n.is_leaf:
            leaf_order.append(n)
        for ch in n.children:
            collect_leaves(ch)

    collect_leaves(tree)
    n_leaves = max(1, len(leaf_order))
    leaf_y = {id(leaf): 45 + idx * 46 for idx, leaf in enumerate(leaf_order)}

    # Compute cumulative branch depths
    depths: dict[int, float] = {}

    def assign_depth(n: TreeNode, acc: float) -> float:
        depths[id(n)] = acc
        if n.is_leaf:
            return acc
        return max(assign_depth(ch, acc + max(0.01, ch.length)) for ch in n.children)

    max_depth = max(0.05, assign_depth(tree, 0.0))

    y_coords: dict[int, float] = {}

    def assign_y(n: TreeNode) -> float:
        if n.is_leaf:
            y_coords[id(n)] = leaf_y[id(n)]
            return y_coords[id(n)]
        ys = [assign_y(ch) for ch in n.children]
        y_coords[id(n)] = sum(ys) / len(ys)
        return y_coords[id(n)]

    assign_y(tree)

    w = 720
    h = 75 + n_leaves * 46
    pad_l = 40
    pad_r = 210
    plot_w = w - pad_l - pad_r

    def x_of(n: TreeNode) -> float:
        return pad_l + (depths[id(n)] / max_depth) * plot_w

    elems: list[str] = []

    def draw(n: TreeNode) -> None:
        nx = x_of(n)
        ny = y_coords[id(n)]
        if n.is_leaf:
            elems.append(f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="4.5" fill="#ea580c" />')
            elems.append(
                f'<text x="{nx + 10:.1f}" y="{ny + 4:.1f}" font-size="13" font-weight="600" fill="#1c1917">'
                f"{html.escape(n.name or '')}</text>"
            )
            return

        child_ys = [y_coords[id(ch)] for ch in n.children]
        elems.append(
            f'<line x1="{nx:.1f}" y1="{min(child_ys):.1f}" x2="{nx:.1f}" y2="{max(child_ys):.1f}" '
            f'stroke="#0d9488" stroke-width="2" />'
        )
        for ch in n.children:
            cx = x_of(ch)
            cy = y_coords[id(ch)]
            elems.append(
                f'<line x1="{nx:.1f}" y1="{cy:.1f}" x2="{cx:.1f}" y2="{cy:.1f}" '
                f'stroke="#0d9488" stroke-width="2" />'
            )
            draw(ch)

        if n.bootstrap is not None:
            elems.append(
                f'<text x="{nx - 6:.1f}" y="{ny - 7:.1f}" text-anchor="end" font-size="11" '
                f'font-family="monospace" fill="#c2410c">{n.bootstrap}%</text>'
            )

    draw(tree)
    return f'<svg viewBox="0 0 {w} {h}" width="100%" xmlns="http://www.w3.org/2000/svg">{"".join(elems)}</svg>'


def write_phylogeny_outputs(
    nj_tree: TreeNode,
    upgma_tree: TreeNode,
    model: str,
    replicates: int,
    nj_nwk: Path,
    upgma_nwk: Path,
    report_txt: Path,
    html_path: Path,
) -> None:
    """Write Newick tree files, plain-text summary, and interactive HTML phylogram."""
    nj_nwk.parent.mkdir(parents=True, exist_ok=True)
    nj_nwk.write_text(nj_tree.to_newick() + "\n", encoding="utf-8")
    upgma_nwk.write_text(upgma_tree.to_newick() + "\n", encoding="utf-8")

    nj_ascii = render_ascii_tree(nj_tree)
    upgma_ascii = render_ascii_tree(upgma_tree)

    report = "\n".join([
        "AUTOMATED PHYLOGENETICS REPORT",
        "==============================",
        f"Evolutionary Model  : {model.upper()}",
        f"Bootstrap Replicates: {replicates}",
        "",
        "Neighbor-Joining (NJ) Newick:",
        nj_tree.to_newick(),
        "",
        "NJ Cladogram:",
        nj_ascii,
        "",
        "UPGMA Newick:",
        upgma_tree.to_newick(),
        "",
        "UPGMA Cladogram:",
        upgma_ascii,
        "",
    ])
    report_txt.write_text(report, encoding="utf-8")

    svg = render_svg_phylogram(nj_tree)
    html_doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>Auto-Phylo Builder — Phylogenetic Tree Report</title>
<style>
  body {{ font-family: system-ui, -apple-system, sans-serif; margin: 2rem auto; max-width: 920px; background: #fffaf3; color: #1c1917; padding: 0 1rem; }}
  .card {{ background: #ffffff; border: 1px solid #fed7aa; border-radius: 14px; padding: 1.25rem; margin-top: 1rem; }}
  pre {{ background: #fff7ed; border: 1px solid #fed7aa; padding: 0.9rem; border-radius: 10px; overflow-x: auto; font-size: 0.85rem; }}
</style>
</head>
<body>
  <h1>Automated Phylogenetics Report ({html.escape(model.upper())} · {replicates} Bootstraps)</h1>
  <div class="card">
    <h2>Neighbor-Joining (NJ) Phylogram</h2>
    {svg}
  </div>
  <div class="card">
    <h2>Newick String</h2>
    <pre>{html.escape(nj_tree.to_newick())}</pre>
  </div>
</body>
</html>
"""
    html_path.write_text(html_doc, encoding="utf-8")
