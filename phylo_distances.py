"""Stage 1: Multi-FASTA loader and evolutionary distance models (p-distance, JC69, K2P)."""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path

PURINES = {"A", "G"}
PYRIMIDINES = {"C", "T", "U"}


@dataclass(frozen=True)
class AlignedSequence:
    """Single aligned sequence entry from a multi-FASTA file."""

    seq_id: str
    description: str
    sequence: str


def load_aligned_fasta(fasta_path: Path) -> list[AlignedSequence]:
    """Read an aligned multi-FASTA file and validate equal sequence lengths."""
    records: list[AlignedSequence] = []
    cur_id: str | None = None
    cur_desc = ""
    chunks: list[str] = []

    with fasta_path.open("r", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    records.append(AlignedSequence(cur_id, cur_desc, "".join(chunks).upper()))
                parts = line[1:].split(maxsplit=1)
                cur_id = parts[0]
                cur_desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                if cur_id is None:
                    raise ValueError(f"Sequence data appeared before FASTA header in {fasta_path}")
                chunks.append(line)

    if cur_id is not None:
        records.append(AlignedSequence(cur_id, cur_desc, "".join(chunks).upper()))

    if len(records) < 3:
        raise ValueError("Need at least 3 sequences to reconstruct a phylogenetic tree")

    expected_len = len(records[0].sequence)
    for rec in records:
        if len(rec.sequence) != expected_len:
            raise ValueError(
                f"Alignment length mismatch for '{rec.seq_id}': {len(rec.sequence)} != {expected_len}"
            )
    return records


def _is_transition(a: str, b: str) -> bool:
    return (a in PURINES and b in PURINES) or (a in PYRIMIDINES and b in PYRIMIDINES)


def pairwise_distance(seq_a: str, seq_b: str, model: str = "k2p", columns: list[int] | None = None) -> float:
    """Compute evolutionary distance between two aligned sequences using p, jc69, or k2p."""
    idxs = columns if columns is not None else range(len(seq_a))
    valid_sites = 0
    transitions = 0
    transversions = 0

    for i in idxs:
        a = seq_a[i]
        b = seq_b[i]
        if a in ("-", "N", "X", "?") or b in ("-", "N", "X", "?"):
            continue
        valid_sites += 1
        if a != b:
            if _is_transition(a, b):
                transitions += 1
            else:
                transversions += 1

    if valid_sites == 0:
        return 0.0

    p_dist = (transitions + transversions) / valid_sites
    model_norm = model.lower()

    if model_norm == "p":
        return p_dist

    if model_norm == "jc69":
        clipped = min(p_dist, 0.74)
        return -0.75 * math.log(1.0 - (4.0 / 3.0) * clipped)

    if model_norm == "k2p":
        p_ti = transitions / valid_sites
        q_tv = transversions / valid_sites
        term1 = max(0.02, 1.0 - 2.0 * p_ti - q_tv)
        term2 = max(0.02, 1.0 - 2.0 * q_tv)
        return max(0.0, -0.5 * math.log(term1) - 0.25 * math.log(term2))

    raise ValueError(f"Unsupported evolutionary model: {model}")


def compute_distance_matrix(
    sequences: list[AlignedSequence],
    model: str = "k2p",
    columns: list[int] | None = None,
) -> list[list[float]]:
    """Build symmetric NxN evolutionary distance matrix."""
    n = len(sequences)
    mat = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = pairwise_distance(sequences[i].sequence, sequences[j].sequence, model=model, columns=columns)
            mat[i][j] = d
            mat[j][i] = d
    return mat


def write_distance_matrix_csv(
    sequences: list[AlignedSequence],
    matrix: list[list[float]],
    output_csv: Path,
) -> None:
    """Save pairwise distance matrix to CSV."""
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    names = [s.seq_id for s in sequences]
    with output_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["taxon", *names])
        for name, row in zip(names, matrix):
            writer.writerow([name, *[f"{d:.6f}" for d in row]])
