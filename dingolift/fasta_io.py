"""Fast FASTA indexing, slicing, and gene extraction (Rust mmap + pure-Python fallback)."""

from __future__ import annotations

import gzip
from pathlib import Path

from dingolift import _rust_core, use_rust


class PyFasta:
    """Pure-Python FASTA reader supporting plain and gzipped FASTA without writing .fai files."""

    def __init__(self, path: str | Path) -> None:
        self.path = str(path)
        self._seqs: dict[str, str] = {}
        self._order: list[str] = []
        self._load()

    def _load(self) -> None:
        with open(self.path, "rb") as probe:
            magic = probe.read(2)
        opener = gzip.open if magic == b"\x1f\x8b" else open
        name: str | None = None
        chunks: list[str] = []
        with opener(self.path, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    if name is not None:
                        self._order.append(name)
                        self._seqs[name] = "".join(chunks)
                    name = line[1:].strip().split()[0]
                    chunks = []
                else:
                    chunks.append(line.strip())
            if name is not None:
                self._order.append(name)
                self._seqs[name] = "".join(chunks)

    def chrom_names(self) -> list[str]:
        return list(self._order)

    def chrom_lengths(self) -> list[tuple[str, int]]:
        return [(c, len(self._seqs[c])) for c in self._order]

    def chrom_len(self, chrom: str) -> int:
        return len(self._seqs[chrom])

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        return self._seqs[chrom][start0:end0]


def get_fasta_chrom_lengths(fasta_path: str | Path) -> list[tuple[str, int]]:
    if use_rust():
        return list(_rust_core.fasta_chrom_lengths(str(fasta_path)))
    return PyFasta(fasta_path).chrom_lengths()


def get_fasta_total_length(fasta_path: str | Path) -> int:
    return sum(length for _, length in get_fasta_chrom_lengths(fasta_path))


def write_single_chrom_fasta(target_fasta: str | Path, chrom: str, out_path: str | Path) -> int:
    if use_rust():
        return int(_rust_core.write_target_chrom_fasta(str(target_fasta), chrom, str(out_path)))
    fa = PyFasta(target_fasta)
    seq = fa.fetch(chrom, 0, fa.chrom_len(chrom))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(f">{chrom}\n{seq}")
    return len(seq)


def extract_gene_sequences_to_fasta(
    fasta_path: str | Path,
    parents: list,
    out_path: str | Path,
    chrom_filter: str | None = None,
    flank: float = 0.0,
    append: bool = False,
) -> None:
    """Extract parent gene sequences (updating parent.start/end when flank > 0)."""
    if use_rust():
        tuples = [(p.id, p.seqid, int(p.start), int(p.end)) for p in parents]
        updated = _rust_core.extract_gene_sequences_rs(
            str(fasta_path),
            tuples,
            str(out_path),
            chrom_filter,
            float(flank),
            bool(append),
        )
        if flank != 0.0:
            by_id = {p.id: p for p in parents}
            for gid, ns, ne in updated:
                by_id[gid].start = ns
                by_id[gid].end = ne
        return

    fa = PyFasta(fasta_path)
    mode = "a" if append else "w"
    with open(out_path, mode, encoding="utf-8") as out:
        for parent in parents:
            if chrom_filter is not None and parent.seqid != chrom_filter:
                continue
            chrom_len = fa.chrom_len(parent.seqid)
            if flank != 0.0:
                gene_length = parent.end - parent.start + 1
                parent.start = round(max(1, parent.start - flank * gene_length))
                parent.end = round(min(parent.end + flank * gene_length, chrom_len))
            seq = fa.fetch(parent.seqid, parent.start - 1, parent.end)
            out.write(f">{parent.id}\n{seq}\n")
