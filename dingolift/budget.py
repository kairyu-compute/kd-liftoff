"""Advisory memory-budget parser and aligner auto-detection for DingoLift."""

from __future__ import annotations

import re
import shlex
import shutil

_SIZE_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*([a-zA-Z]*)\s*$")

_UNIT_MULTIPLIERS: dict[str, int] = {
    "": 1,
    "b": 1,
    "k": 1024,
    "kb": 1000,
    "kib": 1024,
    "m": 1024**2,
    "mb": 1000**2,
    "mib": 1024**2,
    "g": 1024**3,
    "gb": 1000**3,
    "gib": 1024**3,
    "t": 1024**4,
    "tb": 1000**4,
    "tib": 1024**4,
}


def parse_memory_budget(spec: str) -> int:
    """Parse human-readable memory budget strings such as '512M', '2G', or '4GiB' into bytes."""
    m = _SIZE_RE.match(spec)
    if not m:
        raise ValueError(f"Invalid --memory-budget value: {spec!r} (expected e.g. 512M, 2G, 4GiB)")
    val = float(m.group(1))
    unit = m.group(2).lower()
    if unit not in _UNIT_MULTIPLIERS:
        raise ValueError(f"Unknown --memory-budget unit {m.group(2)!r} in {spec!r}")
    byte_count = int(val * _UNIT_MULTIPLIERS[unit])
    if byte_count <= 0:
        raise ValueError(f"--memory-budget must be positive, got {spec!r}")
    return byte_count


def _format_mm2_bases(n_bases: int) -> str:
    if n_bases >= 1_000_000_000 and n_bases % 1_000_000_000 == 0:
        return f"{n_bases // 1_000_000_000}G"
    return f"{max(1, n_bases // 1_000_000)}M"


def apply_advisory_budget(
    budget_spec: str | None,
    requested_threads: int,
    mm2_options: str,
    num_chrom_jobs: int = 1,
) -> tuple[list[str], int, int]:
    """Compute advisory minimap2 options, threads per aligner, and max concurrent jobs.

    Returns `(mm2_tokens, threads_per_alignment, max_workers)`.
    User-provided `-I` or `-K` flags in `mm2_options` are always preserved.
    """
    tokens = shlex.split(mm2_options)
    req_threads = max(1, int(requested_threads))
    n_jobs = max(1, int(num_chrom_jobs))

    if budget_spec is None:
        max_workers = min(req_threads, n_jobs)
        threads_per = max(1, req_threads // n_jobs)
        return tokens, threads_per, max_workers

    budget_bytes = parse_memory_budget(budget_spec)

    # Advisory tuning for minimap2 index batch (-I) and query minibatch (-K).
    # Roughly ~8 bytes per indexed base in minimap2 RAM, so index bases ~ budget / 16.
    has_index_batch = any(t == "-I" or (t.startswith("-I") and len(t) > 2) for t in tokens)
    has_mini_batch = any(t == "-K" or (t.startswith("-K") and len(t) > 2) for t in tokens)

    # Bound concurrent workers so each worker gets at least ~256 MiB advisory headroom
    max_budget_workers = max(1, budget_bytes // (256 * 1024 * 1024))
    max_workers = min(req_threads, n_jobs, max_budget_workers)
    threads_per = max(1, min(req_threads // max_workers, max(1, budget_bytes // (128 * 1024 * 1024))))

    per_worker_bytes = max(64 * 1024 * 1024, budget_bytes // max_workers)
    if not has_index_batch:
        # Clamp -I between 100M and 4G bases
        index_bases = max(100_000_000, min(4_000_000_000, per_worker_bytes // 16))
        tokens.extend(["-I", _format_mm2_bases(index_bases)])
    if not has_mini_batch:
        # Clamp -K between 20M and 500M query bases
        mini_bases = max(20_000_000, min(500_000_000, per_worker_bytes // 32))
        tokens.extend(["-K", _format_mm2_bases(mini_bases)])

    return tokens, threads_per, max_workers


def detect_aligner(explicit_path: str | None) -> str:
    """Resolve aligner executable: honor -m, else auto-detect whippetmap then minimap2."""
    if explicit_path is not None:
        return explicit_path
    for candidate in ("whippetmap", "minimap2"):
        found = shutil.which(candidate)
        if found:
            return found
    return "minimap2"
