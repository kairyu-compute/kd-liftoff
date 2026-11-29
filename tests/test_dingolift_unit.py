"""Unit and coexistence tests for DingoLift 0.1.0rc1."""

from __future__ import annotations

import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

import dingolift
from dingolift import budget, polish
from dingolift.gff_store import FeatureStore


SAMPLE_GFF3 = """\
##gff-version 3
chr1\tSim\tgene\t100\t500\t.\t+\t.\tID=G1;Name=G1
chr1\tSim\tmRNA\t100\t500\t.\t+\t.\tID=T1;Parent=G1;Name=T1
chr1\tSim\texon\t100\t220\t.\t+\t.\tID=E1;Parent=T1
chr1\tSim\texon\t350\t500\t.\t+\t.\tID=E1;Parent=T1
chr1\tSim\tCDS\t120\t220\t.\t+\t0\tID=C1;Parent=T1
chr1\tSim\tCDS\t350\t460\t.\t+\t0\tID=C2;Parent=T1
chr1\tSim\tintron\t221\t349\t.\t+\t.\tID=I1;Parent=T1
chr1\tSim\tgene\t700\t950\t.\t-\t.\tID=G2;Name=G2
"""

SAMPLE_GTF = """\
chr1\tSim\texon\t100\t220\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
chr1\tSim\texon\t350\t500\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
chr1\tSim\tCDS\t120\t220\t.\t+\t0\tgene_id "G1"; transcript_id "T1";
chr1\tSim\tCDS\t350\t460\t.\t+\t0\tgene_id "G1"; transcript_id "T1";
"""


def test_backend_info_and_zero_libhts():
    info = dingolift.backend_info()
    assert info["version"] == "0.1.0rc1"
    assert info["upstream_version"] == "1.6.3"
    assert info["libhts_linked"] is False
    assert info["rust_available"] is True
    assert info["active"] == ("python" if dingolift.is_force_python() else "rust")


def test_coexistence_with_stock_liftoff():
    import liftoff

    assert Path(dingolift.__file__).resolve() != Path(liftoff.__file__).resolve()
    assert "dingolift" in Path(dingolift.__file__).parts
    assert "liftoff" in Path(liftoff.__file__).parts


@pytest.mark.parametrize("force_py", ["0", "1"])
def test_feature_store_gff3_and_gzip(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, force_py: str):
    monkeypatch.setenv("DINGOLIFT_FORCE_PYTHON", force_py)
    gz_path = tmp_path / "sample.gff3.gz"
    with gzip.open(gz_path, "wt", encoding="utf-8") as fh:
        fh.write(SAMPLE_GFF3)

    store = FeatureStore(gz_path)
    assert store.dialect["fmt"] == "gff3"
    assert len(store) == 8
    assert "gene" in store.featuretypes()
    assert store["E1"].start == 100
    assert store["E1_1"].start == 350
    assert [p.id for p in store.parents("C1", level=1)] == ["T1"]
    assert set(p.id for p in store.parents("C1")) == {"T1", "G1"}
    assert len(store.features_of_type("gene")) == 2

    hierarchy, parent_order = store.build_hierarchy(["gene"])
    assert set(hierarchy.parents.keys()) == {"G1", "G2"}
    assert set(hierarchy.intermediates.keys()) == {"T1"}
    # Intron excluded -> 2 exons + 2 CDS = 4 children for G1
    assert len(hierarchy.children["G1"]) == 4
    # Single-level gene G2 includes itself as child
    assert [c.id for c in hierarchy.children["G2"]] == ["G2"]
    assert parent_order.ids == ["G1", "G2"]


@pytest.mark.parametrize("force_py", ["0", "1"])
def test_feature_store_gtf_infer_genes_transcripts(monkeypatch: pytest.MonkeyPatch, force_py: str):
    monkeypatch.setenv("DINGOLIFT_FORCE_PYTHON", force_py)
    store = FeatureStore.from_string(
        SAMPLE_GTF, disable_infer_transcripts=False, disable_infer_genes=False
    )
    assert store.dialect["fmt"] == "gtf"
    hierarchy, _ = store.build_hierarchy(["gene"])
    assert "G1" in hierarchy.parents
    assert hierarchy.parents["G1"].start == 100
    assert hierarchy.parents["G1"].end == 500
    assert "T1" in hierarchy.intermediates
    assert len(hierarchy.children["G1"]) == 4
    assert all(c.attributes["Parent"] == ["T1"] for c in hierarchy.children["G1"])


def test_memory_budget_parsing_and_advisory_tuning():
    assert budget.parse_memory_budget("512M") == 512 * 1024**2
    assert budget.parse_memory_budget("2G") == 2 * 1024**3
    assert budget.parse_memory_budget("4GiB") == 4 * 1024**3
    assert budget.parse_memory_budget("1000MB") == 1_000_000_000
    with pytest.raises(ValueError):
        budget.parse_memory_budget("badsize")

    tokens, threads, workers = budget.apply_advisory_budget(
        "2G", requested_threads=8, mm2_options="-a --end-bonus 5 --eqx -N 50 -p 0.5", num_chrom_jobs=4
    )
    assert "-I" in tokens and "-K" in tokens
    assert 1 <= workers <= 4
    assert threads >= 1

    # Explicit user -I and -K must be preserved untouched
    tokens2, _, _ = budget.apply_advisory_budget(
        "1G", requested_threads=4, mm2_options="-a -I 500M -K 50M --eqx", num_chrom_jobs=1
    )
    assert tokens2.count("-I") == 1
    assert tokens2.count("-K") == 1


def test_aligner_autodetect(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    assert budget.detect_aligner("/custom/minimap2") == "/custom/minimap2"
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    whippet = fake_bin / "whippetmap"
    whippet.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    whippet.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake_bin}:{os.environ.get('PATH', '')}")
    assert Path(budget.detect_aligner(None)).name == "whippetmap"


def test_polish_align_rust_vs_python_parity():
    q = "acgtACGTACGTacgt"
    r = "tttacgtacgtggacgtacgtttt"
    c_rs, off_rs = dingolift._rust_core.polish_align_exon_rs(q, r, 12, 3, 2, -4, 10, 1)
    c_py, off_py = polish._polish_align_exon_py(q, r, 12, 3, 2, -4, 10, 1)
    assert (c_rs, off_rs) == (c_py, off_py)

    # When parasail is installed in coexistence environments, verify exact optimal score parity
    try:
        import parasail
    except ImportError:
        return

    mat = parasail.matrix_create("ACGTacgt*", 2, -4, True)
    for i in range(4):
        mat[i, i + 4] = 3
        mat[i + 4, i] = 3
    for q_seq, r_seq in [
        ("acgtACGTACGTacgt", "tttacgtacgtggacgtacgtttt"),
        ("gtATGCGATCGATCGATAAag", "aaagtatgcgatcgatcgataaagccc"),
        ("acgtATGCCCGGGTTTAGTaa", "ttacgtatgcccggaaagtttagtaagg"),
    ]:
        p_res = parasail.sg_dx_trace_scan_sat(q_seq, r_seq, 10, 1, mat)
        cigar_rs, off_rs = dingolift._rust_core.polish_align_exon_rs(q_seq, r_seq, 0, 3, 2, -4, 10, 1)
        # Reconstruct score from Rust CIGAR and assert exact match to parasail optimal score
        qi, ri = 0, off_rs
        score = 0
        num = 0
        for ch in cigar_rs:
            if ch.isdigit():
                num = num * 10 + int(ch)
                continue
            if ch in ("=", "X"):
                for _ in range(num):
                    if q_seq[qi].lower() == r_seq[ri].lower():
                        score += 3 if (q_seq[qi].isupper() and r_seq[ri].islower()) else 2
                    else:
                        score -= 4
                    qi += 1
                    ri += 1
            elif ch == "D":
                score -= 10 + (num - 1)
                ri += num
            elif ch == "I":
                score -= 10 + (num - 1)
                qi += num
            num = 0
        assert qi == len(q_seq)
        assert score == p_res.score, f"score mismatch: rust={score} vs parasail={p_res.score}"


def test_force_python_env_cli_version():
    env = os.environ.copy()
    env["DINGOLIFT_FORCE_PYTHON"] = "1"
    proc = subprocess.run(
        [sys.executable, "-c", "import dingolift; info=dingolift.backend_info(); assert info['active']=='python'"],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc.returncode == 0
