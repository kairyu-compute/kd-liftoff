#!/usr/bin/env python3
"""Gene-structure parity suite: DingoLift 0.1.0rc1 vs stock Liftoff 1.6.3.

Verifies exact parity on:
- Transferred gene count and gene IDs (including extra copies)
- Exon boundaries: (chrom, start, end, strand) per transcript
- Intron chains per transcript
- CDS coordinates, ORF status flags, and independently translated protein sequences
- Unmapped feature lists
Across default, -copies, -polish, --reuse-alignment (SAM & PAF), --memory-budget,
GTF input, and -db SQLite input, under both Rust default and DINGOLIFT_FORCE_PYTHON=1.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
SENSE_CODONS = [c for c, aa in CODON_TABLE.items() if aa != "*"]
STOP_CODONS = ["TAA", "TAG", "TGA"]
REVCOMP_TRANS = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s: str) -> str:
    return s.translate(REVCOMP_TRANS)[::-1]


def translate_full(dna: str) -> str:
    s = dna.upper()
    return "".join(CODON_TABLE.get(s[i : i + 3], "X") for i in range(0, (len(s) // 3) * 3, 3))


def read_fasta_dict(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def parse_attrs_auto(col9: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    s = col9.strip()
    if "=" in s and ('"' not in s or s.find("=") < s.find('"')):
        for part in s.split(";"):
            part = part.strip()
            if "=" in part:
                k, v = part.split("=", 1)
                attrs[k.strip()] = v.strip()
    else:
        for part in s.split(";"):
            part = part.strip()
            if not part:
                continue
            tokens = part.split(None, 1)
            if len(tokens) == 2:
                attrs[tokens[0]] = tokens[1].strip().strip('"')
    return attrs


def parse_annotation_structure(gff_path: Path, target_seqs: dict[str, str]) -> dict:
    genes: dict[str, tuple[str, int, int, str, str | None]] = {}
    tx_orf_flags: dict[str, dict[str, str]] = {}
    exons_by_tx: dict[str, list[tuple[str, int, int, str]]] = defaultdict(list)
    cds_by_tx: dict[str, list[tuple[str, int, int, str]]] = defaultdict(list)

    orf_keys = (
        "valid_ORF",
        "matches_ref_protein",
        "partial_ORF",
        "missing_start_codon",
        "missing_stop_codon",
        "inframe_stop_codon",
    )

    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) != 9:
                continue
            chrom, _src, ftype, s_str, e_str, _score, strand, _frame, col9 = cols
            start, end = int(s_str), int(e_str)
            attrs = parse_attrs_auto(col9)
            fid = attrs.get("ID") or attrs.get("transcript_id") or attrs.get("gene_id") or ""
            parent = attrs.get("Parent") or attrs.get("transcript_id") or attrs.get("gene_id") or ""

            if ftype == "gene":
                gid = attrs.get("ID") or attrs.get("gene_id") or fid
                genes[gid] = (chrom, start, end, strand, attrs.get("valid_ORFs"))
            elif ftype in ("mRNA", "transcript"):
                tid = attrs.get("ID") or attrs.get("transcript_id") or fid
                tx_orf_flags[tid] = {k: attrs[k] for k in orf_keys if k in attrs}
            elif ftype == "exon":
                exons_by_tx[parent].append((chrom, start, end, strand))
            elif ftype == "CDS":
                cds_by_tx[parent].append((chrom, start, end, strand))

    introns_by_tx: dict[str, list[tuple[str, int, int, str]]] = {}
    for tid, exs in exons_by_tx.items():
        exs.sort(key=lambda x: (x[0], x[1], x[2]))
        introns = []
        for i in range(1, len(exs)):
            if exs[i][0] == exs[i - 1][0]:
                introns.append((exs[i][0], exs[i - 1][2] + 1, exs[i][1] - 1, exs[i][3]))
        introns_by_tx[tid] = introns

    proteins_by_tx: dict[str, str] = {}
    frame_valid_by_tx: dict[str, tuple[bool, bool, bool]] = {}
    for tid, cds_list in cds_by_tx.items():
        cds_list.sort(key=lambda x: (x[0], x[1], x[2]))
        strand = cds_list[0][3]
        seq = "".join(target_seqs[c][s - 1 : e] for c, s, e, _ in cds_list)
        if strand == "-":
            seq = revcomp(seq)
        prot = translate_full(seq)
        proteins_by_tx[tid] = prot
        has_start = len(prot) >= 1 and prot[0] == "M"
        has_stop = len(prot) >= 1 and prot[-1] == "*"
        no_internal_stop = len(prot) >= 3 and ("*" not in prot[:-1])
        frame_valid_by_tx[tid] = (has_start, has_stop, no_internal_stop)

    return {
        "genes": genes,
        "tx_orf_flags": tx_orf_flags,
        "exons_by_tx": dict(exons_by_tx),
        "introns_by_tx": introns_by_tx,
        "cds_by_tx": dict(cds_by_tx),
        "proteins_by_tx": proteins_by_tx,
        "frame_valid_by_tx": frame_valid_by_tx,
    }


def compare_structures(label: str, stock_gff: Path, dingo_gff: Path, stock_unm: Path, dingo_unm: Path, target_seqs: dict[str, str]) -> dict:
    s = parse_annotation_structure(stock_gff, target_seqs)
    d = parse_annotation_structure(dingo_gff, target_seqs)

    assert set(s["genes"].keys()) == set(d["genes"].keys()), (
        f"[{label}] Gene ID set mismatch: stock={len(s['genes'])} vs dingo={len(d['genes'])}, "
        f"only_stock={sorted(set(s['genes']) - set(d['genes']))[:10]}, "
        f"only_dingo={sorted(set(d['genes']) - set(s['genes']))[:10]}"
    )
    for gid in sorted(s["genes"]):
        assert s["genes"][gid] == d["genes"][gid], (
            f"[{label}] Gene {gid} mismatch: stock={s['genes'][gid]} vs dingo={d['genes'][gid]}"
        )

    assert set(s["exons_by_tx"].keys()) == set(d["exons_by_tx"].keys()), f"[{label}] Transcript exon keys mismatch"
    total_exons = 0
    for tid in sorted(s["exons_by_tx"]):
        assert s["exons_by_tx"][tid] == d["exons_by_tx"][tid], (
            f"[{label}] Exon boundaries mismatch on {tid}: stock={s['exons_by_tx'][tid]} vs dingo={d['exons_by_tx'][tid]}"
        )
        total_exons += len(s["exons_by_tx"][tid])

    total_introns = 0
    for tid in sorted(s["introns_by_tx"]):
        assert s["introns_by_tx"][tid] == d["introns_by_tx"][tid], (
            f"[{label}] Intron chain mismatch on {tid}: stock={s['introns_by_tx'][tid]} vs dingo={d['introns_by_tx'][tid]}"
        )
        total_introns += len(s["introns_by_tx"][tid])

    assert set(s["cds_by_tx"].keys()) == set(d["cds_by_tx"].keys()), f"[{label}] Transcript CDS keys mismatch"
    total_cds = 0
    for tid in sorted(s["cds_by_tx"]):
        assert s["cds_by_tx"][tid] == d["cds_by_tx"][tid], (
            f"[{label}] CDS intervals mismatch on {tid}: stock={s['cds_by_tx'][tid]} vs dingo={d['cds_by_tx'][tid]}"
        )
        assert s["proteins_by_tx"][tid] == d["proteins_by_tx"][tid], (
            f"[{label}] Translated protein mismatch on {tid}"
        )
        assert s["frame_valid_by_tx"][tid] == d["frame_valid_by_tx"][tid], (
            f"[{label}] CDS reading frame validity mismatch on {tid}"
        )
        total_cds += len(s["cds_by_tx"][tid])

    assert s["tx_orf_flags"] == d["tx_orf_flags"], f"[{label}] Transcript ORF flags mismatch"

    s_unm = sorted(x.strip() for x in stock_unm.read_text(encoding="utf-8").splitlines() if x.strip())
    d_unm = sorted(x.strip() for x in dingo_unm.read_text(encoding="utf-8").splitlines() if x.strip())
    assert s_unm == d_unm, f"[{label}] Unmapped list mismatch: stock={s_unm} vs dingo={d_unm}"

    return {
        "mode": label,
        "genes": len(d["genes"]),
        "transcripts": len(d["exons_by_tx"]),
        "exons": total_exons,
        "introns": total_introns,
        "cds": total_cds,
        "unmapped": len(d_unm),
        "exact_parity": True,
    }


def generate_self_contained_fixture(work_dir: Path, n_genes: int = 36) -> tuple[Path, Path, Path, Path]:
    """Generate a deterministic eukaryotic multi-exon strain fixture for standalone CI."""
    rng = random.Random(20261139)

    def rand_dna(n: int) -> bytearray:
        tbl = bytes(b"ACGT"[i & 3] for i in range(256))
        return bytearray(rng.randbytes(n).translate(tbl))

    def mutate(seq: str, sub: float, indel: float) -> str:
        alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
        out = []
        i, n = 0, len(seq)
        tot = sub + indel
        while i < n:
            step = max(1, int(rng.expovariate(tot)))
            j = min(n, i + step)
            if j > i:
                out.append(seq[i : j - 1 if j < n else j])
            if j >= n:
                break
            r = rng.random() * tot
            b = seq[j - 1]
            if r < sub:
                out.append(rng.choice(alts.get(b, "ACGT")))
            elif r < sub + indel * 0.5:
                out.append(b + rng.choice("ACGT"))
            i = j
        return "".join(out)

    contigs = [("chrA", rand_dna(320_000)), ("chrB", rand_dna(220_000))]
    gff3_lines = ["##gff-version 3"]
    gtf_lines = []
    gene_idx = 0
    for cname, buf in contigs:
        cnt = 22 if cname == "chrA" else 14
        spacing = (len(buf) - 12_000) // cnt
        for k in range(cnt):
            gene_idx += 1
            gid = f"CIGENE{gene_idx:03d}"
            strand = "+" if (gene_idx & 1) else "-"
            n_exons = 1 if gene_idx == 7 else (3 + (gene_idx % 3))
            g_start = 4_000 + k * spacing
            utr5, utr3 = 60, 90
            cds_lens = [3 * rng.randint(35, 65) for _ in range(n_exons)]
            total_codons = sum(cds_lens) // 3
            cds_seq = "ATG" + "".join(rng.choice(SENSE_CODONS) for _ in range(total_codons - 2)) + rng.choice(STOP_CODONS)
            intron_lens = [rng.randint(180, 420) for _ in range(n_exons - 1)]
            tx_exons = []
            off = 0
            for ei, cl in enumerate(cds_lens):
                ch = cds_seq[off : off + cl]
                off += cl
                if ei == 0:
                    ch = rand_dna(utr5).decode() + ch
                if ei == n_exons - 1:
                    ch = ch + rand_dna(utr3).decode()
                tx_exons.append(ch)
            if strand == "+":
                g_exons = tx_exons
                cds_offs = [(utr5 if ei == 0 else 0, len(ex) - utr3 if ei == n_exons - 1 else len(ex)) for ei, ex in enumerate(g_exons)]
            else:
                g_exons = [revcomp(ex) for ex in reversed(tx_exons)]
                cds_offs = []
                for gi, ex in enumerate(g_exons):
                    oei = n_exons - 1 - gi
                    cds_offs.append((utr3 if oei == n_exons - 1 else 0, len(ex) - utr5 if oei == 0 else len(ex)))

            cur = g_start
            ex_coords, cd_coords = [], []
            for gi, ex_seq in enumerate(g_exons):
                s0, e0 = cur, cur + len(ex_seq)
                buf[s0:e0] = ex_seq.encode()
                ex_coords.append((s0 + 1, e0))
                c0, c1 = cds_offs[gi]
                cd_coords.append((s0 + c0 + 1, s0 + c1))
                if gi < n_exons - 1:
                    ilen = intron_lens[gi]
                    buf[e0 : e0 + 2] = b"GT" if strand == "+" else b"CT"
                    buf[e0 + ilen - 2 : e0 + ilen] = b"AG" if strand == "+" else b"AC"
                    cur = e0 + ilen
                else:
                    cur = e0
            gs, ge = ex_coords[0][0], ex_coords[-1][1]
            tid = f"{gid}.t1"
            gff3_lines.append(f"{cname}\tCISim\tgene\t{gs}\t{ge}\t.\t{strand}\t.\tID={gid};Name={gid}")
            gff3_lines.append(f"{cname}\tCISim\tmRNA\t{gs}\t{ge}\t.\t{strand}\t.\tID={tid};Parent={gid}")
            gtf_lines.append(f'{cname}\tCISim\tgene\t{gs}\t{ge}\t.\t{strand}\t.\tgene_id "{gid}";')
            gtf_lines.append(f'{cname}\tCISim\ttranscript\t{gs}\t{ge}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{tid}";')
            for ei, (es, ee) in enumerate(ex_coords, start=1):
                gff3_lines.append(f"{cname}\tCISim\texon\t{es}\t{ee}\t.\t{strand}\t.\tID={tid}.e{ei};Parent={tid}")
                gtf_lines.append(f'{cname}\tCISim\texon\t{es}\t{ee}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{tid}";')
            for ci, (cs, ce) in enumerate(cd_coords, start=1):
                gff3_lines.append(f"{cname}\tCISim\tCDS\t{cs}\t{ce}\t.\t{strand}\t0\tID={tid}.c{ci};Parent={tid}")
                gtf_lines.append(f'{cname}\tCISim\tCDS\t{cs}\t{ce}\t.\t{strand}\t0\tgene_id "{gid}"; transcript_id "{tid}";')

    ref_fa = work_dir / "ci_ref.fa"
    target_fa = work_dir / "ci_target.fa"
    gff3_path = work_dir / "ci_ref.gff3"
    gtf_path = work_dir / "ci_ref.gtf"

    with ref_fa.open("w", encoding="utf-8") as fh:
        for cname, buf in contigs:
            seq = buf.decode()
            fh.write(f">{cname}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    gff3_path.write_text("\n".join(gff3_lines) + "\n", encoding="utf-8")
    gtf_path.write_text("\n".join(gtf_lines) + "\n", encoding="utf-8")

    # Strain target: SNPs + indels, duplicated 14 kb gene block, split chrB, and deleted tail of chrB (unmapped gene!)
    chrA = contigs[0][1].decode()
    chrB = contigs[1][1].decode()
    strain_A = mutate(chrA, 0.008, 0.0005) + ("A" * 2000) + mutate(chrA[3_500:18_000], 0.003, 0.0001)
    # Delete final 25 kb of chrB so 1-2 genes remain genuinely unmapped
    strain_B1 = mutate(chrB[:100_000], 0.009, 0.0005)
    strain_B2 = mutate(chrB[100_000:-25_000], 0.009, 0.0005)
    with target_fa.open("w", encoding="utf-8") as fh:
        for tname, tseq in [("strain_A", strain_A), ("strain_B1", strain_B1), ("strain_B2", strain_B2)]:
            fh.write(f">{tname}\n")
            for i in range(0, len(tseq), 80):
                fh.write(tseq[i : i + 80] + "\n")
    return target_fa, ref_fa, gff3_path, gtf_path


def run_cli(cmd: list[str], env: dict[str, str] | None = None) -> None:
    res = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={res.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )


def main() -> int:
    parser = argparse.ArgumentParser(description="Gene-structure parity suite: DingoLift vs stock Liftoff 1.6.3")
    parser.add_argument("--dingolift-cli", required=True)
    parser.add_argument("--liftoff-cli", required=True)
    parser.add_argument("--target", type=Path, default=None)
    parser.add_argument("--reference", type=Path, default=None)
    parser.add_argument("--gff3", type=Path, default=None)
    parser.add_argument("--gtf", type=Path, default=None)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--skip-polish", action="store_true")
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="dingolift_parity_") as tmp:
        tdir = Path(tmp)
        in_dir = tdir / "inputs"
        in_dir.mkdir()

        if args.target and args.reference and args.gff3:
            target_fa = in_dir / args.target.name
            ref_fa = in_dir / args.reference.name
            gff3_path = in_dir / args.gff3.name
            shutil.copy2(args.target, target_fa)
            shutil.copy2(args.reference, ref_fa)
            shutil.copy2(args.gff3, gff3_path)
            gtf_path = None
            if args.gtf and args.gtf.exists():
                gtf_path = in_dir / args.gtf.name
                shutil.copy2(args.gtf, gtf_path)
        else:
            target_fa, ref_fa, gff3_path, gtf_path = generate_self_contained_fixture(in_dir)

        target_seqs = read_fasta_dict(target_fa)
        backend_label = "python-fallback" if os.environ.get("DINGOLIFT_FORCE_PYTHON") else "rust-default"
        reports = []

        # 1. Default mode
        s_def_dir, d_def_dir = tdir / "stock_default", tdir / "dingo_default"
        s_def_dir.mkdir(); d_def_dir.mkdir()
        run_cli([
            args.liftoff_cli, "-p", str(args.threads), "-g", str(gff3_path),
            "-o", str(s_def_dir / "out.gff3"), "-u", str(s_def_dir / "unm.txt"),
            "-dir", str(s_def_dir / "inter"), str(target_fa), str(ref_fa),
        ])
        run_cli([
            args.dingolift_cli, "-p", str(args.threads), "-g", str(gff3_path),
            "-o", str(d_def_dir / "out.gff3"), "-u", str(d_def_dir / "unm.txt"),
            "-dir", str(d_def_dir / "inter"), str(target_fa), str(ref_fa),
        ])
        reports.append(compare_structures(
            f"default ({backend_label})",
            s_def_dir / "out.gff3", d_def_dir / "out.gff3",
            s_def_dir / "unm.txt", d_def_dir / "unm.txt", target_seqs,
        ))

        # 2. -copies -sc 0.95 mode
        s_cop_dir, d_cop_dir = tdir / "stock_copies", tdir / "dingo_copies"
        s_cop_dir.mkdir(); d_cop_dir.mkdir()
        run_cli([
            args.liftoff_cli, "-p", str(args.threads), "-copies", "-sc", "0.95", "-g", str(gff3_path),
            "-o", str(s_cop_dir / "out.gff3"), "-u", str(s_cop_dir / "unm.txt"),
            "-dir", str(s_cop_dir / "inter"), str(target_fa), str(ref_fa),
        ])
        run_cli([
            args.dingolift_cli, "-p", str(args.threads), "-copies", "-sc", "0.95", "-g", str(gff3_path),
            "-o", str(d_cop_dir / "out.gff3"), "-u", str(d_cop_dir / "unm.txt"),
            "-dir", str(d_cop_dir / "inter"), str(target_fa), str(ref_fa),
        ])
        reports.append(compare_structures(
            f"copies ({backend_label})",
            s_cop_dir / "out.gff3", d_cop_dir / "out.gff3",
            s_cop_dir / "unm.txt", d_cop_dir / "unm.txt", target_seqs,
        ))

        # 3. -polish mode
        if not args.skip_polish:
            s_pol_dir, d_pol_dir = tdir / "stock_polish", tdir / "dingo_polish"
            s_pol_dir.mkdir(); d_pol_dir.mkdir()
            run_cli([
                args.liftoff_cli, "-p", str(args.threads), "-polish", "-g", str(gff3_path),
                "-o", str(s_pol_dir / "out.gff3"), "-u", str(s_pol_dir / "unm.txt"),
                "-dir", str(s_pol_dir / "inter"), str(target_fa), str(ref_fa),
            ])
            run_cli([
                args.dingolift_cli, "-p", str(args.threads), "-polish", "-g", str(gff3_path),
                "-o", str(d_pol_dir / "out.gff3"), "-u", str(d_pol_dir / "unm.txt"),
                "-dir", str(d_pol_dir / "inter"), str(target_fa), str(ref_fa),
            ])
            reports.append(compare_structures(
                f"polish ({backend_label})",
                s_pol_dir / "out.gff3_polished", d_pol_dir / "out.gff3_polished",
                s_pol_dir / "unm.txt", d_pol_dir / "unm.txt", target_seqs,
            ))

        # 4. --reuse-alignment (SAM) + --memory-budget 1G
        reuse_sam = d_def_dir / "inter" / "reference_all_to_target_all.sam"
        d_reuse_sam = tdir / "dingo_reuse_sam"
        d_reuse_sam.mkdir()
        run_cli([
            args.dingolift_cli, "-p", str(args.threads), "-g", str(gff3_path),
            "--reuse-alignment", str(reuse_sam), "--memory-budget", "1G",
            "-o", str(d_reuse_sam / "out.gff3"), "-u", str(d_reuse_sam / "unm.txt"),
            "-dir", str(d_reuse_sam / "inter"), str(target_fa), str(ref_fa),
        ])
        reports.append(compare_structures(
            f"reuse-sam+budget ({backend_label})",
            s_def_dir / "out.gff3", d_reuse_sam / "out.gff3",
            s_def_dir / "unm.txt", d_reuse_sam / "unm.txt", target_seqs,
        ))

        # 5. --reuse-alignment (PAF with --eqx -c)
        reuse_paf = tdir / "genes_to_target.paf"
        genes_fa = d_def_dir / "inter" / "reference_all_genes.fa"
        run_cli([
            "minimap2", "-c", "--end-bonus", "5", "--eqx", "-N", "50", "-p", "0.5",
            "-t", str(args.threads), "-o", str(reuse_paf), str(target_fa), str(genes_fa),
        ])
        d_reuse_paf = tdir / "dingo_reuse_paf"
        d_reuse_paf.mkdir()
        run_cli([
            args.dingolift_cli, "-p", str(args.threads), "-g", str(gff3_path),
            "--reuse-alignment", str(reuse_paf),
            "-o", str(d_reuse_paf / "out.gff3"), "-u", str(d_reuse_paf / "unm.txt"),
            "-dir", str(d_reuse_paf / "inter"), str(target_fa), str(ref_fa),
        ])
        reports.append(compare_structures(
            f"reuse-paf ({backend_label})",
            s_def_dir / "out.gff3", d_reuse_paf / "out.gff3",
            s_def_dir / "unm.txt", d_reuse_paf / "unm.txt", target_seqs,
        ))

        # 6. Explicit -db SQLite database built by stock Liftoff's gffutils
        stock_db = Path(str(gff3_path) + "_db")
        if stock_db.exists():
            d_db_dir = tdir / "dingo_sqlite_db"
            d_db_dir.mkdir()
            run_cli([
                args.dingolift_cli, "-p", str(args.threads), "-db", str(stock_db),
                "-o", str(d_db_dir / "out.gff3"), "-u", str(d_db_dir / "unm.txt"),
                "-dir", str(d_db_dir / "inter"), str(target_fa), str(ref_fa),
            ])
            reports.append(compare_structures(
                f"sqlite-db ({backend_label})",
                s_def_dir / "out.gff3", d_db_dir / "out.gff3",
                s_def_dir / "unm.txt", d_db_dir / "unm.txt", target_seqs,
            ))

        # 7. GTF parity if GTF file available
        if gtf_path is not None:
            s_gtf_dir, d_gtf_dir = tdir / "stock_gtf", tdir / "dingo_gtf"
            s_gtf_dir.mkdir(); d_gtf_dir.mkdir()
            run_cli([
                args.liftoff_cli, "-p", str(args.threads), "-g", str(gtf_path),
                "-o", str(s_gtf_dir / "out.gtf"), "-u", str(s_gtf_dir / "unm.txt"),
                "-dir", str(s_gtf_dir / "inter"), str(target_fa), str(ref_fa),
            ])
            run_cli([
                args.dingolift_cli, "-p", str(args.threads), "-g", str(gtf_path),
                "-o", str(d_gtf_dir / "out.gtf"), "-u", str(d_gtf_dir / "unm.txt"),
                "-dir", str(d_gtf_dir / "inter"), str(target_fa), str(ref_fa),
            ])
            reports.append(compare_structures(
                f"gtf ({backend_label})",
                s_gtf_dir / "out.gtf", d_gtf_dir / "out.gtf",
                s_gtf_dir / "unm.txt", d_gtf_dir / "unm.txt", target_seqs,
            ))

        for r in reports:
            print(
                f"PASS {r['mode']}: genes={r['genes']}, transcripts={r['transcripts']}, "
                f"exons={r['exons']}, introns={r['introns']}, cds={r['cds']}, unmapped={r['unmapped']}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
