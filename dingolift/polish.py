"""CDS/ORF verification and semi-global affine-gap exon polishing (Rust + pure-Python fallback)."""

from __future__ import annotations

from collections import defaultdict
from itertools import groupby
import os

from dingolift import _rust_core, fasta_io, liftoff_utils, use_rust

_COMPLEMENT_TABLE = str.maketrans(
    "ACGTacgtRYSWKMBVDHryswkmbvdh",
    "TGCAtgcaYRSWMKVBDHyrswmkvbdh",
)

_CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CTN": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GTN": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "TCN": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P", "CCN": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "ACN": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A", "GCN": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R", "CGN": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G", "GGN": "G",
}


def reverse_complement(seq: str) -> str:
    if use_rust():
        return _rust_core.reverse_complement_rs(seq)
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def translate_dna(seq: str) -> str:
    if use_rust():
        return _rust_core.translate_dna_rs(seq)
    s = seq.upper()
    n = (len(s) // 3) * 3
    return "".join(_CODON_TABLE.get(s[i : i + 3], "X") for i in range(0, n, 3))


def check_cds_all(feature_list, feature_hierarchy, ref_fasta_path: str, target_fasta_path: str) -> None:
    """Validate CDS reading frames and reference protein matches across all lifted features."""
    if not feature_list:
        return

    batch_inputs = []
    tx_lookup: dict[tuple[str, str], object] = {}
    gene_has_cds: set[str] = set()

    for gene_key, sub_features in feature_list.items():
        cds_features = [f for f in sub_features if f.featuretype == "CDS"]
        if not cds_features:
            continue
        gene_has_cds.add(gene_key)
        ref_children = feature_hierarchy.children[sub_features[0].id]

        # Group target CDS and ref CDS by Parent transcript ID
        target_groups: dict[str, list] = defaultdict(list)
        for cds in cds_features:
            target_groups[cds.attributes["Parent"][0]].append(cds)

        ref_groups: dict[str, list] = defaultdict(list)
        for rchild in ref_children:
            if rchild.featuretype == "CDS":
                ref_groups[rchild.attributes["Parent"][0]].append(rchild)

        feat_by_id = {f.id: f for f in sub_features}
        for tx_id, t_cds_list in target_groups.items():
            tx_feat = feat_by_id[tx_id]
            tx_lookup[(gene_key, tx_id)] = tx_feat
            r_cds_list = ref_groups.get(tx_id, [])
            t_intervals = [(c.seqid, int(c.start), int(c.end)) for c in t_cds_list]
            r_intervals = [(c.seqid, int(c.start), int(c.end)) for c in r_cds_list]
            t_strand = t_cds_list[0].strand
            r_strand = r_cds_list[0].strand if r_cds_list else "+"
            batch_inputs.append((gene_key, tx_id, t_strand, t_intervals, r_strand, r_intervals))

    if not batch_inputs:
        return

    if use_rust():
        results = _rust_core.check_cds_batch_rs(ref_fasta_path, target_fasta_path, batch_inputs)
    else:
        results = _check_cds_batch_py(ref_fasta_path, target_fasta_path, batch_inputs)

    good_counts: dict[str, int] = {gk: 0 for gk in gene_has_cds}
    for gene_key, tx_id, matches_ref_protein, valid_orf, status_attr in results:
        tx_feat = tx_lookup[(gene_key, tx_id)]
        tx_feat.attributes["matches_ref_protein"] = ["True" if matches_ref_protein else "False"]
        tx_feat.attributes["valid_ORF"] = ["True" if valid_orf else "False"]
        for stale in ("partial_ORF", "missing_start_codon", "missing_stop_codon", "inframe_stop_codon"):
            if stale in tx_feat.attributes:
                del tx_feat.attributes[stale]
        if status_attr is not None:
            tx_feat.attributes[status_attr] = ["True"]
        if valid_orf:
            good_counts[gene_key] += 1

    for gk, count in good_counts.items():
        feature_list[gk][0].attributes["valid_ORFs"] = [str(count)]


def _extract_cds_seq_py(fa: fasta_io.PyFasta, intervals: list[tuple[str, int, int]], strand: str) -> str:
    ordered = sorted(intervals, key=lambda x: x[1])
    seq = "".join(fa.fetch(chrm, max(0, s - 1), max(0, e)) for chrm, s, e in ordered)
    if strand == "-":
        seq = seq.translate(_COMPLEMENT_TABLE)[::-1]
    return seq.upper()


def _check_cds_batch_py(ref_fasta_path: str, target_fasta_path: str, inputs: list):
    ref_fa = fasta_io.PyFasta(ref_fasta_path)
    target_fa = fasta_io.PyFasta(target_fasta_path)
    out = []
    for gene_key, tx_id, t_strand, t_intervals, r_strand, r_intervals in inputs:
        t_seq = _extract_cds_seq_py(target_fa, t_intervals, t_strand)
        r_seq = _extract_cds_seq_py(ref_fa, r_intervals, r_strand)
        t_prot = translate_dna(t_seq)
        r_prot = translate_dna(r_seq)
        matches_ref_protein = t_prot == r_prot
        if len(t_prot) < 3:
            valid_orf, status_attr = False, "partial_ORF"
        elif t_prot[0] != "M":
            valid_orf, status_attr = False, "missing_start_codon"
        elif t_prot[-1] != "*":
            valid_orf, status_attr = False, "missing_stop_codon"
        elif "*" in t_prot[:-1]:
            valid_orf, status_attr = False, "inframe_stop_codon"
        else:
            valid_orf, status_attr = True, None
        out.append((gene_key, tx_id, matches_ref_protein, valid_orf, status_attr))
    return out


# ---------------------------------------------------------------------------
# Semi-global affine-gap exon polishing (-polish)
# ---------------------------------------------------------------------------


def polish_annotations(
    feature_list,
    ref_fa_path: str,
    target_fa_path: str,
    target_chrom_lengths: list[tuple[str, int]],
    args,
    feature_hierarchy,
    target_feature: str,
    py_ref_fa: fasta_io.PyFasta | None = None,
    py_target_fa: fasta_io.PyFasta | None = None,
) -> bool:
    target_sub_features = feature_list[target_feature]
    ref_sub_features = feature_hierarchy.children[target_sub_features[0].id]
    ref_gene = feature_hierarchy.parents[target_sub_features[0].id]

    transcript_list = [f for f in target_sub_features if "matches_ref_protein" in f.attributes]
    good_transcripts = [t for t in transcript_list if t.attributes.get("valid_ORF") == ["True"]]
    if len(transcript_list) == len(good_transcripts):
        return False

    sam_path = os.path.join(args.dir, "polish.sam")
    with open(sam_path, "w", encoding="utf-8") as output_sam:
        for chrom, clen in target_chrom_lengths:
            output_sam.write(f"@SQ\tSN:{chrom}\tLN:{clen}\n")
        target_gene = target_sub_features[0]
        polish_annotation(
            ref_gene,
            target_gene,
            ref_sub_features,
            target_sub_features,
            ref_fa_path,
            target_fa_path,
            dict(target_chrom_lengths),
            output_sam,
            py_ref_fa=py_ref_fa,
            py_target_fa=py_target_fa,
        )
    return True


def polish_annotation(
    ref_gene,
    target_gene,
    ref_children,
    target_children,
    ref_fa_path: str,
    target_fa_path: str,
    target_chrom_len_map: dict[str, int],
    output_sam,
    py_ref_fa: fasta_io.PyFasta | None = None,
    py_target_fa: fasta_io.PyFasta | None = None,
) -> None:
    ref_exons = [f for f in ref_children if f.featuretype == "exon"]
    target_exons = [f for f in target_children if f.featuretype == "exon"]
    ref_cds = [f for f in ref_children if f.featuretype == "CDS"]
    if not ref_exons:
        ref_exons = ref_cds
        target_exons = [f for f in target_children if f.featuretype == "CDS"]

    ref_cds_intervals = liftoff_utils.merge_children_intervals(ref_cds)
    saved_bounds = [(ex.start, ex.end) for ex in ref_exons]
    splice_sites = add_splice_sites(ref_exons, ref_gene)
    try:
        merged_ref_intervals = liftoff_utils.merge_children_intervals(ref_exons)
        exon_group_dict = find_overlapping_exon_groups(merged_ref_intervals, ref_exons)
        target_exon_by_id = {ex.id: ex for ex in target_exons}
        is_reverse = ref_gene.strand != target_gene.strand

        for i, ref_interval in enumerate(merged_ref_intervals):
            target_interval = get_target_interval(exon_group_dict[i], target_exons, target_exon_by_id, ref_interval)
            flank = max(0, (ref_interval[1] - ref_interval[0]) - (target_interval[1] - target_interval[0])) + 10
            if target_interval == [0, 0]:
                continue
            ref_seq = _fetch_lower(ref_fa_path, ref_gene.seqid, ref_interval[0], ref_interval[1], 0, None, py_ref_fa)
            cap_ref_seq = cds_and_splice_sites_to_upper(
                ref_interval, splice_sites, ref_cds_intervals, ref_seq, is_reverse
            )
            t_chrom_len = target_chrom_len_map[target_gene.seqid]
            target_seq = _fetch_lower(
                target_fa_path, target_gene.seqid, target_interval[0], target_interval[1], flank, t_chrom_len, py_target_fa
            )
            hard_clip_start = (
                ref_gene.end - ref_interval[1] if is_reverse else ref_interval[0] - ref_gene.start
            )
            if use_rust():
                cigar_string, target_start_offset = _rust_core.polish_align_exon_rs(
                    cap_ref_seq, target_seq, int(hard_clip_start), 3, 2, -4, 10, 1
                )
            else:
                cigar_string, target_start_offset = _polish_align_exon_py(
                    cap_ref_seq, target_seq, int(hard_clip_start), 3, 2, -4, 10, 1
                )
            if not cigar_string:
                continue
            bit_flag = 16 if is_reverse else 0
            target_start_with_flank = round(max(1, target_interval[0] - flank))
            pos_1based = target_start_with_flank + int(target_start_offset)
            output_sam.write(
                f"{target_gene.id}\t{bit_flag}\t{target_gene.seqid}\t{pos_1based}\t0\t"
                f"{cigar_string}\t*\t0\t0\t{cap_ref_seq.upper()}\t*\n"
            )
    finally:
        for ex, (orig_s, orig_e) in zip(ref_exons, saved_bounds):
            ex.start = orig_s
            ex.end = orig_e


def _fetch_lower(
    fa_path: str,
    chrom: str,
    start_1based: int,
    end_1based: int,
    flank: int,
    chrom_len: int | None,
    py_fa: fasta_io.PyFasta | None,
) -> str:
    flank_start = round(max(1, start_1based - flank))
    flank_end = round(min(end_1based + flank, chrom_len)) if chrom_len is not None else end_1based
    s0 = max(0, flank_start - 1)
    e0 = max(s0, flank_end)
    if use_rust():
        return _rust_core.fasta_fetch(fa_path, chrom, s0, e0).lower()
    fa = py_fa if py_fa is not None else fasta_io.PyFasta(fa_path)
    return fa.fetch(chrom, s0, e0).lower()


def add_splice_sites(exons, parent) -> list[tuple[int, int]]:
    splice_sites: list[tuple[int, int]] = []
    for exon in exons:
        if exon.start - 2 >= parent.start:
            exon.start -= 2
            splice_sites.append((exon.start, exon.start + 1))
        if exon.end + 2 <= parent.end:
            exon.end += 2
            splice_sites.append((exon.end - 1, exon.end))
    return splice_sites


def find_overlapping_exon_groups(merged_ref_intervals, ref_exons) -> dict[int, list[str]]:
    groups: dict[int, list[str]] = {}
    for i, interval in enumerate(merged_ref_intervals):
        groups[i] = [ex.id for ex in ref_exons if interval[0] <= ex.start <= interval[1]]
    return groups


def get_target_interval(exon_group, target_exons, target_exon_by_id, ref_interval) -> list[int]:
    target_group = [target_exon_by_id[eid] for eid in exon_group if eid in target_exon_by_id]
    if target_group:
        return [min(ex.start for ex in target_group), max(ex.end for ex in target_group)]
    if not target_exons:
        return [0, 0]
    span = ref_interval[1] - ref_interval[0]
    return [min(ex.start for ex in target_exons) - span, max(ex.end for ex in target_exons) + span]


def cds_and_splice_sites_to_upper(ref_interval, splice_sites, cds_intervals, ref_seq: str, is_reverse: bool) -> str:
    chars = list(ref_seq)
    r0, r1 = ref_interval
    for s, e in list(splice_sites) + list(cds_intervals):
        if s >= r0 and e <= r1:
            for idx in range(s - r0, e - r0 + 1):
                if 0 <= idx < len(chars):
                    chars[idx] = chars[idx].upper()
    out = "".join(chars)
    return reverse_complement(out) if is_reverse else out


def _polish_align_exon_py(
    ref_exon_seq: str,
    target_seq: str,
    hard_clip_start: int = 0,
    coding_match: int = 3,
    noncoding_match: int = 2,
    mismatch: int = -4,
    gap_open: int = 10,
    gap_extend: int = 1,
) -> tuple[str, int]:
    """Pure-Python Gotoh sg_dx semi-global aligner (fallback under DINGOLIFT_FORCE_PYTHON=1)."""
    q = ref_exon_seq
    r = target_seq
    m = len(q)
    n = len(r)
    if m == 0 or n == 0:
        return "", 0

    neg_inf = -(10**9)
    stride = n + 1
    tb = bytearray((m + 1) * stride)
    h_prev = [0] * stride
    f_prev = [neg_inf] * stride

    for i in range(1, m + 1):
        qi = q[i - 1]
        qi_low = qi.lower()
        qi_upper = qi.isupper()
        h_curr = [neg_inf] * stride
        f_curr = [neg_inf] * stride
        init_gap = -(gap_open + (i - 1) * gap_extend)
        h_curr[0] = init_gap
        f_curr[0] = init_gap
        row_off = i * stride
        tb[row_off] = 2 | (8 if i > 1 else 0)
        e_val = neg_inf

        for j in range(1, n + 1):
            f_open = h_prev[j] - gap_open
            f_ext = f_prev[j] - gap_extend
            if f_ext >= f_open:
                f_best, f_is_ext = f_ext, True
            else:
                f_best, f_is_ext = f_open, False
            f_curr[j] = f_best

            e_open = h_curr[j - 1] - gap_open
            e_ext = e_val - gap_extend
            if e_ext >= e_open:
                e_best, e_is_ext = e_ext, True
            else:
                e_best, e_is_ext = e_open, False
            e_val = e_best

            rj = r[j - 1]
            if qi_low == rj.lower():
                sub = coding_match if (qi_upper and rj.islower()) else noncoding_match
            else:
                sub = mismatch
            diag = h_prev[j - 1] + sub

            if diag >= e_best and diag >= f_best:
                h_best, h_src = diag, 0
            elif f_best >= e_best:
                h_best, h_src = f_best, 2
            else:
                h_best, h_src = e_best, 1
            h_curr[j] = h_best

            code = h_src
            if e_is_ext:
                code |= 4
            if f_is_ext:
                code |= 8
            tb[row_off + j] = code
        h_prev, f_prev = h_curr, f_curr

    best_j = 0
    best_score = neg_inf
    for j in range(n + 1):
        if h_prev[j] >= best_score:
            best_score = h_prev[j]
            best_j = j

    ops_rev: list[str] = []
    i, j, state = m, best_j, 0
    while i > 0:
        code = tb[i * stride + j]
        if state == 0:
            h_src = code & 3
            if h_src == 0:
                ops_rev.append("=" if q[i - 1].lower() == r[j - 1].lower() else "X")
                i -= 1
                j -= 1
            elif h_src == 1:
                state = 1
            else:
                state = 2
        elif state == 1:
            ops_rev.append("D")
            e_ext = (code & 4) != 0
            j -= 1
            if not e_ext:
                state = 0
        else:
            ops_rev.append("I")
            f_ext = (code & 8) != 0
            i -= 1
            if not f_ext:
                state = 0

    ops_rev.reverse()
    start_idx = 0
    while start_idx < len(ops_rev) and ops_rev[start_idx] == "D":
        start_idx += 1
    parts = [f"{sum(1 for _ in grp)}{op}" for op, grp in groupby(ops_rev[start_idx:])]
    cigar = "".join(parts)
    if hard_clip_start > 0:
        cigar = f"{hard_clip_start}H{cigar}"
    return cigar, j
