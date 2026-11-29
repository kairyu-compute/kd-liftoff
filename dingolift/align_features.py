"""Aligner orchestration (minimap2 / whippetmap / --reuse-alignment) and SAM/PAF CIGAR parsing."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import os
import subprocess

from dingolift import _rust_core, budget, fasta_io, liftoff_utils, use_rust
from dingolift.feature_models import AlignedSeg


def align_features_to_target(ref_chroms, target_chroms, args, feature_hierarchy, liftover_type, unmapped_features):
    if getattr(args, "subcommand", None) == "polish":
        sam_files = [os.path.join(args.dir, "polish.sam")]
        return parse_all_sam_files(feature_hierarchy, unmapped_features, liftover_type, sam_files)

    # Support --reuse-alignment <sam/paf> on whole-genome primary and copies passes
    reuse_aln = getattr(args, "reuse_alignment", None)
    if reuse_aln and liftover_type in ("chrm_by_chrm", "copies") and target_chroms == [args.target]:
        if not os.path.exists(reuse_aln):
            raise FileNotFoundError(f"--reuse-alignment file not found: {reuse_aln}")
        print(f"reusing alignment {reuse_aln}")
        return parse_all_sam_files(feature_hierarchy, unmapped_features, liftover_type, [reuse_aln])

    # In -copies mode when flank == 0 and pass 1 aligned reference_all -> target_all, reuse pass-1 SAM!
    if (
        liftover_type == "copies"
        and float(args.flank) == 0.0
        and target_chroms == [args.target]
        and ref_chroms == [args.reference]
    ):
        pass1_sam = os.path.join(args.dir, "reference_all_to_target_all.sam")
        if os.path.exists(pass1_sam) and os.path.getsize(pass1_sam) > 0:
            print("reusing primary alignment for extra gene copies")
            return parse_all_sam_files(feature_hierarchy, unmapped_features, liftover_type, [pass1_sam])

    split_target_sequence(target_chroms, args.target, args.dir)
    genome_size = fasta_io.get_fasta_total_length(args.target)
    mm2_tokens, threads_per_alignment, max_workers = budget.apply_advisory_budget(
        getattr(args, "memory_budget", None),
        int(args.p),
        args.mm2_options,
        num_chrom_jobs=len(target_chroms),
    )

    # Decide whether building an intermediate .mmi index pays off.
    # For single-pass whole-genome alignment, running minimap2 directly on target_file
    # avoids disk write + index reload while producing identical alignments.
    needs_multi_pass = bool(
        args.chroms is not None
        or args.unplaced is not None
        or (args.copies and float(args.flank) > 0.0)
    )

    print("aligning features")
    if len(target_chroms) == 1:
        sam_files = [
            align_single_chroms(
                ref_chroms,
                target_chroms,
                threads_per_alignment,
                mm2_tokens,
                args,
                genome_size,
                liftover_type,
                needs_multi_pass,
                0,
            )
        ]
    else:
        sam_files = []
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            futures = [
                pool.submit(
                    align_single_chroms,
                    ref_chroms,
                    target_chroms,
                    threads_per_alignment,
                    mm2_tokens,
                    args,
                    genome_size,
                    liftover_type,
                    needs_multi_pass,
                    idx,
                )
                for idx in range(len(target_chroms))
            ]
            for fut in futures:
                sam_files.append(fut.result())

    return parse_all_sam_files(feature_hierarchy, unmapped_features, liftover_type, sam_files)


def split_target_sequence(target_chroms, target_fasta_name: str, inter_files: str) -> None:
    for chrm in target_chroms:
        if chrm != target_fasta_name:
            out_path = os.path.join(inter_files, f"{chrm}.fa")
            if not os.path.exists(out_path):
                fasta_io.write_single_chrom_fasta(target_fasta_name, chrm, out_path)


def align_single_chroms(
    ref_chroms,
    target_chroms,
    threads: int,
    mm2_tokens: list[str],
    args,
    genome_size: int,
    liftover_type: str,
    needs_multi_pass: bool,
    index: int,
) -> str:
    max_single_index_size = 4_000_000_000
    features_file, features_name = get_features_file(ref_chroms, args, liftover_type, index)
    target_file, output_file = get_target_file_and_output_file(
        liftover_type, target_chroms, index, features_name, args
    )
    threads_arg = str(max(1, threads))
    aligner_path = budget.detect_aligner(args.m)
    target_prefix = get_target_prefix_name(target_chroms, index, args, liftover_type)

    if genome_size > max_single_index_size:
        split_prefix = os.path.join(args.dir, f"{features_name}_to_{target_prefix}_split")
        command = (
            [aligner_path, "-o", output_file, target_file, features_file]
            + mm2_tokens
            + ["--split-prefix", split_prefix, "-t", threads_arg]
        )
        subprocess.run(command, check=True)
    else:
        existing_mmi = target_file + ".mmi"
        local_mmi = os.path.join(args.dir, os.path.basename(target_file) + ".mmi")
        if os.path.exists(existing_mmi):
            index_target = existing_mmi
        elif os.path.exists(local_mmi):
            index_target = local_mmi
        elif needs_multi_pass:
            subprocess.run(
                [aligner_path, "-d", local_mmi, target_file] + mm2_tokens + ["-t", threads_arg],
                check=True,
            )
            index_target = local_mmi
        else:
            index_target = target_file

        command = (
            [aligner_path, "-o", output_file, index_target, features_file]
            + mm2_tokens
            + ["-t", threads_arg]
        )
        subprocess.run(command, check=True)
    return output_file


def get_features_file(ref_chroms, args, liftover_type: str, index: int) -> tuple[str, str]:
    if ref_chroms[index] == args.reference and liftover_type in ("chrm_by_chrm", "copies"):
        features_name = "reference_all"
    elif liftover_type == "unmapped":
        features_name = "unmapped_to_expected_chrom"
    elif liftover_type == "unplaced":
        features_name = "unplaced"
    else:
        features_name = ref_chroms[index]
    return os.path.join(args.dir, f"{features_name}_genes.fa"), features_name


def get_target_file_and_output_file(
    liftover_type: str, target_chroms, index: int, features_name: str, args
) -> tuple[str, str]:
    if liftover_type != "chrm_by_chrm" or target_chroms[0] == args.target:
        target_file = args.target
        out_file_target = "target_all"
    else:
        target_file = os.path.join(args.dir, f"{target_chroms[index]}.fa")
        out_file_target = target_chroms[index]
    output_file = os.path.join(args.dir, f"{features_name}_to_{out_file_target}.sam")
    return target_file, output_file


def get_target_prefix_name(target_chroms, index: int, args, liftover_type: str) -> str:
    if liftover_type != "chrm_by_chrm" or target_chroms[0] == args.target:
        return "target_all"
    return target_chroms[index]


def parse_all_sam_files(feature_hierarchy, unmapped_features, liftover_type: str, sam_files: list[str]):
    if use_rust():
        parent_bounds = [
            (pid, int(p.start), int(p.end)) for pid, p in feature_hierarchy.parents.items()
        ]
        merged_children = [
            (pid, liftoff_utils.merge_children_intervals(kids))
            for pid, kids in feature_hierarchy.children.items()
        ]
        raw_blocks, unmapped_ids = _rust_core.parse_alignment_files_rs(
            [str(p) for p in sam_files],
            parent_bounds,
            merged_children,
            liftover_type,
        )
        for uid in unmapped_ids:
            if uid in feature_hierarchy.parents:
                unmapped_features.append(feature_hierarchy.parents[uid])
        aligned_segments_dict: dict[str, list[AlignedSeg]] = {}
        for qname, blocks in raw_blocks:
            aligned_segments_dict[qname] = [
                AlignedSeg(aln_id, qn, rn, qbs, qbe, rbs, rbe, is_rev, mm)
                for (aln_id, qn, rn, qbs, qbe, rbs, rbe, is_rev, mm) in blocks
            ]
        return aligned_segments_dict

    return _parse_all_sam_files_py(feature_hierarchy, unmapped_features, liftover_type, sam_files)


# ---------------------------------------------------------------------------
# Pure-Python SAM/PAF CIGAR fallback (used under DINGOLIFT_FORCE_PYTHON=1)
# ---------------------------------------------------------------------------

def _parse_cigar_py(cigar_str: str) -> list[tuple[str, int]]:
    ops: list[tuple[str, int]] = []
    num = 0
    for ch in cigar_str:
        if "0" <= ch <= "9":
            num = num * 10 + (ord(ch) - 48)
        else:
            ops.append((ch, num))
            num = 0
    return ops


def _is_paf_fields(fields: list[str]) -> bool:
    if len(fields) < 12 or fields[4] not in ("+", "-"):
        return False
    try:
        int(fields[1])
        int(fields[2])
        int(fields[3])
        int(fields[7])
        return True
    except ValueError:
        return False


def _block_overlaps_children_py(
    q_start: int,
    q_end: int,
    is_reverse: bool,
    parent,
    merged_children: list[tuple[int, int]],
) -> bool:
    for c0, c1 in merged_children:
        r0 = liftoff_utils.get_relative_child_coord(parent, c0, is_reverse)
        r1 = liftoff_utils.get_relative_child_coord(parent, c1, is_reverse)
        cs, ce = (r0, r1) if r0 <= r1 else (r1, r0)
        if liftoff_utils.count_overlap(cs, ce, q_start, q_end) > 0:
            return True
    return False


def _extract_blocks_py(
    ops: list[tuple[str, int]],
    aln_id: int,
    edited_qname: str,
    ref_name: str,
    ref_start: int,
    query_start: int,
    query_end: int,
    is_reverse: bool,
    parent,
    merged_children: list[tuple[int, int]],
    search_type: str,
) -> list[AlignedSeg]:
    if search_type == "copies" and (parent.end - parent.start + 1) != (query_end - query_start):
        return []
    ref_block_start = ref_start
    ref_block_pos = ref_start
    q_block_start = query_start
    q_block_pos = query_start
    mismatches: list[int] = []
    new_blocks: list[AlignedSeg] = []

    for op, length in ops:
        if op in ("=", "M", "X"):
            if op == "X":
                mismatches.extend(range(q_block_pos, q_block_pos + length))
            q_block_pos += length
            ref_block_pos += length
            if q_block_pos == query_end:
                if _block_overlaps_children_py(
                    q_block_start, q_block_pos - 1, is_reverse, parent, merged_children
                ):
                    new_blocks.append(
                        AlignedSeg(
                            aln_id,
                            edited_qname,
                            ref_name,
                            q_block_start,
                            q_block_pos - 1,
                            ref_block_start,
                            ref_block_pos - 1,
                            is_reverse,
                            mismatches,
                        )
                    )
                break
        elif op in ("I", "D", "N"):
            if _block_overlaps_children_py(
                q_block_start, q_block_pos - 1, is_reverse, parent, merged_children
            ):
                new_blocks.append(
                    AlignedSeg(
                        aln_id,
                        edited_qname,
                        ref_name,
                        q_block_start,
                        q_block_pos - 1,
                        ref_block_start,
                        ref_block_pos - 1,
                        is_reverse,
                        mismatches,
                    )
                )
            mismatches = []
            if op == "I":
                q_block_pos += length
            else:
                ref_block_pos += length
            q_block_start = q_block_pos
            ref_block_start = ref_block_pos
    return new_blocks


def _parse_all_sam_files_py(feature_hierarchy, unmapped_features, liftover_type: str, sam_files: list[str]):
    aligned_segments_dict: dict[str, list[AlignedSeg]] = {}
    merged_cache = {
        pid: liftoff_utils.merge_children_intervals(kids)
        for pid, kids in feature_hierarchy.children.items()
    }
    saw_paf = False
    seen_paf_queries: set[str] = set()
    for fpath in sam_files:
        file_blocks: dict[str, list[AlignedSeg]] = {}
        name_dict: dict[str, int] = {}
        aln_id = 0
        with open(fpath, "r", encoding="utf-8") as fh:
            for raw_line in fh:
                line = raw_line.rstrip("\r\n")
                if not line or line.startswith("@"):
                    continue
                fields = line.split("\t")
                if len(fields) < 6:
                    continue
                if _is_paf_fields(fields):
                    saw_paf = True
                    raw_qname = fields[0]
                    seen_paf_queries.add(raw_qname)
                    if raw_qname not in feature_hierarchy.parents:
                        continue
                    qlen = int(fields[1])
                    paf_qs = int(fields[2])
                    paf_qe = int(fields[3])
                    is_reverse = fields[4] == "-"
                    ref_name = fields[5]
                    ref_start = int(fields[7])
                    cigar_str = None
                    for tag in fields[12:]:
                        if tag.startswith("cg:Z:"):
                            cigar_str = tag[5:]
                            break
                    if cigar_str is None:
                        continue
                    if liftover_type != "copies":
                        edited_qname = f"{raw_qname}_0"
                    else:
                        name_dict[raw_qname] = name_dict.get(raw_qname, 0) + 1
                        edited_qname = f"{raw_qname}_{name_dict[raw_qname]}"
                    aln_id += 1
                    q_start, q_end = (qlen - paf_qe, qlen - paf_qs) if is_reverse else (paf_qs, paf_qe)
                    ops = _parse_cigar_py(cigar_str)
                    blocks = _extract_blocks_py(
                        ops, aln_id, edited_qname, ref_name, ref_start,
                        q_start, q_end, is_reverse,
                        feature_hierarchy.parents[raw_qname],
                        merged_cache.get(raw_qname, []),
                        liftover_type,
                    )
                    file_blocks.setdefault(edited_qname, []).extend(blocks)
                else:
                    raw_qname = fields[0]
                    flag = int(fields[1])
                    if (flag & 4) != 0 or fields[5] == "*":
                        if raw_qname in feature_hierarchy.parents:
                            unmapped_features.append(feature_hierarchy.parents[raw_qname])
                        continue
                    if raw_qname not in feature_hierarchy.parents:
                        continue
                    ref_name = fields[2]
                    ref_start = int(fields[3]) - 1
                    is_reverse = (flag & 16) != 0
                    if liftover_type != "copies":
                        edited_qname = f"{raw_qname}_0"
                    else:
                        name_dict[raw_qname] = name_dict.get(raw_qname, 0) + 1
                        edited_qname = f"{raw_qname}_{name_dict[raw_qname]}"
                    aln_id += 1
                    ops = _parse_cigar_py(fields[5])
                    if not ops:
                        continue
                    q_aln_start = 0
                    for op, length in ops:
                        if op == "H":
                            continue
                        if op == "S":
                            q_aln_start = length
                        break
                    aligned_qlen = sum(length for op, length in ops if op in ("=", "M", "X", "I"))
                    q_start = q_aln_start
                    q_end = q_aln_start + aligned_qlen
                    if ops[0][0] == "H":
                        q_start += ops[0][1]
                        q_end += ops[0][1]
                    blocks = _extract_blocks_py(
                        ops, aln_id, edited_qname, ref_name, ref_start,
                        q_start, q_end, is_reverse,
                        feature_hierarchy.parents[raw_qname],
                        merged_cache.get(raw_qname, []),
                        liftover_type,
                    )
                    file_blocks.setdefault(edited_qname, []).extend(blocks)

        for key in list(file_blocks.keys()):
            if not file_blocks[key]:
                orig = liftoff_utils.convert_id_to_original(key)
                if orig in feature_hierarchy.parents:
                    unmapped_features.append(feature_hierarchy.parents[orig])
                del file_blocks[key]
        aligned_segments_dict.update(file_blocks)
    if saw_paf and liftover_type not in ("copies", "polish"):
        already_unm = {f.id for f in unmapped_features}
        for pid in sorted(feature_hierarchy.parents.keys()):
            if pid not in seen_paf_queries and pid not in already_unm:
                unmapped_features.append(feature_hierarchy.parents[pid])
    return aligned_segments_dict
