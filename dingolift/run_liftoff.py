"""CLI entrypoint and top-level pipeline for DingoLift (Liftoff 1.6.3 flavor)."""

from __future__ import annotations

import argparse

from dingolift import (
    __upstream_version__,
    __version__,
    align_features,
    budget,
    fasta_io,
    lift_features,
    liftover_types,
    polish,
    use_rust,
    write_new_gff,
)


def main(arglist=None):
    args = parse_args(arglist)
    run_all_liftoff_steps(args)


def run_all_liftoff_steps(args):
    if args.chroms is not None:
        ref_chroms, target_chroms = parse_chrm_files(args.chroms)
    else:
        ref_chroms = [args.reference]
        target_chroms = [args.target]

    parent_features_to_lift = get_parent_features_to_lift(args.f)
    lifted_feature_list = {}
    unmapped_features = []

    feature_db, feature_hierarchy, ref_parent_order = liftover_types.lift_original_annotation(
        ref_chroms,
        target_chroms,
        lifted_feature_list,
        args,
        unmapped_features,
        parent_features_to_lift,
    )

    unmapped_features = map_unmapped_features(
        unmapped_features,
        target_chroms,
        lifted_feature_list,
        feature_db,
        feature_hierarchy,
        ref_parent_order,
        args,
    )
    map_features_from_unplaced_seq(
        unmapped_features,
        lifted_feature_list,
        feature_db,
        feature_hierarchy,
        ref_parent_order,
        args,
    )
    write_unmapped_features_file(args.u, unmapped_features)
    map_extra_copies(args, lifted_feature_list, feature_hierarchy, feature_db, ref_parent_order)

    if args.cds and not args.polish:
        check_cds(lifted_feature_list, feature_hierarchy, args)
    if args.polish:
        print("polishing annotations")
        check_cds(lifted_feature_list, feature_hierarchy, args)
        write_new_gff.write_new_gff(lifted_feature_list, args, feature_db)
        find_and_polish_broken_cds(
            args,
            lifted_feature_list,
            feature_hierarchy,
            ref_chroms,
            target_chroms,
            unmapped_features,
            feature_db,
            ref_parent_order,
        )
        if args.o != "stdout":
            args.o += "_polished"
    write_new_gff.write_new_gff(lifted_feature_list, args, feature_db)


def parse_args(arglist):
    parser = argparse.ArgumentParser(
        prog="dingolift",
        description="DingoLift: Rust-accelerated Liftoff 1.6.3 flavor to lift gene annotations between assemblies",
    )
    parser.add_argument("target", help="target fasta genome to lift genes to")
    parser.add_argument("reference", help="reference fasta genome to lift genes from")

    refrgrp = parser.add_argument_group("Required input (annotation)")
    mxgrp = refrgrp.add_mutually_exclusive_group(required=True)
    mxgrp.add_argument("-g", metavar="GFF", help="annotation file to lift over in GFF3 or GTF format (plain or .gz)")
    mxgrp.add_argument(
        "-db",
        metavar="DB",
        help="path to existing gffutils SQLite feature database; if omitted, -g is loaded in memory",
    )

    outgrp = parser.add_argument_group("Output")
    outgrp.add_argument(
        "-o",
        default="stdout",
        metavar="FILE",
        help="write output to FILE in same format as input; default is stdout",
    )
    outgrp.add_argument(
        "-u",
        default="unmapped_features.txt",
        metavar="FILE",
        help='write unmapped features to FILE; default is "unmapped_features.txt"',
    )
    outgrp.add_argument(
        "-exclude_partial",
        action="store_true",
        help="write partial mappings below -s and -a threshold to unmapped_features.txt",
    )
    outgrp.add_argument(
        "-dir",
        default="intermediate_files",
        metavar="DIR",
        help='directory to save intermediate fasta and alignment files; default is "intermediate_files"',
    )

    aligngrp = parser.add_argument_group("Alignments")
    aligngrp.add_argument(
        "-mm2_options",
        metavar="=STR",
        type=str,
        default="-a --end-bonus 5 --eqx -N 50 -p 0.5",
        help='space delimited minimap2 parameters; default="-a --end-bonus 5 --eqx -N 50 -p 0.5"',
    )
    aligngrp.add_argument(
        "-a",
        default=0.5,
        metavar="A",
        type=float,
        help="designate a feature mapped only if it aligns with coverage >= A; default A=0.5",
    )
    aligngrp.add_argument(
        "-s",
        default=0.5,
        metavar="S",
        type=float,
        help="designate a feature mapped only if its child features align with sequence identity >= S; default S=0.5",
    )
    aligngrp.add_argument(
        "-d",
        metavar="D",
        default=2.0,
        type=float,
        help="distance scaling factor for alignment graph edges; default D=2.0",
    )
    aligngrp.add_argument(
        "-flank",
        default=0.0,
        metavar="F",
        type=float,
        help="amount of flanking sequence to align as a fraction [0.0-1.0] of gene length; default F=0.0",
    )
    aligngrp.add_argument(
        "--reuse-alignment",
        dest="reuse_alignment",
        metavar="SAM_OR_PAF",
        default=None,
        help="reuse an existing SAM or PAF alignment file instead of re-running minimap2",
    )
    aligngrp.add_argument(
        "--memory-budget",
        dest="memory_budget",
        metavar="SIZE",
        default=None,
        help="advisory memory budget (e.g. 512M, 2G, 4GiB) tuning minimap2 -I/-K and worker concurrency",
    )

    parser.add_argument(
        "-V",
        "--version",
        help="show program version",
        action="version",
        version=f"dingolift {__version__} (Liftoff {__upstream_version__})",
    )
    parser.add_argument(
        "-p",
        default=1,
        type=int,
        metavar="P",
        help="use P parallel threads/workers to accelerate alignment; default p=1",
    )
    parser.add_argument("-m", help="aligner path (default: auto-detect whippetmap or minimap2)", metavar="PATH")
    parser.add_argument("-f", metavar="TYPES", help="list of feature types to lift over")
    parser.add_argument(
        "-infer_genes",
        action="store_true",
        help="use if annotation file only includes transcripts and exon/CDS features",
    )
    parser.add_argument(
        "-infer_transcripts",
        action="store_true",
        required=False,
        help="use if annotation file only includes exon/CDS features without transcripts/mRNA",
    )
    parser.add_argument(
        "-chroms",
        metavar="TXT",
        help="comma-separated file with corresponding reference,target chromosomes",
    )
    parser.add_argument(
        "-unplaced",
        metavar="TXT",
        help="text file with name(s) of unplaced sequences to map after -chroms",
    )
    parser.add_argument("-copies", action="store_true", help="look for extra gene copies in the target genome")
    parser.add_argument(
        "-sc",
        default=1.0,
        metavar="SC",
        type=float,
        help="with -copies, minimum sequence identity in exons/CDS to call a copy; default is 1.0",
    )
    parser.add_argument(
        "-overlap",
        default=0.1,
        metavar="O",
        type=float,
        help="maximum fraction [0.0-1.0] of overlap allowed between 2 features; default O=0.1",
    )
    parser.add_argument(
        "-mismatch",
        default=2,
        metavar="M",
        type=int,
        help="mismatch penalty in exons when finding best mapping; default M=2",
    )
    parser.add_argument(
        "-gap_open",
        default=2,
        metavar="GO",
        type=int,
        help="gap open penalty in exons when finding best mapping; default GO=2",
    )
    parser.add_argument(
        "-gap_extend",
        default=1,
        metavar="GE",
        type=int,
        help="gap extend penalty in exons when finding best mapping; default GE=1",
    )
    parser.add_argument("-subcommand", required=False, help=argparse.SUPPRESS)
    parser.add_argument("-polish", required=False, action="store_true", default=False)
    parser.add_argument(
        "-cds",
        required=False,
        action="store_true",
        default=True,
        help="annotate status of each CDS (partial, missing start, missing stop, inframe stop codon)",
    )

    parser._positionals.title = "Required input (sequences)"
    parser._optionals.title = "Miscellaneous settings"
    parser._action_groups = [parser._positionals, refrgrp, outgrp, aligngrp, parser._optionals]
    args = parser.parse_args(arglist)

    if "-a" not in args.mm2_options:
        args.mm2_options += " -a"
    if "--eqx" not in args.mm2_options:
        args.mm2_options += " --eqx"
    if "-N" not in args.mm2_options:
        args.mm2_options += " -N 50"
    if "-p" not in args.mm2_options:
        args.mm2_options += " -p 0.5"
    if "--end-bonus" not in args.mm2_options:
        args.mm2_options += " --end-bonus 5"

    if float(args.s) > float(args.sc):
        parser.error("-sc must be greater than or equal to -s")
    if args.chroms is None and args.unplaced is not None:
        parser.error("-unplaced must be used with -chroms")
    if args.memory_budget is not None:
        try:
            budget.parse_memory_budget(args.memory_budget)
        except ValueError as exc:
            parser.error(str(exc))
    return args


def parse_chrm_files(chroms_file: str) -> tuple[list[str], list[str]]:
    ref_chroms: list[str] = []
    target_chroms: list[str] = []
    with open(chroms_file, "r", encoding="utf-8") as fh:
        for line in fh:
            stripped = line.rstrip()
            if not stripped:
                continue
            parts = stripped.split(",")
            ref_chroms.append(parts[0])
            if len(parts) > 1:
                target_chroms.append(parts[1])
    return ref_chroms, target_chroms


def get_parent_features_to_lift(feature_types_file: str | None) -> list[str]:
    feature_types = ["gene"]
    if feature_types_file is not None:
        with open(feature_types_file, "r", encoding="utf-8") as fh:
            for line in fh:
                ft = line.rstrip()
                if ft:
                    feature_types.append(ft)
    return feature_types


def map_unmapped_features(
    unmapped_features,
    target_chroms,
    lifted_feature_list,
    feature_db,
    feature_hierarchy,
    ref_parent_order,
    args,
):
    if unmapped_features and target_chroms[0] != args.target:
        print("mapping unaligned features to whole genome")
        return liftover_types.map_unmapped_genes_agaisnt_all(
            unmapped_features,
            [args.reference],
            [args.target],
            lifted_feature_list,
            feature_db,
            feature_hierarchy,
            ref_parent_order,
            args,
        )
    return unmapped_features


def map_features_from_unplaced_seq(
    unmapped_features, lifted_feature_list, feature_db, feature_hierarchy, ref_parent_order, args
):
    if args.unplaced is not None and args.chroms is not None:
        print("mapping unplaced genes")
        ref_chroms, _ = parse_chrm_files(args.unplaced)
        liftover_types.map_unplaced_genes(
            unmapped_features,
            ref_chroms,
            [args.target],
            lifted_feature_list,
            feature_db,
            feature_hierarchy,
            ref_parent_order,
            args,
        )


def write_unmapped_features_file(out_arg: str, unmapped_features) -> None:
    with open(out_arg, "w", encoding="utf-8") as fh:
        for gene in unmapped_features:
            fh.write(gene.id + "\n")


def map_extra_copies(args, lifted_feature_list, feature_hierarchy, feature_db, ref_parent_order):
    if args.copies:
        print("mapping gene copies")
        liftover_types.map_extra_copies(
            [args.reference],
            [args.target],
            lifted_feature_list,
            feature_hierarchy,
            feature_db,
            ref_parent_order,
            args,
        )


def find_and_polish_broken_cds(
    args,
    lifted_feature_list,
    feature_hierarchy,
    ref_chroms,
    target_chroms,
    unmapped_features,
    feature_db,
    ref_parent_order,
):
    args.subcommand = "polish"
    polish_lifted_features = {}
    target_chrom_lengths = fasta_io.get_fasta_chrom_lengths(args.target)
    py_ref_fa = None if use_rust() else fasta_io.PyFasta(args.reference)
    py_target_fa = None if use_rust() else fasta_io.PyFasta(args.target)
    orig_d = args.d
    try:
        for target_feature in lifted_feature_list:
            if polish.polish_annotations(
                lifted_feature_list,
                args.reference,
                args.target,
                target_chrom_lengths,
                args,
                feature_hierarchy,
                target_feature,
                py_ref_fa=py_ref_fa,
                py_target_fa=py_target_fa,
            ):
                aligned_segments = align_features.align_features_to_target(
                    ref_chroms, target_chroms, args, feature_hierarchy, "chrm_by_chrm", unmapped_features
                )
                if not aligned_segments:
                    continue
                aligned_segments_new = {target_feature: list(aligned_segments.values())[0]}
                for seg in aligned_segments_new[target_feature]:
                    seg.query_name = target_feature
                args.d = 100000000
                lift_features.lift_all_features(
                    aligned_segments_new,
                    args.a,
                    feature_db,
                    feature_hierarchy,
                    unmapped_features,
                    polish_lifted_features,
                    args.s,
                    None,
                    args,
                    ref_parent_order,
                )
    finally:
        args.d = orig_d
        args.subcommand = None

    check_cds(polish_lifted_features, feature_hierarchy, args)
    for feature, polished_list in polish_lifted_features.items():
        original_feature = lifted_feature_list[feature][0]
        polished_feature = polished_list[0]
        replace = False
        if "valid_ORFs" not in polished_feature.attributes or int(
            polished_feature.attributes["valid_ORFs"][0]
        ) > int(original_feature.attributes["valid_ORFs"][0]):
            replace = True
        elif polished_feature.attributes["valid_ORFs"][0] == original_feature.attributes["valid_ORFs"][0]:
            if polished_feature.attributes["sequence_ID"][0] > original_feature.attributes["sequence_ID"][0]:
                replace = True
            elif polished_feature.attributes["coverage"][0] > original_feature.attributes["coverage"][0]:
                replace = True
        if replace:
            lifted_feature_list[feature] = polished_list


def check_cds(feature_list, feature_hierarchy, args):
    polish.check_cds_all(feature_list, feature_hierarchy, args.reference, args.target)


if __name__ == "__main__":
    main()
