"""Liftover pass orchestration (primary, unmapped, unplaced, and extra copies)."""

from __future__ import annotations

from dingolift import (
    align_features,
    extract_features,
    fix_overlapping_features,
    lift_features,
    liftoff_utils,
)


def lift_original_annotation(
    ref_chroms, target_chroms, lifted_features_list, args, unmapped_features, parents_to_lift
):
    liftover_type = "chrm_by_chrm"
    if target_chroms[0] == args.target and not args.exclude_partial:
        min_cov, min_seqid = 0.05, 0.05
    else:
        min_cov, min_seqid = args.a, args.s

    feature_hierarchy, feature_db, ref_parent_order = extract_features.extract_features_to_lift(
        ref_chroms, liftover_type, parents_to_lift, args
    )
    align_and_lift_features(
        ref_chroms,
        target_chroms,
        args,
        feature_hierarchy,
        liftover_type,
        unmapped_features,
        feature_db,
        lifted_features_list,
        ref_parent_order,
        min_cov,
        min_seqid,
        args.overlap,
    )
    return feature_db, feature_hierarchy, ref_parent_order


def align_and_lift_features(
    ref_chroms,
    target_chroms,
    args,
    feature_hierarchy,
    liftover_type,
    unmapped_features,
    feature_db,
    lifted_features_list,
    ref_parent_order,
    min_cov,
    min_seqid,
    max_overlap,
):
    aligned_segments = align_features.align_features_to_target(
        ref_chroms, target_chroms, args, feature_hierarchy, liftover_type, unmapped_features
    )
    print("lifting features")
    feature_locations = None
    lift_features.lift_all_features(
        aligned_segments,
        min_cov,
        feature_db,
        feature_hierarchy,
        unmapped_features,
        lifted_features_list,
        min_seqid,
        feature_locations,
        args,
        ref_parent_order,
    )
    fix_overlapping_features.fix_incorrectly_overlapping_features(
        lifted_features_list,
        lifted_features_list,
        aligned_segments,
        unmapped_features,
        min_cov,
        feature_hierarchy,
        feature_db,
        ref_parent_order,
        min_seqid,
        args,
        max_overlap,
    )


def map_unmapped_genes_agaisnt_all(
    unmapped_features,
    ref_chroms,
    target_chroms,
    lifted_features_list,
    feature_db,
    feature_hierarchy,
    ref_parent_order,
    args,
):
    liftoff_utils.clear_scores(lifted_features_list, feature_hierarchy.parents)
    unmapped_dict = {f.id: f for f in unmapped_features}
    min_cov, min_seqid = (args.a, args.s) if args.exclude_partial else (0.05, 0.05)
    liftover_type = "unmapped"
    extract_features.get_gene_sequences(unmapped_dict, ref_chroms, args, liftover_type)
    unmapped_out: list = []
    align_and_lift_features(
        ref_chroms,
        target_chroms,
        args,
        feature_hierarchy,
        liftover_type,
        unmapped_out,
        feature_db,
        lifted_features_list,
        ref_parent_order,
        min_cov,
        min_seqid,
        args.overlap,
    )
    return unmapped_out


def map_unplaced_genes(
    unmapped_features,
    ref_chroms,
    target_chroms,
    lifted_features_list,
    feature_db,
    feature_hierarchy,
    ref_parent_order,
    args,
):
    liftoff_utils.clear_scores(lifted_features_list, feature_hierarchy.parents)
    liftover_type = "unplaced"
    ref_chrom_set = set(ref_chroms)
    unplaced_dict = {
        fid: feat
        for fid, feat in feature_hierarchy.parents.items()
        if feat.seqid in ref_chrom_set
    }
    extract_features.get_gene_sequences(unplaced_dict, ref_chroms, args, liftover_type)
    min_cov, min_seqid = (args.a, args.s) if args.exclude_partial else (0.05, 0.05)
    align_and_lift_features(
        ref_chroms,
        target_chroms,
        args,
        feature_hierarchy,
        liftover_type,
        unmapped_features,
        feature_db,
        lifted_features_list,
        ref_parent_order,
        min_cov,
        min_seqid,
        args.overlap,
    )


def map_extra_copies(
    ref_chroms, target_chroms, lifted_features_list, feature_hierarchy, feature_db, ref_parent_order, args
):
    liftoff_utils.clear_scores(lifted_features_list, feature_hierarchy.parents)
    unmapped_features: list = []
    liftover_type = "copies"
    # Skip redundant FASTA extraction when pass-1 alignment or --reuse-alignment will be reused
    can_reuse = (
        getattr(args, "reuse_alignment", None) is not None
        or (float(args.flank) == 0.0 and ref_chroms == [args.reference] and target_chroms == [args.target])
    )
    if not can_reuse:
        extract_features.get_gene_sequences(feature_hierarchy.parents, ref_chroms, args, liftover_type)
    min_cov, min_seqid = 0, args.sc
    align_and_lift_features(
        ref_chroms,
        target_chroms,
        args,
        feature_hierarchy,
        liftover_type,
        unmapped_features,
        feature_db,
        lifted_features_list,
        ref_parent_order,
        min_cov,
        min_seqid,
        args.overlap,
    )
