"""Resolution of incorrectly overlapping homologous lifted features."""

from __future__ import annotations

from dingolift import lift_features, liftoff_utils


def fix_incorrectly_overlapping_features(
    all_lifted_features,
    features_to_check,
    all_aligned_segs,
    unmapped_features,
    threshold,
    feature_hierarchy,
    feature_db,
    ref_parent_order,
    seq_id_threshold,
    args,
    max_overlap,
):
    features_to_remap, feature_locations = check_homologues(
        all_lifted_features,
        features_to_check,
        feature_hierarchy.parents,
        ref_parent_order,
        max_overlap,
    )
    resolve_overlapping_homologues(
        all_aligned_segs,
        all_lifted_features,
        features_to_remap,
        unmapped_features,
        threshold,
        feature_hierarchy,
        feature_db,
        ref_parent_order,
        seq_id_threshold,
        feature_locations,
        args,
        max_overlap,
    )


def check_homologues(all_lifted_features, lifted_features_to_check, parent_dict, ref_parent_order, max_overlap):
    all_feature_list = liftoff_utils.get_parent_list(all_lifted_features)
    features_to_check_list = liftoff_utils.get_parent_list(lifted_features_to_check)
    target_parent_order = liftoff_utils.find_parent_order(all_feature_list)
    remap_features: set[str] = set()
    feature_locations = liftoff_utils.IntervalIndex(all_feature_list)

    for feature in features_to_check_list:
        copy_id = feature.attributes["copy_num_ID"][0]
        overlaps = liftoff_utils.find_overlaps(
            feature.start - 1,
            feature.end - 1,
            feature.seqid,
            feature.strand,
            copy_id,
            feature_locations,
            parent_dict,
            all_lifted_features,
            max_overlap,
        )
        for overlap in overlaps:
            if overlap[2][0] != copy_id:
                feature_to_compare = overlap[2][1]
                compare_overlapping_feature(
                    feature_to_compare, feature, remap_features, ref_parent_order, target_parent_order
                )
    return remap_features, feature_locations


def compare_overlapping_feature(
    overlapping_feature, feature, remap_features, ref_parent_order, target_parent_order
):
    feature_to_remap = find_feature_to_remap(
        feature, overlapping_feature, ref_parent_order, target_parent_order, remap_features
    )
    remap_features.add(feature_to_remap.attributes["copy_num_ID"][0])


def find_feature_to_remap(feature, overlap_feature, ref_parent_order, target_parent_order, remap_features):
    feature_is_copy = is_copy(feature)
    overlap_feature_is_copy = is_copy(overlap_feature)
    if feature_is_copy and not overlap_feature_is_copy:
        return feature
    if overlap_feature_is_copy and not feature_is_copy:
        return overlap_feature
    if already_in_list(feature, remap_features):
        return feature
    if already_in_list(overlap_feature, remap_features):
        return overlap_feature
    if has_greater_seq_id(feature, overlap_feature):
        return overlap_feature
    if has_greater_seq_id(overlap_feature, feature):
        return feature
    farthest_neighbor_distance = find_out_of_order_feature(
        feature_is_copy,
        ref_parent_order,
        target_parent_order,
        feature,
        overlap_feature_is_copy,
        overlap_feature,
    )
    if farthest_neighbor_distance is not None:
        return farthest_neighbor_distance
    if is_shorter(feature, overlap_feature):
        return feature
    if is_shorter(overlap_feature, feature):
        return overlap_feature
    return overlap_feature


def is_copy(feature) -> bool:
    return feature.attributes["copy_num_ID"][0][-2:] != "_0"


def already_in_list(feature, remap_features: set[str]) -> bool:
    return feature.attributes["copy_num_ID"][0] in remap_features


def has_greater_seq_id(feature1, feature2) -> bool:
    return feature1.score < feature2.score


def find_out_of_order_feature(
    feature_is_copy, ref_parent_order, target_parent_order, feature, overlap_feature_is_copy, overlap_feature
):
    neighbor_distance_feature = (
        check_order(ref_parent_order, target_parent_order, feature, overlap_feature)
        if not feature_is_copy
        else None
    )
    neighbor_distance_overlap_feature = (
        check_order(ref_parent_order, target_parent_order, overlap_feature, feature)
        if not overlap_feature_is_copy
        else None
    )
    if neighbor_distance_feature is not None and neighbor_distance_overlap_feature is not None:
        if neighbor_distance_feature < neighbor_distance_overlap_feature:
            return overlap_feature
        return feature
    return None


def check_order(ref_parent_order, target_parent_order, feature, overlap_feature):
    ref_neighbor_upstream = liftoff_utils.find_nonoverlapping_upstream_neighbor(ref_parent_order, feature.id)
    if ref_neighbor_upstream is not None:
        return find_distance_between_features(
            ref_neighbor_upstream, target_parent_order, feature, overlap_feature
        )
    return None


def find_distance_between_features(ref_neighbor_upstream, target_parent_order, feature, overlap_feature):
    feat_loc = target_parent_order.index_of(feature.id)
    neigh_loc = target_parent_order.index_of(ref_neighbor_upstream)
    if feat_loc is not None and neigh_loc is not None:
        lo, hi = (feat_loc, neigh_loc) if feat_loc <= neigh_loc else (neigh_loc, feat_loc)
        distance = hi - lo
        if overlap_feature.id in target_parent_order.ids[lo : hi + 1]:
            distance -= 1
        return distance
    return None


def is_shorter(feature1, feature2) -> bool:
    return (feature1.end - feature1.start) < (feature2.end - feature2.start)


def resolve_overlapping_homologues(
    all_aligned_segs,
    lifted_feature_list,
    features_to_remap,
    unmapped_features,
    threshold,
    feature_hierarchy,
    feature_db,
    ref_parent_order,
    seq_id_threshold,
    feature_locations,
    args,
    max_overlap,
):
    iteration = 0
    max_iter = 10 * len(features_to_remap)
    while features_to_remap:
        iteration += 1
        if iteration > max_iter:
            break
        aligned_segs_for_remap = remove_features_and_get_alignments(
            features_to_remap, lifted_feature_list, all_aligned_segs
        )
        lift_features.lift_all_features(
            aligned_segs_for_remap,
            threshold,
            feature_db,
            feature_hierarchy,
            unmapped_features,
            lifted_feature_list,
            seq_id_threshold,
            feature_locations,
            args,
            ref_parent_order,
        )
        features_to_check = get_successfully_remapped_features(lifted_feature_list, features_to_remap)
        features_to_remap, feature_locations = check_homologues(
            lifted_feature_list,
            features_to_check,
            feature_hierarchy.parents,
            ref_parent_order,
            max_overlap,
        )
    remove_unresolved_features(
        features_to_remap, feature_hierarchy.parents, lifted_feature_list, unmapped_features
    )
    return lifted_feature_list


def remove_features_and_get_alignments(features_to_remap, lifted_feature_list, all_aligned_segs):
    aligned_segs_for_remap = {}
    for feature_to_remap in features_to_remap:
        del lifted_feature_list[feature_to_remap]
        aligned_segs_for_remap[feature_to_remap] = all_aligned_segs[feature_to_remap]
    return aligned_segs_for_remap


def get_successfully_remapped_features(lifted_feature_list, features_to_remap):
    return {
        ft: lifted_feature_list[ft] for ft in features_to_remap if ft in lifted_feature_list
    }


def remove_unresolved_features(features_to_remap, parent_dict, lifted_feature_list, unmapped_features):
    for feature in features_to_remap:
        unmapped_features.append(parent_dict[liftoff_utils.convert_id_to_original(feature)])
        del lifted_feature_list[feature]
