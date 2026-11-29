"""Reconstruct parent/intermediate hierarchy and filter lifted features."""

from __future__ import annotations

from dingolift.feature_models import NewFeature


def merge_lifted_features(
    mapped_children,
    parent,
    unmapped_features,
    aln_cov_threshold,
    copy_id,
    feature_order,
    feature_hierarchy,
    aln_cov,
    seq_id,
    seq_id_threshold,
):
    feature_list: dict[str, NewFeature] = {}
    non_parents = []
    top_target_feature = None
    if not mapped_children:
        unmapped_features.append(parent)
        return []
    for child_feature in mapped_children.values():
        feature_list[child_feature.id] = child_feature
        if not is_top_parent(child_feature, parent):
            non_parents.append((child_feature, child_feature.attributes["Parent"][0]))
        else:
            top_target_feature = child_feature
    while non_parents:
        non_parents, top_target_feature = create_parents(
            non_parents, parent, feature_hierarchy, feature_list
        )
    return process_final_features_list(
        feature_list,
        top_target_feature,
        seq_id,
        seq_id_threshold,
        aln_cov,
        aln_cov_threshold,
        unmapped_features,
        parent,
        feature_order,
        copy_id,
    )


def is_top_parent(child, parent) -> bool:
    return child.id == parent.id


def create_parents(non_parents, top_ref_parent, feature_hierarchy, feature_list):
    added_parent_ids: set[str] = set()
    new_non_parents = []
    top_target_feature = None
    for _child, parent_id in non_parents:
        if parent_id not in added_parent_ids:
            target_parent_feature = make_new_parent(feature_list, parent_id, feature_hierarchy)
            if not is_top_parent(target_parent_feature, top_ref_parent):
                new_non_parents.append((target_parent_feature, target_parent_feature.attributes["Parent"][0]))
            else:
                top_target_feature = target_parent_feature
            added_parent_ids.add(parent_id)
    return new_non_parents, top_target_feature


def make_new_parent(feature_list, parent_id: str, feature_hierarchy) -> NewFeature:
    children = [
        feature
        for feature in feature_list.values()
        if "Parent" in feature.attributes and feature.attributes["Parent"][0] == parent_id
    ]
    starts = [child.start for child in children]
    ends = [child.end for child in children]
    ref_parent = get_ref_parent(parent_id, feature_hierarchy)
    target_parent_feature = NewFeature(
        ref_parent.id,
        ref_parent.featuretype,
        children[0].seqid,
        "Liftoff",
        children[0].strand,
        min(starts),
        max(ends),
        dict(ref_parent.attributes),
    )
    feature_list[target_parent_feature.id] = target_parent_feature
    return target_parent_feature


def get_ref_parent(parent_id: str, feature_hierarchy) -> NewFeature:
    if parent_id in feature_hierarchy.parents:
        return feature_hierarchy.parents[parent_id]
    return feature_hierarchy.intermediates[parent_id]


def process_final_features_list(
    feature_list,
    top_target_feature,
    seq_id,
    seq_id_threshold,
    aln_cov,
    aln_cov_threshold,
    unmapped_features,
    parent,
    feature_order,
    copy_id,
):
    final_features = [f for f in feature_list.values() if f != top_target_feature]
    final_features.sort(key=lambda x: (x.seqid, x.start))
    final_features.sort(key=lambda x: feature_order[x.featuretype])
    final_features.insert(0, top_target_feature)
    if aln_cov < aln_cov_threshold or seq_id < seq_id_threshold:
        unmapped_features.append(parent)
        return []
    top_target_feature.score = 1 - seq_id
    top_target_feature.attributes["copy_num_ID"] = [copy_id]
    top_target_feature.attributes["coverage"] = [str(aln_cov)[0:5]]
    top_target_feature.attributes["sequence_ID"] = [str(seq_id)[0:5]]
    return final_features
