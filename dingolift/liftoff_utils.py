"""Utility functions and chromosome/strand-partitioned interval index for DingoLift."""

from __future__ import annotations

from bisect import bisect_right

from dingolift.feature_models import NewFeature, ParentOrder


def count_overlap(start1: int, end1: int, start2: int, end2: int) -> int:
    return min(end1, end2) - max(start1, start2) + 1


def get_relative_child_coord(parent: NewFeature, coord: int, is_reverse: bool) -> int:
    if is_reverse:
        return parent.end - coord
    return coord - parent.start


def merge_children_intervals(children: list[NewFeature]) -> list[tuple[int, int]]:
    if not children:
        return []
    intervals = sorted((child.start, child.end) for child in children)
    merged: list[tuple[int, int]] = [intervals[0]]
    for s, e in intervals[1:]:
        ps, pe = merged[-1]
        if s <= pe:
            if e > pe:
                merged[-1] = (ps, e)
        else:
            merged.append((s, e))
    return merged


def get_parent_list(feature_list: dict[str, list[NewFeature]]) -> list[NewFeature]:
    return [fset[0] for fset in feature_list.values() if fset]


def clear_scores(
    feature_list: dict[str, list[NewFeature]],
    parent_dict: dict[str, NewFeature],
) -> dict[str, list[NewFeature]]:
    for features in feature_list.values():
        for feature in features:
            if feature.id in parent_dict:
                feature.score = -1
    return feature_list


def find_parent_order(parents: list[NewFeature]) -> ParentOrder:
    return ParentOrder(parents)


def convert_id_to_original(fid: str) -> str:
    frag_split = fid.split("_frag")[0]
    copy_tag_len = len(frag_split.split("_")[-1])
    return frag_split[: -copy_tag_len - 1]


def get_copy_tag(fid: str) -> str:
    copy_tag_len = len(fid.split("_")[-1])
    return fid[-copy_tag_len - 1 :]


def get_strand(aln, parent: NewFeature) -> str:
    if aln.is_reverse:
        return "+" if parent.strand == "-" else "-"
    return parent.strand


class IntervalIndex:
    """Fast chromosome+strand-partitioned interval lookup replacing third-party InterLap."""

    def __init__(self, features: list[NewFeature]) -> None:
        buckets: dict[tuple[str, str], list[tuple[int, int, str, NewFeature]]] = {}
        for feat in features:
            key = (feat.seqid, feat.strand)
            buckets.setdefault(key, []).append(
                (feat.start - 1, feat.end - 1, feat.attributes["copy_num_ID"][0], feat)
            )
        self._buckets: dict[tuple[str, str], tuple[list[int], list[int], list[tuple[int, int, str, NewFeature]]]] = {}
        for key, items in buckets.items():
            items.sort(key=lambda x: (x[0], x[1]))
            starts = [x[0] for x in items]
            prefix_max_end: list[int] = []
            cur_max = -1
            for x in items:
                if x[1] > cur_max:
                    cur_max = x[1]
                prefix_max_end.append(cur_max)
            self._buckets[key] = (starts, prefix_max_end, items)

    def find(self, chrm: str, strand: str, start: int, end: int) -> list[tuple[int, int, tuple[str, NewFeature]]]:
        bucket = self._buckets.get((chrm, strand))
        if bucket is None:
            return []
        starts, prefix_max_end, items = bucket
        hi = bisect_right(starts, end)
        hits: list[tuple[int, int, tuple[str, NewFeature]]] = []
        idx = hi - 1
        while idx >= 0 and prefix_max_end[idx] >= start:
            s, e, copy_id, feat = items[idx]
            if e >= start:
                hits.append((s, e, (copy_id, feat)))
            idx -= 1
        hits.reverse()
        return hits


def find_overlaps(
    start: int,
    end: int,
    chrm: str,
    strand: str,
    feature_name: str,
    intervals: IntervalIndex,
    parent_dict: dict[str, NewFeature],
    lifted_features_list: dict[str, list[NewFeature]],
    max_overlap_non_copies: float,
) -> list[tuple[int, int, tuple[str, NewFeature]]]:
    filtered_overlaps = intervals.find(chrm, strand, start, end)
    if not filtered_overlaps:
        return []
    incorrect_overlaps = []
    ref_feature = parent_dict[convert_id_to_original(feature_name)]
    feat_is_copy = get_copy_tag(feature_name) != "_0"
    for ov in filtered_overlaps:
        ov_copy_id = ov[2][0]
        if ov_copy_id not in lifted_features_list:
            continue
        shortest_feature_length = min(end - start, ov[1] - ov[0]) + 1
        if shortest_feature_length <= 0:
            continue
        overlap_amount = count_overlap(start, end, ov[0], ov[1])
        ref_overlap_feature = parent_dict[convert_id_to_original(ov_copy_id)]
        max_overlap = 0.0 if (feat_is_copy or get_copy_tag(ov_copy_id) != "_0") else max_overlap_non_copies
        if (
            not overlaps_in_ref_annotation(ref_feature, ref_overlap_feature)
            and (overlap_amount / shortest_feature_length) > max_overlap
        ):
            incorrect_overlaps.append(ov)
    return incorrect_overlaps


def overlaps_in_ref_annotation(ref_feature1: NewFeature, ref_feature2: NewFeature) -> bool:
    if ref_feature1.seqid != ref_feature2.seqid:
        return False
    if ref_feature1.strand != ref_feature2.strand:
        return False
    if ref_feature1.id == ref_feature2.id:
        return False
    return count_overlap(ref_feature1.start, ref_feature1.end, ref_feature2.start, ref_feature2.end) > 0


def find_nonoverlapping_upstream_neighbor(parent_order: ParentOrder, feature_name: str) -> str | None:
    loc = parent_order.index_of(feature_name)
    if loc is None or loc <= 0:
        return None
    neighbor = parent_order.features[loc - 1]
    feature = parent_order.features[loc]
    if neighbor.seqid != feature.seqid:
        return None
    return neighbor.id
