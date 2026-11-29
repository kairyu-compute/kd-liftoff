"""Alignment chaining DAG, Dijkstra shortest path, and child coordinate projection."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
import heapq

from dingolift import _rust_core, liftoff_utils, use_rust
from dingolift.feature_models import AlignedSeg, NewFeature


def _collect_forbidden_intervals(
    alignments: list[AlignedSeg],
    inter,
    parent: NewFeature,
    parent_dict: dict[str, NewFeature],
    lifted_features_list: dict[str, list[NewFeature]],
) -> list[tuple[str, str, int, int]]:
    if inter is None or not alignments:
        return []
    # Gather bounding target span per (chrom, strand) among candidate alignments
    spans: dict[tuple[str, str], list[int]] = {}
    feature_name = alignments[0].query_name
    for aln in alignments:
        strand = liftoff_utils.get_strand(aln, parent)
        key = (aln.reference_name, strand)
        if key not in spans:
            spans[key] = [aln.reference_block_start, aln.reference_block_end]
        else:
            if aln.reference_block_start < spans[key][0]:
                spans[key][0] = aln.reference_block_start
            if aln.reference_block_end > spans[key][1]:
                spans[key][1] = aln.reference_block_end

    forbidden: list[tuple[str, str, int, int]] = []
    seen: set[tuple[str, str, int, int]] = set()
    for (chrm, strand), (s, e) in spans.items():
        overlaps = liftoff_utils.find_overlaps(
            s, e, chrm, strand, feature_name, inter, parent_dict, lifted_features_list, 0
        )
        for ov_s, ov_e, _ in overlaps:
            item = (chrm, strand, ov_s, ov_e)
            if item not in seen:
                seen.add(item)
                forbidden.append(item)
    return forbidden


def find_best_mapping(
    alignments: list[AlignedSeg],
    query_length: int,
    parent: NewFeature,
    feature_hierarchy,
    previous_feature_start: int,
    previous_feature_ref_start: int,
    previous_gene_seq: str,
    inter,
    lifted_features_list: dict[str, list[NewFeature]],
    args,
):
    children = feature_hierarchy.children[parent.id]
    if not alignments:
        return {}, 0, 0

    if use_rust():
        forbidden = _collect_forbidden_intervals(
            alignments, inter, parent, feature_hierarchy.parents, lifted_features_list
        )
        block_tuples = [a.to_rust_tuple() for a in alignments]
        child_spans = [(int(c.start), int(c.end)) for c in children]
        mapped_raw, coverage, seq_id = _rust_core.find_best_mapping_rs(
            block_tuples,
            int(parent.start),
            int(parent.end),
            parent.strand,
            child_spans,
            int(previous_feature_start),
            int(previous_feature_ref_start),
            str(previous_gene_seq),
            int(args.mismatch),
            int(args.gap_open),
            int(args.gap_extend),
            float(args.d),
            forbidden,
        )
        if not mapped_raw:
            return {}, 0, 0
        mapped_children: dict[str, NewFeature] = {}
        for child_idx, seqid, strand, start, end in mapped_raw:
            child = children[child_idx]
            attrs = dict(child.attributes)
            if "ID" not in attrs:
                attrs["ID"] = [child.id]
            new_child = NewFeature(
                child.id, child.featuretype, seqid, "Liftoff", strand, start, end, attrs
            )
            mapped_children[new_child.id] = new_child
        return mapped_children, coverage, seq_id

    return _find_best_mapping_py(
        alignments,
        query_length,
        parent,
        children,
        feature_hierarchy.parents,
        previous_feature_start,
        previous_feature_ref_start,
        previous_gene_seq,
        inter,
        lifted_features_list,
        args,
    )


# ---------------------------------------------------------------------------
# Pure-Python DAG + Dijkstra fallback (used under DINGOLIFT_FORCE_PYTHON=1)
# ---------------------------------------------------------------------------


def _distance_difference(
    feature_ref_start: int,
    feature_target_start: int,
    previous_feature_ref_start: int,
    previous_feature_target_start: int,
    query_start: int,
) -> int:
    expected = feature_ref_start - previous_feature_ref_start
    actual = feature_target_start - query_start - previous_feature_target_start
    return abs(expected - actual)


def _node_overlap(u: AlignedSeg, v: AlignedSeg) -> int:
    if u.reference_name == "start" or v.reference_name == "start":
        return 0
    return max(0, u.query_block_end - v.query_block_start + 1)


def _spans_overlap(from_node, to_node, parent, intervals, parent_dict, lifted_features_list) -> bool:
    if intervals is None or from_node.reference_name != to_node.reference_name:
        return False
    ov = _node_overlap(from_node, to_node)
    strand = liftoff_utils.get_strand(from_node, parent)
    hits = liftoff_utils.find_overlaps(
        from_node.reference_block_end,
        to_node.reference_block_start + ov,
        from_node.reference_name,
        strand,
        from_node.query_name,
        intervals,
        parent_dict,
        lifted_features_list,
        0,
    )
    return len(hits) > 0


def _node_weight(aln: AlignedSeg, children_coords: list[tuple[int, int]], parent: NewFeature, args) -> int:
    weight = 0
    mm = aln.mismatches
    for c0, c1 in children_coords:
        r0 = liftoff_utils.get_relative_child_coord(parent, c0, aln.is_reverse)
        r1 = liftoff_utils.get_relative_child_coord(parent, c1, aln.is_reverse)
        cs, ce = (r0, r1) if r0 <= r1 else (r1, r0)
        lo = bisect_left(mm, cs)
        hi = bisect_right(mm, ce)
        weight += (hi - lo) * args.mismatch
    return weight


def _edge_weight(
    from_node: AlignedSeg,
    to_node: AlignedSeg,
    children_coords: list[tuple[int, int]],
    parent: NewFeature,
    args,
) -> int:
    ov = _node_overlap(from_node, to_node)
    ur0 = from_node.query_block_end + 1
    ur1 = to_node.query_block_start + ov - 1
    umin, umax = (ur0, ur1) if ur0 <= ur1 else (ur1, ur0)
    is_rev = to_node.is_reverse if from_node.reference_name == "start" else from_node.is_reverse
    unaligned_exon_bases = 0
    for c0, c1 in children_coords:
        r0 = liftoff_utils.get_relative_child_coord(parent, c0, is_rev)
        r1 = liftoff_utils.get_relative_child_coord(parent, c1, is_rev)
        cs, ce = (r0, r1) if r0 <= r1 else (r1, r0)
        overlap = liftoff_utils.count_overlap(cs, ce, umin, umax)
        if overlap == 1 and ur0 == ur1 + 1 and from_node.reference_name == to_node.reference_name:
            unaligned_exon_bases += (
                (to_node.reference_block_start + ov) - from_node.reference_block_end - 1
            ) * args.gap_extend
        else:
            unaligned_exon_bases += max(0, overlap) * args.gap_extend
    if unaligned_exon_bases > 0:
        unaligned_exon_bases += args.gap_open - args.gap_extend
    return unaligned_exon_bases


def _find_best_mapping_py(
    alignments: list[AlignedSeg],
    query_length: int,
    parent: NewFeature,
    children: list[NewFeature],
    parent_dict: dict[str, NewFeature],
    previous_feature_start: int,
    previous_feature_ref_start: int,
    previous_gene_seq: str,
    inter,
    lifted_features_list: dict[str, list[NewFeature]],
    args,
):
    children_coords = liftoff_utils.merge_children_intervals(children)
    alns = list(alignments)
    if inter is not None:
        by_id: dict[int, list[AlignedSeg]] = {}
        for a in alns:
            by_id.setdefault(a.aln_id, []).append(a)
        kept: list[AlignedSeg] = []
        for group in by_id.values():
            ms = min(x.reference_block_start for x in group)
            me = max(x.reference_block_end for x in group)
            chrm = group[0].reference_name
            strand = liftoff_utils.get_strand(group[0], parent)
            if not liftoff_utils.find_overlaps(
                ms, me, chrm, strand, group[0].query_name, inter, parent_dict, lifted_features_list, 0
            ):
                kept.extend(group)
        alns = kept

    if not alns:
        return {}, 0, 0

    alns.sort(key=lambda x: x.query_block_start)
    alns.sort(
        key=lambda x: (
            previous_gene_seq != x.reference_name,
            _distance_difference(
                parent.start,
                x.reference_block_start,
                previous_feature_ref_start,
                previous_feature_start,
                x.query_block_start,
            ),
        )
    )
    order_dict: dict[int, int] = {}
    for a in alns:
        if a.aln_id not in order_dict:
            order_dict[a.aln_id] = len(order_dict)
    alns.sort(key=lambda x: (order_dict[x.aln_id], x.query_block_start))

    nodes: list[AlignedSeg] = [AlignedSeg("start", "start", "start", -1, -1, -1, -1, False, [])]
    node_weights: list[int] = [0]
    adj: list[list[tuple[int, int]]] = [[]]

    prev_aln_id = -1
    prev_node = 0
    head_nodes: list[int] = []

    for a in alns:
        if a.aln_id != prev_aln_id:
            prev_node = 0
            prev_aln_id = a.aln_id
        if a.reference_block_start == -1:
            continue
        if prev_node != 0 and _spans_overlap(nodes[prev_node], a, parent, inter, parent_dict, lifted_features_list):
            continue
        idx = len(nodes)
        if prev_node == 0:
            head_nodes.append(idx)
        nodes.append(a)
        node_weights.append(_node_weight(a, children_coords, parent, args))
        adj.append([])
        adj[prev_node].append((idx, _edge_weight(nodes[prev_node], a, children_coords, parent, args)))
        prev_node = idx

    num_real = len(nodes)
    for head_idx in head_nodes:
        to_node = nodes[head_idx]
        for from_idx in range(1, num_real):
            from_node = nodes[from_idx]
            if from_node.aln_id == to_node.aln_id:
                continue
            if from_node.query_block_end >= to_node.query_block_end:
                continue
            if from_node.is_reverse != to_node.is_reverse:
                continue
            if from_node.reference_name != to_node.reference_name:
                continue
            if to_node.reference_block_start < from_node.reference_block_end:
                continue
            if (to_node.reference_block_end - from_node.reference_block_start) > args.d * (
                to_node.query_block_end - from_node.query_block_start
            ):
                continue
            if _spans_overlap(from_node, to_node, parent, inter, parent_dict, lifted_features_list):
                continue
            adj[from_idx].append((head_idx, _edge_weight(from_node, to_node, children_coords, parent, args)))

    target_idx = len(nodes)
    nodes.append(AlignedSeg("end", "end", "end", query_length, query_length, query_length, query_length, False, []))
    node_weights.append(0)
    adj.append([])
    for idx in range(target_idx):
        if not adj[idx]:
            adj[idx].append((target_idx, _edge_weight(nodes[idx], nodes[target_idx], children_coords, parent, args)))

    inf = 10**18
    dist = [inf] * len(nodes)
    prev = [-1] * len(nodes)
    dist[0] = 0
    heap: list[tuple[int, int, int]] = [(0, 0, 0)]
    seq = 0
    while heap:
        d, _, u = heapq.heappop(heap)
        if u == target_idx:
            break
        if d > dist[u]:
            continue
        for v, cost in adj[u]:
            nd = d + node_weights[u] + node_weights[v] + 2 * cost
            if nd < dist[v]:
                dist[v] = nd
                prev[v] = u
                seq += 1
                heapq.heappush(heap, (nd, seq, v))

    if prev[target_idx] == -1:
        return {}, 0, 0

    path_idx: list[int] = []
    cur = prev[target_idx]
    while cur > 0:
        path_idx.append(cur)
        cur = prev[cur]
    path_idx.reverse()
    if not path_idx:
        return {}, 0, 0

    path_nodes = [
        AlignedSeg(
            nodes[i].aln_id,
            nodes[i].query_name,
            nodes[i].reference_name,
            nodes[i].query_block_start,
            nodes[i].query_block_end,
            nodes[i].reference_block_start,
            nodes[i].reference_block_end,
            nodes[i].is_reverse,
            nodes[i].mismatches,
        )
        for i in path_idx
    ]
    for i in range(1, len(path_nodes)):
        ov = _node_overlap(path_nodes[i - 1], path_nodes[i])
        path_nodes[i].query_block_start += ov
        path_nodes[i].reference_block_start += ov
    path_nodes.sort(key=lambda x: x.query_block_start)

    mapped_children: dict[str, NewFeature] = {}
    total_bases = mismatches = insertions = deletions = 0
    is_rev = path_nodes[0].is_reverse
    ref_name = path_nodes[0].reference_name
    strand = liftoff_utils.get_strand(path_nodes[0], parent)

    for child in children:
        total_bases += child.end - child.start + 1
        rc1 = liftoff_utils.get_relative_child_coord(parent, child.start, is_rev)
        rc2 = liftoff_utils.get_relative_child_coord(parent, child.end, is_rev)
        rel_start, rel_end = (rc1, rc2) if rc1 <= rc2 else (rc2, rc1)

        nearest_start = -1
        for node in path_nodes:
            if rel_start <= node.query_block_end:
                if rel_start >= node.query_block_start:
                    nearest_start = rel_start
                elif node.query_block_start < rel_end:
                    nearest_start = node.query_block_start
                break

        nearest_end = -1
        for i, node in enumerate(path_nodes):
            if rel_end <= node.query_block_end:
                if rel_end >= node.query_block_start:
                    nearest_end = rel_end
                elif i > 0 and path_nodes[i - 1].query_block_end > rel_start:
                    nearest_end = path_nodes[i - 1].query_block_end
                break
        if nearest_end == -1 and path_nodes[-1].query_block_end < rel_end and path_nodes[-1].query_block_end > rel_start:
            nearest_end = path_nodes[-1].query_block_end

        if nearest_start != -1 and nearest_end != -1:
            lifted_start = start_node = 0
            lifted_end = end_node = 0
            for i, node in enumerate(path_nodes):
                if node.query_block_start <= nearest_start <= node.query_block_end:
                    lifted_start = node.reference_block_start + (nearest_start - node.query_block_start)
                    start_node = i
                if node.query_block_start <= nearest_end <= node.query_block_end:
                    lifted_end = node.reference_block_start + (nearest_end - node.query_block_start)
                    end_node = i
            for i in range(start_node + 1, end_node + 1):
                deletions += path_nodes[i].query_block_start - path_nodes[i - 1].query_block_end - 1
                insertions += path_nodes[i].reference_block_start - path_nodes[i - 1].reference_block_end - 1
            deletions += (nearest_start - rel_start) + (rel_end - nearest_end)
            for node in path_nodes:
                mm = node.mismatches
                mismatches += bisect_right(mm, rel_end) - bisect_left(mm, rel_start)
            attrs = dict(child.attributes)
            if "ID" not in attrs:
                attrs["ID"] = [child.id]
            new_child = NewFeature(
                child.id,
                child.featuretype,
                ref_name,
                "Liftoff",
                strand,
                min(lifted_start, lifted_end) + 1,
                max(lifted_start, lifted_end) + 1,
                attrs,
            )
            mapped_children[new_child.id] = new_child
        else:
            deletions += child.end - child.start + 1

    aln_len = total_bases + insertions
    cov = (total_bases - deletions) / total_bases if total_bases > 0 else 0.0
    seq_id = (aln_len - insertions - mismatches - deletions) / aln_len if aln_len > 0 else 0.0
    return mapped_children, cov, seq_id
