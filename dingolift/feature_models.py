"""Core feature, hierarchy, alignment block, and parent-order models."""

from __future__ import annotations


class NewFeature:
    __slots__ = ("id", "featuretype", "seqid", "source", "strand", "start", "end", "attributes", "score")

    def __init__(
        self,
        id: str,
        featuretype: str,
        seqid: str,
        source: str,
        strand: str,
        start: int,
        end: int,
        attributes: dict[str, list[str]],
        score: float | str = ".",
    ) -> None:
        self.id = id
        self.featuretype = featuretype
        self.seqid = seqid
        self.source = source
        self.strand = strand
        self.start = int(start)
        self.end = int(end)
        self.attributes = attributes
        self.score = score


# Upstream Liftoff compatibility alias
new_feature = NewFeature


class FeatureHierarchy:
    __slots__ = ("parents", "intermediates", "children")

    def __init__(
        self,
        parents: dict[str, NewFeature],
        intermediates: dict[str, NewFeature],
        children: dict[str, list[NewFeature]],
    ) -> None:
        self.parents = parents
        self.intermediates = intermediates
        self.children = children


feature_hierarchy = FeatureHierarchy


class AlignedSeg:
    __slots__ = (
        "aln_id",
        "query_name",
        "reference_name",
        "query_block_start",
        "query_block_end",
        "reference_block_start",
        "reference_block_end",
        "is_reverse",
        "mismatches",
    )

    def __init__(
        self,
        aln_id: int | str,
        query_name: str,
        reference_name: str,
        query_block_start: int,
        query_block_end: int,
        reference_block_start: int,
        reference_block_end: int,
        is_reverse: bool | int,
        mismatches: list[int],
    ) -> None:
        self.aln_id = aln_id
        self.query_name = query_name
        self.reference_name = reference_name
        self.query_block_start = int(query_block_start)
        self.query_block_end = int(query_block_end)
        self.reference_block_start = int(reference_block_start)
        self.reference_block_end = int(reference_block_end)
        self.is_reverse = bool(is_reverse) if isinstance(is_reverse, bool) else is_reverse
        self.mismatches = mismatches

    def to_rust_tuple(self) -> tuple[int, str, str, int, int, int, int, bool, list[int]]:
        return (
            int(self.aln_id),
            self.query_name,
            self.reference_name,
            self.query_block_start,
            self.query_block_end,
            self.reference_block_start,
            self.reference_block_end,
            bool(self.is_reverse),
            self.mismatches,
        )


aligned_seg = AlignedSeg


class ParentOrder:
    """Genomic ordering of parent features with O(1) index lookup by feature ID."""

    __slots__ = ("ids", "features", "id_to_index")

    def __init__(self, parents: list[NewFeature]) -> None:
        sorted_parents = sorted(parents, key=lambda x: (x.seqid, x.start))
        self.ids: list[str] = [p.id for p in sorted_parents]
        self.features: list[NewFeature] = sorted_parents
        self.id_to_index: dict[str, int] = {}
        for idx, pid in enumerate(self.ids):
            if pid not in self.id_to_index:
                self.id_to_index[pid] = idx

    def __len__(self) -> int:
        return len(self.ids)

    def index_of(self, feature_id: str) -> int | None:
        return self.id_to_index.get(feature_id)
