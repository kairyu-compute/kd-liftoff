"""FeatureDB-compatible GFF3/GTF feature store (Rust in-memory + SQLite -db + Python fallback)."""

from __future__ import annotations

import gzip
import json
import sqlite3
from collections import deque
from pathlib import Path

from dingolift import _rust_core, use_rust
from dingolift.feature_models import FeatureHierarchy, NewFeature, ParentOrder


def _tuple_to_feature(tup: tuple) -> NewFeature:
    fid, ftype, seqid, source, strand, start, end, attrs = tup
    return NewFeature(fid, ftype, seqid, source, strand, start, end, attrs)


class FeatureStore:
    """In-memory GFF3/GTF feature store exposing a gffutils FeatureDB-compatible interface."""

    def __init__(
        self,
        gff_path: str | Path,
        disable_infer_transcripts: bool = True,
        disable_infer_genes: bool = True,
    ) -> None:
        self.path = str(gff_path)
        self._rust_store = None
        self._py_store = None

        if use_rust():
            self._rust_store = _rust_core.RustGffStore(
                self.path,
                bool(disable_infer_transcripts),
                bool(disable_infer_genes),
            )
            self.dialect = {"fmt": self._rust_store.fmt}
        else:
            self._py_store = _PyGffStore.from_file(
                self.path,
                disable_infer_transcripts=disable_infer_transcripts,
                disable_infer_genes=disable_infer_genes,
            )
            self.dialect = {"fmt": self._py_store.fmt}

    @classmethod
    def from_string(
        cls,
        text: str,
        disable_infer_transcripts: bool = True,
        disable_infer_genes: bool = True,
    ) -> "FeatureStore":
        obj = cls.__new__(cls)
        obj.path = "<string>"
        obj._rust_store = None
        obj._py_store = None
        if use_rust():
            obj._rust_store = _rust_core.RustGffStore.from_string(
                text,
                bool(disable_infer_transcripts),
                bool(disable_infer_genes),
            )
            obj.dialect = {"fmt": obj._rust_store.fmt}
        else:
            obj._py_store = _PyGffStore.from_string(
                text,
                disable_infer_transcripts=disable_infer_transcripts,
                disable_infer_genes=disable_infer_genes,
            )
            obj.dialect = {"fmt": obj._py_store.fmt}
        return obj

    def __len__(self) -> int:
        if self._rust_store is not None:
            return len(self._rust_store)
        return len(self._py_store)

    def __getitem__(self, feature_id: str) -> NewFeature:
        if self._rust_store is not None:
            return _tuple_to_feature(self._rust_store.get_feature(feature_id))
        return self._py_store.get_feature(feature_id)

    def featuretypes(self) -> list[str]:
        if self._rust_store is not None:
            return list(self._rust_store.featuretypes())
        return list(self._py_store.featuretypes)

    def parents(self, feature_id: str, level: int | None = None) -> list[NewFeature]:
        if self._rust_store is not None:
            return [_tuple_to_feature(t) for t in self._rust_store.parents(feature_id, level)]
        return self._py_store.parents(feature_id, level=level)

    def children(self, feature_id: str, level: int | None = None) -> list[NewFeature]:
        if self._rust_store is not None:
            return [_tuple_to_feature(t) for t in self._rust_store.children(feature_id, level)]
        return self._py_store.children(feature_id, level=level)

    def features_of_type(self, featuretype: str) -> list[NewFeature]:
        if self._rust_store is not None:
            return [_tuple_to_feature(t) for t in self._rust_store.features_of_type(featuretype)]
        return self._py_store.features_of_type(featuretype)

    def build_hierarchy(self, parent_types_to_lift: list[str]) -> tuple[FeatureHierarchy, ParentOrder]:
        if self._rust_store is not None:
            raw_parents, raw_inter, raw_children, _parent_order_ids = self._rust_store.build_hierarchy(
                list(parent_types_to_lift)
            )
            parent_dict = {f.id: f for f in (_tuple_to_feature(t) for t in raw_parents)}
            inter_dict = {f.id: f for f in (_tuple_to_feature(t) for t in raw_inter)}
            child_dict = {
                pid: [_tuple_to_feature(t) for t in kids]
                for pid, kids in raw_children.items()
            }
            parent_order = ParentOrder(list(parent_dict.values()))
            return FeatureHierarchy(parent_dict, inter_dict, child_dict), parent_order

        return self._py_store.build_hierarchy(parent_types_to_lift)


class SqliteFeatureDB:
    """Compatibility reader for pre-built gffutils SQLite databases supplied via -db."""

    def __init__(self, db_path: str | Path) -> None:
        self.db_path = str(db_path)
        self.conn = sqlite3.connect(self.db_path)
        self.dialect = self._load_dialect()

    def _load_dialect(self) -> dict:
        cur = self.conn.cursor()
        try:
            row = cur.execute("SELECT dialect FROM meta LIMIT 1").fetchone()
            if row and row[0]:
                return json.loads(row[0])
        except sqlite3.Error:
            pass
        return {"fmt": "gff3"}

    def featuretypes(self) -> list[str]:
        cur = self.conn.cursor()
        return [r[0] for r in cur.execute("SELECT DISTINCT featuretype FROM features")]

    def parents(self, feature_id: str, level: int | None = None) -> list[NewFeature]:
        cur = self.conn.cursor()
        if level is None:
            rows = cur.execute(
                "SELECT f.id, f.featuretype, f.seqid, f.source, f.strand, f.start, f.end, f.attributes "
                "FROM relations r JOIN features f ON f.id = r.parent WHERE r.child = ? AND r.parent != r.child",
                (feature_id,),
            ).fetchall()
        else:
            rows = cur.execute(
                "SELECT f.id, f.featuretype, f.seqid, f.source, f.strand, f.start, f.end, f.attributes "
                "FROM relations r JOIN features f ON f.id = r.parent "
                "WHERE r.child = ? AND r.level = ? AND r.parent != r.child",
                (feature_id, level),
            ).fetchall()
        return [
            NewFeature(r[0], r[1], r[2], r[3], r[4], r[5], r[6], json.loads(r[7]))
            for r in rows
        ]

    def build_hierarchy(self, parent_types_to_lift: list[str]) -> tuple[FeatureHierarchy, ParentOrder]:
        cur = self.conn.cursor()
        rel_rows = [
            (r[0], r[1], r[2])
            for r in cur.execute("SELECT parent, child, level FROM relations")
            if r[0] != r[1]
        ]
        all_rows = cur.execute(
            "SELECT id, seqid, source, featuretype, start, end, score, strand, frame, attributes FROM features"
        ).fetchall()

        all_features: dict[str, NewFeature] = {}
        for r in all_rows:
            all_features[r[0]] = NewFeature(
                r[0], r[3], r[1], r[2], r[7], r[4], r[5], json.loads(r[9])
            )

        all_children_ids = {c for _, c, _ in rel_rows}
        all_parent_ids = {p for p, _, _ in rel_rows}
        all_ids = set(all_features.keys())

        highest_parents = all_ids - all_children_ids
        lowest_children = all_ids - all_parent_ids
        intermediates = all_children_ids & all_parent_ids

        parent_type_set = set(parent_types_to_lift)
        parent_dict: dict[str, NewFeature] = {}
        child_dict: dict[str, list[NewFeature]] = {}
        intermediate_dict: dict[str, NewFeature] = {}

        for pid in highest_parents:
            feat = all_features[pid]
            if feat.featuretype in parent_type_set:
                parent_dict[pid] = feat
                child_dict[pid] = []

        # Direct level-1 parent lookup for Parent attribute backfill
        direct_parent: dict[str, str] = {}
        any_parent: dict[str, str] = {}
        for p, c, lvl in rel_rows:
            if lvl == 1 and c not in direct_parent:
                direct_parent[c] = p
            if c not in any_parent:
                any_parent[c] = p

        added_children: set[str] = set()
        for p, c, _lvl in rel_rows:
            if c in lowest_children and p in parent_dict:
                orig = all_features[c]
                if orig.featuretype != "intron":
                    attrs = dict(orig.attributes)
                    if "Parent" not in attrs:
                        attrs["Parent"] = [direct_parent.get(c, any_parent.get(c, ""))]
                    child = NewFeature(
                        orig.id, orig.featuretype, orig.seqid, orig.source,
                        orig.strand, orig.start, orig.end, attrs,
                    )
                    child_dict[p].append(child)
                    added_children.add(c)

        for fid in lowest_children - added_children:
            if fid in parent_dict:
                child_dict[fid] = [parent_dict[fid]]

        for mid in intermediates:
            orig = all_features[mid]
            attrs = dict(orig.attributes)
            if "Parent" not in attrs:
                attrs["Parent"] = [direct_parent.get(mid, any_parent.get(mid, ""))]
            intermediate_dict[mid] = NewFeature(
                orig.id, orig.featuretype, orig.seqid, orig.source,
                orig.strand, orig.start, orig.end, attrs,
            )

        parent_order = ParentOrder(list(parent_dict.values()))
        return FeatureHierarchy(parent_dict, intermediate_dict, child_dict), parent_order


# ---------------------------------------------------------------------------
# Pure-Python GFF3/GTF parser fallback (used when DINGOLIFT_FORCE_PYTHON=1)
# ---------------------------------------------------------------------------


def _detect_fmt_py(text: str) -> str:
    for line in text.splitlines():
        t = line.strip()
        if not t:
            continue
        if t.startswith("##gff-version") and "3" in t:
            return "gff3"
        if t.startswith("#"):
            continue
        cols = t.split("\t")
        col9 = cols[8] if len(cols) > 8 else ""
        eq_pos = col9.find("=")
        q_pos = col9.find('"')
        if eq_pos != -1 and (q_pos == -1 or eq_pos < q_pos):
            return "gff3"
        if '"' in col9 or "gene_id " in col9 or "transcript_id " in col9:
            return "gtf"
        return "gff3"
    return "gff3"


def _parse_gff3_attrs_py(raw: str) -> dict[str, list[str]]:
    attrs: dict[str, list[str]] = {}
    t = raw.strip()
    if not t or t == ".":
        return attrs
    for item in t.split(";"):
        item = item.strip()
        if not item or "=" not in item:
            continue
        k, v = item.split("=", 1)
        k = k.strip()
        if not k:
            continue
        vals = v.strip().split(",")
        if k in attrs:
            attrs[k].extend(vals)
        else:
            attrs[k] = vals
    return attrs


def _parse_gtf_attrs_py(raw: str) -> dict[str, list[str]]:
    attrs: dict[str, list[str]] = {}
    n = len(raw)
    i = 0
    while i < n:
        while i < n and (raw[i].isspace() or raw[i] == ";"):
            i += 1
        if i >= n:
            break
        ks = i
        while i < n and not raw[i].isspace() and raw[i] not in ";=":
            i += 1
        key = raw[ks:i]
        while i < n and (raw[i].isspace() or raw[i] == "="):
            i += 1
        if i >= n or not key:
            break
        if raw[i] == '"':
            i += 1
            vs = i
            while i < n and raw[i] != '"':
                i += 1
            val = raw[vs:i]
            if i < n and raw[i] == '"':
                i += 1
        else:
            vs = i
            while i < n and raw[i] != ";":
                i += 1
            val = raw[vs:i].strip()
        attrs.setdefault(key, []).append(val)
        while i < n and raw[i] != ";":
            i += 1
        if i < n and raw[i] == ";":
            i += 1
    return attrs


class _PyGffStore:
    def __init__(
        self,
        fmt: str,
        features: list[NewFeature],
        id_to_idx: dict[str, int],
        featuretypes: list[str],
        direct_parents: list[list[int]],
        direct_children: list[list[int]],
    ) -> None:
        self.fmt = fmt
        self.features = features
        self.id_to_idx = id_to_idx
        self.featuretypes = featuretypes
        self.direct_parents = direct_parents
        self.direct_children = direct_children

    @classmethod
    def from_file(
        cls,
        path: str,
        disable_infer_transcripts: bool = True,
        disable_infer_genes: bool = True,
    ) -> "_PyGffStore":
        with open(path, "rb") as probe:
            magic = probe.read(2)
        if magic == b"\x1f\x8b":
            with gzip.open(path, "rt", encoding="utf-8") as fh:
                text = fh.read()
        else:
            with open(path, "r", encoding="utf-8") as fh:
                text = fh.read()
        return cls.from_string(
            text,
            disable_infer_transcripts=disable_infer_transcripts,
            disable_infer_genes=disable_infer_genes,
        )

    @classmethod
    def from_string(
        cls,
        text: str,
        disable_infer_transcripts: bool = True,
        disable_infer_genes: bool = True,
    ) -> "_PyGffStore":
        fmt = _detect_fmt_py(text)
        is_gtf = fmt == "gtf"
        features: list[NewFeature] = []
        id_to_idx: dict[str, int] = {}
        used_ids: set[str] = set()
        suffix_map: dict[str, int] = {}
        ftypes: list[str] = []
        ftype_seen: set[str] = set()
        gtf_parent_refs: list[str | None] = []
        auto_counter = 0

        def make_unique(base: str) -> str:
            if base not in used_ids:
                used_ids.add(base)
                return base
            c = suffix_map.get(base, 0)
            while True:
                c += 1
                cand = f"{base}_{c}"
                if cand not in used_ids:
                    suffix_map[base] = c
                    used_ids.add(cand)
                    return cand

        for line_no, raw_line in enumerate(text.splitlines(), start=1):
            line = raw_line.rstrip("\r")
            if not line:
                continue
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) != 9:
                raise ValueError(f"ERROR:Incorrect GFF/GTF syntax on line {line_no}")
            seqid, source, ftype, start_s, end_s, _score, strand, _frame, attrs_raw = cols
            try:
                start = int(start_s)
                end = int(end_s)
            except ValueError as exc:
                raise ValueError(f"ERROR:Incorrect GFF/GTF syntax on line {line_no}") from exc

            attrs = _parse_gtf_attrs_py(attrs_raw) if is_gtf else _parse_gff3_attrs_py(attrs_raw)

            def first(k: str) -> str | None:
                vals = attrs.get(k)
                return vals[0] if vals and vals[0] else None

            if is_gtf:
                if ftype == "gene":
                    base_id = first("gene_id")
                elif ftype in ("transcript", "mRNA"):
                    base_id = first("transcript_id")
                else:
                    base_id = first("ID")
            else:
                base_id = first("ID")

            if not base_id:
                auto_counter += 1
                base_id = f"{ftype}_{auto_counter}"

            uid = make_unique(base_id)
            if is_gtf:
                if ftype == "gene":
                    gp = None
                elif ftype in ("transcript", "mRNA"):
                    gp = first("gene_id")
                else:
                    gp = first("transcript_id") or first("gene_id")
            else:
                gp = None

            if ftype not in ftype_seen:
                ftype_seen.add(ftype)
                ftypes.append(ftype)

            id_to_idx[uid] = len(features)
            gtf_parent_refs.append(gp)
            features.append(NewFeature(uid, ftype, seqid, source, strand, start, end, attrs))

        if not disable_infer_transcripts:
            tx_spans: dict[str, list] = {}
            for f in features:
                tids = f.attributes.get("transcript_id")
                if tids and tids[0] and tids[0] not in id_to_idx:
                    tid = tids[0]
                    gid = (f.attributes.get("gene_id") or [None])[0]
                    if tid not in tx_spans:
                        tx_spans[tid] = [f.seqid, f.source, f.strand, f.start, f.end, gid]
                    else:
                        tx_spans[tid][3] = min(tx_spans[tid][3], f.start)
                        tx_spans[tid][4] = max(tx_spans[tid][4], f.end)
            for tid, (seqid, source, strand, start, end, gid) in tx_spans.items():
                attrs = {}
                if gid:
                    attrs["gene_id"] = [gid]
                attrs["transcript_id"] = [tid]
                if not is_gtf:
                    attrs["ID"] = [tid]
                    if gid:
                        attrs["Parent"] = [gid]
                if "transcript" not in ftype_seen:
                    ftype_seen.add("transcript")
                    ftypes.append("transcript")
                id_to_idx[tid] = len(features)
                used_ids.add(tid)
                gtf_parent_refs.append(gid)
                features.append(NewFeature(tid, "transcript", seqid, source, strand, start, end, attrs))

        if not disable_infer_genes:
            g_spans: dict[str, list] = {}
            for f in features:
                gids = f.attributes.get("gene_id")
                if gids and gids[0] and gids[0] not in id_to_idx:
                    gid = gids[0]
                    if gid not in g_spans:
                        g_spans[gid] = [f.seqid, f.source, f.strand, f.start, f.end]
                    else:
                        g_spans[gid][3] = min(g_spans[gid][3], f.start)
                        g_spans[gid][4] = max(g_spans[gid][4], f.end)
            for gid, (seqid, source, strand, start, end) in g_spans.items():
                attrs = {"gene_id": [gid]}
                if not is_gtf:
                    attrs["ID"] = [gid]
                if "gene" not in ftype_seen:
                    ftype_seen.add("gene")
                    ftypes.append("gene")
                id_to_idx[gid] = len(features)
                used_ids.add(gid)
                gtf_parent_refs.append(None)
                features.append(NewFeature(gid, "gene", seqid, source, strand, start, end, attrs))

        n = len(features)
        direct_parents: list[list[int]] = [[] for _ in range(n)]
        direct_children: list[list[int]] = [[] for _ in range(n)]
        for i in range(n):
            if is_gtf:
                gp = gtf_parent_refs[i]
                if gp and gp in id_to_idx:
                    p_idx = id_to_idx[gp]
                    if p_idx != i and p_idx not in direct_parents[i]:
                        direct_parents[i].append(p_idx)
                        direct_children[p_idx].append(i)
            else:
                for pid in features[i].attributes.get("Parent", []):
                    if pid in id_to_idx:
                        p_idx = id_to_idx[pid]
                        if p_idx != i and p_idx not in direct_parents[i]:
                            direct_parents[i].append(p_idx)
                            direct_children[p_idx].append(i)

        return cls(fmt, features, id_to_idx, ftypes, direct_parents, direct_children)

    def __len__(self) -> int:
        return len(self.features)

    def get_feature(self, feature_id: str) -> NewFeature:
        return self.features[self.id_to_idx[feature_id]]

    def _walk(self, start_idx: int, adj: list[list[int]], level: int | None) -> list[int]:
        out: list[int] = []
        visited = {start_idx}
        q: deque[tuple[int, int]] = deque([(start_idx, 0)])
        while q:
            cur, d = q.popleft()
            if level is not None and d >= level:
                continue
            for nxt in adj[cur]:
                if nxt not in visited:
                    visited.add(nxt)
                    nd = d + 1
                    if level is None or nd == level:
                        out.append(nxt)
                    q.append((nxt, nd))
        return out

    def parents(self, feature_id: str, level: int | None = None) -> list[NewFeature]:
        if feature_id not in self.id_to_idx:
            return []
        return [self.features[i] for i in self._walk(self.id_to_idx[feature_id], self.direct_parents, level)]

    def children(self, feature_id: str, level: int | None = None) -> list[NewFeature]:
        if feature_id not in self.id_to_idx:
            return []
        return [self.features[i] for i in self._walk(self.id_to_idx[feature_id], self.direct_children, level)]

    def features_of_type(self, featuretype: str) -> list[NewFeature]:
        return [f for f in self.features if f.featuretype == featuretype]

    def build_hierarchy(self, parent_types_to_lift: list[str]) -> tuple[FeatureHierarchy, ParentOrder]:
        parent_type_set = set(parent_types_to_lift)
        selected_parents: set[int] = set()
        parent_dict: dict[str, NewFeature] = {}
        child_dict: dict[str, list[NewFeature]] = {}
        inter_dict: dict[str, NewFeature] = {}

        for i, f in enumerate(self.features):
            if not self.direct_parents[i] and f.featuretype in parent_type_set:
                selected_parents.add(i)
                clone = NewFeature(
                    f.id, f.featuretype, f.seqid, f.source, f.strand, f.start, f.end,
                    {k: list(v) for k, v in f.attributes.items()},
                )
                parent_dict[f.id] = clone
                child_dict[f.id] = []

        added_lowest: set[int] = set()
        for i, f in enumerate(self.features):
            if self.direct_children[i] or f.featuretype == "intron" or not self.direct_parents[i]:
                continue
            dp_id = self.features[self.direct_parents[i][0]].id
            for anc in self._walk(i, self.direct_parents, None):
                if anc in selected_parents:
                    attrs = {k: list(v) for k, v in f.attributes.items()}
                    if "Parent" not in attrs:
                        attrs["Parent"] = [dp_id]
                    child_dict[self.features[anc].id].append(
                        NewFeature(f.id, f.featuretype, f.seqid, f.source, f.strand, f.start, f.end, attrs)
                    )
                    added_lowest.add(i)

        for p_idx in selected_parents:
            if not self.direct_children[p_idx] and p_idx not in added_lowest:
                pid = self.features[p_idx].id
                child_dict[pid].append(parent_dict[pid])

        for i, f in enumerate(self.features):
            if self.direct_parents[i] and self.direct_children[i]:
                attrs = {k: list(v) for k, v in f.attributes.items()}
                if "Parent" not in attrs:
                    attrs["Parent"] = [self.features[self.direct_parents[i][0]].id]
                inter_dict[f.id] = NewFeature(
                    f.id, f.featuretype, f.seqid, f.source, f.strand, f.start, f.end, attrs
                )

        parent_order = ParentOrder(list(parent_dict.values()))
        return FeatureHierarchy(parent_dict, inter_dict, child_dict), parent_order
