// DingoLift: GPL-3.0 Rust-accelerated Liftoff 1.6.3 flavor.
// In-memory GFF3/GTF feature store eliminating gffutils SQLite bottlenecks.

use std::collections::VecDeque;
use std::fs::File;
use std::io::Read;
use std::path::Path;

use flate2::read::GzDecoder;
use rustc_hash::{FxHashMap, FxHashSet};

#[derive(Clone, Debug)]
pub struct FeatureRecord {
    pub id: String,
    pub featuretype: String,
    pub seqid: String,
    pub source: String,
    pub strand: String,
    pub start: i64,
    pub end: i64,
    pub score: String,
    pub frame: String,
    pub attributes: Vec<(String, Vec<String>)>,
}

impl FeatureRecord {
    pub fn get_attr(&self, key: &str) -> Option<&[String]> {
        for (k, v) in &self.attributes {
            if k == key {
                return Some(v.as_slice());
            }
        }
        None
    }

    pub fn has_attr(&self, key: &str) -> bool {
        self.attributes.iter().any(|(k, _)| k == key)
    }

    pub fn ensure_parent_attr(&mut self, parent_id: &str) {
        if !self.has_attr("Parent") {
            self.attributes
                .push(("Parent".to_string(), vec![parent_id.to_string()]));
        }
    }
}

#[derive(Clone, Debug)]
pub struct HierarchyData {
    pub parents: Vec<FeatureRecord>,
    pub intermediates: Vec<FeatureRecord>,
    pub children: Vec<(String, Vec<FeatureRecord>)>,
    pub parent_order: Vec<String>,
}

#[derive(Clone, Debug)]
pub struct GffStore {
    pub fmt: String,
    pub features: Vec<FeatureRecord>,
    pub id_to_idx: FxHashMap<String, usize>,
    pub featuretypes: Vec<String>,
    pub direct_parents: Vec<Vec<usize>>,
    pub direct_children: Vec<Vec<usize>>,
}

fn read_file_bytes_auto_gz(path: &Path) -> Result<Vec<u8>, String> {
    let mut file = File::open(path)
        .map_err(|e| format!("Failed to open annotation file '{}': {}", path.display(), e))?;
    let mut raw = Vec::new();
    file.read_to_end(&mut raw)
        .map_err(|e| format!("Failed to read annotation file '{}': {}", path.display(), e))?;
    if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
        let mut dec = GzDecoder::new(&raw[..]);
        let mut out = Vec::with_capacity(raw.len() * 3);
        dec.read_to_end(&mut out)
            .map_err(|e| format!("Failed to decompress gzip annotation '{}': {}", path.display(), e))?;
        Ok(out)
    } else {
        Ok(raw)
    }
}

fn detect_format(text: &str) -> &'static str {
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with("##gff-version") && trimmed.contains('3') {
            return "gff3";
        }
        if trimmed.starts_with('#') {
            continue;
        }
        let mut fields = trimmed.split('\t');
        let col9 = fields.nth(8).unwrap_or("");
        if let Some(eq_pos) = col9.find('=') {
            if let Some(quote_pos) = col9.find('"') {
                if eq_pos < quote_pos {
                    return "gff3";
                }
            } else {
                return "gff3";
            }
        }
        if col9.contains('"') || col9.contains("gene_id ") || col9.contains("transcript_id ") {
            return "gtf";
        }
        return "gff3";
    }
    "gff3"
}

fn parse_gff3_attributes(raw: &str) -> Vec<(String, Vec<String>)> {
    let mut attrs: Vec<(String, Vec<String>)> = Vec::new();
    let mut key_pos: FxHashMap<String, usize> = FxHashMap::default();
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "." {
        return attrs;
    }
    for part in trimmed.split(';') {
        let item = part.trim();
        if item.is_empty() {
            continue;
        }
        if let Some(eq_idx) = item.find('=') {
            let key = item[..eq_idx].trim();
            let val_str = item[eq_idx + 1..].trim();
            if key.is_empty() {
                continue;
            }
            let vals: Vec<String> = val_str.split(',').map(|s| s.to_string()).collect();
            if let Some(&idx) = key_pos.get(key) {
                attrs[idx].1.extend(vals);
            } else {
                let idx = attrs.len();
                key_pos.insert(key.to_string(), idx);
                attrs.push((key.to_string(), vals));
            }
        }
    }
    attrs
}

fn parse_gtf_attributes(raw: &str) -> Vec<(String, Vec<String>)> {
    let mut attrs: Vec<(String, Vec<String>)> = Vec::new();
    let mut key_pos: FxHashMap<String, usize> = FxHashMap::default();
    let bytes = raw.as_bytes();
    let n = bytes.len();
    let mut i = 0;

    while i < n {
        while i < n && (bytes[i].is_ascii_whitespace() || bytes[i] == b';') {
            i += 1;
        }
        if i >= n {
            break;
        }
        let key_start = i;
        while i < n && !bytes[i].is_ascii_whitespace() && bytes[i] != b';' && bytes[i] != b'=' {
            i += 1;
        }
        let key = &raw[key_start..i];
        while i < n && (bytes[i].is_ascii_whitespace() || bytes[i] == b'=') {
            i += 1;
        }
        if i >= n || key.is_empty() {
            break;
        }
        let val = if bytes[i] == b'"' {
            i += 1;
            let vstart = i;
            while i < n && bytes[i] != b'"' {
                i += 1;
            }
            let s = &raw[vstart..i];
            if i < n && bytes[i] == b'"' {
                i += 1;
            }
            s.to_string()
        } else {
            let vstart = i;
            while i < n && bytes[i] != b';' {
                i += 1;
            }
            raw[vstart..i].trim().to_string()
        };
        if let Some(&idx) = key_pos.get(key) {
            attrs[idx].1.push(val);
        } else {
            let idx = attrs.len();
            key_pos.insert(key.to_string(), idx);
            attrs.push((key.to_string(), vec![val]));
        }
        while i < n && bytes[i] != b';' {
            i += 1;
        }
        if i < n && bytes[i] == b';' {
            i += 1;
        }
    }
    attrs
}

fn make_unique_id(
    base: &str,
    used_ids: &mut FxHashSet<String>,
    suffix_map: &mut FxHashMap<String, usize>,
) -> String {
    if !used_ids.contains(base) {
        used_ids.insert(base.to_string());
        return base.to_string();
    }
    let counter = suffix_map.entry(base.to_string()).or_insert(0);
    loop {
        *counter += 1;
        let candidate = format!("{}_{}", base, *counter);
        if !used_ids.contains(&candidate) {
            used_ids.insert(candidate.clone());
            return candidate;
        }
    }
}

impl GffStore {
    pub fn from_file(
        path: &Path,
        disable_infer_transcripts: bool,
        disable_infer_genes: bool,
    ) -> Result<Self, String> {
        let bytes = read_file_bytes_auto_gz(path)?;
        let text = String::from_utf8(bytes)
            .map_err(|e| format!("Invalid UTF-8 in annotation '{}': {}", path.display(), e))?;
        Self::from_str(&text, disable_infer_transcripts, disable_infer_genes)
    }

    pub fn from_str(
        text: &str,
        disable_infer_transcripts: bool,
        disable_infer_genes: bool,
    ) -> Result<Self, String> {
        let fmt = detect_format(text).to_string();
        let is_gtf = fmt == "gtf";

        let mut features: Vec<FeatureRecord> = Vec::with_capacity(text.len() / 80);
        let mut id_to_idx: FxHashMap<String, usize> = FxHashMap::default();
        let mut used_ids: FxHashSet<String> = FxHashSet::default();
        let mut suffix_map: FxHashMap<String, usize> = FxHashMap::default();
        let mut featuretype_set: FxHashSet<String> = FxHashSet::default();
        let mut featuretypes: Vec<String> = Vec::new();
        let mut gtf_parent_refs: Vec<Option<String>> = Vec::new();

        let mut auto_counter: usize = 0;

        for (line_idx, raw_line) in text.lines().enumerate() {
            let line = raw_line.trim_end_matches('\r');
            if line.is_empty() {
                continue;
            }
            if line.starts_with("##FASTA") {
                break;
            }
            if line.starts_with('#') {
                continue;
            }

            let mut cols = line.split('\t');
            let seqid = cols.next();
            let source = cols.next();
            let featuretype = cols.next();
            let start_s = cols.next();
            let end_s = cols.next();
            let score = cols.next();
            let strand = cols.next();
            let frame = cols.next();
            let attrs_raw = cols.next();
            let extra = cols.next();

            if extra.is_some() || attrs_raw.is_none() {
                return Err(format!(
                    "ERROR:Incorrect GFF/GTF syntax on line {}",
                    line_idx + 1
                ));
            }

            let start: i64 = start_s.unwrap().trim().parse().map_err(|_| {
                format!("ERROR:Incorrect GFF/GTF syntax on line {}", line_idx + 1)
            })?;
            let end: i64 = end_s.unwrap().trim().parse().map_err(|_| {
                format!("ERROR:Incorrect GFF/GTF syntax on line {}", line_idx + 1)
            })?;

            let ftype = featuretype.unwrap().to_string();
            let attrs = if is_gtf {
                parse_gtf_attributes(attrs_raw.unwrap())
            } else {
                parse_gff3_attributes(attrs_raw.unwrap())
            };

            let get_first = |k: &str| -> Option<String> {
                attrs
                    .iter()
                    .find(|(ak, _)| ak == k)
                    .and_then(|(_, v)| v.first())
                    .cloned()
                    .filter(|s| !s.is_empty())
            };

            let base_id = if is_gtf {
                if ftype == "gene" {
                    get_first("gene_id").unwrap_or_else(|| {
                        auto_counter += 1;
                        format!("{}_{}", ftype, auto_counter)
                    })
                } else if ftype == "transcript" || ftype == "mRNA" {
                    get_first("transcript_id").unwrap_or_else(|| {
                        auto_counter += 1;
                        format!("{}_{}", ftype, auto_counter)
                    })
                } else {
                    get_first("ID").unwrap_or_else(|| {
                        auto_counter += 1;
                        format!("{}_{}", ftype, auto_counter)
                    })
                }
            } else {
                get_first("ID").unwrap_or_else(|| {
                    auto_counter += 1;
                    format!("{}_{}", ftype, auto_counter)
                })
            };

            let unique_id = make_unique_id(&base_id, &mut used_ids, &mut suffix_map);

            let gtf_parent = if is_gtf {
                if ftype == "gene" {
                    None
                } else if ftype == "transcript" || ftype == "mRNA" {
                    get_first("gene_id")
                } else {
                    get_first("transcript_id").or_else(|| get_first("gene_id"))
                }
            } else {
                None
            };

            if featuretype_set.insert(ftype.clone()) {
                featuretypes.push(ftype.clone());
            }

            let idx = features.len();
            id_to_idx.insert(unique_id.clone(), idx);
            gtf_parent_refs.push(gtf_parent);
            features.push(FeatureRecord {
                id: unique_id,
                featuretype: ftype,
                seqid: seqid.unwrap().to_string(),
                source: source.unwrap().to_string(),
                strand: strand.unwrap().to_string(),
                start,
                end,
                score: score.unwrap().to_string(),
                frame: frame.unwrap().to_string(),
                attributes: attrs,
            });
        }

        // Optional inference of missing transcripts (-infer_transcripts)
        if !disable_infer_transcripts {
            struct SpanInfo {
                seqid: String,
                source: String,
                strand: String,
                start: i64,
                end: i64,
                gene_id: Option<String>,
            }
            let mut tx_spans: FxHashMap<String, SpanInfo> = FxHashMap::default();
            let mut tx_order: Vec<String> = Vec::new();
            for f in &features {
                if let Some(tids) = f.get_attr("transcript_id") {
                    if let Some(tid) = tids.first() {
                        if !tid.is_empty() && !id_to_idx.contains_key(tid) {
                            let gid = f
                                .get_attr("gene_id")
                                .and_then(|v| v.first())
                                .cloned();
                            tx_spans
                                .entry(tid.clone())
                                .and_modify(|s| {
                                    if f.start < s.start {
                                        s.start = f.start;
                                    }
                                    if f.end > s.end {
                                        s.end = f.end;
                                    }
                                })
                                .or_insert_with(|| {
                                    tx_order.push(tid.clone());
                                    SpanInfo {
                                        seqid: f.seqid.clone(),
                                        source: f.source.clone(),
                                        strand: f.strand.clone(),
                                        start: f.start,
                                        end: f.end,
                                        gene_id: gid,
                                    }
                                });
                        }
                    }
                }
            }
            for tid in tx_order {
                if let Some(info) = tx_spans.remove(&tid) {
                    let mut attrs = Vec::new();
                    if let Some(ref gid) = info.gene_id {
                        attrs.push(("gene_id".to_string(), vec![gid.clone()]));
                    }
                    attrs.push(("transcript_id".to_string(), vec![tid.clone()]));
                    if !is_gtf {
                        attrs.push(("ID".to_string(), vec![tid.clone()]));
                        if let Some(ref gid) = info.gene_id {
                            attrs.push(("Parent".to_string(), vec![gid.clone()]));
                        }
                    }
                    let ftype = "transcript".to_string();
                    if featuretype_set.insert(ftype.clone()) {
                        featuretypes.push(ftype.clone());
                    }
                    let idx = features.len();
                    id_to_idx.insert(tid.clone(), idx);
                    used_ids.insert(tid.clone());
                    gtf_parent_refs.push(info.gene_id.clone());
                    features.push(FeatureRecord {
                        id: tid,
                        featuretype: ftype,
                        seqid: info.seqid,
                        source: info.source,
                        strand: info.strand,
                        start: info.start,
                        end: info.end,
                        score: ".".to_string(),
                        frame: ".".to_string(),
                        attributes: attrs,
                    });
                }
            }
        }

        // Optional inference of missing genes (-infer_genes)
        if !disable_infer_genes {
            struct GeneSpan {
                seqid: String,
                source: String,
                strand: String,
                start: i64,
                end: i64,
            }
            let mut gene_spans: FxHashMap<String, GeneSpan> = FxHashMap::default();
            let mut gene_order: Vec<String> = Vec::new();
            for f in &features {
                if let Some(gids) = f.get_attr("gene_id") {
                    if let Some(gid) = gids.first() {
                        if !gid.is_empty() && !id_to_idx.contains_key(gid) {
                            gene_spans
                                .entry(gid.clone())
                                .and_modify(|s| {
                                    if f.start < s.start {
                                        s.start = f.start;
                                    }
                                    if f.end > s.end {
                                        s.end = f.end;
                                    }
                                })
                                .or_insert_with(|| {
                                    gene_order.push(gid.clone());
                                    GeneSpan {
                                        seqid: f.seqid.clone(),
                                        source: f.source.clone(),
                                        strand: f.strand.clone(),
                                        start: f.start,
                                        end: f.end,
                                    }
                                });
                        }
                    }
                }
            }
            for gid in gene_order {
                if let Some(info) = gene_spans.remove(&gid) {
                    let mut attrs = vec![("gene_id".to_string(), vec![gid.clone()])];
                    if !is_gtf {
                        attrs.push(("ID".to_string(), vec![gid.clone()]));
                    }
                    let ftype = "gene".to_string();
                    if featuretype_set.insert(ftype.clone()) {
                        featuretypes.push(ftype.clone());
                    }
                    let idx = features.len();
                    id_to_idx.insert(gid.clone(), idx);
                    used_ids.insert(gid.clone());
                    gtf_parent_refs.push(None);
                    features.push(FeatureRecord {
                        id: gid,
                        featuretype: ftype,
                        seqid: info.seqid,
                        source: info.source,
                        strand: info.strand,
                        start: info.start,
                        end: info.end,
                        score: ".".to_string(),
                        frame: ".".to_string(),
                        attributes: attrs,
                    });
                }
            }
        }

        // Build direct parent/child edges
        let n = features.len();
        let mut direct_parents: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut direct_children: Vec<Vec<usize>> = vec![Vec::new(); n];

        for i in 0..n {
            if is_gtf {
                if let Some(ref p_id) = gtf_parent_refs[i] {
                    if let Some(&p_idx) = id_to_idx.get(p_id) {
                        if p_idx != i && !direct_parents[i].contains(&p_idx) {
                            direct_parents[i].push(p_idx);
                            direct_children[p_idx].push(i);
                        }
                    }
                }
            } else if let Some(parents) = features[i].get_attr("Parent") {
                for p_id in parents {
                    if let Some(&p_idx) = id_to_idx.get(p_id) {
                        if p_idx != i && !direct_parents[i].contains(&p_idx) {
                            direct_parents[i].push(p_idx);
                            direct_children[p_idx].push(i);
                        }
                    }
                }
            }
        }

        Ok(Self {
            fmt,
            features,
            id_to_idx,
            featuretypes,
            direct_parents,
            direct_children,
        })
    }

    pub fn ancestors(&self, idx: usize, level: Option<usize>) -> Vec<usize> {
        let mut result = Vec::new();
        let mut visited: FxHashSet<usize> = FxHashSet::default();
        let mut queue: VecDeque<(usize, usize)> = VecDeque::new();
        visited.insert(idx);
        queue.push_back((idx, 0));
        while let Some((cur, depth)) = queue.pop_front() {
            if let Some(target_level) = level {
                if depth >= target_level {
                    continue;
                }
            }
            for &p in &self.direct_parents[cur] {
                if visited.insert(p) {
                    let next_depth = depth + 1;
                    if level.is_none() || level == Some(next_depth) {
                        result.push(p);
                    }
                    queue.push_back((p, next_depth));
                }
            }
        }
        result
    }

    pub fn descendants(&self, idx: usize, level: Option<usize>) -> Vec<usize> {
        let mut result = Vec::new();
        let mut visited: FxHashSet<usize> = FxHashSet::default();
        let mut queue: VecDeque<(usize, usize)> = VecDeque::new();
        visited.insert(idx);
        queue.push_back((idx, 0));
        while let Some((cur, depth)) = queue.pop_front() {
            if let Some(target_level) = level {
                if depth >= target_level {
                    continue;
                }
            }
            for &c in &self.direct_children[cur] {
                if visited.insert(c) {
                    let next_depth = depth + 1;
                    if level.is_none() || level == Some(next_depth) {
                        result.push(c);
                    }
                    queue.push_back((c, next_depth));
                }
            }
        }
        result
    }

    pub fn build_hierarchy(&self, parent_types_to_lift: &[String]) -> HierarchyData {
        let n = self.features.len();
        let parent_type_set: FxHashSet<&str> =
            parent_types_to_lift.iter().map(|s| s.as_str()).collect();

        let mut selected_parent_set: FxHashSet<usize> = FxHashSet::default();
        let mut parents: Vec<FeatureRecord> = Vec::new();
        let mut child_buckets: FxHashMap<usize, Vec<FeatureRecord>> = FxHashMap::default();

        // Highest parents: features with no parents
        for i in 0..n {
            if self.direct_parents[i].is_empty()
                && parent_type_set.contains(self.features[i].featuretype.as_str())
            {
                selected_parent_set.insert(i);
                parents.push(self.features[i].clone());
                child_buckets.insert(i, Vec::new());
            }
        }

        // Lowest children: features with no children
        let mut added_lowest: FxHashSet<usize> = FxHashSet::default();
        for i in 0..n {
            if !self.direct_children[i].is_empty() {
                continue;
            }
            if self.features[i].featuretype == "intron" {
                continue;
            }
            if self.direct_parents[i].is_empty() {
                continue;
            }
            let ancs = self.ancestors(i, None);
            let direct_parent_id = self.direct_parents[i]
                .first()
                .map(|&p| self.features[p].id.as_str())
                .unwrap_or("");
            for anc in ancs {
                if selected_parent_set.contains(&anc) {
                    let mut child = self.features[i].clone();
                    if !direct_parent_id.is_empty() {
                        child.ensure_parent_attr(direct_parent_id);
                    }
                    if let Some(bucket) = child_buckets.get_mut(&anc) {
                        bucket.push(child);
                    }
                    added_lowest.insert(i);
                }
            }
        }

        // Single-level features (parents with no children)
        for &p_idx in &selected_parent_set {
            if self.direct_children[p_idx].is_empty() && !added_lowest.contains(&p_idx) {
                if let Some(bucket) = child_buckets.get_mut(&p_idx) {
                    bucket.push(self.features[p_idx].clone());
                }
            }
        }

        // Intermediates: features with both parent and child
        let mut intermediates: Vec<FeatureRecord> = Vec::new();
        for i in 0..n {
            if !self.direct_parents[i].is_empty() && !self.direct_children[i].is_empty() {
                let mut rec = self.features[i].clone();
                if let Some(&dp) = self.direct_parents[i].first() {
                    rec.ensure_parent_attr(&self.features[dp].id);
                }
                intermediates.push(rec);
            }
        }

        // Parent order sorted by (seqid, start), matching liftoff_utils.find_parent_order
        let mut parent_sort_refs: Vec<(&str, i64, &str)> = parents
            .iter()
            .map(|p| (p.seqid.as_str(), p.start, p.id.as_str()))
            .collect();
        parent_sort_refs.sort_by(|a, b| a.0.cmp(b.0).then_with(|| a.1.cmp(&b.1)));
        let parent_order: Vec<String> = parent_sort_refs
            .into_iter()
            .map(|(_, _, id)| id.to_string())
            .collect();

        let mut children: Vec<(String, Vec<FeatureRecord>)> = Vec::with_capacity(parents.len());
        for p in &parents {
            let p_idx = self.id_to_idx[&p.id];
            let bucket = child_buckets.remove(&p_idx).unwrap_or_default();
            children.push((p.id.clone(), bucket));
        }

        HierarchyData {
            parents,
            intermediates,
            children,
            parent_order,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gff3_hierarchy_and_create_unique() {
        let gff = "\
##gff-version 3
chr1\tsrc\tgene\t100\t500\t.\t+\t.\tID=G1;Name=G1
chr1\tsrc\tmRNA\t100\t500\t.\t+\t.\tID=T1;Parent=G1
chr1\tsrc\texon\t100\t200\t.\t+\t.\tID=E1;Parent=T1
chr1\tsrc\texon\t300\t500\t.\t+\t.\tID=E1;Parent=T1
chr1\tsrc\tCDS\t120\t200\t.\t+\t0\tID=C1;Parent=T1
chr1\tsrc\tintron\t201\t299\t.\t+\t.\tID=I1;Parent=T1
chr1\tsrc\tgene\t600\t900\t.\t-\t.\tID=G2
";
        let store = GffStore::from_str(gff, true, true).unwrap();
        assert_eq!(store.fmt, "gff3");
        assert!(store.id_to_idx.contains_key("E1"));
        assert!(store.id_to_idx.contains_key("E1_1"));

        let h = store.build_hierarchy(&["gene".to_string()]);
        assert_eq!(h.parents.len(), 2);
        assert_eq!(h.intermediates.len(), 1);
        assert_eq!(h.intermediates[0].id, "T1");
        assert_eq!(h.parent_order, vec!["G1", "G2"]);

        let g1_children = &h.children.iter().find(|(k, _)| k == "G1").unwrap().1;
        // Intron must be excluded, leaving E1, E1_1, C1
        assert_eq!(g1_children.len(), 3);

        // Single-level gene G2 must contain itself as child
        let g2_children = &h.children.iter().find(|(k, _)| k == "G2").unwrap().1;
        assert_eq!(g2_children.len(), 1);
        assert_eq!(g2_children[0].id, "G2");
    }

    #[test]
    fn test_gtf_hierarchy_and_inference() {
        let gtf = "\
chrA\tsim\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
chrA\tsim\texon\t300\t450\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";
chrA\tsim\tCDS\t110\t200\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\";
";
        let store = GffStore::from_str(gtf, false, false).unwrap();
        assert_eq!(store.fmt, "gtf");
        assert!(store.id_to_idx.contains_key("G1"));
        assert!(store.id_to_idx.contains_key("T1"));
        let h = store.build_hierarchy(&["gene".to_string()]);
        assert_eq!(h.parents.len(), 1);
        assert_eq!(h.parents[0].start, 100);
        assert_eq!(h.parents[0].end, 450);
        assert_eq!(h.intermediates.len(), 1);
        assert_eq!(h.children[0].1.len(), 3);
        assert_eq!(
            h.children[0].1[0].get_attr("Parent"),
            Some(&["T1".to_string()][..])
        );
    }

    #[test]
    fn test_syntax_error_line_number() {
        let bad = "##gff-version 3\nchr1\tsrc\tgene\t100\n";
        let err = GffStore::from_str(bad, true, true).unwrap_err();
        assert!(err.contains("line 2"), "unexpected error: {}", err);
    }
}
