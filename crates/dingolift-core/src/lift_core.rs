// DingoLift: GPL-3.0 Rust-accelerated Liftoff 1.6.3 flavor.
// Fast FASTA slicing, SAM/PAF CIGAR projection, alignment DAG shortest path,
// CDS/ORF verification, and semi-global affine-gap polish alignment.

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use flate2::read::GzDecoder;
use memchr::memchr;
use memmap2::Mmap;
use rayon::prelude::*;
use rustc_hash::FxHashMap;

// ---------------------------------------------------------------------------
// 1. Zero-copy mmap / gzipped FASTA reader
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct FaiEntry {
    pub length: usize,
    pub offset: u64,
    pub line_bases: usize,
    pub line_width: usize,
}

enum FastaBacking {
    Mmap {
        mmap: Mmap,
        index: FxHashMap<String, FaiEntry>,
        order: Vec<String>,
    },
    Memory {
        seqs: FxHashMap<String, Vec<u8>>,
        order: Vec<String>,
    },
}

pub struct FastaReader {
    backing: FastaBacking,
}

impl FastaReader {
    pub fn open(path: &Path) -> Result<Self, String> {
        let mut head = [0u8; 2];
        let mut f = File::open(path)
            .map_err(|e| format!("Failed to open FASTA '{}': {}", path.display(), e))?;
        let n_read = f
            .read(&mut head)
            .map_err(|e| format!("Failed to read FASTA '{}': {}", path.display(), e))?;
        if n_read >= 2 && head[0] == 0x1f && head[1] == 0x8b {
            return Self::open_gzip(path);
        }

        let meta = f
            .metadata()
            .map_err(|e| format!("Failed to stat FASTA '{}': {}", path.display(), e))?;
        if meta.len() == 0 {
            return Ok(Self {
                backing: FastaBacking::Memory {
                    seqs: FxHashMap::default(),
                    order: Vec::new(),
                },
            });
        }

        let mmap = unsafe {
            Mmap::map(&f)
                .map_err(|e| format!("Failed to mmap FASTA '{}': {}", path.display(), e))?
        };

        // Try existing sibling .fai first (read-only, never pollutes input dir)
        let fai_path = Path::new(&format!("{}.fai", path.display())).to_path_buf();
        if fai_path.exists() {
            if let Ok((index, order)) = parse_fai_file(&fai_path) {
                return Ok(Self {
                    backing: FastaBacking::Mmap { mmap, index, order },
                });
            }
        }

        // Build .fai in memory via single SIMD memchr pass
        let (index, order) = index_plain_fasta_bytes(&mmap)?;
        Ok(Self {
            backing: FastaBacking::Mmap { mmap, index, order },
        })
    }

    fn open_gzip(path: &Path) -> Result<Self, String> {
        let f = File::open(path)
            .map_err(|e| format!("Failed to open gzip FASTA '{}': {}", path.display(), e))?;
        let mut reader = BufReader::with_capacity(256 * 1024, GzDecoder::new(f));
        let mut seqs: FxHashMap<String, Vec<u8>> = FxHashMap::default();
        let mut order: Vec<String> = Vec::new();
        let mut current_name: Option<String> = None;
        let mut current_seq: Vec<u8> = Vec::new();
        let mut line = Vec::with_capacity(1024);

        loop {
            line.clear();
            let n = reader
                .read_until(b'\n', &mut line)
                .map_err(|e| format!("Failed to read gzip FASTA '{}': {}", path.display(), e))?;
            if n == 0 {
                break;
            }
            if line[0] == b'>' {
                if let Some(name) = current_name.take() {
                    order.push(name.clone());
                    seqs.insert(name, std::mem::take(&mut current_seq));
                }
                let header = std::str::from_utf8(&line[1..])
                    .map_err(|e| format!("Invalid UTF-8 FASTA header: {}", e))?;
                let name = header
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string();
                current_name = Some(name);
            } else {
                let mut end = line.len();
                while end > 0 && (line[end - 1] == b'\n' || line[end - 1] == b'\r') {
                    end -= 1;
                }
                current_seq.extend_from_slice(&line[..end]);
            }
        }
        if let Some(name) = current_name {
            order.push(name.clone());
            seqs.insert(name, current_seq);
        }

        Ok(Self {
            backing: FastaBacking::Memory { seqs, order },
        })
    }

    pub fn chrom_names(&self) -> &[String] {
        match &self.backing {
            FastaBacking::Mmap { order, .. } => order,
            FastaBacking::Memory { order, .. } => order,
        }
    }

    pub fn chrom_len(&self, chrom: &str) -> Option<usize> {
        match &self.backing {
            FastaBacking::Mmap { index, .. } => index.get(chrom).map(|e| e.length),
            FastaBacking::Memory { seqs, .. } => seqs.get(chrom).map(|s| s.len()),
        }
    }

    pub fn total_length(&self) -> usize {
        match &self.backing {
            FastaBacking::Mmap { index, .. } => index.values().map(|e| e.length).sum(),
            FastaBacking::Memory { seqs, .. } => seqs.values().map(|s| s.len()).sum(),
        }
    }

    /// Fetch 0-based half-open slice [start0, end0) of `chrom` into `out`.
    pub fn fetch_into(&self, chrom: &str, start0: usize, end0: usize, out: &mut Vec<u8>) -> Result<(), String> {
        match &self.backing {
            FastaBacking::Mmap { mmap, index, .. } => {
                let entry = index
                    .get(chrom)
                    .ok_or_else(|| format!("Chromosome '{}' not found in FASTA", chrom))?;
                let s = start0.min(entry.length);
                let e = end0.min(entry.length);
                if s >= e {
                    return Ok(());
                }
                let needed = e - s;
                out.reserve(needed);
                if entry.line_bases == 0 || entry.line_width == entry.line_bases {
                    let b0 = entry.offset as usize + s;
                    let b1 = (entry.offset as usize + e).min(mmap.len());
                    out.extend_from_slice(&mmap[b0..b1]);
                    return Ok(());
                }
                let mut pos = s;
                while pos < e {
                    let line_idx = pos / entry.line_bases;
                    let col = pos % entry.line_bases;
                    let take = (entry.line_bases - col).min(e - pos);
                    let byte_off = entry.offset as usize + line_idx * entry.line_width + col;
                    let byte_end = (byte_off + take).min(mmap.len());
                    out.extend_from_slice(&mmap[byte_off..byte_end]);
                    pos += take;
                }
                Ok(())
            }
            FastaBacking::Memory { seqs, .. } => {
                let seq = seqs
                    .get(chrom)
                    .ok_or_else(|| format!("Chromosome '{}' not found in FASTA", chrom))?;
                let s = start0.min(seq.len());
                let e = end0.min(seq.len());
                if s < e {
                    out.extend_from_slice(&seq[s..e]);
                }
                Ok(())
            }
        }
    }

    pub fn fetch(&self, chrom: &str, start0: usize, end0: usize) -> Result<Vec<u8>, String> {
        let mut out = Vec::new();
        self.fetch_into(chrom, start0, end0, &mut out)?;
        Ok(out)
    }
}

fn parse_fai_file(path: &Path) -> Result<(FxHashMap<String, FaiEntry>, Vec<String>), String> {
    let f = File::open(path).map_err(|e| e.to_string())?;
    let reader = BufReader::new(f);
    let mut index = FxHashMap::default();
    let mut order = Vec::new();
    for line in reader.lines() {
        let line = line.map_err(|e| e.to_string())?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 5 {
            return Err("Malformed .fai line".to_string());
        }
        let name = cols[0].to_string();
        let entry = FaiEntry {
            length: cols[1].parse().map_err(|_| "bad fai length")?,
            offset: cols[2].parse().map_err(|_| "bad fai offset")?,
            line_bases: cols[3].parse().map_err(|_| "bad fai line_bases")?,
            line_width: cols[4].parse().map_err(|_| "bad fai line_width")?,
        };
        order.push(name.clone());
        index.insert(name, entry);
    }
    Ok((index, order))
}

fn index_plain_fasta_bytes(data: &[u8]) -> Result<(FxHashMap<String, FaiEntry>, Vec<String>), String> {
    let mut index: FxHashMap<String, FaiEntry> = FxHashMap::default();
    let mut order: Vec<String> = Vec::new();
    let mut pos: usize = 0;
    let n = data.len();

    let mut cur_name: Option<String> = None;
    let mut cur_offset: u64 = 0;
    let mut cur_len: usize = 0;
    let mut cur_line_bases: usize = 0;
    let mut cur_line_width: usize = 0;
    let mut saw_seq_line = false;

    while pos < n {
        let nl = memchr(b'\n', &data[pos..]).map(|i| pos + i);
        let line_end = nl.unwrap_or(n);
        let raw_width = if nl.is_some() {
            line_end - pos + 1
        } else {
            line_end - pos
        };
        let mut content_end = line_end;
        if content_end > pos && data[content_end - 1] == b'\r' {
            content_end -= 1;
        }
        let line = &data[pos..content_end];

        if !line.is_empty() && line[0] == b'>' {
            if let Some(name) = cur_name.take() {
                order.push(name.clone());
                index.insert(
                    name,
                    FaiEntry {
                        length: cur_len,
                        offset: cur_offset,
                        line_bases: cur_line_bases,
                        line_width: cur_line_width,
                    },
                );
            }
            let hdr = std::str::from_utf8(&line[1..])
                .map_err(|e| format!("Invalid UTF-8 FASTA header: {}", e))?;
            let name = hdr.split_whitespace().next().unwrap_or("").to_string();
            cur_name = Some(name);
            cur_offset = (pos + raw_width) as u64;
            cur_len = 0;
            cur_line_bases = 0;
            cur_line_width = 0;
            saw_seq_line = false;
        } else if cur_name.is_some() && !line.is_empty() {
            if !saw_seq_line {
                cur_offset = pos as u64;
                cur_line_bases = line.len();
                cur_line_width = raw_width;
                saw_seq_line = true;
            }
            cur_len += line.len();
        }
        pos += raw_width;
    }

    if let Some(name) = cur_name {
        order.push(name.clone());
        index.insert(
            name,
            FaiEntry {
                length: cur_len,
                offset: cur_offset,
                line_bases: cur_line_bases,
                line_width: cur_line_width,
            },
        );
    }

    Ok((index, order))
}

/// Extract gene sequences with optional flank into FASTA file; returns updated (id, start, end).
pub fn extract_gene_sequences(
    fasta_path: &Path,
    parents: &[(String, String, i64, i64)],
    chrom_filter: Option<&str>,
    flank: f64,
    out_path: &Path,
    append: bool,
) -> Result<Vec<(String, i64, i64)>, String> {
    let reader = FastaReader::open(fasta_path)?;
    let file = if append {
        OpenOptions::new()
            .create(true)
            .append(true)
            .open(out_path)
            .map_err(|e| format!("Failed to open '{}': {}", out_path.display(), e))?
    } else {
        File::create(out_path)
            .map_err(|e| format!("Failed to create '{}': {}", out_path.display(), e))?
    };
    let mut writer = BufWriter::with_capacity(256 * 1024, file);
    let mut updated = Vec::with_capacity(parents.len());
    let mut seq_buf: Vec<u8> = Vec::with_capacity(8192);

    for (gene_id, seqid, start, end) in parents {
        if let Some(cf) = chrom_filter {
            if seqid != cf {
                continue;
            }
        }
        let chrom_len = reader
            .chrom_len(seqid)
            .ok_or_else(|| format!("Reference contig '{}' not found in FASTA", seqid))?
            as i64;
        let (new_start, new_end) = if flank == 0.0 {
            (*start, *end)
        } else {
            let gene_len = (*end - *start + 1) as f64;
            let ns = (*start as f64 - flank * gene_len)
                .max(1.0)
                .round_ties_even() as i64;
            let ne = (*end as f64 + flank * gene_len)
                .min(chrom_len as f64)
                .round_ties_even() as i64;
            (ns, ne)
        };
        seq_buf.clear();
        let s0 = (new_start - 1).max(0) as usize;
        let e0 = new_end.max(0) as usize;
        reader.fetch_into(seqid, s0, e0, &mut seq_buf)?;
        writer
            .write_all(b">")
            .and_then(|_| writer.write_all(gene_id.as_bytes()))
            .and_then(|_| writer.write_all(b"\n"))
            .and_then(|_| writer.write_all(&seq_buf))
            .and_then(|_| writer.write_all(b"\n"))
            .map_err(|e| format!("Failed writing gene FASTA: {}", e))?;
        updated.push((gene_id.clone(), new_start, new_end));
    }
    writer
        .flush()
        .map_err(|e| format!("Failed flushing gene FASTA: {}", e))?;
    Ok(updated)
}

// ---------------------------------------------------------------------------
// 2. SAM & PAF CIGAR parser -> AlignedBlocks (exact Liftoff semantics)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct AlignedBlock {
    pub aln_id: i64,
    pub query_name: String,
    pub reference_name: String,
    pub query_block_start: i64,
    pub query_block_end: i64,
    pub reference_block_start: i64,
    pub reference_block_end: i64,
    pub is_reverse: bool,
    pub mismatches: Vec<i64>,
}

#[inline]
fn count_overlap(s1: i64, e1: i64, s2: i64, e2: i64) -> i64 {
    e1.min(e2) - s1.max(s2) + 1
}

#[inline]
fn get_relative_child_coord(parent_start: i64, parent_end: i64, coord: i64, is_reverse: bool) -> i64 {
    if is_reverse {
        parent_end - coord
    } else {
        coord - parent_start
    }
}

pub fn merge_intervals(intervals: &[(i64, i64)]) -> Vec<(i64, i64)> {
    if intervals.is_empty() {
        return Vec::new();
    }
    let mut sorted = intervals.to_vec();
    sorted.sort_by_key(|x| x.0);
    let mut merged = Vec::with_capacity(sorted.len());
    merged.push(sorted[0]);
    for &(s, e) in &sorted[1..] {
        let last = merged.last_mut().unwrap();
        if s <= last.1 {
            if e > last.1 {
                last.1 = e;
            }
        } else {
            merged.push((s, e));
        }
    }
    merged
}

#[inline]
fn block_overlaps_children(
    q_start: i64,
    q_end: i64,
    is_reverse: bool,
    parent_start: i64,
    parent_end: i64,
    merged_children: &[(i64, i64)],
) -> bool {
    for &(c0, c1) in merged_children {
        let r0 = get_relative_child_coord(parent_start, parent_end, c0, is_reverse);
        let r1 = get_relative_child_coord(parent_start, parent_end, c1, is_reverse);
        let cs = r0.min(r1);
        let ce = r0.max(r1);
        if count_overlap(cs, ce, q_start, q_end) > 0 {
            return true;
        }
    }
    false
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum CigarOp {
    Match,    // = or M
    Mismatch, // X
    Ins,      // I
    Del,      // D or N
    SoftClip, // S
    HardClip, // H
    Pad,      // P
}

fn parse_cigar(cigar_str: &str) -> Result<Vec<(CigarOp, i64)>, String> {
    let mut ops = Vec::with_capacity(cigar_str.len() / 3 + 1);
    let mut num: i64 = 0;
    for b in cigar_str.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as i64;
        } else {
            let op = match b {
                b'=' | b'M' => CigarOp::Match,
                b'X' => CigarOp::Mismatch,
                b'I' => CigarOp::Ins,
                b'D' | b'N' => CigarOp::Del,
                b'S' => CigarOp::SoftClip,
                b'H' => CigarOp::HardClip,
                b'P' => CigarOp::Pad,
                _ => return Err(format!("Unexpected CIGAR op '{}'", b as char)),
            };
            ops.push((op, num));
            num = 0;
        }
    }
    Ok(ops)
}

fn extract_blocks_from_cigar(
    ops: &[(CigarOp, i64)],
    aln_id: i64,
    edited_qname: &str,
    ref_name: &str,
    ref_start: i64,
    query_start: i64,
    query_end: i64,
    is_reverse: bool,
    parent_start: i64,
    parent_end: i64,
    merged_children: &[(i64, i64)],
    search_type: &str,
) -> Vec<AlignedBlock> {
    let end_to_end = (parent_end - parent_start + 1) == (query_end - query_start);
    if search_type == "copies" && !end_to_end {
        return Vec::new();
    }

    let mut ref_block_start = ref_start;
    let mut ref_block_pos = ref_start;
    let mut q_block_start = query_start;
    let mut q_block_pos = query_start;
    let mut mismatches: Vec<i64> = Vec::new();
    let mut new_blocks: Vec<AlignedBlock> = Vec::new();

    for &(op, len) in ops {
        match op {
            CigarOp::Match | CigarOp::Mismatch => {
                if op == CigarOp::Mismatch {
                    for pos in q_block_pos..(q_block_pos + len) {
                        mismatches.push(pos);
                    }
                }
                q_block_pos += len;
                ref_block_pos += len;
                if q_block_pos == query_end {
                    let qb_end = q_block_pos - 1;
                    let rb_end = ref_block_pos - 1;
                    if block_overlaps_children(
                        q_block_start,
                        qb_end,
                        is_reverse,
                        parent_start,
                        parent_end,
                        merged_children,
                    ) {
                        new_blocks.push(AlignedBlock {
                            aln_id,
                            query_name: edited_qname.to_string(),
                            reference_name: ref_name.to_string(),
                            query_block_start: q_block_start,
                            query_block_end: qb_end,
                            reference_block_start: ref_block_start,
                            reference_block_end: rb_end,
                            is_reverse,
                            mismatches: std::mem::take(&mut mismatches),
                        });
                    }
                    break;
                }
            }
            CigarOp::Ins | CigarOp::Del => {
                let qb_end = q_block_pos - 1;
                let rb_end = ref_block_pos - 1;
                if block_overlaps_children(
                    q_block_start,
                    qb_end,
                    is_reverse,
                    parent_start,
                    parent_end,
                    merged_children,
                ) {
                    new_blocks.push(AlignedBlock {
                        aln_id,
                        query_name: edited_qname.to_string(),
                        reference_name: ref_name.to_string(),
                        query_block_start: q_block_start,
                        query_block_end: qb_end,
                        reference_block_start: ref_block_start,
                        reference_block_end: rb_end,
                        is_reverse,
                        mismatches: std::mem::take(&mut mismatches),
                    });
                } else {
                    mismatches.clear();
                }
                if op == CigarOp::Ins {
                    q_block_pos += len;
                } else {
                    ref_block_pos += len;
                }
                q_block_start = q_block_pos;
                ref_block_start = ref_block_pos;
            }
            CigarOp::SoftClip | CigarOp::HardClip | CigarOp::Pad => {}
        }
    }
    new_blocks
}

fn is_paf_line(fields: &[&str]) -> bool {
    fields.len() >= 12
        && (fields[4] == "+" || fields[4] == "-")
        && fields[1].parse::<i64>().is_ok()
        && fields[2].parse::<i64>().is_ok()
        && fields[3].parse::<i64>().is_ok()
        && fields[7].parse::<i64>().is_ok()
}

pub fn parse_alignment_files(
    paths: &[&Path],
    parent_bounds: &FxHashMap<String, (i64, i64)>,
    merged_children_map: &FxHashMap<String, Vec<(i64, i64)>>,
    search_type: &str,
) -> Result<(Vec<(String, Vec<AlignedBlock>)>, Vec<String>), String> {
    let mut merged_blocks: FxHashMap<String, Vec<AlignedBlock>> = FxHashMap::default();
    let mut key_order: Vec<String> = Vec::new();
    let mut unmapped_parents: Vec<String> = Vec::new();
    let mut saw_paf = false;
    let mut seen_paf_queries: rustc_hash::FxHashSet<String> = rustc_hash::FxHashSet::default();

    for path in paths {
        let f = File::open(path)
            .map_err(|e| format!("Failed to open alignment '{}': {}", path.display(), e))?;
        let reader = BufReader::with_capacity(256 * 1024, f);
        let mut file_blocks: FxHashMap<String, Vec<AlignedBlock>> = FxHashMap::default();
        let mut file_order: Vec<String> = Vec::new();
        let mut name_dict: FxHashMap<String, i64> = FxHashMap::default();
        let mut aln_id: i64 = 0;

        for line_res in reader.lines() {
            let line = line_res.map_err(|e| format!("Failed reading alignment: {}", e))?;
            if line.is_empty() || line.starts_with('@') {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 6 {
                continue;
            }

            if is_paf_line(&fields) {
                saw_paf = true;
                // PAF format: qname qlen qstart qend strand tname tlen tstart tend ... cg:Z:<cigar>
                let raw_qname = fields[0];
                seen_paf_queries.insert(raw_qname.to_string());
                let qlen: i64 = fields[1].parse().unwrap_or(0);
                let paf_qstart: i64 = fields[2].parse().unwrap_or(0);
                let paf_qend: i64 = fields[3].parse().unwrap_or(0);
                let is_reverse = fields[4] == "-";
                let ref_name = fields[5];
                let ref_start: i64 = fields[7].parse().unwrap_or(0);
                let cigar_str = fields[12..]
                    .iter()
                    .find_map(|tag| tag.strip_prefix("cg:Z:"));
                let Some(cigar_str) = cigar_str else {
                    continue;
                };
                let Some(&(p_start, p_end)) = parent_bounds.get(raw_qname) else {
                    continue;
                };
                let empty_slice: &[(i64, i64)] = &[];
                let merged_ch = merged_children_map
                    .get(raw_qname)
                    .map(|v| v.as_slice())
                    .unwrap_or(empty_slice);

                let edited_qname = if search_type != "copies" {
                    format!("{}_0", raw_qname)
                } else {
                    let c = name_dict.entry(raw_qname.to_string()).or_insert(0);
                    *c += 1;
                    format!("{}_{}", raw_qname, *c)
                };
                aln_id += 1;

                // Convert PAF query coordinates to SAM query coordinates (oriented along target)
                let (query_start, query_end) = if is_reverse {
                    (qlen - paf_qend, qlen - paf_qstart)
                } else {
                    (paf_qstart, paf_qend)
                };
                let ops = parse_cigar(cigar_str)?;
                let blocks = extract_blocks_from_cigar(
                    &ops,
                    aln_id,
                    &edited_qname,
                    ref_name,
                    ref_start,
                    query_start,
                    query_end,
                    is_reverse,
                    p_start,
                    p_end,
                    merged_ch,
                    search_type,
                );
                if !file_blocks.contains_key(&edited_qname) {
                    file_order.push(edited_qname.clone());
                    file_blocks.insert(edited_qname, blocks);
                } else if let Some(v) = file_blocks.get_mut(&edited_qname) {
                    v.extend(blocks);
                }
            } else {
                // SAM format: QNAME FLAG RNAME POS MAPQ CIGAR ...
                let raw_qname = fields[0];
                let flag: u16 = fields[1]
                    .parse()
                    .map_err(|_| format!("Invalid SAM flag '{}'", fields[1]))?;
                let is_unmapped = (flag & 4) != 0;
                if is_unmapped {
                    if parent_bounds.contains_key(raw_qname) {
                        unmapped_parents.push(raw_qname.to_string());
                    }
                    continue;
                }
                let ref_name = fields[2];
                let ref_start: i64 = fields[3]
                    .parse::<i64>()
                    .map_err(|_| format!("Invalid SAM POS '{}'", fields[3]))?
                    - 1;
                let cigar_str = fields[5];
                if cigar_str == "*" {
                    if parent_bounds.contains_key(raw_qname) {
                        unmapped_parents.push(raw_qname.to_string());
                    }
                    continue;
                }
                let is_reverse = (flag & 16) != 0;
                let Some(&(p_start, p_end)) = parent_bounds.get(raw_qname) else {
                    continue;
                };
                let empty_slice: &[(i64, i64)] = &[];
                let merged_ch = merged_children_map
                    .get(raw_qname)
                    .map(|v| v.as_slice())
                    .unwrap_or(empty_slice);

                let edited_qname = if search_type != "copies" {
                    format!("{}_0", raw_qname)
                } else {
                    let c = name_dict.entry(raw_qname.to_string()).or_insert(0);
                    *c += 1;
                    format!("{}_{}", raw_qname, *c)
                };
                aln_id += 1;

                let ops = parse_cigar(cigar_str)?;
                if ops.is_empty() {
                    continue;
                }
                // Match pysam query_alignment_start / query_alignment_end + hard clip shift
                let mut q_aln_start: i64 = 0;
                for &(op, len) in &ops {
                    match op {
                        CigarOp::HardClip => continue,
                        CigarOp::SoftClip => {
                            q_aln_start = len;
                            break;
                        }
                        _ => break,
                    }
                }
                let mut aligned_qlen: i64 = 0;
                for &(op, len) in &ops {
                    match op {
                        CigarOp::Match | CigarOp::Mismatch | CigarOp::Ins => aligned_qlen += len,
                        _ => {}
                    }
                }
                let mut query_start = q_aln_start;
                let mut query_end = q_aln_start + aligned_qlen;
                if ops[0].0 == CigarOp::HardClip {
                    query_start += ops[0].1;
                    query_end += ops[0].1;
                }

                let blocks = extract_blocks_from_cigar(
                    &ops,
                    aln_id,
                    &edited_qname,
                    ref_name,
                    ref_start,
                    query_start,
                    query_end,
                    is_reverse,
                    p_start,
                    p_end,
                    merged_ch,
                    search_type,
                );
                if !file_blocks.contains_key(&edited_qname) {
                    file_order.push(edited_qname.clone());
                    file_blocks.insert(edited_qname, blocks);
                } else if let Some(v) = file_blocks.get_mut(&edited_qname) {
                    v.extend(blocks);
                }
            }
        }

        // remove_alignments_without_children
        for key in file_order {
            if let Some(blocks) = file_blocks.remove(&key) {
                if blocks.is_empty() {
                    unmapped_parents.push(convert_id_to_original(&key).to_string());
                } else {
                    if !merged_blocks.contains_key(&key) {
                        key_order.push(key.clone());
                    }
                    merged_blocks.insert(key, blocks);
                }
            }
        }
    }

    // PAF omits unmapped queries; record any absent parent as unmapped outside copies/polish passes.
    if saw_paf && search_type != "copies" && search_type != "polish" {
        let existing_unmapped: rustc_hash::FxHashSet<String> =
            unmapped_parents.iter().cloned().collect();
        let mut missing: Vec<String> = parent_bounds
            .keys()
            .filter(|pid| !seen_paf_queries.contains(*pid) && !existing_unmapped.contains(*pid))
            .cloned()
            .collect();
        missing.sort();
        unmapped_parents.extend(missing);
    }

    let mut out = Vec::with_capacity(key_order.len());
    for k in key_order {
        if let Some(v) = merged_blocks.remove(&k) {
            out.push((k, v));
        }
    }
    Ok((out, unmapped_parents))
}

fn convert_id_to_original(id: &str) -> &str {
    let frag = id.split("_frag").next().unwrap_or(id);
    if let Some(pos) = frag.rfind('_') {
        &frag[..pos]
    } else {
        frag
    }
}

// ---------------------------------------------------------------------------
// 3. Exact Liftoff Alignment DAG + Dijkstra + Child Coordinate Projection
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct MappedChildCoord {
    pub child_idx: usize,
    pub seqid: String,
    pub strand: String,
    pub start: i64,
    pub end: i64,
}

#[derive(Clone, Debug)]
pub struct BestMappingResult {
    pub mapped_children: Vec<MappedChildCoord>,
    pub coverage: f64,
    pub seq_id: f64,
}

#[inline]
fn distance_difference(
    feature_ref_start: i64,
    feature_target_start: i64,
    previous_feature_ref_start: i64,
    previous_feature_target_start: i64,
    query_start: i64,
) -> i64 {
    let expected = feature_ref_start - previous_feature_ref_start;
    let actual = feature_target_start - query_start - previous_feature_target_start;
    (expected - actual).abs()
}

#[inline]
fn compute_strand(is_reverse: bool, parent_strand: &str) -> String {
    if is_reverse {
        if parent_strand == "-" {
            "+".to_string()
        } else {
            "-".to_string()
        }
    } else {
        parent_strand.to_string()
    }
}

#[inline]
fn node_overlap(u: &AlignedBlock, v: &AlignedBlock) -> i64 {
    if u.reference_name == "start" || v.reference_name == "start" {
        0
    } else {
        (u.query_block_end - v.query_block_start + 1).max(0)
    }
}

fn compute_node_weight(
    aln: &AlignedBlock,
    children_coords: &[(i64, i64)],
    parent_start: i64,
    parent_end: i64,
    mismatch_penalty: i64,
) -> i64 {
    let mut weight = 0i64;
    for &(c0, c1) in children_coords {
        let r0 = get_relative_child_coord(parent_start, parent_end, c0, aln.is_reverse);
        let r1 = get_relative_child_coord(parent_start, parent_end, c1, aln.is_reverse);
        let cs = r0.min(r1);
        let ce = r0.max(r1);
        // Binary search on sorted aln.mismatches
        let lo = aln.mismatches.partition_point(|&m| m < cs);
        let hi = aln.mismatches.partition_point(|&m| m <= ce);
        weight += (hi - lo) as i64 * mismatch_penalty;
    }
    weight
}

fn compute_edge_weight(
    from_node: &AlignedBlock,
    to_node: &AlignedBlock,
    children_coords: &[(i64, i64)],
    parent_start: i64,
    parent_end: i64,
    gap_open: i64,
    gap_extend: i64,
) -> i64 {
    let ov = node_overlap(from_node, to_node);
    let ur0 = from_node.query_block_end + 1;
    let ur1 = to_node.query_block_start + ov - 1;
    let umin = ur0.min(ur1);
    let umax = ur0.max(ur1);
    let is_rev = if from_node.reference_name == "start" {
        to_node.is_reverse
    } else {
        from_node.is_reverse
    };

    let mut unaligned_exon_bases = 0i64;
    for &(c0, c1) in children_coords {
        let r0 = get_relative_child_coord(parent_start, parent_end, c0, is_rev);
        let r1 = get_relative_child_coord(parent_start, parent_end, c1, is_rev);
        let cs = r0.min(r1);
        let ce = r0.max(r1);
        let overlap = count_overlap(cs, ce, umin, umax);
        if overlap == 1 && ur0 == ur1 + 1 && from_node.reference_name == to_node.reference_name {
            unaligned_exon_bases +=
                ((to_node.reference_block_start + ov) - from_node.reference_block_end - 1)
                    * gap_extend;
        } else {
            unaligned_exon_bases += overlap.max(0) * gap_extend;
        }
    }
    if unaligned_exon_bases > 0 {
        unaligned_exon_bases += gap_open - gap_extend;
    }
    unaligned_exon_bases
}

fn find_nearest_aligned_start(rel_start: i64, rel_end: i64, path: &[AlignedBlock]) -> i64 {
    for node in path {
        if rel_start <= node.query_block_end {
            if rel_start >= node.query_block_start {
                return rel_start;
            } else if node.query_block_start < rel_end {
                return node.query_block_start;
            }
            return -1;
        }
    }
    -1
}

fn find_nearest_aligned_end(path: &[AlignedBlock], rel_end: i64, rel_start: i64) -> i64 {
    let mut nearest_end = -1i64;
    for i in 0..path.len() {
        let node = &path[i];
        if rel_end <= node.query_block_end {
            if rel_end >= node.query_block_start {
                nearest_end = rel_end;
            } else if i > 0 && path[i - 1].query_block_end > rel_start {
                nearest_end = path[i - 1].query_block_end;
            }
            break;
        }
    }
    if nearest_end == -1 {
        if let Some(last) = path.last() {
            if last.query_block_end < rel_end && last.query_block_end > rel_start {
                nearest_end = last.query_block_end;
            }
        }
    }
    nearest_end
}

fn convert_coord(rel_coord: i64, path: &[AlignedBlock]) -> (i64, usize) {
    let mut lifted = 0i64;
    let mut idx = 0usize;
    for (i, node) in path.iter().enumerate() {
        if rel_coord >= node.query_block_start && rel_coord <= node.query_block_end {
            lifted = node.reference_block_start + (rel_coord - node.query_block_start);
            idx = i;
        }
    }
    (lifted, idx)
}

#[inline]
fn spans_forbidden_interval(
    from_node: &AlignedBlock,
    to_node: &AlignedBlock,
    parent_strand: &str,
    forbidden: &[(String, String, i64, i64)],
) -> bool {
    if forbidden.is_empty() || from_node.reference_name != to_node.reference_name {
        return false;
    }
    let ov = node_overlap(from_node, to_node);
    let q_s = from_node.reference_block_end;
    let q_e = to_node.reference_block_start + ov;
    let strand = compute_strand(from_node.is_reverse, parent_strand);
    for (f_chr, f_str, f_s, f_e) in forbidden {
        if f_chr == &from_node.reference_name && f_str == &strand {
            if count_overlap(q_s, q_e, *f_s, *f_e) > 0 {
                return true;
            }
        }
    }
    false
}

/// Exact Liftoff `find_best_mapping`: sorts alignments, constructs DAG, solves shortest path,
/// trims overlaps, and projects all child intervals to target coordinates.
#[allow(clippy::too_many_arguments)]
pub fn find_best_mapping(
    mut alignments: Vec<AlignedBlock>,
    parent_start: i64,
    parent_end: i64,
    parent_strand: &str,
    children: &[(i64, i64)],
    previous_feature_start: i64,
    previous_feature_ref_start: i64,
    previous_gene_seq: &str,
    mismatch_penalty: i64,
    gap_open: i64,
    gap_extend: i64,
    distance_factor: f64,
    forbidden_intervals: &[(String, String, i64, i64)],
) -> BestMappingResult {
    let query_length = parent_end - parent_start + 1;
    let children_coords = merge_intervals(children);

    // Filter whole alignment groups overlapping forbidden intervals (when remapping overlaps)
    if !forbidden_intervals.is_empty() {
        let mut group_bounds: FxHashMap<i64, (i64, i64, String, String)> = FxHashMap::default();
        for aln in &alignments {
            let strand = compute_strand(aln.is_reverse, parent_strand);
            group_bounds
                .entry(aln.aln_id)
                .and_modify(|g| {
                    if aln.reference_block_start < g.0 {
                        g.0 = aln.reference_block_start;
                    }
                    if aln.reference_block_end > g.1 {
                        g.1 = aln.reference_block_end;
                    }
                })
                .or_insert_with(|| {
                    (
                        aln.reference_block_start,
                        aln.reference_block_end,
                        aln.reference_name.clone(),
                        strand,
                    )
                });
        }
        alignments.retain(|aln| {
            let (ms, me, ref chrom, ref strand) = group_bounds[&aln.aln_id];
            !forbidden_intervals.iter().any(|(fc, fs, fs0, fe0)| {
                fc == chrom && fs == strand && count_overlap(ms, me, *fs0, *fe0) > 0
            })
        });
    }

    if alignments.is_empty() {
        return BestMappingResult {
            mapped_children: Vec::new(),
            coverage: 0.0,
            seq_id: 0.0,
        };
    }

    // Exact sorting sequence from find_best_mapping.py lines 42-44, 69-77
    alignments.sort_by_key(|x| x.query_block_start);
    alignments.sort_by_key(|x| {
        (
            previous_gene_seq != x.reference_name,
            distance_difference(
                parent_start,
                x.reference_block_start,
                previous_feature_ref_start,
                previous_feature_start,
                x.query_block_start,
            ),
        )
    });
    let mut order_dict: FxHashMap<i64, usize> = FxHashMap::default();
    let mut next_order = 0usize;
    for aln in &alignments {
        order_dict.entry(aln.aln_id).or_insert_with(|| {
            let o = next_order;
            next_order += 1;
            o
        });
    }
    alignments.sort_by_key(|x| (order_dict[&x.aln_id], x.query_block_start));

    // Build graph nodes: 0 = start, 1..=K = valid blocks, K+1 = end
    let start_node = AlignedBlock {
        aln_id: -1,
        query_name: "start".to_string(),
        reference_name: "start".to_string(),
        query_block_start: -1,
        query_block_end: -1,
        reference_block_start: -1,
        reference_block_end: -1,
        is_reverse: false,
        mismatches: Vec::new(),
    };
    let mut nodes: Vec<AlignedBlock> = Vec::with_capacity(alignments.len() + 2);
    let mut node_weights: Vec<i64> = Vec::with_capacity(alignments.len() + 2);
    let mut adj: Vec<Vec<(usize, i64)>> = Vec::with_capacity(alignments.len() + 2);
    nodes.push(start_node);
    node_weights.push(0);
    adj.push(Vec::new());

    let mut previous_node_id: i64 = -1;
    let mut previous_node: usize = 0;
    let mut head_nodes: Vec<usize> = Vec::new();

    for aln in alignments {
        if aln.aln_id != previous_node_id {
            previous_node = 0;
            previous_node_id = aln.aln_id;
        }
        if aln.reference_block_start == -1 {
            continue;
        }
        if previous_node != 0
            && spans_forbidden_interval(&nodes[previous_node], &aln, parent_strand, forbidden_intervals)
        {
            continue;
        }
        let node_num = nodes.len();
        if previous_node == 0 {
            head_nodes.push(node_num);
        }
        let nw = compute_node_weight(&aln, &children_coords, parent_start, parent_end, mismatch_penalty);
        let ew = compute_edge_weight(
            &nodes[previous_node],
            &aln,
            &children_coords,
            parent_start,
            parent_end,
            gap_open,
            gap_extend,
        );
        nodes.push(aln);
        node_weights.push(nw);
        adj.push(Vec::new());
        adj[previous_node].push((node_num, ew));
        previous_node = node_num;
    }

    // Chain alignments across different aln_ids
    let num_real_nodes = nodes.len();
    for &head_idx in &head_nodes {
        for from_idx in 1..num_real_nodes {
            let from_node = &nodes[from_idx];
            let to_node = &nodes[head_idx];
            if from_node.aln_id == to_node.aln_id {
                continue;
            }
            if from_node.query_block_end >= to_node.query_block_end {
                continue;
            }
            if from_node.is_reverse != to_node.is_reverse {
                continue;
            }
            if from_node.reference_name != to_node.reference_name {
                continue;
            }
            if to_node.reference_block_start < from_node.reference_block_end {
                continue;
            }
            let expected_dist = (to_node.query_block_end - from_node.query_block_start) as f64;
            let actual_dist = (to_node.reference_block_end - from_node.reference_block_start) as f64;
            if actual_dist > distance_factor * expected_dist {
                continue;
            }
            if spans_forbidden_interval(from_node, to_node, parent_strand, forbidden_intervals) {
                continue;
            }
            let ew = compute_edge_weight(
                from_node,
                to_node,
                &children_coords,
                parent_start,
                parent_end,
                gap_open,
                gap_extend,
            );
            adj[from_idx].push((head_idx, ew));
        }
    }

    // Add target end node
    let target_idx = nodes.len();
    let end_node = AlignedBlock {
        aln_id: -2,
        query_name: "end".to_string(),
        reference_name: "end".to_string(),
        query_block_start: query_length,
        query_block_end: query_length,
        reference_block_start: query_length,
        reference_block_end: query_length,
        is_reverse: false,
        mismatches: Vec::new(),
    };
    nodes.push(end_node);
    node_weights.push(0);
    adj.push(Vec::new());

    for idx in 0..target_idx {
        if adj[idx].is_empty() {
            let ew = compute_edge_weight(
                &nodes[idx],
                &nodes[target_idx],
                &children_coords,
                parent_start,
                parent_end,
                gap_open,
                gap_extend,
            );
            adj[idx].push((target_idx, ew));
        }
    }

    // Dijkstra shortest path matching NetworkX weight = w[u]/2 + w[v]/2 + edge_cost
    // Multiply all costs by 2 for exact integer arithmetic with identical tie-breaking!
    let total_nodes = nodes.len();
    let mut dist = vec![i64::MAX; total_nodes];
    let mut prev = vec![usize::MAX; total_nodes];
    let mut heap: BinaryHeap<Reverse<(i64, usize, usize)>> = BinaryHeap::new();
    let mut push_seq: usize = 0;

    dist[0] = 0;
    heap.push(Reverse((0, 0, 0)));

    while let Some(Reverse((d, _, u))) = heap.pop() {
        if u == target_idx {
            break;
        }
        if d > dist[u] {
            continue;
        }
        for &(v, edge_cost) in &adj[u] {
            let step = node_weights[u] + node_weights[v] + 2 * edge_cost;
            let nd = d.saturating_add(step);
            if nd < dist[v] {
                dist[v] = nd;
                prev[v] = u;
                push_seq += 1;
                heap.push(Reverse((nd, push_seq, v)));
            }
        }
    }

    if prev[target_idx] == usize::MAX {
        return BestMappingResult {
            mapped_children: Vec::new(),
            coverage: 0.0,
            seq_id: 0.0,
        };
    }

    let mut path_indices = Vec::new();
    let mut cur = prev[target_idx];
    while cur != 0 && cur != usize::MAX {
        path_indices.push(cur);
        cur = prev[cur];
    }
    path_indices.reverse();

    if path_indices.is_empty() {
        return BestMappingResult {
            mapped_children: Vec::new(),
            coverage: 0.0,
            seq_id: 0.0,
        };
    }

    let mut path_nodes: Vec<AlignedBlock> = path_indices
        .into_iter()
        .map(|i| nodes[i].clone())
        .collect();

    // trim_path_boundaries
    for i in 1..path_nodes.len() {
        let ov = node_overlap(&path_nodes[i - 1], &path_nodes[i]);
        path_nodes[i].query_block_start += ov;
        path_nodes[i].reference_block_start += ov;
    }
    path_nodes.sort_by_key(|n| n.query_block_start);

    // convert_all_children_coords
    let mut mapped_children = Vec::with_capacity(children.len());
    let mut total_bases: i64 = 0;
    let mut mismatches: i64 = 0;
    let mut insertions: i64 = 0;
    let mut deletions: i64 = 0;
    let is_rev = path_nodes[0].is_reverse;
    let ref_name = path_nodes[0].reference_name.clone();
    let strand = compute_strand(is_rev, parent_strand);

    for (child_idx, &(c_start, c_end)) in children.iter().enumerate() {
        total_bases += c_end - c_start + 1;
        let rc1 = get_relative_child_coord(parent_start, parent_end, c_start, is_rev);
        let rc2 = get_relative_child_coord(parent_start, parent_end, c_end, is_rev);
        let rel_start = rc1.min(rc2);
        let rel_end = rc1.max(rc2);

        let nearest_start = find_nearest_aligned_start(rel_start, rel_end, &path_nodes);
        let nearest_end = find_nearest_aligned_end(&path_nodes, rel_end, rel_start);

        if nearest_start != -1 && nearest_end != -1 {
            let (lifted_start, start_node) = convert_coord(nearest_start, &path_nodes);
            let (lifted_end, end_node) = convert_coord(nearest_end, &path_nodes);

            for i in (start_node + 1)..=end_node {
                deletions += path_nodes[i].query_block_start - path_nodes[i - 1].query_block_end - 1;
                insertions +=
                    path_nodes[i].reference_block_start - path_nodes[i - 1].reference_block_end - 1;
            }
            deletions += (nearest_start - rel_start) + (rel_end - nearest_end);

            for node in &path_nodes {
                let lo = node.mismatches.partition_point(|&m| m < rel_start);
                let hi = node.mismatches.partition_point(|&m| m <= rel_end);
                mismatches += (hi - lo) as i64;
            }

            mapped_children.push(MappedChildCoord {
                child_idx,
                seqid: ref_name.clone(),
                strand: strand.clone(),
                start: lifted_start.min(lifted_end) + 1,
                end: lifted_start.max(lifted_end) + 1,
            });
        } else {
            deletions += c_end - c_start + 1;
        }
    }

    let aln_len = total_bases + insertions;
    let coverage = if total_bases > 0 {
        (total_bases - deletions) as f64 / total_bases as f64
    } else {
        0.0
    };
    let seq_id = if aln_len > 0 {
        (aln_len - insertions - mismatches - deletions) as f64 / aln_len as f64
    } else {
        0.0
    };

    BestMappingResult {
        mapped_children,
        coverage,
        seq_id,
    }
}

// ---------------------------------------------------------------------------
// 4. Parallel Rust CDS / ORF Verification (exact Liftoff polish.py semantics)
// ---------------------------------------------------------------------------

pub struct CdsCheckInput {
    pub gene_key: String,
    pub tx_id: String,
    pub target_strand: String,
    pub target_intervals: Vec<(String, i64, i64)>,
    pub ref_strand: String,
    pub ref_intervals: Vec<(String, i64, i64)>,
}

pub struct CdsCheckOutput {
    pub gene_key: String,
    pub tx_id: String,
    pub matches_ref_protein: bool,
    pub valid_orf: bool,
    pub status_attr: Option<&'static str>,
}

#[inline]
fn complement_byte(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'a' => b't',
        b't' => b'a',
        b'c' => b'g',
        b'g' => b'c',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        b'r' => b'y',
        b'y' => b'r',
        b's' => b's',
        b'w' => b'w',
        b'k' => b'm',
        b'm' => b'k',
        b'b' => b'v',
        b'v' => b'b',
        b'd' => b'h',
        b'h' => b'd',
        _ => b,
    }
}

pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_byte(b)).collect()
}

#[inline]
fn translate_codon(b0: u8, b1: u8, b2: u8) -> u8 {
    let c = [
        b0.to_ascii_uppercase(),
        b1.to_ascii_uppercase(),
        b2.to_ascii_uppercase(),
    ];
    match &c {
        b"TTT" | b"TTC" => b'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" | b"CTN" => b'L',
        b"ATT" | b"ATC" | b"ATA" => b'I',
        b"ATG" => b'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" | b"GTN" => b'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"TCN" | b"AGT" | b"AGC" => b'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" | b"CCN" => b'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" | b"ACN" => b'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" | b"GCN" => b'A',
        b"TAT" | b"TAC" => b'Y',
        b"TAA" | b"TAG" | b"TGA" => b'*',
        b"CAT" | b"CAC" => b'H',
        b"CAA" | b"CAG" => b'Q',
        b"AAT" | b"AAC" => b'N',
        b"AAA" | b"AAG" => b'K',
        b"GAT" | b"GAC" => b'D',
        b"GAA" | b"GAG" => b'E',
        b"TGT" | b"TGC" => b'C',
        b"TGG" => b'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"CGN" | b"AGA" | b"AGG" => b'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" | b"GGN" => b'G',
        _ => b'X',
    }
}

pub fn translate_dna(seq: &[u8]) -> Vec<u8> {
    let n_codons = seq.len() / 3;
    let mut prot = Vec::with_capacity(n_codons);
    for i in 0..n_codons {
        prot.push(translate_codon(seq[3 * i], seq[3 * i + 1], seq[3 * i + 2]));
    }
    prot
}

fn extract_cds_sequence(
    fasta: &FastaReader,
    intervals: &[(String, i64, i64)],
    strand: &str,
) -> Result<Vec<u8>, String> {
    let mut sorted = intervals.to_vec();
    sorted.sort_by_key(|x| x.1);
    let mut seq = Vec::new();
    for (chrom, start, end) in &sorted {
        let s0 = (*start - 1).max(0) as usize;
        let e0 = (*end).max(0) as usize;
        fasta.fetch_into(chrom, s0, e0, &mut seq)?;
    }
    if strand == "-" {
        seq = reverse_complement(&seq);
    }
    for b in &mut seq {
        b.make_ascii_uppercase();
    }
    Ok(seq)
}

pub fn check_cds_batch(
    ref_fasta_path: &Path,
    target_fasta_path: &Path,
    inputs: &[CdsCheckInput],
) -> Result<Vec<CdsCheckOutput>, String> {
    let ref_fa = FastaReader::open(ref_fasta_path)?;
    let target_fa = FastaReader::open(target_fasta_path)?;

    let results: Result<Vec<CdsCheckOutput>, String> = inputs
        .par_iter()
        .map(|item| {
            let target_cds =
                extract_cds_sequence(&target_fa, &item.target_intervals, &item.target_strand)?;
            let ref_cds =
                extract_cds_sequence(&ref_fa, &item.ref_intervals, &item.ref_strand)?;
            let target_prot = translate_dna(&target_cds);
            let ref_prot = translate_dna(&ref_cds);
            let matches_ref_protein = target_prot == ref_prot;

            let (valid_orf, status_attr) = if target_prot.len() < 3 {
                (false, Some("partial_ORF"))
            } else if target_prot[0] != b'M' {
                (false, Some("missing_start_codon"))
            } else if *target_prot.last().unwrap() != b'*' {
                (false, Some("missing_stop_codon"))
            } else if target_prot[..target_prot.len() - 1].contains(&b'*') {
                (false, Some("inframe_stop_codon"))
            } else {
                (true, None)
            };

            Ok(CdsCheckOutput {
                gene_key: item.gene_key.clone(),
                tx_id: item.tx_id.clone(),
                matches_ref_protein,
                valid_orf,
                status_attr,
            })
        })
        .collect();
    results
}

// ---------------------------------------------------------------------------
// 5. Semi-Global Affine-Gap Polish Aligner (exact Liftoff sg_dx parity)
// ---------------------------------------------------------------------------

#[inline]
fn polish_sub_score(q: u8, r: u8, coding_match: i32, noncoding_match: i32, mismatch: i32) -> i32 {
    if q.eq_ignore_ascii_case(&r) {
        if q.is_ascii_uppercase() && r.is_ascii_lowercase() {
            coding_match
        } else {
            noncoding_match
        }
    } else {
        mismatch
    }
}

/// Semi-global affine-gap alignment (`sg_dx`: free gaps at start/end of target `r`,
/// penalized gaps at start/end of query `q`).
/// Returns `(cigar_string, target_start_offset)` matching `liftoff/polish.py`.
pub fn polish_align_exon(
    ref_exon_seq: &str,
    target_seq: &str,
    hard_clip_start: i64,
    coding_match: i32,
    noncoding_match: i32,
    mismatch: i32,
    gap_open: i32,
    gap_extend: i32,
) -> (String, usize) {
    let q = ref_exon_seq.as_bytes();
    let r = target_seq.as_bytes();
    let m = q.len();
    let n = r.len();
    if m == 0 || n == 0 {
        return (String::new(), 0);
    }

    const NEG_INF: i32 = i32::MIN / 4;
    // Traceback bits per cell:
    // bits 0..2: H source (0 = diag, 1 = E (gap in q / D), 2 = F (gap in r / I))
    // bit 2: E came from E extend (1) vs H open (0)
    // bit 3: F came from F extend (1) vs H open (0)
    let stride = n + 1;
    let mut tb = vec![0u8; (m + 1) * stride];

    let mut h_prev = vec![0i32; stride]; // free leading gaps in target r
    let mut f_prev = vec![NEG_INF; stride];
    let mut h_curr = vec![NEG_INF; stride];
    let mut f_curr = vec![NEG_INF; stride];

    for i in 1..=m {
        // Penalized leading gaps in query q (deletion of q / I in SAM)
        let init_gap = -(gap_open + (i as i32 - 1) * gap_extend);
        h_curr[0] = init_gap;
        f_curr[0] = init_gap;
        tb[i * stride] = 2 | (if i > 1 { 8 } else { 0 });

        let mut e_val = NEG_INF;
        let qi = q[i - 1];
        let row_off = i * stride;

        for j in 1..=n {
            // F[i][j]: gap in target r (consume q[i-1])
            let f_open = h_prev[j] - gap_open;
            let f_ext = f_prev[j] - gap_extend;
            let (f_best, f_is_ext) = if f_ext >= f_open {
                (f_ext, true)
            } else {
                (f_open, false)
            };
            f_curr[j] = f_best;

            // E[i][j]: gap in query q (consume r[j-1])
            let e_open = h_curr[j - 1] - gap_open;
            let e_ext = e_val - gap_extend;
            let (e_best, e_is_ext) = if e_ext >= e_open {
                (e_ext, true)
            } else {
                (e_open, false)
            };
            e_val = e_best;

            // Diagonal match/mismatch
            let diag = h_prev[j - 1]
                + polish_sub_score(qi, r[j - 1], coding_match, noncoding_match, mismatch);

            let (h_best, h_src) = if diag >= e_best && diag >= f_best {
                (diag, 0u8)
            } else if f_best >= e_best {
                (f_best, 2u8)
            } else {
                (e_best, 1u8)
            };
            h_curr[j] = h_best;

            let mut code = h_src;
            if e_is_ext {
                code |= 4;
            }
            if f_is_ext {
                code |= 8;
            }
            tb[row_off + j] = code;
        }
        std::mem::swap(&mut h_prev, &mut h_curr);
        std::mem::swap(&mut f_prev, &mut f_curr);
    }

    // Free trailing gaps in target r: pick best j in 0..=n along row m
    let mut best_j = 0usize;
    let mut best_score = NEG_INF;
    for j in 0..=n {
        if h_prev[j] >= best_score {
            best_score = h_prev[j];
            best_j = j;
        }
    }

    // Traceback from (m, best_j) back to i == 0
    let mut ops_rev: Vec<u8> = Vec::with_capacity(m + n);
    let mut i = m;
    let mut j = best_j;
    let mut state = 0u8; // 0 = H, 1 = E, 2 = F

    while i > 0 {
        let code = tb[i * stride + j];
        if state == 0 {
            let h_src = code & 3;
            if h_src == 0 {
                // Match or mismatch
                let op = if q[i - 1].eq_ignore_ascii_case(&r[j - 1]) {
                    b'='
                } else {
                    b'X'
                };
                ops_rev.push(op);
                i -= 1;
                j -= 1;
            } else if h_src == 1 {
                state = 1;
            } else {
                state = 2;
            }
        } else if state == 1 {
            // E: gap in query q -> 'D' in SAM (consumes r)
            ops_rev.push(b'D');
            let e_ext = (code & 4) != 0;
            j -= 1;
            if !e_ext {
                state = 0;
            }
        } else {
            // F: gap in target r -> 'I' in SAM (consumes q)
            ops_rev.push(b'I');
            let f_ext = (code & 8) != 0;
            i -= 1;
            if !f_ext {
                state = 0;
            }
        }
    }

    let target_start_offset = j;
    ops_rev.reverse();

    // Condense CIGAR string (strip leading D if any, prepend hard_clip_start H)
    let mut start_idx = 0usize;
    while start_idx < ops_rev.len() && ops_rev[start_idx] == b'D' {
        start_idx += 1;
    }

    let mut cigar = String::with_capacity(64);
    if hard_clip_start > 0 {
        cigar.push_str(&format!("{}H", hard_clip_start));
    }
    let slice = &ops_rev[start_idx..];
    if !slice.is_empty() {
        let mut cur_op = slice[0];
        let mut run_len = 1usize;
        for &op in &slice[1..] {
            if op == cur_op {
                run_len += 1;
            } else {
                cigar.push_str(&format!("{}{}", run_len, cur_op as char));
                cur_op = op;
                run_len = 1;
            }
        }
        cigar.push_str(&format!("{}{}", run_len, cur_op as char));
    }

    (cigar, target_start_offset)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn test_translate_and_revcomp() {
        assert_eq!(reverse_complement(b"ATGCCC"), b"GGGCAT");
        assert_eq!(translate_dna(b"ATGTTTTAA"), b"MF*");
        assert_eq!(translate_dna(b"ATGGGNCCNTGA"), b"MGP*");
    }

    #[test]
    fn test_polish_align_exon_exact_and_gap() {
        let (cigar, offset) =
            polish_align_exon("ACGTACGT", "ttacgtacgttt", 0, 3, 2, -4, 10, 1);
        assert_eq!(offset, 2);
        assert_eq!(cigar, "8=");

        let (cigar2, offset2) =
            polish_align_exon("AAAAACCCCC", "ttaaaaaggccccctt", 5, 3, 2, -4, 10, 1);
        assert_eq!(offset2, 2);
        assert_eq!(cigar2, "5H5=2D5=");
    }

    #[test]
    fn test_sam_and_paf_cigar_parity() {
        let tmp = std::env::temp_dir();
        let sam_path = tmp.join("dingolift_unit_test.sam");
        let paf_path = tmp.join("dingolift_unit_test.paf");

        // Forward gene G1 (len 100) aligned at target pos 500 (0-based), reverse gene G2 (len 100) aligned rc at 900
        {
            let mut sf = File::create(&sam_path).unwrap();
            writeln!(sf, "@SQ\tSN:tchr1\tLN:5000").unwrap();
            writeln!(sf, "G1\t0\ttchr1\t501\t60\t40=1X9=2D50=\t*\t0\t0\t*\t*").unwrap();
            writeln!(sf, "G2\t16\ttchr1\t901\t60\t50=2I48=\t*\t0\t0\t*\t*").unwrap();
        }
        {
            let mut pf = File::create(&paf_path).unwrap();
            writeln!(
                pf,
                "G1\t100\t0\t100\t+\ttchr1\t5000\t500\t602\t99\t102\t60\tcg:Z:40=1X9=2D50="
            )
            .unwrap();
            writeln!(
                pf,
                "G2\t100\t0\t100\t-\ttchr1\t5000\t900\t998\t98\t100\t60\tcg:Z:50=2I48="
            )
            .unwrap();
        }

        let mut bounds = FxHashMap::default();
        bounds.insert("G1".to_string(), (101, 200));
        bounds.insert("G2".to_string(), (301, 400));
        bounds.insert("G3_UNMAPPED".to_string(), (501, 600));
        let mut children = FxHashMap::default();
        children.insert("G1".to_string(), vec![(101, 145), (155, 200)]);
        children.insert("G2".to_string(), vec![(301, 340), (360, 400)]);
        children.insert("G3_UNMAPPED".to_string(), vec![(501, 600)]);

        {
            let mut sf = OpenOptions::new().append(true).open(&sam_path).unwrap();
            writeln!(sf, "G3_UNMAPPED\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*").unwrap();
        }

        let (sam_res, sam_unm) =
            parse_alignment_files(&[sam_path.as_path()], &bounds, &children, "chrm_by_chrm")
                .unwrap();
        let (paf_res, paf_unm) =
            parse_alignment_files(&[paf_path.as_path()], &bounds, &children, "chrm_by_chrm")
                .unwrap();
        assert_eq!(sam_unm, vec!["G3_UNMAPPED".to_string()]);
        assert_eq!(paf_unm, vec!["G3_UNMAPPED".to_string()]);
        assert_eq!(sam_res.len(), 2);
        assert_eq!(paf_res.len(), 2);

        for ((k1, b1), (k2, b2)) in sam_res.iter().zip(paf_res.iter()) {
            assert_eq!(k1, k2);
            assert_eq!(b1.len(), b2.len());
            for (x, y) in b1.iter().zip(b2.iter()) {
                assert_eq!(x.query_block_start, y.query_block_start);
                assert_eq!(x.query_block_end, y.query_block_end);
                assert_eq!(x.reference_block_start, y.reference_block_start);
                assert_eq!(x.reference_block_end, y.reference_block_end);
                assert_eq!(x.is_reverse, y.is_reverse);
                assert_eq!(x.mismatches, y.mismatches);
            }
        }

        // Run find_best_mapping on G1 and verify exact projected exon coordinates
        let g1_blocks = sam_res[0].1.clone();
        let best = find_best_mapping(
            g1_blocks,
            101,
            200,
            "+",
            &[(101, 145), (155, 200)],
            0,
            0,
            "",
            2,
            2,
            1,
            2.0,
            &[],
        );
        assert_eq!(best.mapped_children.len(), 2);
        // Exon 1 (rel 0..=44) -> ref 500..=544 -> 1-based 501..=545
        assert_eq!(best.mapped_children[0].start, 501);
        assert_eq!(best.mapped_children[0].end, 545);
        // Exon 2 (rel 54..=99, after 2D at rel 50) -> ref 556..=601 -> 1-based 557..=602
        assert_eq!(best.mapped_children[1].start, 557);
        assert_eq!(best.mapped_children[1].end, 602);

        let _ = std::fs::remove_file(&sam_path);
        let _ = std::fs::remove_file(&paf_path);
    }

    #[test]
    fn test_fasta_mmap_and_flank_extract() {
        let tmp = std::env::temp_dir();
        let fa_path = tmp.join("dingolift_unit_ref.fa");
        let out_path = tmp.join("dingolift_unit_genes.fa");
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1 desc").unwrap();
            writeln!(f, "ACGTACGTAC").unwrap();
            writeln!(f, "GGTTAACCGG").unwrap();
        }
        let upd = extract_gene_sequences(
            &fa_path,
            &[("G1".to_string(), "chr1".to_string(), 5, 14)],
            None,
            0.0,
            &out_path,
            false,
        )
        .unwrap();
        assert_eq!(upd, vec![("G1".to_string(), 5, 14)]);
        let content = std::fs::read_to_string(&out_path).unwrap();
        assert_eq!(content, ">G1\nACGTACGGTT\n");

        let _ = std::fs::remove_file(&fa_path);
        let _ = std::fs::remove_file(&out_path);
    }
}
